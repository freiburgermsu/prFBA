#!/usr/bin/env python
"""Consensus vote vs union on the GEM flux harness's MAG arms (pre-declared test).

Spec: gem_flux_validation/VOTE_MAG_ARMS_PREDECLARE.md (sha256 d9ef6938...9b8f; written before
any MAG-arm vote genome was built or scored). Template: flux_gem.py (the 16S GEM run); its model
builder, readouts and prFBA solver are imported from it, not copied. What is MAG-specific here:
the records (score_mag's ASV-schema records rebuilt from the stored panel skani hits, the
selection re-run with mag_skani_hits.ANI_KNOBS), the vote's stage 0 (the caller's ANI_KNOBS),
the PGFam store for the panel neighbours, and the genome cache (private, atomic writes).

Arms (per organism, for mag_c100_excl and mag_c50_excl):
  union   the harness's stored MAG arm, unchanged (k/n over the selected reps; plan.json reps,
          stored model in gem_flux_validation/data/main).
  vote    primary. Neighbours from the selection AUDIT (sel['decisions'], the first 100 by rank),
          stage 0 with ANI_KNOBS (coverage = aligned_len/asv_len = AF_query/100 >= 0.15,
          identity = ANI/100 >= 0.83, edlib_identity None passes), sorted (-identity,
          -align_score), one neighbour per species, K 100, w = exp(-(id1 - id)/tau), tau 0.02,
          reps_first False (pfunc_estimator._assemble); no survivor -> the selected reps at w 1.
          Keep filter (neighbours with a non-empty PGFam set), q_p, THR 0.5 - 1e-12, carriers
          TOPC 8, donor walk-down (first carrier whose PATRIC dict has a feature in the family),
          F2 = PGFam-less-only functions of the reps at k/n.
  e1      exploratory: stage 0 with the 16S constants as the port ships
          (pfunc_estimator.neighbours_from_decisions unchanged: coverage >= 0.90, floor 0.865).
  e2      exploratory: the primary at tau 0.05.
Pricing: p = 1 for every feature (prFBA two-tier) in both arms (primary).

Stages
  hoods     records + selection (asserted equal to the stored harness picks), neighbourhoods of
            the three variants, PGFam vote and carriers -> hoods.pkl, pgfam_store.pkl,
            hoods_summary.json, fetch_needed.txt
  fetch     carriers absent from both genome caches -> genome_cache/ (BV-BRC, PATRIC only)
  genomes   vote function sets (donors + F2) per arm and variant -> genomes/<gid>.json,
            genomes_summary.json, fetch_needed_round2.txt (uncached carriers the walk-down
            skipped: fetch them and re-run genomes until the list is empty)
  describe  the pre-declared descriptive counts                -> describe.json
  run       per organism models (flux_gem.build_family, base gapfill, readouts) + prFBA p = 1
                                                               -> rows/<gid>.json
  control   the runner on one organism's stored truth and mag_c100_excl arms
  score     flux_gem_mag_score.py                              -> cells.csv, summary.json

Reads (never writes) ~/Documents/prFBA: gem_flux_validation/ (plan, stored rows and models),
mag_validation/ (hits, manifests, cells, panel PGFam index), bvbrc_cache/ (genome dicts and
genome_gene_families.json), the 16S benchmark bulk consensus/work/pgfam_sets.pkl. Writes only
under consensus/work/flux_gem_mag/.

Run under PYTHONPATH=~/Documents/ModelSEEDpy-c2e31a0 (the pin is checked) for run/control.
Interpreter: ~/Documents/py_venv/bin/python. CPU only: gapfilling/ATP correction/LPs have no GPU
path (gf_core docstring); the neighbourhood math is small set arithmetic.
Memory (run): one organism needs 1-4 new model builds (141/32/14/13 of 200); each model is freed
once written and solved. Launch under systemd-run --user -p MemoryMax=16G -p OOMPolicy=kill with
--workers 5 (5 x 2.8 GB peak per worker = 14 GB); stage_run checks FM's 20 GB floor first, and a
worker killed by the OOM killer stops the run (BrokenProcessPool, exit 3) instead of hanging it.
"""
from __future__ import annotations

import argparse
import csv
import gc
import gzip
import json
import os
import pickle
import sys
import threading
import time
import traceback
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import flux_gem as FG  # noqa: E402  (puts the live tree and gem_flux_validation/scripts on sys.path)

REPO = FG.REPO
GFV = FG.GFV
PLAN = FG.PLAN
STORED = FG.STORED
MV = os.path.join(REPO, "mag_validation")
D100_SCRIPTS = os.path.join(REPO, "region_validation_d100", "scripts")
LIVE_WORK = os.path.join(REPO, "region_validation", "shared_reference", "picrust2_matching_review",
                         "consensus", "work")
PGFAM_SETS_16S = os.path.join(LIVE_WORK, "pgfam_sets.pkl")          # read-only
HOODS_16S = os.path.join(LIVE_WORK, "flux_gem", "hoods.pkl")         # read-only (parity check)
PGFAM_CACHE = os.path.join(REPO, "bvbrc_cache", "genome_gene_families.json")  # read-only, streamed
SHARED_CACHE = FG.GENOME_CACHE                                       # read-only
OUT = os.path.join(HERE, "work", "flux_gem_mag")
PRIV_CACHE = os.path.join(OUT, "genome_cache")

ARMS = {"mag_c100_excl": "c100_x0", "mag_c50_excl": "c50_x0"}       # = plan.MAGA
COMPL = {"c100_x0": "1.0", "c50_x0": "0.5"}
VARIANTS = ("vote", "e1", "e2")
K = 100
TAU = 0.02
TAU_E2 = 0.05
HITS_USED = 100
THR = FG.THR
TOPC = FG.TOPC
ANI_EXCL = 95.0


def log(m):
    print(time.strftime("%H:%M:%S"), m, flush=True)


def _paths_like_plan():
    """sys.path as plan.py has it when it recomputes the MAG picks (mag_validation and the d100
    scripts first; _common resolved from the d100 tree before score_mag inserts its own)."""
    for p in (MV, D100_SCRIPTS):
        if p in sys.path:
            sys.path.remove(p)
        sys.path.insert(0, p)
    import _common  # noqa: F401  (resolved from the d100 tree, as in plan.py)


def atomic_json(obj, path, **kw):
    tmp = f"{path}.tmp.{os.getpid()}"
    with open(tmp, "w") as fh:
        json.dump(obj, fh, **kw)
    os.replace(tmp, path)


def atomic_pickle(obj, path):
    tmp = f"{path}.tmp.{os.getpid()}"
    with open(tmp, "wb") as fh:
        pickle.dump(obj, fh, protocol=5)
    os.replace(tmp, path)


# ============================================================================ genome caches
def genome_path(gid):
    """The shared cache (read-only) first, then the private one."""
    for d in (SHARED_CACHE, PRIV_CACHE):
        p = os.path.join(d, f"{gid}.json")
        if os.path.exists(p):
            return p
    return None


def cached(gid):
    return genome_path(gid) is not None


_GD = {}
_FF = {}


def genome_dict(gid):
    """BV-BRC PATRIC-only genome dict (build_synthetic_genomes.load_source_genome filters on read)."""
    if gid not in _GD:
        import build_synthetic_genomes as BSG
        p = genome_path(gid)
        _GD[gid] = BSG.load_source_genome(p) if p else None
    return _GD[gid]


def fams_of(gid):
    if gid not in _FF:
        gd = genome_dict(gid)
        _FF[gid] = None if gd is None else FG.fam_fns(gd)
    return _FF[gid]


def fetch_one(gid):
    """Fetch one genome into the PRIVATE cache, atomically (tmp + os.replace); never the shared one."""
    import build_synthetic_genomes as BSG
    t = time.time()
    if cached(gid):
        return gid, True, 0.0, ""
    try:
        g = BSG.fetch_source_genome(str(gid), "fast")
        os.makedirs(PRIV_CACHE, exist_ok=True)
        path = os.path.join(PRIV_CACHE, f"{gid}.json")
        tmp = f"{path}.tmp.{os.getpid()}.{threading.get_ident()}"
        with open(tmp, "w") as fh:
            json.dump(g, fh)
        os.replace(tmp, path)
        return gid, cached(gid), round(time.time() - t, 1), ""
    except Exception as exc:  # noqa: BLE001
        return gid, False, round(time.time() - t, 1), f"{type(exc).__name__}: {str(exc)[:160]}"


# ============================================================================ records
def load_mag_inputs(gids):
    """The stored panel skani hits, manifests and harness cells of the sample's c100/c50 MAGs
    (the inputs plan.recompute_mag reads; that function returns only the picks)."""
    want = {f"{g}_{t}": (g, t) for g in gids for t in ARMS.values()}
    batch_of = {}
    for b in sorted(os.listdir(f"{MV}/batches")):
        for line in open(f"{MV}/batches/{b}"):
            batch_of[line.strip()] = b
    meta, hits = {}, defaultdict(list)
    for b in sorted({batch_of[g] for g in gids}):
        for r in json.load(open(f"{MV}/manifests/{b}.json"))["rows"]:
            if r["mag"] in want:
                meta[r["mag"]] = r
        with open(f"{MV}/hits/{b}.tsv") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                q = os.path.basename(row["Query_file"])[:-4]
                if q in want:
                    hits[q].append(dict(ref=os.path.basename(row["Ref_file"])[:-4],
                                        ani=float(row["ANI"]),
                                        af_query=float(row["Align_fraction_query"]),
                                        af_ref=float(row["Align_fraction_ref"])))
    cells = {}
    for r in csv.DictReader(open(f"{MV}/out/mag_cells_all.csv")):
        if r["contamination"] == "0" and r["completeness"] in ("1.0", "0.5"):
            cells[(r["genome_id"], r["completeness"], r["regime"])] = r
    return meta, hits, cells


# ============================================================================ neighbours
def stage0(decs, knobs):
    """select_references stage 0 on audit decisions with the caller's knobs (the MAG analogue of
    pfunc_estimator.neighbours_from_decisions' hard-coded 16S constants): coverage >= cov_min,
    |SW - edlib| <= swed_max (None passes), identity >= family_floor (and not marked
    identity_floor by the selector). Survivors sorted (-identity, -align_score), stable."""
    surv = []
    for d in decs:
        cov, agree, ident = d.get("coverage"), d.get("edlib_agreement"), d.get("identity")
        if cov is None or ident is None or cov < knobs["cov_min"]:
            continue
        if agree is not None and agree > knobs["swed_max"]:
            continue
        if ident < knobs["family_floor"] or d.get("stage") == "identity_floor":
            continue
        surv.append(d)
    surv.sort(key=lambda d: (-d["identity"], -d["align_score"]))
    return surv


def neighbours(sel, knobs, tau=TAU, hits_used=HITS_USED, info=None):
    """The vote's neighbour list [(gid, w)] from a selection audit, stage 0 with `knobs`;
    everything after stage 0 is pfunc_estimator._assemble (dedup species, K, reps_first False,
    fallback = the reps at w 1), as neighbours_from_decisions does."""
    import pfunc_estimator as P
    reps = [(str(s["genome_id"]), s.get("identity"), s.get("species")) for s in sel.get("selected") or []]
    decs = list(sel.get("decisions") or [])
    order = sorted(range(len(decs)), key=lambda i: (decs[i].get("rank")
                                                    if decs[i].get("rank") is not None else i, i))
    decs = [decs[i] for i in order[:hits_used]]
    surv = stage0(decs, knobs)
    survivors = [(str(d["genome_id"]), float(d["identity"]), d.get("species")) for d in surv]
    return [(str(g), float(w)) for g, w in P._assemble(reps, survivors, "species", K, tau, False, info)]


def vote_hood(nb, sets):
    """flux_gem.stage_hoods' vote on one neighbour list (flux_gem.py:96-130, without the R1/R2
    reaction prevalence): keep filter, q by np.bincount / w.sum(), voted families q >= THR,
    carriers in -w order (list order breaks ties), at most TOPC."""
    import numpy as np
    wall = sum(w for _, w in nb)
    keep = [(g, w) for g, w in nb if g in sets and len(sets[g])]
    w_nopg = wall - sum(w for _, w in keep)
    if not keep:
        return {"nbrs": [], "q": {}, "carriers": {}, "n_raw": len(nb), "n_cons": 0,
                "w_nopgfam_share": 1.0 if wall else 0.0}
    gids = [g for g, _ in keep]
    w = np.array([x for _, x in keep], dtype=float)
    arrs = [sets[g] for g in gids]
    cat = np.concatenate(arrs)
    owner = np.repeat(np.arange(len(arrs)), [len(x) for x in arrs])
    u, inv = np.unique(cat, return_inverse=True)
    q = np.bincount(inv, weights=w[owner], minlength=u.size) / w.sum()
    qd = {int(f): float(x) for f, x in zip(u, q)}
    cons = [int(f) for f in u[q >= THR]]
    order = sorted(range(len(gids)), key=lambda j: -w[j])
    cs = {f: [] for f in cons}
    consset = set(cons)
    for j in order:
        for f in sets[gids[j]]:
            f = int(f)
            if f in consset and len(cs[f]) < TOPC:
                cs[f].append(gids[j])
    return {"nbrs": keep, "q": qd, "carriers": cs, "n_raw": len(nb), "n_cons": len(cons),
            "w_nopgfam_share": w_nopg / wall if wall else 0.0}


def parity_16s(sets16, n=40):
    """(1) vote_hood on the stored 16S neighbour lists reproduces the stored q and carriers of
    flux_gem's hoods.pkl; returns the number of records checked."""
    with open(HOODS_16S, "rb") as fh:
        hoods = pickle.load(fh)["hoods"]
    keys = sorted(k for k, h in hoods.items() if h["nbrs"])[:n]
    for k in keys:
        h = hoods[k]
        mine = vote_hood([(g, w) for g, w in h["nbrs"]], sets16)
        assert mine["nbrs"] == [(g, w) for g, w in h["nbrs"]], k
        assert mine["q"] == h["q"], k
        assert mine["carriers"] == h["carriers"], k
    del hoods
    return len(keys)


# ============================================================================ hoods
def stage_hoods(a):
    import numpy as np
    _paths_like_plan()
    import pfunc_estimator as P
    import select_references as SR
    import score_mag as SM
    from mag_skani_hits import ANI_KNOBS
    os.makedirs(OUT, exist_ok=True)
    plan = json.load(open(PLAN))["organisms"]
    gids = sorted(plan)
    kn_mag = {**SR.DEFAULT_KNOBS, **ANI_KNOBS}
    kn_16s = dict(SR.DEFAULT_KNOBS)
    t0 = time.time()
    meta, hits, cells = load_mag_inputs(gids)
    log(f"hoods: inputs for {len(meta)} MAGs ({sum(len(v) for v in hits.values())} hits) in {time.time() - t0:.0f}s")
    pgf = SM.load_pgfams()
    log(f"hoods: panel PGFam index (selector gene provider) {len(pgf)} genomes")
    recs = {}
    chk = Counter()
    for g in gids:
        o = plan[g]
        src_tid = SM.src_taxon(g)
        for arm, tier in ARMS.items():
            qname = f"{g}_{tier}"
            m = meta[qname]
            raw = hits.get(qname, [])
            pool = SM.exclude_hits(raw, g, src_tid)
            rec, _b = SM.build_record(qname, pool, m["src_bp"] + m["contam_bp"])
            sel = SR.select_representatives(rec, knobs=ANI_KNOBS,
                                            gene_provider=lambda x: set(pgf.get(x) or ()))
            picks = [str(x["genome_id"]) for x in (sel.get("selected") or [])]
            st = cells.get((g, COMPL[tier], "exclude")) or {}
            assert (picks[0] if picks else "") == (st.get("anchor") or ""), (qname, picks, st.get("anchor"))
            assert len(picks) == int(st.get("n_selected") or 0), (qname, picks, st.get("n_selected"))
            assert picks == o["arms"][arm]["reps"], (qname, picks, o["arms"][arm]["reps"])
            chk["picks_equal_stored"] += 1
            # stage-0 parity: the ANI_KNOBS filter over the whole audit equals the selector's own
            # stage-0 survivors (every decision not excluded at reliability_gate/identity_floor/tier_floor)
            if picks:
                mine = {id(d) for d in stage0(sel["decisions"], kn_mag)}
                theirs = {id(d) for d in sel["decisions"]
                          if d["stage"] not in ("reliability_gate", "identity_floor", "tier_floor")}
                assert mine == theirs, (qname, "stage-0 parity")
                chk["stage0_parity"] += 1
            banned = {h["ref"] for h in raw if h["ani"] >= ANI_EXCL} | {g}
            ani_of = {}
            for h in raw:
                ani_of[h["ref"]] = max(ani_of.get(h["ref"], -1.0), h["ani"])
            recs[(g, arm)] = {"sel": sel, "picks": picks, "banned": banned, "ani_raw": ani_of,
                              "n_hits_raw": len(raw), "n_hits_excl": len(pool),
                              "n_decisions": len(sel.get("decisions") or [])}
    log(f"hoods: selection recomputed, {dict(chk)}")
    # ---- neighbour lists
    nbl, info_of = {}, {}
    for (g, arm), r in recs.items():
        if not r["picks"]:
            continue
        sel = r["sel"]
        for var in VARIANTS:
            info = {}
            if var == "vote":
                nb = neighbours(sel, kn_mag, TAU, info=info)
            elif var == "e2":
                nb = neighbours(sel, kn_mag, TAU_E2, info=info)
            else:
                nb = [(str(x), float(w)) for x, w in
                      P.neighbours_from_decisions(sel, dedup="species", K=K, tau=TAU, reps_first=False,
                                                  info=info, hits_used=HITS_USED)]
                # my stage-0 generalisation with the 16S constants == the port's function
                assert neighbours(sel, kn_16s, TAU) == nb, (g, arm, "16S parity")
                chk["e1_parity_with_port"] += 1
            nbl[(g, arm, var)] = nb
            info_of[(g, arm, var)] = info
        # hit cap: would survivors beyond the first 100 hits change the primary list?
        if r["n_decisions"] > HITS_USED:
            chk["records_over_100_hits"] += 1
            if neighbours(sel, kn_mag, TAU, hits_used=10 ** 9) != nbl[(g, arm, "vote")]:
                chk["records_where_cap_changes_neighbours"] += 1
    # ---- PGFam store: the 16S benchmark's sets, then one streaming pass for the rest
    need = set(gids)
    for (g, arm), r in recs.items():
        need |= set(r["picks"])
    for nb in nbl.values():
        need |= {x for x, _ in nb}
    t0 = time.time()
    with open(PGFAM_SETS_16S, "rb") as fh:
        ps = pickle.load(fh)
    vocab16, sets16 = ps["vocab"], ps["sets"]
    del ps
    n_par = parity_16s(sets16)
    chk["vote_parity_with_16s_hoods"] = n_par
    have = need & set(sets16)
    missing = sorted(need - set(sets16))
    log(f"hoods: need {len(need)} PGFam sets; {len(have)} in the 16S benchmark sets, {len(missing)} to stream "
        f"({time.time() - t0:.0f}s); vote parity with the 16S hoods on {n_par} records")
    store_src = {}
    fam_str = {}
    for x in have:
        fam_str[x] = [vocab16[i] for i in sets16[x]]
        store_src[x] = "pgfam_sets_16s"
    del sets16, vocab16
    absent = []
    if missing:
        st = P.PGFamStore()
        t0 = time.time()
        stats = st.ensure(missing, cache_path=PGFAM_CACHE, side_path=None, fetch=False, log=log)
        log(f"hoods: streamed {PGFAM_CACHE} in {time.time() - t0:.0f}s: {stats}")
        for x in missing:
            s = st.get(x)
            if s is None:
                absent.append(x)
                continue
            fam_str[x] = sorted(s)
            store_src[x] = "genome_gene_families_stream"
        del st
    vocab = sorted({p for v in fam_str.values() for p in v})
    vidx = {p: i for i, p in enumerate(vocab)}
    sets = {x: np.array(sorted({vidx[p] for p in v}), dtype=np.int32) for x, v in fam_str.items()}
    del fam_str
    atomic_pickle({"vocab": vocab, "sets": sets, "source": store_src, "absent": absent,
                   "pgfam_cache": {"path": PGFAM_CACHE, "size": os.path.getsize(PGFAM_CACHE),
                                   "mtime": os.path.getmtime(PGFAM_CACHE)}},
                  os.path.join(OUT, "pgfam_store.pkl"))
    chk["pgfam_absent"] = len(absent)
    chk["pgfam_empty"] = sum(1 for x in sets.values() if not len(x))
    # ---- vote, carriers, gene capture, leak assertions
    hoods, need_fetch = {}, set()
    f1_mismatch = []
    for (g, arm), r in sorted(recs.items()):
        o = plan[g]
        a_ = o["arms"][arm]
        key = f"{g}__{arm}"
        T = set(int(x) for x in sets.get(g, []))
        base = {"gid": g, "arm": arm, "reps": r["picks"], "n_hits_raw": r["n_hits_raw"],
                "n_hits_excl": r["n_hits_excl"], "n_decisions": r["n_decisions"]}
        if not r["picks"]:
            hoods[key] = {**base, "answered": False}
            continue
        U = set()
        for x in r["picks"]:
            U |= set(int(f) for f in sets.get(x, []))
        f1_u = (2 * len(T & U) / (len(T) + len(U))) if (T or U) else None
        f1_plan = (a_.get("pgfam") or {}).get("f1")
        if f1_plan is None or f1_u is None or abs(f1_u - f1_plan) > 1e-12:
            f1_mismatch.append((key, f1_u, f1_plan))
        tax = SM.src_taxon(g)
        src_sp = SR._norm(o["lineage"].get("species"))
        sp_of = {str(d["genome_id"]): d.get("species") for d in r["sel"]["decisions"]}
        hv = {}
        for var in VARIANTS:
            nb = nbl[(g, arm, var)]
            h = vote_hood(nb, sets)
            for x, _w in nb:
                assert x not in r["banned"], (key, var, x, "source or ANI >= 95 reference among neighbours")
                assert SM.src_taxon(x) != tax, (key, var, x, "source taxon among neighbours")
                assert r["ani_raw"].get(x, 0.0) < ANI_EXCL, (key, var, x)
            for f, lst in h["carriers"].items():
                for x in lst:
                    assert x not in r["banned"] and SM.src_taxon(x) != tax, (key, var, x, "carrier leak")
            chk["leak_checked_lists"] += 1
            wall = sum(w for _, w in nb)
            V = set(h["carriers"])
            f1_v = (2 * len(T & V) / (len(T) + len(V))) if (T or V) else None
            info = info_of[(g, arm, var)]
            h.update({"applied": bool(h["nbrs"]), "fallback_reps": bool(info.get("fallback_reps")),
                      "n_stage0": info.get("n_stage0"), "nbrs_raw": nb,
                      "w_src_species_share": (sum(w for x, w in nb if src_sp and SR._norm(sp_of.get(x)) == src_sp)
                                              / wall) if wall else 0.0,
                      "added": len(V - U), "removed": len(U - V), "differs": V != U,
                      "f1_vote": f1_v, "f1_union": f1_u})
            for f, lst in h["carriers"].items():
                if lst and not cached(lst[0]):
                    need_fetch.add(lst[0])
            hv[var] = h
        hoods[key] = {**base, "answered": True, "union_families": sorted(U), "truth_n": len(T),
                      "f1_plan": f1_plan, "variants": hv}
    if f1_mismatch:
        json.dump(f1_mismatch, open(os.path.join(OUT, "f1_mismatch.json"), "w"), indent=1)
    assert not f1_mismatch, f"{len(f1_mismatch)} union PGFam F1 differ from plan.json (f1_mismatch.json)"
    chk["union_f1_equal_plan"] = sum(1 for h in hoods.values() if h.get("answered"))
    cross = 0
    for g in gids:
        h50 = hoods.get(f"{g}__mag_c50_excl")
        r100 = recs[(g, "mag_c100_excl")]
        if h50 and h50.get("answered"):
            cross += sum(1 for x, _ in h50["variants"]["vote"]["nbrs_raw"]
                         if r100["ani_raw"].get(x, 0.0) >= ANI_EXCL)
    chk["c50_vote_neighbours_at_ani95_in_c100_hits"] = cross
    atomic_pickle({"hoods": hoods, "vocab": vocab}, os.path.join(OUT, "hoods.pkl"))
    with open(os.path.join(OUT, "fetch_needed.txt"), "w") as fh:
        fh.write("\n".join(sorted(need_fetch)) + ("\n" if need_fetch else ""))
    summ = {"checks": dict(chk), "fetch_needed_round1": len(need_fetch),
            "pgfam_store": {"n": len(sets), "by_source": dict(Counter(store_src.values())),
                            "absent": len(absent), "vocab": len(vocab)}}
    atomic_json(summ, os.path.join(OUT, "hoods_summary.json"), indent=1)
    log(f"hoods: {json.dumps(summ)}")


# ============================================================================ fetch
def stage_fetch(a):
    from concurrent.futures import ThreadPoolExecutor
    lst = os.path.join(OUT, a.fetch_list or "fetch_needed.txt")
    want = [g for g in open(lst).read().split() if g]
    want = [g for g in want if not cached(g)]
    failp = os.path.join(OUT, "fetch_failed.json")
    failed = json.load(open(failp)) if os.path.exists(failp) else {}
    log(f"fetch: {len(want)} genomes into {PRIV_CACHE}, {a.threads} threads")
    n = 0
    with ThreadPoolExecutor(a.threads) as ex:
        for gid, ok, dt, err in ex.map(fetch_one, want):
            n += 1
            if not ok:
                failed[gid] = err or "not cached after build"
            else:
                failed.pop(gid, None)
            if n % 50 == 0 or not ok:
                log(f"fetch {n}/{len(want)} {gid} ok={ok} {dt}s {err}")
    atomic_json(failed, failp, indent=1)
    log(f"fetch done: {n} tried, {len(failed)} failed in total")


# ============================================================================ genomes
def vote_functions(h, vocab, nopg, shipped, skipped):
    """flux_gem.stage_genomes' consensus set (flux_gem.py:242-264) with the donor walk-down:
    each voted family takes the function strings of the first carrier (rank order) whose PATRIC
    dict has a feature in it; a carrier absent from both caches is skipped and recorded (fetch
    it and re-run); a family with no donor is dropped. F2 = PGFam-less-only functions of the
    reps at k/n; a function in both takes the max."""
    cons_w, donors, glob = {}, Counter(), []
    for f, carriers in h["carriers"].items():
        p = vocab[f]
        q = h["q"][f]
        fns = None
        for rank, g in enumerate(carriers):
            ff = fams_of(g)
            if ff is None:
                skipped.add(g)
                continue
            if ff[0].get(p):
                fns = ff[0][p]
                donors[rank] += 1
                break
        if fns is None:
            glob.append(p)
            continue
        for fn in fns:
            cons_w[fn] = max(cons_w.get(fn, 0.0), q)
    f2 = set().union(*nopg.values()) if nopg else set()
    for fn in f2:
        cons_w[fn] = max(cons_w.get(fn, 0.0), shipped[fn])
    return cons_w, donors, glob, f2


def stage_genomes(a):
    import gf_core as G
    from run_models import arm_weights
    os.makedirs(os.path.join(OUT, "genomes"), exist_ok=True)
    plan = json.load(open(PLAN))["organisms"]
    hp = pickle.load(open(os.path.join(OUT, "hoods.pkl"), "rb"))
    hoods, vocab = hp["hoods"], hp["vocab"]
    plan_dir = os.path.dirname(PLAN)
    stats, skipped_all, per_org = Counter(), set(), {}
    for gid, o in sorted(plan.items()):
        out = {}
        for arm in ARMS:
            h0 = hoods[f"{gid}__{arm}"]
            if not h0["answered"]:
                out[arm] = {"answered": False}
                stats[f"{arm}_abstained"] += 1
                continue
            a_ = o["arms"][arm]
            reps = a_["reps"]
            fsets, nopg = {}, {}
            for g in reps:
                gd = genome_dict(g)
                assert gd is not None, f"shipped rep {g} not cached"
                fsets[g] = G.function_set(gd)
                nopg[g] = fams_of(g)[1]
            shipped = arm_weights(plan_dir, a_, reps, fsets)
            assert G.fn_digest(shipped) == a_["fn_digest"], (gid, arm, "shipped digest")
            out[arm] = {"answered": True, "shipped_digest": a_["fn_digest"], "n_shipped": len(shipped)}
            for var in VARIANTS:
                h = h0["variants"][var]
                skipped = set()
                if not h["applied"]:
                    # D6 (port): no neighbour with a PGFam set -> the vote is not applied, the union stands
                    cw, donors, glob, f2 = dict(shipped), Counter(), [], set()
                    stats[f"{arm}_{var}_not_applied"] += 1
                else:
                    cw, donors, glob, f2 = vote_functions(h, vocab, nopg, shipped, skipped)
                skipped_all |= skipped
                dig = G.fn_digest(cw)
                stats[f"{arm}_{var}_no_donor_families"] += len(glob)
                stats[f"{arm}_{var}_fallthrough"] += sum(v for r, v in donors.items() if r > 0)
                stats[f"{arm}_{var}_same_as_union"] += int(dig == a_["fn_digest"])
                out[arm][var] = {"applied": h["applied"], "cons": cw, "cons_digest": dig,
                                 "n_functions": len(cw), "n_cons_pgfam": len(h["carriers"]),
                                 "n_f2": len(f2), "n_no_donor": len(glob), "no_donor_pgfams": glob,
                                 "donor_rank": {str(k): v for k, v in sorted(donors.items())},
                                 "carriers_skipped_uncached": sorted(skipped),
                                 "n_nbrs": len(h["nbrs"]), "fallback_reps": h["fallback_reps"],
                                 "same_as_union": dig == a_["fn_digest"]}
        atomic_json(out, os.path.join(OUT, "genomes", f"{gid}.json"))
        per_org[gid] = {arm: {k: ({kk: vv for kk, vv in v.items() if kk != "cons"} if isinstance(v, dict) else v)
                              for k, v in d.items()} for arm, d in out.items()}
        _GD.clear()
        _FF.clear()
    with open(os.path.join(OUT, "fetch_needed_round2.txt"), "w") as fh:
        fh.write("\n".join(sorted(skipped_all)) + ("\n" if skipped_all else ""))
    atomic_json({"stats": dict(stats), "n_carriers_skipped_uncached": len(skipped_all), "per_org": per_org},
                os.path.join(OUT, "genomes_summary.json"), indent=1)
    log(f"genomes: {dict(stats)}; uncached carriers skipped by the walk-down: {len(skipped_all)}"
        + (" -> fetch --fetch-list fetch_needed_round2.txt and re-run genomes" if skipped_all else ""))


# ============================================================================ describe
def stage_describe(a):
    """The pre-declared descriptive counts per arm (and e1/e2)."""
    import statistics
    hp = pickle.load(open(os.path.join(OUT, "hoods.pkl"), "rb"))
    hoods = hp["hoods"]
    gs_path = os.path.join(OUT, "genomes_summary.json")
    gsum = json.load(open(gs_path))["per_org"] if os.path.exists(gs_path) else None
    out = {}
    for arm in ARMS:
        hs = [h for k, h in sorted(hoods.items()) if h["arm"] == arm]
        ans = [h for h in hs if h["answered"]]
        out[arm] = {"n_organisms": len(hs), "n_answered": len(ans), "n_abstained": len(hs) - len(ans),
                    "n_records_over_100_hits": sum(1 for h in ans if h["n_decisions"] > HITS_USED)}
        for var in VARIANTS:
            vs = [h["variants"][var] for h in ans]
            d = {"n_family_set_differs": sum(1 for v in vs if v["differs"]),
                 "mean_families_added": statistics.mean(v["added"] for v in vs) if vs else None,
                 "mean_families_removed": statistics.mean(v["removed"] for v in vs) if vs else None,
                 "median_families_added": statistics.median(v["added"] for v in vs) if vs else None,
                 "median_families_removed": statistics.median(v["removed"] for v in vs) if vs else None,
                 "mean_families_added_among_differing": (statistics.mean(v["added"] for v in vs if v["differs"])
                                                         if any(v["differs"] for v in vs) else None),
                 "mean_families_removed_among_differing": (statistics.mean(v["removed"] for v in vs if v["differs"])
                                                           if any(v["differs"] for v in vs) else None),
                 "n_no_stage0_survivor": sum(1 for v in vs if v["fallback_reps"]),
                 "share_no_stage0_survivor": (sum(1 for v in vs if v["fallback_reps"]) / len(vs)) if vs else None,
                 "n_not_applied_no_pgfam_neighbour": sum(1 for v in vs if not v["applied"]),
                 "median_n_neighbours": statistics.median(len(v["nbrs"]) for v in vs) if vs else None,
                 "median_n_stage0": statistics.median(v["n_stage0"] or 0 for v in vs) if vs else None,
                 "median_n_voted_families": statistics.median(v["n_cons"] for v in vs) if vs else None,
                 "median_n_union_families": statistics.median(len(h["union_families"]) for h in ans) if ans else None,
                 "mean_w_src_species_share": statistics.mean(v["w_src_species_share"] for v in vs) if vs else None,
                 "max_w_src_species_share": max((v["w_src_species_share"] for v in vs), default=None),
                 "mean_w_nopgfam_share": statistics.mean(v["w_nopgfam_share"] for v in vs) if vs else None,
                 "mean_pgfam_f1_vote": statistics.mean(v["f1_vote"] for v in vs if v["f1_vote"] is not None) if vs else None,
                 "mean_pgfam_f1_union": statistics.mean(v["f1_union"] for v in vs if v["f1_union"] is not None) if vs else None,
                 # descriptive only, over all answered organisms; the decision's low-power count
                 # is the scorer's, over the RESULTS.md-scoreable population (flux_gem_mag_score)
                 "low_power_all_answered": sum(1 for v in vs if v["differs"]) < 20}
            if gsum is not None:
                gg = [gsum[h["gid"]][arm][var] for h in ans]
                d["n_function_set_differs"] = sum(1 for x in gg if not x["same_as_union"])
                d["n_no_donor_families_total"] = sum(x["n_no_donor"] for x in gg)
                d["n_records_with_no_donor_family"] = sum(1 for x in gg if x["n_no_donor"])
                d["n_donor_fallthrough_total"] = sum(sum(v for r, v in x["donor_rank"].items() if r != "0") for x in gg)
                d["n_carriers_skipped_uncached"] = len({c for x in gg for c in x["carriers_skipped_uncached"]})
                d["median_n_functions"] = statistics.median(x["n_functions"] for x in gg) if gg else None
            out[arm][var] = d
    atomic_json(out, os.path.join(OUT, "describe.json"), indent=1)
    for arm, d in out.items():
        log(f"{arm}: answered {d['n_answered']}/{d['n_organisms']}")
        for var in VARIANTS:
            x = d[var]
            log(f"  {var:4s} differs {x['n_family_set_differs']:3d}  +{x['mean_families_added']:.1f} "
                f"-{x['mean_families_removed']:.1f}  no-survivor {x['n_no_stage0_survivor']} "
                f"({x['share_no_stage0_survivor']:.3f})  fnset-differs {x.get('n_function_set_differs')}  "
                f"F1 vote {x['mean_pgfam_f1_vote']:.4f} union {x['mean_pgfam_f1_union']:.4f}"
                f"{'  (<20 differ among all answered)' if x['low_power_all_answered'] else ''}")


# ============================================================================ run
def run_org(job):
    import gf_core as G
    G.worker_init()
    import cobra
    from run_models import media_table, growing_media, arm_weights
    from score import ruzicka
    gid, o = job["gid"], job["org"]
    t0 = time.time()
    tk = o["template"]
    res = {"genome_id": gid, "template": tk, "status": "ok", "arms": {}, "union": {}, "models": {}}
    try:
        stored = json.load(open(os.path.join(STORED, "rows", f"{gid}.json")))
        gen = json.load(open(os.path.join(OUT, "genomes", f"{gid}.json")))
        tdig = o["arms"]["truth"]["fn_digest"]
        trec = stored["models"][tdig]
        truth_grow = growing_media(trec)
        truth_gene_core = {r.rsplit("_", 1)[0] for r in trec["draft"]["gene_rxns"]}
        tab = media_table()
        glc = tab["glucose"]
        import build_synthetic_genomes as BSG
        # Memory: a built model is written and solved in the iteration that builds it and never
        # used again (a later variant with the same digest reuses its record and solutions), so
        # it is freed right there; `built` keeps only the digests. RSS then stays one build deep
        # instead of growing with the row's 1-4 new builds.
        built = set()         # digests built in this row
        solved = {}           # digest -> prFBA solutions on glucose
        for arm in ARMS:
            ga = gen[arm]
            if not ga.get("answered"):
                continue
            a_ = o["arms"][arm]
            udig = a_["fn_digest"]
            for var in job["variants"]:
                g = ga[var]
                cw, dig = g["cons"], g["cons_digest"]
                mid = G.safe_id(tk, "cons", dig)
                reuse = None
                if dig in built:
                    reuse = "built_in_this_row"
                elif var != "vote" and dig == udig:
                    reuse = "stored_union_model"
                if reuse is None:
                    t = time.time()
                    fam = FG.build_family(cw, tk, mid, truth_grow, tab, {"base": {}}, truth_gene_core)
                    mdl, _fp, rec, _r1 = fam["base"]
                    rec["t"]["family_total"] = round(time.time() - t, 2)
                    built.add(dig)
                    res["models"][dig] = rec
                    path = os.path.join(OUT, "models", f"{tk}_{dig}.json.gz")
                    if not os.path.exists(path):
                        tmp = f"{path}.tmp.{os.getpid()}"
                        with gzip.open(tmp, "wt") as fh:
                            json.dump(cobra.io.model_to_dict(mdl), fh)
                        os.replace(tmp, path)
                    if rec["growth"]["glucose"] > 0:
                        # p = 1 for every feature (primary pricing); the vote's graded q (exploratory)
                        solved[dig] = {"two_tier": FG.prfba_set(mdl, cw, tk, mid, glc, "two_tier"),
                                       "graded_q": FG.prfba_set(mdl, cw, tk, mid, glc, "graded")}
                    del fam, mdl, _fp, _r1
                    gc.collect()
                arec = {"digest": dig, "n_functions": len(cw), "reuse": reuse, "same_as_union": dig == udig,
                        "prfba": {}}
                if reuse == "stored_union_model":
                    arec["model_source"] = "stored"
                else:
                    arec["model_source"] = "rows"
                    arec["prfba"] = dict(solved.get(dig) or {})
                res["arms"][f"{var}_{arm}"] = arec
            # union: stored model re-solved at p = 1 (control against the stored solution)
            sm = cobra.io.model_from_dict(json.load(gzip.open(os.path.join(STORED, "models", f"{tk}_{udig}.json.gz"), "rt")))
            fsets = {x: G.function_set(BSG.load_source_genome(genome_path(x))) for x in a_["reps"]}
            uw = arm_weights(os.path.dirname(PLAN), a_, a_["reps"], fsets)
            urec = {"digest": udig, "prfba": {}}
            if stored["models"][udig]["growth"]["glucose"] > 0:
                urec["prfba"]["two_tier"] = FG.prfba_set(sm, uw, tk, G.safe_id(tk, udig), glc, "two_tier")
                st = (stored["arms"][arm].get("prfba") or {})
                ref = st.get("two_tier") or (st.get("shipped") if a_["n"] == 1 else None)
                urec["stored_p1_key"] = "two_tier" if st.get("two_tier") else ("shipped" if a_["n"] == 1 else None)
                if ref and ref.get("status") == "optimal" and urec["prfba"]["two_tier"].get("status") == "optimal":
                    urec["p1_vs_stored_ruzicka"] = ruzicka(ref["internal"], urec["prfba"]["two_tier"]["internal"])
            res["union"][arm] = urec
            del sm, fsets
            gc.collect()
    except Exception as exc:  # noqa: BLE001
        res["status"] = "error"
        res["error"] = f"{type(exc).__name__}: {exc}"
        res["traceback"] = traceback.format_exc()[-3000:]
    res["t_total"] = round(time.time() - t0, 2)
    import resource
    res["maxrss_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)
    atomic_json(res, os.path.join(OUT, "rows", f"{gid}.json"))
    return gid, res["status"], res["t_total"], res.get("error", "")


def stage_run(a):
    import gf_core as G
    G.check_pins()
    plan = json.load(open(PLAN))["organisms"]
    for d in ("rows", "models"):
        os.makedirs(os.path.join(OUT, d), exist_ok=True)
    rnd2 = os.path.join(OUT, "fetch_needed_round2.txt")
    assert not open(rnd2).read().split(), "genomes left uncached carriers: fetch them and re-run genomes"
    gids = sorted(plan, key=lambda g: (plan[g]["template"] != "archaea", g))
    if a.only:
        gids = [g for g in gids if g in set(a.only)]

    variants = list(a.variants or VARIANTS)

    def done(g):
        """A row is done when its status is ok and it carries every requested variant of each
        answered MAG arm (a row lacking one, e.g. the vote arm, is rebuilt whole)."""
        p = os.path.join(OUT, "rows", f"{g}.json")
        if not os.path.exists(p):
            return False
        r = json.load(open(p))
        if r.get("status") != "ok":
            return False
        return all(f"{v}_{arm}" in r.get("arms", {}) for arm in ARMS if plan[g]["arms"][arm]["reps"]
                   for v in variants)
    gids = [g for g in gids if not done(g)]
    if a.limit:
        gids = gids[:a.limit]
    log(f"{len(gids)} organisms to run, {a.workers} workers, variants {variants}")
    mem_preflight(a.workers)
    import multiprocessing as mp
    from concurrent.futures import ProcessPoolExecutor, as_completed
    from concurrent.futures.process import BrokenProcessPool
    ctx = mp.get_context("spawn")
    jobs = [{"gid": g, "org": plan[g], "variants": variants} for g in gids]
    n = 0
    # ProcessPoolExecutor, not multiprocessing.Pool: a worker killed by the cgroup's OOM killer
    # makes Pool lose its task and imap_unordered wait forever (reproduced with SIGKILL on
    # Python 3.12.3); the executor raises BrokenProcessPool instead, so the run fails loudly.
    # Rows already written stay; a re-run skips them (done()).
    try:
        with ProcessPoolExecutor(a.workers, mp_context=ctx, max_tasks_per_child=1) as ex:
            futs = [ex.submit(run_org, j) for j in jobs]
            for f in as_completed(futs):
                gid, st, tt, err = f.result()
                n += 1
                log(f"{n}/{len(jobs)} {gid} {st} {tt} {err}")
    except BrokenProcessPool as exc:
        log(f"run: a worker died abruptly (OOM kill?) after {n}/{len(jobs)} rows: {exc}; "
            "rows written so far are kept, re-run to resume")
        sys.exit(3)


PEAK_GB_PER_WORKER = 2.8   # the stored harness rows' peak RSS per worker (RESULTS.md: 2.7 GB; 16S consensus 2.2)
HOST_FLOOR_GB = 20.0       # FM rule: keep at least 20 GB available


def mem_preflight(workers):
    """Refuse to start when FM would drop under its 20 GB floor at the per-worker peak, and say
    whether the unit's own memory.max (systemd-run -p MemoryMax=...) fits that peak."""
    avail = None
    for line in open("/proc/meminfo"):
        if line.startswith("MemAvailable:"):
            avail = int(line.split()[1]) / 2 ** 20
    need = workers * PEAK_GB_PER_WORKER
    cg_max = None
    try:
        rel = [ln.split(":", 2)[2].strip() for ln in open("/proc/self/cgroup") if ln.startswith("0::")][0]
        v = open(f"/sys/fs/cgroup{rel}/memory.max").read().strip()
        cg_max = None if v == "max" else int(v) / 2 ** 30
    except (OSError, IndexError, ValueError):
        pass
    log(f"memory: {workers} workers x {PEAK_GB_PER_WORKER} GB = {need:.1f} GB at peak; host available "
        f"{avail:.1f} GB (floor {HOST_FLOOR_GB:.0f}); unit memory.max "
        f"{'none' if cg_max is None else f'{cg_max:.1f} GB'}")
    if avail is not None and avail - need < HOST_FLOOR_GB:
        sys.exit(f"memory: {avail:.1f} GB available - {need:.1f} GB < the {HOST_FLOOR_GB:.0f} GB floor; "
                 "lower --workers or wait")
    if cg_max is not None and need > cg_max:
        log(f"memory: WARNING the per-worker peak ({need:.1f} GB) exceeds the unit's memory.max "
            f"({cg_max:.1f} GB): lower --workers")


# ============================================================================ control
def stage_control(a):
    """The runner (flux_gem.build_family, no scores) on one organism's stored truth and
    mag_c100_excl function sets: reaction sets, gapfill solution, Biolog vector and glucose
    growth must equal the stored model records (flux_gem.stage_control's checks)."""
    import gf_core as G
    G.check_pins()
    G.worker_init()
    import build_synthetic_genomes as BSG
    from run_models import arm_weights, media_table, growing_media
    from score import ruzicka
    plan = json.load(open(PLAN))["organisms"]
    gid = a.only[0] if a.only else sorted(plan)[0]
    o = plan[gid]
    tk = o["template"]
    stored = json.load(open(os.path.join(STORED, "rows", f"{gid}.json")))
    tab = media_table()
    out = {"genome_id": gid}
    truth_grow = set()
    for arm in ("truth", "mag_c100_excl"):
        a_ = o["arms"][arm]
        fsets = {g: G.function_set(BSG.load_source_genome(genome_path(g))) for g in a_["reps"]}
        w = arm_weights(os.path.dirname(PLAN), a_, a_["reps"], fsets)
        dig = a_["fn_digest"]
        assert G.fn_digest(w) == dig
        fam = FG.build_family(w, tk, G.safe_id(tk, dig), truth_grow, tab, {"base": {}}, set())
        _m, _fp, rec, _r1 = fam["base"]
        ref = stored["models"][dig]
        if arm == "truth":
            truth_grow = growing_media(ref)
        chk = {"draft_rxns": rec["draft"]["rxns"] == ref["draft"]["rxns"],
               "gene_rxns": rec["draft"]["gene_rxns"] == ref["draft"]["gene_rxns"],
               "gapfill_new": rec["gapfill"]["new_rxn"] == ref["gapfill"]["new_rxn"],
               "final_rxns": rec["final"]["rxns"] == ref["final"]["rxns"],
               "biolog": rec["biolog"] == ref["biolog"],
               "growth_glucose": abs(rec["growth"]["glucose"] - ref["growth"]["glucose"]) < 1e-6,
               "growth_glucose_vals": [rec["growth"]["glucose"], ref["growth"]["glucose"]]}
        rg, sg = (rec.get("pfba") or {}).get("glucose"), (ref.get("pfba") or {}).get("glucose")
        chk["pfba_glucose_internal_ruzicka"] = ruzicka(sg["internal"], rg["internal"]) if (rg and sg) else None
        if not chk["gapfill_new"]:
            chk["gapfill_diff"] = {"mine_only": sorted(set(rec["gapfill"]["new_rxn"]) - set(ref["gapfill"]["new_rxn"])),
                                   "stored_only": sorted(set(ref["gapfill"]["new_rxn"]) - set(rec["gapfill"]["new_rxn"]))}
        out[arm] = chk
        log(f"control {gid} {arm}: {chk}")
    atomic_json(out, os.path.join(OUT, f"control_{gid}.json"), indent=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["hoods", "fetch", "genomes", "describe", "run", "control", "score"])
    # 5 x 2.8 GB (the stored harness rows' peak per worker) = 14 GB fits MemoryMax=16G;
    # 6 x 2.8 = 16.8 GB does not (mem_preflight warns), 6 x 2.2 (16S consensus peak) = 13.2 does
    ap.add_argument("--workers", type=int, default=5)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--fetch-list")
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--limit", type=int)
    ap.add_argument("--variants", nargs="*", choices=list(VARIANTS))
    ap.add_argument("--smoke", action="store_true", help="score: mark the summary as a smoke run")
    a = ap.parse_args()
    if a.stage == "score":
        import flux_gem_mag_score
        flux_gem_mag_score.main(smoke=a.smoke)
        return
    globals()[f"stage_{a.stage}"](a)


if __name__ == "__main__":
    main()
