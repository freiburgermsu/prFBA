#!/usr/bin/env python
"""Panel-10k stage 2b (PANEL10K_DESIGN.md, "Gene content"): consensus-vote gene content for every
16S and MAG arm. The vote is prFBA's default gene-content rule (Andrew, 2026-12-20 9:34 PM CST:
"use the consensus as the default for probabilistic genome reconstruction"; chosen for this panel
the same evening, "Consensus vote (Recommended)").

The vote is consensus_vote.py as shipped (the port, 7ed8d8d, merged 89face7): neighbours from the
selection AUDIT (the first 100 decisions by rank), stage 0, one neighbour per species, K 100,
w = exp(-(id1 - id)/0.02), reps_first False; keep filter (neighbours with a non-empty PGFam set);
q >= 0.5 - 1e-12; carriers in -w order, at most 8; donor walk-down (the first carrier whose
BV-BRC PATRIC dict has a feature in the family gives all its function strings in that family);
F2 = the function strings found only on PGFam-less features of the built reps (at k/n). The
model is a function of (template, function set) (gf_core.fn_digest), so pricing (E3) does not
enter. An arm whose vote has no usable neighbour or no function falls back to the union of its
reps, as the builder does (ContentContext.apply), and is counted.
  16S arms  stage 0 = consensus_vote.vote_neighbours (the 16S constants: coverage >= 0.90,
            |SW - edlib| <= 0.02, identity >= 0.865), on the audit select_representatives returns
            for the arm's record (stored 100-hit record, or the 500/5000-hit record for keys
            re-searched in stage 1b), masked as p10k_select / p10k_deep mask it.
  MAG arms  stage 0 with the caller's ANI_KNOBS (coverage = AF_query/100 >= 0.15, identity =
            ANI/100 >= 0.83), everything after stage 0 unchanged: the pre-declared MAG-arm vote
            test's rule (VOTE_MAG_ARMS_PREDECLARE.md; flux_gem_mag.py stage0/neighbours in
            ~/Documents/prFBA-votemag, copied here), which found no reason to keep MAGs on the
            union (VOTE_MAG_ARMS_RESULT.md; neither file is in the repository yet). The shipped MAG pipeline adopts the vote as its own
            amendment; this panel uses the tested rule.
Every recomputed selection must equal the stored one (stage-1 / 1b reps for 16S, plan.py's MAG
picks): the vote reads the audit of exactly the arm the union would have built.

  hoods   records, audits, neighbour lists; PGFam store filled ONCE (the shared cache streamed,
          absent neighbours fetched from BV-BRC into vote/pgfam_fetched.json, never the shared
          cache) -> vote/hoods.pkl, vote/pgfam_store.pkl, vote/hoods_summary.json
  vote    per organism and arm (forked workers sharing the store): the vote's function set ->
          vote/sets/<d[:2]>/<digest>.txt.gz (sorted function strings, one per line) and
          vote/arms.json. Genome dicts are read from the genome cache only; a rep or carrier not
          cached is listed (vote/fetch_needed.txt), fetched (gf_core.source_genome, 12 threads,
          atomic cache write) and its organisms re-voted, until none is missing.
  units   units_vote.json: the truth units of units.json unchanged, and one unit per (template,
          vote set) for every arm of plan.json (content 'vote' or 'union_fallback', fnset path)
"""
import argparse
import collections
import gzip
import json
import os
import pickle
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import plan as PL  # noqa: E402  (sys.path for the d100 / mag_validation scripts)
import p10k_select as PS  # noqa: E402
import p10k_plan as PP  # noqa: E402
import gf_core as G  # noqa: E402

OUT = PS.OUT
VD = os.path.join(OUT, "vote")
RV_DATA = f"{PL.RV}/data"
DEEP_RAW = {500: os.path.join(OUT, "deep", "raw", "asv_top20_alignment_hits.json"),
            5000: os.path.join(OUT, "deep5000", "raw", "asv_top20_alignment_hits.json")}
MAG_ARMS = (("mag_c100_incl", "include"), ("mag_c100_excl", "exclude"))
LRU = 200      # slim genome dicts per worker (~1-2 MB each in Python objects)

STORE = None
HOODS = None


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def default_sel():
    for f in ("selections_16s_deep5000.json", "selections_16s_deep.json"):
        if os.path.exists(os.path.join(OUT, f)):
            return f
    raise SystemExit("no stage-1b selections")


# ============================================================================ MAG neighbours
def stage0(decs, knobs):
    """flux_gem_mag.stage0 (prFBA-votemag): select_references stage 0 on audit decisions with
    the caller's knobs. Survivors sorted (-identity, -align_score), stable."""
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


def mag_neighbours(sel, knobs, info=None):
    """flux_gem_mag.neighbours (prFBA-votemag): stage 0 with `knobs`, then pfunc_estimator.
    _assemble exactly as neighbours_from_decisions (species dedup, K 100, tau 0.02, reps_first
    False, first 100 decisions by rank, fallback = the reps at w 1)."""
    import consensus_vote as CV
    import pfunc_estimator as P
    reps = [(str(s["genome_id"]), s.get("identity"), s.get("species")) for s in sel.get("selected") or []]
    decs = list(sel.get("decisions") or [])
    order = sorted(range(len(decs)), key=lambda i: (decs[i].get("rank")
                                                    if decs[i].get("rank") is not None else i, i))
    decs = [decs[i] for i in order[:CV.HITS_USED]]
    surv = [(str(d["genome_id"]), float(d["identity"]), d.get("species")) for d in stage0(decs, knobs)]
    return [(str(g), float(w)) for g, w in P._assemble(reps, surv, CV.DEDUP, CV.K, CV.TAU, False, info)]


# ============================================================================ hoods
def masked_records(sel16):
    """Yield (key, mode, masked record, stored row) for every 16S arm with reps (status ok),
    each from the record its stored selection was made from (100 hits, or the row's depth)."""
    import ijson
    import score_genecap as SG
    from _common import PATHS, _norm
    recs = {g["genome_id"]: g for g in json.load(open(f"{RV_DATA}/selection_10k.json"))["genomes"]}
    S = sel16["selections"]
    keys = set(S)
    stored = {}
    with open(PATHS.hits_json, "rb") as fh:
        for k, v in ijson.kvitems(fh, "", use_float=True):
            if k in keys:
                stored[k] = v
    deep = {}
    need = {(row[m] or {}).get("depth") for row in S.values() for m in PS.MODES if row.get(m)} - {None}
    if need:
        fan = json.load(open(f"{RV_DATA}/amplicon_md5_fanout.json"))
        for d in sorted(need):
            raw = json.load(open(DEEP_RAW[d]))
            want = {k for k, row in S.items() if any((row.get(m) or {}).get("depth") == d for m in PS.MODES)}
            deep[d] = {k: rec for m5, rec in raw.items() for k in fan.get(m5, []) if k in want}
            assert set(deep[d]) == want, (d, len(deep[d]), len(want))
            del raw
    log(f"16S: {len(stored)} stored records, deep {{{', '.join(f'{d}: {len(v)}' for d, v in deep.items())}}}")
    for k in sorted(S):
        g, reg = k.split("__")
        r = recs[g]
        tid = SG._src_taxon_id(g)
        row = S[k]
        for mode in PS.MODES:
            x = row.get(mode) or {}
            if x.get("status") != "ok":
                continue
            d = x.get("depth")
            rec = deep[d][k] if d else stored[k]
            if mode == "include":
                mr = rec
            elif mode == "excl":
                mr = PS.mask_record(rec, g, tid, None, None, _norm)
            else:
                rk, nm = ("Genus", r.get("genus")) if mode == "gmask" else ("Family", r.get("family"))
                mr = PS.mask_record(rec, g, tid, rk, nm, _norm)
            yield k, mode, mr, x


def stream_counts(cand, keep, store):
    """One streaming pass over the shared PGFam cache: gene counts (len of the PGFam set, as
    PGFamStore.get gives them to the selector in stages 1 / 1b) for `cand`; the sets themselves
    for `keep` (into `store`)."""
    import ijson
    import pfunc_estimator as P
    t0, n, counts = time.time(), 0, {}
    with open(P.DEFAULT_PGFAM_CACHE, "rb") as fh:
        for g, fams in ijson.kvitems(fh, "", use_float=True):
            n += 1
            if g in cand:
                fs = set(fams)
                counts[g] = len(fs)
                if g in keep:
                    store.add(g, fs)
    log(f"[pgfam] streamed {n} cache keys in {time.time() - t0:.0f}s: counts for {len(counts)}/{len(cand)}, "
        f"sets kept {len(store)}")
    return counts


def cmd_hoods(a):
    import consensus_vote as CV
    import pfunc_estimator as P
    import score_genecap as SG
    import select_references as SR
    from mag_skani_hits import ANI_KNOBS
    os.makedirs(VD, exist_ok=True)
    sel16 = json.load(open(os.path.join(OUT, a.sel)))
    # pass 1: genome ids (gene counts for every hit; sets for the first 100 of every masked record)
    cand, keep = set(), set()
    for _k, _m, mr, x in masked_records(sel16):
        keep.update(str(r) for r in x.get("reps") or [])
        hh = mr.get("top20") or []
        cand.update(str(h["genome_id"]) for h in hh)
        keep.update(str(h["genome_id"]) for h in sorted(hh, key=lambda h: h.get("rank") or 0)[:CV.HITS_USED])
    genomes = sorted({k.split("__")[0] for k in sel16["selections"]} |
                     {g["genome_id"] for g in json.load(open(f"{RV_DATA}/selection_10k.json"))["genomes"]})
    mag, chk_mag = PP.mag_selections(genomes, keep_audit=True)
    assert chk_mag["match"] == chk_mag["n"], chk_mag["mismatch"][:3]
    for (g, arm), x in mag.items():
        for d in (x.get("_sel") or {}).get("decisions") or []:
            keep.add(str(d["genome_id"]))
    log(f"pass 1: {len(cand)} 16S hit genomes, {len(keep)} neighbour candidates (16S + MAG)")
    store = P.PGFamStore()
    counts = stream_counts(cand | keep, keep, store)
    gcf = lambda g: counts.get(str(g)) or None  # noqa: E731
    # pass 2: audits -> neighbour lists, with the stored picks checked
    hoods = collections.defaultdict(dict)
    chk = collections.Counter()
    bad = []
    t = time.time()
    for k, mode, mr, x in masked_records(sel16):
        g, reg = k.split("__")
        s = SR.select_representatives(mr, gene_count_fn=gcf)
        reps = SG.selected_rep_gids(s)
        chk["s16"] += 1
        if reps != list(x.get("reps") or []):
            bad.append([k, mode, reps, x.get("reps")])
            continue
        chk["s16_equal"] += 1
        info = {}
        nb = CV.vote_neighbours(s, info=info)
        hoods[g][PP.S16[(reg, mode)]] = {"reps": reps, "nb": nb, "n_stage0": info.get("n_stage0"),
                                         "fallback_reps": info.get("fallback_reps")}
        if chk["s16"] % 10000 == 0:
            log(f"16S audits {chk['s16']} ({time.time() - t:.0f}s)")
    kn_mag = {**SR.DEFAULT_KNOBS, **ANI_KNOBS}
    for (g, arm), x in mag.items():
        if x.get("status") != "ok":
            continue
        info = {}
        nb = mag_neighbours(x["_sel"], kn_mag, info=info)
        hoods[g][arm] = {"reps": list(x["reps"]), "nb": nb, "n_stage0": info.get("n_stage0"),
                         "fallback_reps": info.get("fallback_reps")}
        chk["mag"] += 1
    log("selection checks", dict(chk), bad[:3])
    assert not bad, f"{len(bad)} recomputed 16S selections differ from the stored ones"
    need = {gid for arms in hoods.values() for h in arms.values() for gid, _w in h["nb"]}
    absent = need - store.genome_ids()
    log(f"{len(need)} neighbour genomes; {len(absent)} absent from the shared PGFam cache: fetching")
    st = store.ensure(absent, cache_path=None, side_path=os.path.join(VD, "pgfam_fetched.json"),
                      fetch=True, workers=8, log=lambda m: log(m))
    # the store keeps the neighbours only
    for gid in list(store.genome_ids() - need):
        del store._sets[gid]
    with open(os.path.join(VD, "hoods.pkl.tmp"), "wb") as fh:
        pickle.dump(dict(hoods), fh, protocol=5)
    os.replace(os.path.join(VD, "hoods.pkl.tmp"), os.path.join(VD, "hoods.pkl"))
    fetched = sorted(set(json.load(open(os.path.join(VD, "pgfam_fetched.json")))) & need) \
        if os.path.exists(os.path.join(VD, "pgfam_fetched.json")) else []
    with open(os.path.join(VD, "pgfam_store.pkl.tmp"), "wb") as fh:
        pickle.dump({"sets": {gid: store.get(gid) for gid in store.genome_ids()},
                     "missing": sorted(need - store.genome_ids()), "fetched": fetched}, fh, protocol=5)
    os.replace(os.path.join(VD, "pgfam_store.pkl.tmp"), os.path.join(VD, "pgfam_store.pkl"))
    summ = {"selections": a.sel, "checks": dict(chk), "n_organisms": len(hoods),
            "n_arms": sum(len(v) for v in hoods.values()),
            "arms": dict(collections.Counter(arm for v in hoods.values() for arm in v)),
            "n_neighbour_genomes": len(need), "pgfam_absent_from_shared_cache": len(absent),
            "pgfam_fetch": {k: v for k, v in st.items() if k != "fetch_failed"} | {"fetch_failed": st.get("fetch_failed")},
            "pgfam_unavailable": len(need - store.genome_ids()),
            "mag_checks": {k: v for k, v in chk_mag.items() if k != "mismatch"},
            "prfba_head": G.git_head(PL.REPO), "rule_id": CV.RULE_ID}
    json.dump(summ, open(os.path.join(VD, "hoods_summary.json"), "w"), indent=1)
    log("hoods done", {k: v for k, v in summ.items() if k != "arms"})


# ============================================================================ vote
def slim(gid):
    """{'features': [{'functions', 'pgfam_id'}]} of a cached genome dict (what fam_fns and the
    function set read), or None when the genome is not in the genome cache."""
    import build_synthetic_genomes as BSG
    p = os.path.join(G.GENOME_CACHE, f"{gid}.json")
    if not os.path.exists(p):
        return None
    gd = BSG.load_source_genome(p)
    return {"features": [{"functions": list(ft.get("functions") or []), "pgfam_id": ft.get("pgfam_id")}
                         for ft in gd.get("features", [])]}


_CACHE = collections.OrderedDict()


def _memo_fam_fns():
    """consensus_vote.fam_fns, computed once per cached genome dict (stored on the slim dict):
    choose_donors and f2_functions call it on every load; the result is the port's own."""
    import consensus_vote as CV
    if getattr(CV.fam_fns, "_p10k_memo", False):
        return
    orig = CV.fam_fns

    def fam_fns(gd):
        v = gd.get("_ff")
        if v is None:
            v = orig(gd)
            gd["_ff"] = v
        return v
    fam_fns._p10k_memo = True
    CV.fam_fns = fam_fns


def cached_slim(gid):
    gid = str(gid)
    if gid in _CACHE:
        _CACHE.move_to_end(gid)
        return _CACHE[gid]
    v = slim(gid)
    if v is not None:
        _CACHE[gid] = v
        if len(_CACHE) > LRU:
            _CACHE.popitem(last=False)
    return v


def write_set(fns, digest):
    d = os.path.join(VD, "sets", digest[:2])
    p = os.path.join(d, f"{digest}.txt.gz")
    if os.path.exists(p):
        return p
    os.makedirs(d, exist_ok=True)
    tmp = f"{p}.{os.getpid()}.tmp"
    with gzip.open(tmp, "wt") as fh:
        fh.write("".join(f + "\n" for f in sorted(fns)))
    os.replace(tmp, p)
    return p


def read_set(path):
    with gzip.open(path, "rt") as fh:
        return [x for x in fh.read().split("\n") if x]


def vote_arm(h):
    """(result dict, missing genome ids). The vote as consensus_vote.vote_content computes it,
    on the arm's neighbour list; union fallback per ContentContext.apply."""
    import consensus_vote as CV
    reps = h["reps"]
    rep_dicts = [cached_slim(r) for r in reps]
    if any(d is None and r in FAILED for r, d in zip(reps, rep_dicts)):
        return {"content": "genome_unavailable",
                "reps_unavailable": sorted(r for r in reps if r in FAILED)}, []
    miss = [r for r, d in zip(reps, rep_dicts) if d is None]
    if miss:
        return None, miss
    union = set()
    for d in rep_dicts:
        union |= G.function_set(d)
    skipped = set()

    def load(g):     # a carrier whose fetch failed is passed over, as the builder's loader does
        d = cached_slim(g)
        if d is None and str(g) not in FAILED:
            skipped.add(str(g))
        return d
    out = {"n_reps": len(reps), "union_digest": G.fn_digest(union), "n_union": len(union)}
    try:
        kept, kd = CV.keep_filter(h["nb"], STORE, FETCHED)
        if not kept:
            raise CV.NoUsableNeighbour("no usable neighbour")
        q, voted = CV.vote(kept, STORE)
        cs = CV.carriers(kept, STORE, voted)
        donors, no_donor, dd = CV.choose_donors(cs, load)
        if skipped:
            return None, sorted(skipped)
        n = len(rep_dicts)
        prev = collections.Counter()
        for gd in rep_dicts:
            prev.update({fn for ft in gd.get("features", []) for fn in (ft.get("functions") or [])})
        kn = {fn: c / n for fn, c in prev.items()}
        f2 = CV.f2_functions(rep_dicts)
        weights, route = CV.vote_function_weights(q, donors, f2, kn)
        if not weights:
            raise CV.NoUsableNeighbour("the vote produced no function")
        fns = set(weights)
        out.update(content="vote", n_raw=kd["n_raw"], n_neighbours=kd["n_neighbours"],
                   n_missing=kd["n_missing"], n_empty=kd["n_empty"],
                   excluded_weight_share=round(kd["excluded_weight_share"], 6),
                   fetched_weight_share=round(kd["fetched_weight_share"], 6),
                   n_voted_families=len(voted), n_no_donor=dd["n_no_donor"],
                   n_fallthrough=dd["n_fallthrough"], n_f2=len(f2),
                   n_donor_genomes=len({g for g, _r, _f in donors.values()}),
                   n_by_route=dict(collections.Counter(route.values())))
    except CV.NoUsableNeighbour as exc:
        fns = union
        out.update(content="union_fallback", reason=str(exc)[:200])
    out["digest"] = G.fn_digest(fns)
    out["n_functions"] = len(fns)
    out["equal_union"] = out["digest"] == out["union_digest"]
    write_set(fns, out["digest"])
    return out, []


def hood_key(h):
    """Fingerprint of an arm's vote inputs (reps, neighbour list): a stored result whose key
    differs (e.g. after the depth-5000 re-selection) is voted again."""
    import hashlib
    return hashlib.sha1(json.dumps([h["reps"], h["nb"]]).encode()).hexdigest()[:16]


def stale(g, done_g):
    return [arm for arm, h in HOODS[g].items()
            if arm not in done_g or done_g[arm].get("hood_key") != hood_key(h)]


def vote_org(g):
    res, miss = {}, set()
    for arm, h in HOODS[g].items():
        if arm not in TODO_ARMS.get(g, HOODS[g]):
            continue
        try:
            r, m = vote_arm(h)
        except Exception as exc:  # noqa: BLE001
            r, m = {"content": "error", "error": f"{type(exc).__name__}: {str(exc)[:300]}"}, []
        if m:
            miss.update(m)
        else:
            r["hood_key"] = hood_key(h)
            res[arm] = r
    return g, res, sorted(miss)


def load_shared():
    global STORE, HOODS, FETCHED
    _memo_fam_fns()
    import pfunc_estimator as P
    with open(os.path.join(VD, "pgfam_store.pkl"), "rb") as fh:
        d = pickle.load(fh)
    STORE = P.PGFamStore()
    for gid, s in d["sets"].items():
        STORE._sets[gid] = s
    FETCHED = set(d["fetched"])
    with open(os.path.join(VD, "hoods.pkl"), "rb") as fh:
        HOODS = pickle.load(fh)
    # the store and the neighbour lists are millions of long-lived objects: keep them out of the
    # cyclic GC (each full collection walked them all, ~100x slowdown) and unshared pages out of
    # the forked workers' copy-on-write
    import gc
    gc.collect()
    gc.freeze()


FETCHED = set()
FAILED = set()
TODO_ARMS = {}


def fetch_genomes(ids):
    t, failed = time.time(), []

    def one(x):
        try:
            G.source_genome(x)
            return x, None
        except Exception as exc:  # noqa: BLE001
            return x, f"{type(exc).__name__}: {exc}"
    with ThreadPoolExecutor(12) as ex:
        for i, (x, err) in enumerate(ex.map(one, sorted(ids)), 1):
            if err:
                failed.append((x, err))
            if i % 500 == 0:
                log(f"fetched {i}/{len(ids)} ({time.time() - t:.0f}s, {len(failed)} failed)")
    log(f"fetch: {len(ids)} genomes in {time.time() - t:.0f}s, {len(failed)} failed", failed[:3])
    return failed


def cmd_vote(a):
    import multiprocessing as mp
    load_shared()
    path = os.path.join(VD, "arms.json")
    done = json.load(open(path)) if os.path.exists(path) else {"organisms": {}, "fetch_failed": []}
    global FAILED, TODO_ARMS
    failed_ids = {x for x, _e in done["fetch_failed"]}
    scope = sorted(HOODS)[:a.limit] if a.limit else sorted(HOODS)

    for g in list(done["organisms"]):      # arms no longer in the hoods (e.g. now abstained)
        if g not in HOODS:
            del done["organisms"][g]
            continue
        for arm in list(done["organisms"][g]):
            if arm not in HOODS[g]:
                del done["organisms"][g][arm]

    def open_orgs():
        global TODO_ARMS
        TODO_ARMS = {g: stale(g, done["organisms"].get(g, {})) for g in scope}
        TODO_ARMS = {g: v for g, v in TODO_ARMS.items() if v}
        return sorted(TODO_ARMS)
    todo = open_orgs()
    rnd = 0
    while todo:
        rnd += 1
        FAILED = set(failed_ids)     # read by the forked workers of this round
        log(f"round {rnd}: {len(todo)} organisms, {a.workers} workers")
        miss_all = collections.Counter()
        t0 = time.time()
        ctx = mp.get_context("fork")
        with ctx.Pool(a.workers) as pool:
            for i, (g, res, miss) in enumerate(pool.imap_unordered(vote_org, todo, chunksize=4), 1):
                done["organisms"].setdefault(g, {}).update(res)
                miss_all.update(miss)
                if i % 500 == 0 or i == len(todo):
                    log(f"  {i}/{len(todo)} ({time.time() - t0:.0f}s) genomes to fetch {len(miss_all)}")
                if i % 1000 == 0:     # resumable mid-round
                    json.dump(done, open(path + ".tmp", "w"))
                    os.replace(path + ".tmp", path)
        json.dump(done, open(path + ".tmp", "w"))
        os.replace(path + ".tmp", path)
        want = set(miss_all) - failed_ids
        if not want:
            break
        open(os.path.join(VD, "fetch_needed.txt"), "w").write("".join(f"{x}\n" for x in sorted(want)))
        f = fetch_genomes(want)
        done["fetch_failed"] += f
        failed_ids |= {x for x, _e in f}
        todo = open_orgs()
        if rnd >= a.max_rounds:
            log(f"stopping after {rnd} rounds with {len(todo)} organisms open")
            break
    json.dump(done, open(path + ".tmp", "w"))
    os.replace(path + ".tmp", path)
    c = collections.Counter((arm, r.get("content")) for v in done["organisms"].values() for arm, r in v.items())
    for k, v in sorted(c.items(), key=str):
        print(f"  {k[0]:16s} {str(k[1]):18s} {v}")
    eq = collections.Counter((arm, r.get("equal_union")) for v in done["organisms"].values()
                             for arm, r in v.items() if r.get("content") == "vote")
    print("vote set == union set:", {f"{k[0]}|{k[1]}": v for k, v in sorted(eq.items(), key=str)})


# ============================================================================ units
def cmd_units(a):
    plan = json.load(open(os.path.join(OUT, "plan.json")))
    units = json.load(open(os.path.join(OUT, "units.json")))
    arms = json.load(open(os.path.join(VD, "arms.json")))["organisms"]
    out = {uid: u for uid, u in units.items() if u["truth_of"]}
    for u in out.values():
        u["cells"] = [c for c in u["cells"] if c[1] == "truth"]
    chk = collections.Counter()
    for g, o in plan["organisms"].items():
        tk = o["template"]
        for arm, a_ in o["arms"].items():
            if arm == "truth" or not a_.get("reps") or a_.get("status") != "ok" or "fn_digest" not in a_:
                continue
            r = (arms.get(g) or {}).get(arm)
            if r is None or r.get("content") not in ("vote", "union_fallback"):
                chk[f"no_vote:{(r or {}).get('content')}"] += 1
                continue
            assert r["union_digest"] == a_["fn_digest"], (g, arm, "union digest differs from plan.json")
            d = r["digest"]
            uid = f"{tk}_{d}"
            u = out.setdefault(uid, {"template": tk, "digest": d, "reps": a_["reps"], "n_functions": r["n_functions"],
                                     "content": r["content"],
                                     "fnset": os.path.relpath(os.path.join(VD, "sets", d[:2], f"{d}.txt.gz"), OUT),
                                     "truth_of": [], "cells": []})
            if u["truth_of"] and "fnset" not in u:     # a vote set equal to a truth genome's set
                chk["vote_set_is_a_truth_model"] += 1
            u["cells"].append([g, arm])
            chk[r["content"]] += 1
    json.dump(out, open(os.path.join(OUT, "units_vote.json"), "w"))
    log("units_vote.json:", len(out), "units;", dict(chk))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("hoods", "vote", "units"))
    ap.add_argument("--sel", default=None)
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--max-rounds", type=int, default=6)
    a = ap.parse_args()
    a.sel = a.sel or default_sel()
    {"hoods": cmd_hoods, "vote": cmd_vote, "units": cmd_units}[a.cmd](a)
