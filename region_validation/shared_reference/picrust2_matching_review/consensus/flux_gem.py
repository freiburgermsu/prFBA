#!/usr/bin/env python
"""Consensus gene content in the GEM flux harness (CONSENSUS_RUN_RULE.md Part 4a).

Reuses gem_flux_validation read-only (its 200 organisms, plan, code, stored rows and models);
writes only under consensus/work/flux_gem/.

Stages
  hoods     neighbours of the 400 self-excluded records (200 organisms x FL, V4), PGFam vote,
            reaction prevalence q_r, carriers per consensus PGFam      -> hoods.pkl, fetch_needed.txt
  fetch     fetch-and-cache the top carriers not in the genome cache (BV-BRC, PATRIC only)
  genomes   consensus function sets (F1 donors + F2 carry-over) and the old set's graded weights
                                                                         -> genomes/<gid>.json
  run       per organism (spawned workers, Gurobi on CPU): consensus models FL (+ R2 gapfill
            scores raw and x2) and V4, prFBA factorial, controls        -> rows/<gid>.json
  control   my runner on one organism's truth and s16_fl_excl arms against the stored rows
  score     harness metrics against the stored truth and 16S rows        -> summary.json

Run under PYTHONPATH=~/Documents/ModelSEEDpy-c2e31a0 (the pin is checked) for run/control.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import pickle
import sys
import time
import traceback
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
REV = os.path.dirname(HERE)
REPO = os.path.expanduser("~/Documents/prFBA")
GFV = os.path.join(REPO, "gem_flux_validation")
GFS = os.path.join(GFV, "scripts")
for p in (REPO, GFS):
    if p not in sys.path:
        sys.path.insert(0, p)

WORK = os.path.join(HERE, "work")
OUT = os.path.join(WORK, "flux_gem")
PLAN = os.path.join(GFV, "data", "main", "plan.json")
STORED = os.path.join(GFV, "data", "main")
FMAPS = os.path.join(REPO, "region_validation_d100", "picrust2_comparison", "data", "function_maps.json")
GENOME_CACHE = os.path.join(REPO, "bvbrc_cache", "kbase_genome_cache")
THR = 0.5 - 1e-12
REG = {"fl": ("FullLength16S", "s16_fl_excl"), "v4": ("V4", "s16_v4_excl")}
TOPC = 8          # carriers kept per consensus PGFam


def log(m):
    print(time.strftime("%H:%M:%S"), m, flush=True)


def cached(gid):
    return os.path.exists(os.path.join(GENOME_CACHE, f"{gid}.json"))


# ============================================================================ hoods
def stage_hoods(a):
    import numpy as np
    import pfunc_estimator as PE
    import select_references as S
    os.makedirs(OUT, exist_ok=True)
    plan = json.load(open(PLAN))["organisms"]
    recs = json.load(open(os.path.join(WORK, "gemflux_records.json")))
    with open(os.path.join(WORK, "pgfam_sets.pkl"), "rb") as fh:
        ps = pickle.load(fh)
    vocab, sets = ps["vocab"], ps["sets"]
    fam_index = {p: i for i, p in enumerate(vocab)}
    maps = json.load(open(FMAPS))
    rxn_of = {}
    for p, rs in maps["pgfam_rxn"].items():
        i = fam_index.get(p)
        if i is not None and rs:
            rxn_of[i] = sorted(set(rs))
    hoods, need = {}, set()
    stats = Counter()
    for gid, o in sorted(plan.items()):
        for reg, (rname, arm) in REG.items():
            key = f"{gid}__{rname}"
            rec = recs[key]
            if isinstance(rec.get("asv_len"), str):
                rec["asv_len"] = int(float(rec["asv_len"]))
            reps = o["arms"][arm]["reps"]
            info = {}
            nb = PE.neighbours_from_hits(rec, reps=reps, dedup="species", reps_first=False, info=info)
            stats[f"{reg}_fallback_reps"] += int(bool(info.get("fallback_reps")))
            tax = gid.split(".")[0]
            assert all(g != gid and g.split(".")[0] != tax for g, _ in nb), (gid, reg)
            sp_of = {}
            for h in rec.get("top20") or []:
                sp_of.setdefault(str(h["genome_id"]), (h.get("lineage") or {}).get("Species"))
            src_sp = S._norm(o["lineage"].get("species"))
            wall = sum(w for _, w in nb)
            w_src_sp = sum(w for g, w in nb if src_sp and S._norm(sp_of.get(g)) == src_sp)
            keep = [(g, w) for g, w in nb if g in sets and len(sets[g])]
            w_nopg = wall - sum(w for _, w in keep)
            gids = [g for g, _ in keep]
            w = np.array([x for _, x in keep], dtype=float)
            if not keep:
                stats[f"{reg}_empty"] += 1
                hoods[key] = {"gid": gid, "reg": reg, "nbrs": [], "q": {}, "rq": {}, "carriers": {}}
                continue
            arrs = [sets[g] for g in gids]
            cat = np.concatenate(arrs)
            owner = np.repeat(np.arange(len(arrs)), [len(x) for x in arrs])
            u, inv = np.unique(cat, return_inverse=True)
            q = np.bincount(inv, weights=w[owner], minlength=u.size) / w.sum()
            qd = {int(f): float(x) for f, x in zip(u, q)}
            cons = [int(f) for f in u[q >= THR]]
            # reaction prevalence over the same neighbours (rxn_role of each neighbour)
            rq = Counter()
            for g, wj in keep:
                rs = set()
                for f in sets[g]:
                    rs.update(rxn_of.get(int(f), ()))
                for r in rs:
                    rq[r] += wj
            tot = w.sum()
            rqd = {r: v / tot for r, v in rq.items()}
            # carriers per consensus PGFam, in weight order (list order breaks ties)
            order = sorted(range(len(gids)), key=lambda j: -w[j])
            cs = {f: [] for f in cons}
            consset = set(cons)
            for j in order:
                for f in sets[gids[j]]:
                    f = int(f)
                    if f in consset and len(cs[f]) < TOPC:
                        cs[f].append(gids[j])
            for f, lst in cs.items():
                if lst and not cached(lst[0]):
                    need.add(lst[0])
            hoods[key] = {"gid": gid, "reg": reg, "nbrs": keep, "q": qd, "rq": rqd, "carriers": cs,
                          "n_raw": len(nb), "w_nopgfam_share": w_nopg / wall if wall else 0.0,
                          "w_src_species_share": w_src_sp / wall if wall else 0.0,
                          "id_fallback": bool(info.get("fallback_reps")), "n_cons": len(cons)}
            stats[f"{reg}_ok"] += 1
    with open(os.path.join(OUT, "hoods.pkl"), "wb") as fh:
        pickle.dump({"hoods": hoods, "vocab_idx": None}, fh, protocol=5)
    open(os.path.join(OUT, "fetch_needed.txt"), "w").write("\n".join(sorted(need)) + "\n")
    summ = {k: v for k, v in stats.items()}
    for reg in REG:
        hs = [h for h in hoods.values() if h["reg"] == reg and h["nbrs"]]
        summ[f"{reg}_n_nbrs_median"] = float(np.median([len(h["nbrs"]) for h in hs]))
        summ[f"{reg}_n_cons_median"] = float(np.median([h["n_cons"] for h in hs]))
        summ[f"{reg}_w_src_species_share_max"] = max(h["w_src_species_share"] for h in hs)
        summ[f"{reg}_w_src_species_share_mean"] = float(np.mean([h["w_src_species_share"] for h in hs]))
        summ[f"{reg}_w_nopgfam_share_mean"] = float(np.mean([h["w_nopgfam_share"] for h in hs]))
    summ["fetch_needed_round1"] = len(need)
    json.dump(summ, open(os.path.join(OUT, "hoods_summary.json"), "w"), indent=1)
    log(f"hoods: {summ}")


# ============================================================================ fetch
def fetch_one(gid):
    import build_synthetic_genomes as BSG
    t = time.time()
    try:
        BSG.build_genome(str(gid), GENOME_CACHE, "fast")
        return gid, cached(gid), round(time.time() - t, 1), ""
    except Exception as exc:  # noqa: BLE001
        return gid, False, round(time.time() - t, 1), f"{type(exc).__name__}: {str(exc)[:160]}"


def stage_fetch(a):
    from concurrent.futures import ThreadPoolExecutor
    want = [g for g in open(os.path.join(OUT, a.fetch_list or "fetch_needed.txt")).read().split() if g]
    want = [g for g in want if not cached(g)]
    failp = os.path.join(OUT, "fetch_failed.json")
    failed = json.load(open(failp)) if os.path.exists(failp) else {}
    log(f"fetch: {len(want)} genomes, {a.threads} threads")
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
    json.dump(failed, open(failp, "w"), indent=1)
    log(f"fetch done: {n} tried, {len(failed)} failed in total")


# ============================================================================ genomes
_GD = {}


def genome_dict(gid):
    if gid not in _GD:
        import build_synthetic_genomes as BSG
        p = os.path.join(GENOME_CACHE, f"{gid}.json")
        # BV-BRC PATRIC features only: the loader drops RefSeq CDSs some cache files still hold
        _GD[gid] = BSG.load_source_genome(p) if os.path.exists(p) else None
    return _GD[gid]


def fam_fns(gd):
    """{pgfam: set(function strings)}, and the function strings found only on PGFam-less features."""
    by, with_pg, without = {}, set(), set()
    for ft in gd.get("features", []):
        fns = [f for f in (ft.get("functions") or []) if f]
        p = ft.get("pgfam_id")
        if p:
            by.setdefault(p, set()).update(fns)
            with_pg.update(fns)
        else:
            without.update(fns)
    return by, without - with_pg


def stage_genomes(a):
    import gf_core as G
    from run_models import arm_weights
    os.makedirs(os.path.join(OUT, "genomes"), exist_ok=True)
    plan = json.load(open(PLAN))["organisms"]
    hoods = pickle.load(open(os.path.join(OUT, "hoods.pkl"), "rb"))["hoods"]
    with open(os.path.join(WORK, "pgfam_sets.pkl"), "rb") as fh:
        vocab = pickle.load(fh)["vocab"]
    fam_index = {p: i for i, p in enumerate(vocab)}
    plan_dir = os.path.dirname(PLAN)
    need_global, stats = set(), Counter()
    out_all = {}
    for gid, o in sorted(plan.items()):
        out = {}
        for reg, (rname, arm) in REG.items():
            h = hoods[f"{gid}__{rname}"]
            a_ = o["arms"][arm]
            reps = a_["reps"]
            fsets, ffam, nopg = {}, {}, {}
            for g in reps:
                gd = genome_dict(g)
                assert gd is not None, f"shipped rep {g} not cached"
                fsets[g] = G.function_set(gd)
                ffam[g], nopg[g] = fam_fns(gd)
            shipped = arm_weights(plan_dir, a_, reps, fsets)
            assert G.fn_digest(shipped) == a_["fn_digest"], (gid, reg, "shipped digest")
            # ---- consensus set
            cons_w, donors, glob = {}, Counter(), []
            for f, carriers in h["carriers"].items():
                p = vocab[f]
                q = h["q"][f]
                fns = None
                for rank, g in enumerate(carriers):
                    gd = genome_dict(g)
                    if gd is None:
                        continue
                    by, _ = fam_fns(gd) if g not in _FF else _FF[g]
                    _FF[g] = (by, _)
                    if by.get(p):
                        fns = by[p]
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
            # ---- old set, graded p = the vote's q; PGFam-less-only functions keep k/n
            old_g = {}
            for fn in shipped:
                fams = {p for g in reps for p, fns in ffam[g].items() if fn in fns}
                if fams:
                    old_g[fn] = max((h["q"].get(fam_index.get(p, -1), 0.0) for p in fams), default=0.0)
                else:
                    old_g[fn] = shipped[fn]
            need_global.update(glob)
            stats[f"{reg}_global_fallback_pgfams"] += len(glob)
            out[reg] = {"cons": cons_w, "cons_digest": G.fn_digest(cons_w), "old_graded": old_g,
                        "shipped_digest": a_["fn_digest"], "n_cons_pgfam": len(h["carriers"]),
                        "n_f2": len(f2), "n_global": len(glob), "global_pgfams": glob,
                        "donor_rank": dict(donors), "rq": h["rq"], "n_nbrs": len(h["nbrs"]),
                        "w_src_species_share": h.get("w_src_species_share"),
                        "w_nopgfam_share": h.get("w_nopgfam_share")}
        json.dump(out, open(os.path.join(OUT, "genomes", f"{gid}.json"), "w"))
        out_all[gid] = {r: {k: v for k, v in d.items() if k not in ("cons", "old_graded", "rq")}
                        for r, d in out.items()}
        _GD.clear()
        _FF.clear()
    json.dump({"stats": dict(stats), "n_global_pgfams": len(need_global), "per_org": out_all},
              open(os.path.join(OUT, "genomes_summary.json"), "w"), indent=1)
    log(f"genomes: {dict(stats)}; distinct PGFams needing the global fallback {len(need_global)}")


_FF = {}


# ============================================================================ run
def gapfill_scored(base, tk, tests, gf_ms, scores, probe_ids=None, probe_pick=None):
    """gf_core.gapfill with MSGapfill(reaction_scores=...) and a penalty read-back."""
    import gf_core as G
    from modelseedpy import MSGapfill
    from modelseedpy.core.msbuilder import MSBuilder
    from modelseedpy.core.msmodel import get_reaction_constraints_from_direction
    pa = G._W["pa"]
    tmpl = pa.load_template(tk)[0]
    gf = MSGapfill(base, default_gapfill_templates=[tmpl], test_conditions=tests,
                   default_target="bio1", reaction_scores=scores or {})
    pk = gf.gfpkgmgr.getpkg("GapfillingPkg")
    # rule clarification 12: effective penalties of fixed probe candidates, compared across variants
    if probe_ids is None and probe_pick:
        sc = sorted(r for r in pk.gapfilling_penalties if r.split("_")[0] in probe_pick)
        un = sorted(r for r in pk.gapfilling_penalties if r.split("_")[0] not in probe_pick)
        probe_ids = [sc[i] for i in sorted({0, len(sc) // 2, len(sc) - 1}) if sc] + \
                    [un[i] for i in sorted({0, len(un) // 2, len(un) - 1}) if un]
    readback = {"n_candidates": len(pk.gapfilling_penalties),
                "n_scored_candidates": sum(1 for r in pk.gapfilling_penalties if r.split("_")[0] in (scores or {})),
                "probe_ids": list(probe_ids or []),
                "eff": {r: dict(pk.gapfilling_penalties.get(r, {})) for r in (probe_ids or [])},
                "score": {r: (scores.get(r.split("_")[0]) or {}).get("c") for r in (probe_ids or [])} if scores else {}}
    err = ""
    try:
        res = gf.run_gapfilling(gf_ms)
    except Exception as exc:  # noqa: BLE001
        res, err = None, f"gapfill_exception:{type(exc).__name__}:{str(exc)[:120]}"
    gap_sol, sinks, sol_ex = {}, {}, []
    if res and res.get("new"):
        for rid, d in res["new"].items():
            if rid[:-1] in tmpl.reactions:
                gap_sol[rid[:-1]] = get_reaction_constraints_from_direction(d)
            elif rid.startswith("DM_"):
                sinks[rid] = d
            elif rid.startswith("EX_"):
                sol_ex.append(rid)
            else:
                raise RuntimeError(f"gapfill solution reaction {rid} unexpected")
    elif res is None and not err:
        err = "gapfill_infeasible"
    proposed_rev = dict((res or {}).get("reversed") or {})
    mdl = base.copy()
    MSBuilder.integrate_gapfill_solution(tmpl, mdl, gap_sol)
    for rid, d in sorted(sinks.items()):
        if rid not in mdl.reactions:
            mdl.add_reactions([gf.gfmodel.reactions.get_by_id(rid).copy()])
        mdl.reactions.get_by_id(rid).bounds = get_reaction_constraints_from_direction(d)
    applied = []
    for rid, d in sorted(proposed_rev.items()):
        if rid in mdl.reactions:
            r = mdl.reactions.get_by_id(rid)
            if d in (">", "="):
                r.upper_bound = max(r.upper_bound, 1000.0)
            if d in ("<", "="):
                r.lower_bound = min(r.lower_bound, -1000.0)
            applied.append(rid)
    return mdl, {"n_new_rxn": len(gap_sol), "new_rxn": sorted(gap_sol), "sinks": sorted(sinks),
                 "n_solution_ex": len(sol_ex), "reversed_applied": applied, "error": err}, readback


def readouts(mdl, rec, truth_grow, tab):
    import gf_core as G
    from run_models import flux_block, growing_media, FVA_FRAC
    pa = G._W["pa"]
    _, gf_cpds = G.gapfill_medium("glucose")
    rec["sanity_gate"] = pa.sanity_gate(mdl)
    yc = pa.yield_check(mdl, gf_cpds)
    rec["yield_check"] = {k: G.jsafe(v) for k, v in yc.items()}
    _, comp = pa.complete_media()
    glc = G._W["glucose"][0]
    rec["growth"] = {"glucose": round(G.growth_on(mdl, glc), 6), "complete": round(G.growth_on(mdl, comp), 6)}
    rec["biolog"] = G.biolog_vectors(mdl)
    rec["gs_atp"] = G.genome_scale_atp(mdl)
    fcore, _ = G.rxn_sets(mdl)
    rec["final"] = {"n_rxn": len(mdl.reactions), "rxns": sorted(fcore)}
    rec["pfba"] = flux_block(mdl, sorted(growing_media(rec) | truth_grow), tab)
    rec["fva_glucose"] = G.fva_ranges(mdl, tab["glucose"], [r.id for r in mdl.reactions if r.id[:3] == "rxn"],
                                      frac=FVA_FRAC)
    return rec


def add_r1(base, tk, rq):
    """Rule clarification 9: template reactions with q_r >= 0.5 the draft lacks with a gene, each on
    a pseudo-gene r1_<rxn>, in the template's own direction. Returns {pseudo-gene: q_r}, stats."""
    import gf_core as G
    from modelseedpy.core.msbuilder import MSBuilder
    from cobra import Gene  # noqa: F401
    tmpl = G._W["pa"].load_template(tk)[0]
    bare_t = {}
    for r in tmpl.reactions:
        bare_t.setdefault(r.id.rsplit("_", 1)[0], r.id)
    have = {r.id.rsplit("_", 1)[0] for r in base.reactions if r.id.startswith("rxn") and r.genes}
    add, gp, skipped, already = [], {}, 0, 0
    for rx, q in sorted(rq.items()):
        if q < THR:
            continue
        if rx in have:
            already += 1
            continue
        tid = bare_t.get(rx)
        if tid is None:
            skipped += 1
            continue
        mr = tmpl.reactions.get_by_id(tid).to_reaction(base)
        if mr.id in base.reactions:
            # present without a gene (e.g. a spontaneous/non-gene template reaction): attach the gene
            mr = base.reactions.get_by_id(mr.id)
        else:
            add.append(mr)
        gene = f"r1_{mr.id}"
        mr.gene_reaction_rule = gene
        gp[gene] = float(q)
    base.add_reactions([r for r in add])
    MSBuilder.add_exchanges_to_model(base)
    return gp, {"n_candidates": len(rq), "n_added": len(add), "n_gene_attached": len(gp) - len(add),
                "n_not_in_template": skipped, "n_already_with_gene": already}


def build_family(fn_w, tk, mid, truth_grow, tab, score_sets, truth_gene_core, r1_rq=None):
    """draft -> ATP correction once -> one gapfill per score set -> readouts each."""
    import gf_core as G
    t = time.time()
    base, feat_probs = G.build_draft(fn_w, tk, mid)
    r1 = None
    if r1_rq is not None:
        r1_gp, r1_stats = add_r1(base, tk, r1_rq)
        r1 = {"gene_p": r1_gp, "stats": r1_stats}
    core, gpr = G.rxn_sets(base)
    draft = {"n_rxn": len(base.reactions), "n_metabolic": len(core), "n_gene_rxn": len(gpr),
             "n_genes": len(base.genes), "rxns": sorted(core), "gene_rxns": sorted(gpr)}
    core_vec, selected, tests, n_atp_gf = G.atp_correct(base, tk)
    gf_ms, _ = G.gapfill_medium("glucose")
    t_common = round(time.time() - t, 2)
    out = {}
    pick = set().union(*[set(v) for v in score_sets.values()]) if score_sets else set()
    probe_ids = None
    for label, scores in score_sets.items():
        t = time.time()
        mdl, gfb, rb = gapfill_scored(base.copy(), tk, tests, gf_ms, scores, probe_ids=probe_ids,
                                      probe_pick=pick)
        probe_ids = rb["probe_ids"]
        rec = {"t": {"common": t_common}, "draft": draft, "core_atp": {k: round(v, 6) for k, v in core_vec.items()},
               "atp_correction": {"selected_media": selected, "n_atp_gapfill": n_atp_gf}, "gapfill": gfb}
        readouts(mdl, rec, truth_grow, tab)
        newc = {r.rsplit("_", 1)[0] for r in gfb["new_rxn"]}
        rec["gapfill_truth_support"] = {"n_new": len(newc), "n_gene_in_truth": len(newc & truth_gene_core)}
        rec["penalty_readback"] = rb
        rec["t"]["variant"] = round(time.time() - t, 2)
        if r1 is not None:
            rec["r1"] = r1["stats"]
        out[label] = (mdl, feat_probs, rec, r1)
    return out


def prfba_set(mdl, fn_w, tk, dig_or_mid, glc, kind, extra=None):
    """prFBA on glucose with feature probabilities from fn_w (positional on the sorted function list);
    extra = {pseudo-gene: p} (R1)."""
    import gf_core as G
    from run_models import prfba_fluxes, rxn_probs
    fns = sorted(fn_w)
    base = G.safe_id(dig_or_mid)
    if kind == "two_tier":
        fp = {f"{base}_{i}": 1.0 for i in range(len(fns))}
        fp.update({k: 1.0 for k in (extra or {})})
    else:
        fp = {f"{base}_{i}": float(fn_w[fn]) for i, fn in enumerate(fns)}
        fp.update(extra or {})
    missing = [g.id for g in mdl.genes if g.id not in fp]
    assert not missing, f"{len(missing)} model genes without a probability, e.g. {missing[:3]}"
    return prfba_fluxes(mdl, glc, rxn_probs(mdl, fp))


def run_org(job):
    import gf_core as G
    G.worker_init()
    import cobra
    from run_models import media_table, growing_media
    gid, o = job["gid"], job["org"]
    t0 = time.time()
    tk = o["template"]
    res = {"genome_id": gid, "template": tk, "status": "ok", "arms": {}, "old": {}}
    try:
        stored = json.load(open(os.path.join(STORED, "rows", f"{gid}.json")))
        gen = json.load(open(os.path.join(OUT, "genomes", f"{gid}.json")))
        tdig = o["arms"]["truth"]["fn_digest"]
        trec = stored["models"][tdig]
        truth_grow = growing_media(trec)
        truth_gene_core = {r.rsplit("_", 1)[0] for r in trec["draft"]["gene_rxns"]}
        tab = media_table()
        glc = tab["glucose"]
        for reg, (rname, arm) in REG.items():
            g = gen[reg]
            cw = g["cons"]
            dig = g["cons_digest"]
            mid = G.safe_id(tk, "cons", dig)
            score_sets = {"base": {}}
            if reg == "fl":
                rq = g["rq"]
                score_sets["r2_raw"] = {r: {"c": float(v)} for r, v in rq.items() if v > 0}
                score_sets["r2_x2"] = {r: {"c": min(1.0, 2 * float(v))} for r, v in rq.items() if v > 0}
                if job.get("empty_ctl"):
                    score_sets["empty_ctl"] = {}
            fam = build_family(cw, tk, mid, truth_grow, tab, score_sets, truth_gene_core)
            if reg == "fl":
                r1_add = json.load(open(os.path.join(OUT, "r1_add.json")))[gid]
                fam1 = build_family(cw, tk, mid, truth_grow, tab, {"r1": {}}, truth_gene_core, r1_rq=r1_add)
                fam.update(fam1)
            for label, (mdl, _fp, rec, r1) in fam.items():
                arec = {"model_rec": rec, "digest": dig, "n_functions": len(cw), "prfba": {}}
                ex = (r1 or {}).get("gene_p")
                if rec["growth"]["glucose"] > 0:
                    arec["prfba"]["shipped"] = prfba_set(mdl, cw, tk, mid, glc, "graded", ex)
                    arec["prfba"]["two_tier"] = prfba_set(mdl, cw, tk, mid, glc, "two_tier", ex)
                res["arms"][f"cons_{reg}" + ("" if label == "base" else f"_{label}")] = arec
                if label == "base":
                    path = os.path.join(OUT, "models", f"{tk}_{dig}.json.gz")
                    if not os.path.exists(path):
                        with gzip.open(path + ".tmp", "wt") as fh:
                            json.dump(cobra.io.model_to_dict(mdl), fh)
                        os.replace(path + ".tmp", path)
            # old set: stored model, two-tier (control against the stored value) and graded q
            sdig = g["shipped_digest"]
            om = cobra.io.model_from_dict(json.load(gzip.open(os.path.join(STORED, "models", f"{tk}_{sdig}.json.gz"),
                                                              "rt")))
            ow = g["old_graded"]
            orec = {"digest": sdig, "prfba": {}}
            if stored["models"][sdig]["growth"]["glucose"] > 0:
                orec["prfba"]["graded"] = prfba_set(om, ow, tk, G.safe_id(tk, sdig), glc, "graded")
                orec["prfba"]["two_tier"] = prfba_set(om, ow, tk, G.safe_id(tk, sdig), glc, "two_tier")
                st = (stored["arms"][arm].get("prfba") or {})
                ref = st.get("two_tier") or (st.get("shipped") if o["arms"][arm]["n"] == 1 else None)
                if ref and ref.get("status") == "optimal" and orec["prfba"]["two_tier"].get("status") == "optimal":
                    from score import ruzicka
                    orec["two_tier_vs_stored_ruzicka"] = ruzicka(ref["internal"], orec["prfba"]["two_tier"]["internal"])
            res["old"][reg] = orec
    except Exception as exc:  # noqa: BLE001
        res["status"] = "error"
        res["error"] = f"{type(exc).__name__}: {exc}"
        res["traceback"] = traceback.format_exc()[-3000:]
    res["t_total"] = round(time.time() - t0, 2)
    import resource
    res["maxrss_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)
    tmp = os.path.join(OUT, "rows", f"{gid}.json.tmp")
    json.dump(res, open(tmp, "w"))
    os.replace(tmp, os.path.join(OUT, "rows", f"{gid}.json"))
    return gid, res["status"], res["t_total"], res.get("error", "")


def stage_run(a):
    import gf_core as G
    G.check_pins()
    plan = json.load(open(PLAN))["organisms"]
    for d in ("rows", "models"):
        os.makedirs(os.path.join(OUT, d), exist_ok=True)
    gids = sorted(plan, key=lambda g: (plan[g]["template"] != "archaea", g))
    if a.only:
        gids = [g for g in gids if g in set(a.only)]

    def done(g):
        p = os.path.join(OUT, "rows", f"{g}.json")
        return os.path.exists(p) and json.load(open(p)).get("status") == "ok"
    gids = [g for g in gids if not done(g)]
    if a.limit:
        gids = gids[:a.limit]
    log(f"{len(gids)} organisms to run, {a.workers} workers")
    import multiprocessing as mp
    ctx = mp.get_context("spawn")
    ctl = set(sorted(plan)[::10])          # rule clarification 10: every 10th organism
    jobs = [{"gid": g, "org": plan[g], "empty_ctl": g in ctl} for g in gids]
    n = 0
    with ctx.Pool(a.workers, maxtasksperchild=1) as pool:
        for gid, st, tt, err in pool.imap_unordered(run_org, jobs):
            n += 1
            log(f"{n}/{len(jobs)} {gid} {st} {tt} {err}")


# ============================================================================ control
def stage_control(a):
    """My pipeline (build_family with no scores) on the stored truth and s16_fl_excl arms of one
    organism: reaction sets, gapfill solution, Biolog vector and glucose growth must match."""
    import gf_core as G
    G.check_pins()
    G.worker_init()
    from run_models import arm_weights, media_table, growing_media
    plan = json.load(open(PLAN))["organisms"]
    gid = a.only[0] if a.only else sorted(plan)[0]
    o = plan[gid]
    tk = o["template"]
    stored = json.load(open(os.path.join(STORED, "rows", f"{gid}.json")))
    tab = media_table()
    out = {"genome_id": gid}
    truth_grow = set()
    for arm in ("truth", "s16_fl_excl"):
        a_ = o["arms"][arm]
        fsets = {g: G.function_set(G.source_genome(g)) for g in a_["reps"]}
        w = arm_weights(os.path.dirname(PLAN), a_, a_["reps"], fsets)
        dig = a_["fn_digest"]
        assert G.fn_digest(w) == dig
        fam = build_family(w, tk, G.safe_id(tk, dig), truth_grow, tab, {"base": {}}, set())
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
        if not chk["gapfill_new"]:
            chk["gapfill_diff"] = {"mine_only": sorted(set(rec["gapfill"]["new_rxn"]) - set(ref["gapfill"]["new_rxn"])),
                                   "stored_only": sorted(set(ref["gapfill"]["new_rxn"]) - set(rec["gapfill"]["new_rxn"]))}
        if not chk["biolog"]:
            chk["biolog_n_diff"] = sum(1 for p in ref["biolog"] for k, v in ref["biolog"][p].items()
                                       if abs(rec["biolog"].get(p, {}).get(k, -1) - v) > 1e-6)
        out[arm] = chk
        log(f"control {gid} {arm}: {chk}")
    json.dump(out, open(os.path.join(OUT, f"control_{gid}.json"), "w"), indent=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["hoods", "fetch", "genomes", "run", "control", "score"])
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--fetch-list")
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--limit", type=int)
    a = ap.parse_args()
    if a.stage == "score":
        import flux_gem_score
        flux_gem_score.main()
        return
    globals()[f"stage_{a.stage}"](a)


if __name__ == "__main__":
    main()
