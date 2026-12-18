#!/usr/bin/env python
"""Part 4b of CONSENSUS_RUN_RULE.md (clarification 13): consensus content in the Stage O harness.

Stages
  pop     the vote's EC set for each of the 360 Stage O cells (ec_run's CV, recomputed and checked
          against tp_CV / np_CV of ec_scored_cells.csv.gz), written into a copy of the population
          whose member_ec is {"vote": E}; and the 8-amplicon rebuild-control key list.
          -> work/stage_o/population_vote.json, work/stage_o/control_keys.txt
  score   pair the consensus rows (work/stage_o/cons/per_amplicon.jsonl) with Stage O's stored
          union rows; Q1, Q2, secondary, rebuild control.     -> work/stage_o/summary.json

The model builds run through scripts/objective_tuning.py itself (see run_stage_o.sh).
CPU only: set arithmetic here; Gurobi in the harness (no GPU path).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
SR = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = os.path.join(HERE, "work", "stage_o")
POP = os.path.join(SR, "data", "weighted_objective", "population.json")
STORED = os.path.join(SR, "data", "objective_tuning", "per_amplicon.jsonl")
OT_SUMMARY = os.path.join(SR, "data", "objective_tuning", "summary.json")
ARMS = ["two_tier/lin/G0/X100", "kn/lin/G0/X100", "est/lin/G0/X100", "est/lin/G0/X1",
        "oracle/lin/G0/X100"]
SEED, B = 1729, 2000


def log(m):
    print(time.strftime("%H:%M:%S"), m, flush=True)


# ============================================================================ pop
def stage_pop(a):
    import orjson
    import pandas as pd
    import ec_run as E
    PE = E.PE
    os.makedirs(OUT, exist_ok=True)
    pop = json.load(open(POP))
    jobs = pop["jobs"]
    keys = {j["key"] for j in jobs}
    sc = pd.read_csv(os.path.join(HERE, "work", "ec", "ec_scored_cells.csv.gz"),
                     usecols=["amplicon", "md5", "fold", "abstained", "src", "tp_CV", "np_CV"])
    sc = sc[sc.amplicon.isin(keys)].set_index("amplicon")
    assert len(sc) == len(keys) and int(sc.abstained.sum()) == 0
    E.load_shared()
    G = E.G
    sets, fam_ec, names = G["sets"], G["fam_ec"], G["ec_names"]
    empty = np.zeros(0, dtype=np.int32)
    vote, chk = {}, Counter()
    for fold in sorted({j["fold"] for j in jobs}):
        fj = [j for j in jobs if j["fold"] == fold]
        pr = orjson.loads(open(os.path.join(E.P.D, "prfba", f"f{fold:02d}_d100", "predictions.json"),
                               "rb").read())
        et = {m: (v.get("reps") or []) for m, v in pr["pred"]["exact_tie"].items()}
        del pr
        hits = orjson.loads(open(os.path.join(E.P.D, "prfba", f"f{fold:02d}_d100", "hits",
                                              "asv_top20_alignment_hits.json"), "rb").read())
        for j in fj:
            row = sc.loc[j["key"]]
            assert row.md5 == j["md5"] and int(row.fold) == fold
            rec = hits[j["md5"]]
            info = {}
            nb = PE.neighbours_from_hits(rec, reps=et.get(j["md5"], []), dedup="species",
                                         reps_first=False, info=info)
            keep = [(g, w) for g, w in nb if g in sets and len(sets[g])]
            if info.get("fallback_reps"):
                chk["fallback_reps"] += 1
            if keep:
                hf = E.Hood([sets[g] for g in [g for g, _ in keep]])
                fams = hf.u[hf.q(np.array([w for _, w in keep])) >= E.THR]
                p = E.csr_union(*fam_ec, fams)
            else:
                p = empty
            t = G["g_ec"].get(str(j["src_genome_id"]), empty)
            tp, npred = E.nint(t, p), int(p.size)
            ok = (tp == int(row.tp_CV) and npred == int(row.np_CV))
            chk["match" if ok else "mismatch"] += 1
            # the job's own truth must be the benchmark's truth (same EC names)
            tj = set(E.P.norm_ec(e) for e in j["truth_ec"]) - {None}
            chk["truth_equal" if tj == {names[i] for i in t} else "truth_differs"] += 1
            vote[j["key"]] = sorted(names[i] for i in p)
        del hits
        log(f"fold {fold}: {len(fj)} cells")
    if chk["mismatch"]:
        raise SystemExit(f"vote EC sets do not reproduce ec_scored_cells: {dict(chk)}")
    out = {"meta": dict(pop["meta"]), "jobs": []}
    out["meta"]["consensus_4b"] = {
        "rule": "CONSENSUS_RUN_RULE.md clarification 13", "member_ec": "{'vote': CV EC set}",
        "checks": dict(chk), "source_population_sha256":
            hashlib.sha256(open(POP, "rb").read()).hexdigest(), "generated": time.strftime("%Y-%m-%dT%H:%M:%S%z")}
    for j in jobs:
        jj = dict(j)
        jj["member_ec"] = {"vote": vote[j["key"]]}
        jj["union_n_ec"] = len(set().union(*map(set, j["member_ec"].values())))
        out["jobs"].append(jj)
    json.dump(out, open(os.path.join(OUT, "population_vote.json"), "w"))
    by = {}
    for j in sorted(jobs, key=lambda x: x["key"]):
        by.setdefault(j["stratum"], [])
        if len(by[j["stratum"]]) < 2:
            by[j["stratum"]].append(j["key"])
    ctl = [k for s in sorted(by) for k in by[s]]
    open(os.path.join(OUT, "control_keys.txt"), "w").write(",".join(ctl) + "\n")
    nv = [len(v) for v in vote.values()]
    nu = [jj["union_n_ec"] for jj in out["jobs"]]
    log(f"checks {dict(chk)}; vote |E| median {int(np.median(nv))}, union |E| median "
        f"{int(np.median(nu))}; control keys {ctl}")


# ============================================================================ score
def load_rows(path):
    rows = {}
    for line in open(path):
        r = json.loads(line)
        if r.get("status") != "error":
            rows[r["key"]] = r
    return rows


def arm_val(r, arm, k="taf_face_mid"):
    v = ((r.get("arms") or {}).get(arm) or {}).get(k)
    return None if v is None else float(v)


def pooled(diff, strata, groups, weights):
    """Stratum-weighted mean and a cluster bootstrap (groups resampled within strata)."""
    diff, strata, groups = np.asarray(diff, float), np.asarray(strata), np.asarray(groups)
    rng = np.random.default_rng(SEED)
    est = sum(w * diff[strata == s].mean() for s, w in weights.items() if (strata == s).any())
    draws = np.zeros(B)
    per = {}
    for s in weights:
        m = strata == s
        if not m.any():
            continue
        gk, inv = np.unique(groups[m], return_inverse=True)
        gs = np.bincount(inv, weights=diff[m], minlength=gk.size)
        gn = np.bincount(inv, minlength=gk.size).astype(float)
        per[s] = (gs, gn)
    for b in range(B):
        tot = 0.0
        for s, w in weights.items():
            if s not in per:
                continue
            gs, gn = per[s]
            idx = rng.integers(0, gs.size, gs.size)
            tot += w * gs[idx].sum() / gn[idx].sum()
        draws[b] = tot
    lo, hi = np.percentile(draws, [2.5, 97.5])
    return {"est": round(float(est), 5), "ci95": [round(float(lo), 5), round(float(hi), 5)]}


def stage_score(a):
    pop = {j["key"]: j for j in json.load(open(POP))["jobs"]}
    cons = load_rows(os.path.join(OUT, "cons", "per_amplicon.jsonl"))
    uni = load_rows(STORED)
    ots = json.load(open(OT_SUMMARY))
    wts = find_weights(ots)
    keys = sorted(k for k in pop if k in cons and k in uni and cons[k]["status"] == "ok"
                  and uni[k]["status"] == "ok")
    res = {"n_pop": len(pop), "n_cons_rows": len(cons), "n_paired_ok": len(keys),
           "cons_status": dict(Counter(r["status"] for r in cons.values())),
           "pooling_weights": wts, "arms": ARMS}
    strata = [pop[k]["stratum"] for k in keys]
    groups = [pop[k]["group_id"] for k in keys]

    def contrast(fc, fu):
        d = [fc(cons[k]) - fu(uni[k]) for k in keys]
        if any(x is None for x in d):
            raise SystemExit("missing value in a contrast")
        return {pl: pooled(d, strata, groups, w) for pl, w in wts.items()}

    def tv(arm, k="taf_face_mid"):
        return lambda r: arm_val(r, arm, k)

    res["Q1_two_tier_taf_mid"] = contrast(tv("two_tier/lin/G0/X100"), tv("two_tier/lin/G0/X100"))
    res["Q2_tuned_taf_mid"] = contrast(tv("est/lin/G0/X1"), tv("est/lin/G0/X1"))
    sec = {}
    for k in ("taf_face_min", "taf_face_max"):
        sec[f"two_tier_{k}"] = contrast(tv("two_tier/lin/G0/X100", k), tv("two_tier/lin/G0/X100", k))
        sec[f"tuned_{k}"] = contrast(tv("est/lin/G0/X1", k), tv("est/lin/G0/X1", k))
    sec["shipped_taf_mid"] = contrast(tv("kn/lin/G0/X100"), tv("kn/lin/G0/X100"))
    sec["est_x100_taf_mid"] = contrast(tv("est/lin/G0/X100"), tv("est/lin/G0/X100"))
    for f in ("static_precision_gb", "n_gene_backed", "n_gapfilled", "D_flux_gb_two_tier"):
        sec[f] = contrast(lambda r, f=f: float(r["model"][f]), lambda r, f=f: float(r["model"][f]))
    # within each content: pricing effect (tuned - two-tier), and the oracle headroom
    within = {}
    for name, rows in (("cons", cons), ("union", uni)):
        def dd(a1, a2, rows=rows):
            d = [arm_val(rows[k], a1) - arm_val(rows[k], a2) for k in keys]
            return {pl: pooled(d, strata, groups, w) for pl, w in wts.items()}
        within[name] = {"tuned_minus_two_tier": dd("est/lin/G0/X1", "two_tier/lin/G0/X100"),
                        "oracle_minus_two_tier": dd("oracle/lin/G0/X100", "two_tier/lin/G0/X100")}
        within[name]["mean_taf_mid"] = {arm: {pl: round(float(sum(
            w * np.mean([arm_val(rows[k], arm) for k in keys if pop[k]["stratum"] == s])
            for s, w in ws.items())), 5) for pl, ws in wts.items()} for arm in ARMS}
    res["secondary"] = sec
    res["within"] = within
    # rebuild control
    cpath = os.path.join(OUT, "union_ctl", "per_amplicon.jsonl")
    if os.path.exists(cpath):
        ctl = load_rows(cpath)
        out = {}
        for k, r in ctl.items():
            u = uni.get(k)
            ok = (r["status"] == "ok" and u is not None
                  and r["gapfill"]["n_new_rxn"] == u["gapfill"]["n_new_rxn"]
                  and r["model"]["n_gene_backed"] == u["model"]["n_gene_backed"]
                  and abs(r["model"]["D_flux_gb_two_tier"] - u["model"]["D_flux_gb_two_tier"]) <= 1e-6
                  and all(abs(arm_val(r, a) - arm_val(u, a)) <= 1e-6
                          for a in ("two_tier/lin/G0/X100", "kn/lin/G0/X100")))
            out[k] = bool(ok)
        res["rebuild_control"] = {"n": len(out), "n_match": sum(out.values()), "by_key": out}
    else:
        res["rebuild_control"] = None
    json.dump(res, open(os.path.join(OUT, "summary.json"), "w"), indent=1)
    log(json.dumps({k: res[k] for k in ("n_paired_ok", "cons_status", "Q1_two_tier_taf_mid",
                                         "Q2_tuned_taf_mid", "rebuild_control")}, indent=1))


def find_weights(ots):
    """Stage O's pooling weights (A: n >= 2 strata; B: all answered), from its summary."""
    def walk(x, path=""):
        if isinstance(x, dict):
            if set(x) >= {"n2", "n3", "n4+"} and all(isinstance(v, (int, float)) for v in x.values()):
                yield path, x
            for k, v in x.items():
                yield from walk(v, path + "/" + str(k))
    found = list(walk(ots))
    A = next((w for p, w in found if "n1" not in w and abs(sum(w.values()) - 1) < 1e-6), None)
    Bw = next((w for p, w in found if "n1" in w and abs(sum(w.values()) - 1) < 1e-6), None)
    if A is None or Bw is None:
        raise SystemExit(f"pooling weights not found in Stage O summary: {[p for p, _ in found]}")
    return {"B": Bw, "A": A}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", choices=("pop", "score", "weights"))
    a = ap.parse_args()
    if a.stage == "pop":
        stage_pop(a)
    elif a.stage == "weights":
        print(find_weights(json.load(open(OT_SUMMARY))))
    else:
        stage_score(a)


if __name__ == "__main__":
    main()
