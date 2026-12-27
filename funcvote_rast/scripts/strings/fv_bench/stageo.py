#!/usr/bin/env python
"""Stage O (truth-absent flux of 360 16S amplicons) for the PGFam, string and role votes, through
blend_stage_o.py: its 'vote' arm, imported unmodified, with this file's populations and paths.

  stageo.py prep  [--workers 8]                                    -> out/stageo/population_<arm>.json, adds.json, est_ecs.json.gz
  stageo.py run   --arm pgfam|string|role|control [--setup historical|repaired] [--only KEY,KEY] [--workers 8]
                                                                   -> out/stageo/<setup>/<arm>/vote.jsonl
  stageo.py score [--setup ...]                                    -> out/stageo/<setup>/summary.json
An arm is the EC set of its function strings; the harness builds the genome from ECs.
Truths  ec    the harness's own rule, with the ECs of the organism's own function strings
        role  the same, or in the organism's PGFam role set (its PGFams' template reactions): the
              machinery's second truth, recomputed from fv1
Pricing 'two_tier' p = 1 for every gene-backed reaction (content alone). 'est' = E3 from the neighbours'
        and clade members' ECs, read here from their function strings, so ECs outside the benchmark's
        universe are priced too; one pricing table for all arms.
Setups  historical  ModelSEEDpy c2e31a0, the machinery's pin and the stored rows' (default)
        repaired    c2e31a0-gfcand + resolve_patch, as gem.py
'control' reruns the stored benchmark population as it was, to compare with blend_stage_o/work/vote.jsonl.
Resumable per amplicon; an arm's folder keeps the hashes of its inputs, and run refuses to add rows to
those of another prep. CPU only (Gurobi)."""
import argparse
import gzip
import hashlib
import json
import os
import shutil
import sys
import time
from collections import Counter
from types import SimpleNamespace

import common as C
from common import log

BLEND = os.path.join(C.REV, "blend_stage_o")
for _p in (BLEND, C.CONS):
    if _p not in sys.path:
        sys.path.insert(0, _p)
import blend_stage_o as B  # noqa: E402

OUT = os.path.join(C.OUT, "stageo")
STOCK = {"population": B.POPV, "adds": os.path.join(B.OUT, "adds.json"), "vote": os.path.join(B.OUT, "vote.jsonl")}
SETUPS = {"historical": ("ModelSEEDpy-c2e31a0", "c2e31a0"), "repaired": ("ModelSEEDpy-c2e31a0-gfcand", "e1a4d70")}


# ---------------------------------------------------------------- prep
def prep(a):
    E = C.ec_run()
    pop = json.load(open(STOCK["population"]))
    jobs = pop["jobs"]
    amps = json.load(open(B.WEIGHTS))["amplicons"]
    est = {g for j in jobs for x in [amps[j["key"]]] for g in [n for n, _ in x["neighbours"]] + list((x.get("clade") or {}).get("members") or [])}
    hood = {}
    for fold in sorted({j["fold"] for j in jobs}):
        hood.update({(fold, m): v for m, v in C.fold_neighbours(E, fold, sorted({j["md5"] for j in jobs if j["fold"] == fold})).items()})
        log(f"fold {fold} read")
    need = est | {j["src_genome_id"] for j in jobs} | {g for nb, reps in hood.values() for g in [n for n, _ in nb] + reps}
    D = C.Data(need, a.workers)
    maps = json.load(open(C.FMAPS))["pgfam_rxn"]
    stock = json.load(open(STOCK["adds"]))
    norm = lambda ecs: sorted({E.P.norm_ec(e) for e in ecs} - {None})  # noqa: E731
    out, adds, chk = {x: [] for x in C.ARMS}, {}, Counter()
    own = lambda g: norm(C.ecs_of(D.st.keys(g, "string")))  # noqa: E731
    for j in jobs:
        nb, reps = hood[j["fold"], j["md5"]]
        if reps != list(j["reps"]):
            raise RuntimeError(f"{j['key']}: selected genomes differ from the population's")
        truth, n = own(j["src_genome_id"]), {}
        for arm in C.ARMS:
            ecs = norm(C.ecs_of(D.functions(arm, nb, reps)))
            n[arm] = len(ecs)
            out[arm].append({**{k: v for k, v in j.items() if k not in ("checks", "union_n_ec")}, "member_ec": {arm: ecs}, "truth_ec": truth})
        rx = sorted({r for p in D.st.keys(j["src_genome_id"], "pgfam") for r in maps.get(p, ())})
        adds[j["key"]] = {"add": {}, "losers": [], "truth_rxn_role": rx}
        chk["role_truth_equals_stored"] += rx == stock[j["key"]]["truth_rxn_role"]
        chk["ec_truth_equals_stored"] += truth == sorted(j["truth_ec"])
    meta = {**pop["meta"], "fv_bench": {"arms": "EC sets of the votes' function strings, fv1", "store": D.provenance(), "checks": dict(chk)}}
    for arm, js in out.items():
        C.dump({"meta": meta, "jobs": js}, os.path.join(OUT, f"population_{arm}.json"))
    C.dump(adds, os.path.join(OUT, "adds.json"))
    ecs = {g: own(g) for g in sorted(est)}
    uni = json.load(open(os.path.join(E.P.D, "panel_ec_universe.json")))["ec"]
    allec = set(norm(uni)).union(*ecs.values(), *(set(j["truth_ec"]) for j in out["role"]), *(set(j["member_ec"][x]) for x in C.ARMS for j in out[x]))
    C.dump({"ec": sorted(allec)}, os.path.join(OUT, "panel_ec_universe.json"))
    with gzip.open(os.path.join(OUT, "est_ecs.json.gz"), "wt") as fh:
        json.dump(ecs, fh)
    med = {x: sorted(len(j["member_ec"][x]) for j in out[x])[len(jobs) // 2] for x in C.ARMS}
    log(f"{len(jobs)} amplicons; median ECs {med}; {dict(chk)}; universe {len(allec)} ECs ({len(set(norm(uni)))} in the benchmark's)")


# ---------------------------------------------------------------- run
def winit_repaired(*a):
    """Worker start-up under the repaired gapfiller: the patches, then the machinery's own winit."""
    sys.path.append(os.path.join(C.REPO, "gem_flux_validation", "atp_loops"))
    import resolve_patch
    resolve_patch.apply()
    resolve_patch.apply_tolerance()
    B.winit(*a)


def attach_est(jobs, Wt, universe):
    """objective_tuning.attach_est, with each genome's ECs from its function strings."""
    ix = {e: i for i, e in enumerate(universe)}
    with gzip.open(os.path.join(OUT, "est_ecs.json.gz"), "rt") as fh:
        ecs = json.load(fh)
    masks = {g: sum(1 << ix[e] for e in v) for g, v in ecs.items()}
    for j in jobs:
        a = Wt["amplicons"][j["key"]]
        gl = {g for g, _ in a["neighbours"]} | set((a.get("clade") or {}).get("members") or [])
        j["est"] = {"neighbours": [[g, float(w)] for g, w in a["neighbours"]], "clade": a.get("clade"), "alpha": float(a.get("alpha", 0.0)),
                    "masks": {g: masks[g] for g in gl}}


def same_inputs(d, paths):
    """Raise when d holds rows made from other inputs: the machinery resumes by amplicon key alone."""
    h = {}
    for name, p in paths.items():
        with (gzip.open if p.endswith(".gz") else open)(p, "rb") as fh:
            raw = fh.read()
        if name == "population":                          # its meta names the snapshot; the jobs are the input
            raw = json.dumps(json.loads(raw)["jobs"], sort_keys=True).encode()
        h[name] = hashlib.sha256(raw).hexdigest()
    mark = os.path.join(d, "inputs.json")
    old = json.load(open(mark)) if os.path.exists(mark) else None
    rows = os.path.join(d, "vote.jsonl")
    if os.path.exists(rows) and os.path.getsize(rows) and old != h:
        what = [k for k in h if (old or {}).get(k) != h[k]] if old else "no inputs.json"
        raise SystemExit(f"{rows} holds rows of other inputs ({what}); move {d} away, then run again")
    C.dump(h, mark)


def run(a):
    msp, pin = SETUPS[a.setup]
    sys.path.insert(0, os.path.join(C.DOCS, msp))
    sys.path.insert(1, B.SCR)
    import objective_tuning as OT
    d = os.path.join(OUT, a.setup, a.arm)
    os.makedirs(d, exist_ok=True)
    ctl = a.arm == "control"
    own = {} if ctl else {"est_ecs": os.path.join(OUT, "est_ecs.json.gz"), "universe": os.path.join(OUT, "panel_ec_universe.json")}
    same_inputs(d, {"population": STOCK["population"] if ctl else os.path.join(OUT, f"population_{a.arm}.json"),
                    "adds": STOCK["adds"] if ctl else os.path.join(OUT, "adds.json"), "weights": B.WEIGHTS, **own})
    shutil.copyfile(STOCK["adds"] if ctl else os.path.join(OUT, "adds.json"), os.path.join(d, "adds.json"))
    B.OUT, B.PIN, B.POPV = d, pin, STOCK["population"] if ctl else os.path.join(OUT, f"population_{a.arm}.json")
    if not ctl:
        OT.D, OT.attach_est = OUT, attach_est             # the extended universe is read from OT.D
    if a.setup == "repaired":
        B.winit = winit_repaired
    B.stage_run(SimpleNamespace(arm="vote", tag="", only=a.only, workers=a.workers))


# ---------------------------------------------------------------- score
def values():
    """name -> function of a row. TAF = truth-absent gene-backed flux at the optimum / the model's own D."""
    D = lambda r: r["model"]["D_flux_gb_two_tier"]  # noqa: E731
    role = lambda arm, h: lambda r: (lambda x: {"mid": (x["ab2_flux_min"] + x["ab2_flux_max"]) / 2, "min": x["ab2_flux_min"],  # noqa: E731
                                                "max": x["ab2_flux_max"]}[h] / D(r))(r["arms"][arm]["role"])
    V = {}
    for lab, arm in (("two_tier", B.ARMS[0]), ("tuned_est", B.ARMS[2]), ("est_X100", B.ARMS[1])):
        for h in ("mid", "min", "max"):
            V[f"taf_{lab}|truth ec|{h}"] = lambda r, arm=arm, h=h: r["arms"][arm][f"taf_face_{h}"]
            V[f"taf_{lab}|truth role|{h}"] = role(arm, h)
    V.update({"n_ec": lambda r: r["model"]["n_union_ec"], "n_gene_backed": lambda r: r["model"]["n_gene_backed"], "n_gapfilled": lambda r: r["model"]["n_gapfilled"],
              "static_precision|truth ec": lambda r: r["model"]["static_precision_gb"],
              "static_precision|truth role": lambda r: 1 - r["arms"][B.ARMS[0]]["role"]["n_ab2"] / r["arms"][B.ARMS[0]]["role"]["n_gb"],
              "truth_reactions_recovered": lambda r: r["model"]["n_supported"] / r["model"]["n_truth_gpr"],
              "yield_ratio": lambda r: r["gapfill"]["yield_ratio"] or 0.0, "D": D})
    return V


def score(a):
    import numpy as np
    import stage_o as SO
    wts = SO.find_weights(json.load(open(SO.OT_SUMMARY)))
    d = os.path.join(OUT, a.setup)
    pop = {j["key"]: j for j in json.load(open(STOCK["population"]))["jobs"]}
    path = lambda x: os.path.join(d, x, "vote.jsonl")  # noqa: E731
    raw = {x: [json.loads(s) for s in open(path(x))] for x in C.ARMS + ("control",) if os.path.exists(path(x))}
    rows = {x: {r["key"]: r for r in v} for x, v in raw.items()}
    S = {"setup": a.setup, "modelseedpy": SETUPS[a.setup][0], "n_amplicons": len(pop), "pooling_weights": wts,
         "bootstrap": {"unit": "group_id within stratum", "draws": SO.B, "seed": SO.SEED},
         "arms": {x: {"rows": len(v), "status": dict(Counter(f"{r['status']}{': ' + r['reason'][:60] if r['reason'] else ''}" for r in v.values())),
                      "fail_atp_from_nothing": sum(r["status"] == "gated" for r in v.values()),
                      "seconds_median": float(np.median([r["wall_seconds"] for r in v.values()])),
                      "maxrss_gb": max(r.get("worker_maxrss_gb") or 0 for r in v.values())} for x, v in rows.items()}}
    arms = [x for x in C.ARMS if x in rows]
    keys = sorted(k for k in pop if all((rows[x].get(k) or {}).get("status") == "ok" for x in arms))
    st, gr = [pop[k]["stratum"] for k in keys], [pop[k]["group_id"] for k in keys]
    S["scored_in_every_arm"], S["strata"] = len(keys), dict(Counter(st))
    S["pooled_estimates_complete"] = set(st) >= {s for w in wts.values() for s in w}
    if keys and arms:
        whole = S["pooled_estimates_complete"]            # pooled() drops an absent stratum's weight, so no partial averages
        val = {x: {n: [f(rows[x][k]) for k in keys] for n, f in values().items()} for x in arms}
        S["mean"] = {x: {n: {p: SO.pooled(v, st, gr, w) for p, w in wts.items()} for n, v in val[x].items()} for x in arms if whole}
        S["difference"] = {f"{x}-{y}": {n: {p: SO.pooled(np.subtract(val[x][n], val[y][n]), st, gr, w) for p, w in wts.items()} for n in val[x]}
                           for x, y in C.CONTRASTS if whole and x in val and y in val}
        lab = "taf_two_tier|truth ec|mid"
        S["amplicons_moving"] = {f"{x}-{y}": {"up_gt_0.01": int((z > 0.01).sum()), "down_gt_0.01": int((z < -0.01).sum()), "median": round(float(np.median(z)), 5)}
                                 for x, y in C.CONTRASTS if x in val and y in val for z in [np.subtract(val[x][lab], val[y][lab])]}
        S["per_amplicon"] = {k: {x: {n: val[x][n][i] for n in (lab, "taf_two_tier|truth role|mid", "taf_tuned_est|truth ec|mid", "n_gapfilled")} for x in arms}
                          for i, k in enumerate(keys)}
    if "control" in rows:
        ref = {r["key"]: r for r in map(json.loads, open(STOCK["vote"]))}
        m = lambda r: (r["gapfill"]["n_new_rxn"], r["model"]["n_gene_backed"], round(r["model"]["D_flux_gb_two_tier"], 5), round(r["arms"][B.ARMS[0]]["taf_face_mid"], 5))  # noqa: E731
        both = [k for k, r in rows["control"].items() if r["status"] == ref[k]["status"] == "ok"]
        S["control_equals_stored_rows"] = {"compared": len(both), "equal": sum(m(rows["control"][k]) == m(ref[k]) for k in both)}
    S["written"] = time.strftime("%F %T %Z")
    C.dump(S, os.path.join(d, "summary.json"))
    log(f"{a.setup}: {S['scored_in_every_arm']} amplicons scored in every arm; {S['arms']}; control {S.get('control_equals_stored_rows')}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", choices=("prep", "run", "score"))
    ap.add_argument("--arm", choices=C.ARMS + ("control",))
    ap.add_argument("--setup", choices=tuple(SETUPS), default="historical")
    ap.add_argument("--only")
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()
    if a.stage == "run" and not a.arm:
        ap.error("run needs --arm")
    {"prep": prep, "run": run, "score": score}[a.stage](a)
