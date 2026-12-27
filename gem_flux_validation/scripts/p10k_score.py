#!/usr/bin/env python
"""Panel-10k stage 4 (PANEL10K_DESIGN.md, "Summary and figure"): score every organism x arm.

An organism is scoreable when its truth unit's record is ok and passes score.model_gates. Each
arm cell is then one of: abstained (no reps: abstained / mask_undefined / depth_exhausted_* /
no_record / no_draft), genome_unavailable, model_missing (unit not built or errored),
gated:<reason> (the arm model fails the gates), ok (score.score_cell unchanged against the truth
record). flux_glc_internal is defined only where both models grow on glucose.
Summary per arm: counts, answer rate, mean +- SD (sample SD over organisms), median and IQR, a
bootstrap 95% CI of the mean, per domain; the gene-content route (vote / union fallback; the vote
set equal to the union set); the common-population sensitivity per input (organisms scored in all
four arms of that input). Identity control (the 200 main-run organisms): the panel truth record
against the main run's truth record (identity_control.compare: structure, ATP, Biolog, growth)
and their glucose flux agreement, the solver's alternate-optimum floor.
Output: data/panel10k/cells.csv, summary.json.
"""
import argparse
import csv
import glob
import json
import os
import sys
import time
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

OUT = os.path.join(os.path.dirname(HERE), "data", "panel10k")
MAIN = os.path.join(os.path.dirname(HERE), "data", "main")
MODELS, RES = os.path.join(OUT, "models"), OUT     # --models, --res: the rebuild keeps its own (panel10k_fix)
INPUTS = {"s16_fl": "full-length 16S", "s16_v4": "V4 16S", "mag_c100": "MAG, complete"}
REGIMES = {"incl": "source kept", "excl": "source removed", "gmask": "genus masked",
           "fmask": "family masked"}
ARMS = ("s16_fl_incl", "s16_fl_excl", "s16_fl_gmask", "s16_fl_fmask",
        "s16_v4_incl", "s16_v4_excl", "s16_v4_gmask", "s16_v4_fmask",
        "mag_c100_incl", "mag_c100_excl")
METRICS = ("flux_glc_internal", "flux_glc_exchange", "biolog_jaccard", "growth_glc_log2")
PRIMARY = "flux_glc_internal"
BOOT, SEED = 2000, 1729

UNITS = None
CELL_UNIT = None
ARMSV = None
PLAN = None


def samefile(a, b):
    """os.path.samefile, also where one of the two does not exist (a copy without the first run's folders)"""
    try:
        return os.path.samefile(a, b)
    except FileNotFoundError:
        return os.path.abspath(a) == os.path.abspath(b)


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def rec_of(uid, cache):
    if uid not in cache:
        try:
            r = json.load(open(os.path.join(MODELS, f"{uid}.json")))
            cache[uid] = r.get("record") if r.get("status") == "ok" else None
        except FileNotFoundError:
            cache[uid] = None
    return cache[uid]


def score_org(g):
    import score as S
    o = PLAN[g]
    cache = {}
    tuid = CELL_UNIT.get((g, "truth"))
    truth = rec_of(tuid, cache) if tuid else None
    if truth is None:
        return g, "truth_missing", []
    ok, why = S.model_gates(truth)
    if not ok:
        return g, f"truth_gated:{why}", []
    cells = []
    for arm in ARMS:
        a = o["arms"].get(arm) or {}
        v = (ARMSV.get(g) or {}).get(arm) or {}
        base = {"genome_id": g, "arm": arm, "domain": o.get("domain"), "template": o["template"],
                "n": a.get("n"), "tier": a.get("tier"), "depth": a.get("depth"),
                "content": v.get("content"), "vote_equals_union": v.get("equal_union_keys", v.get("equal_union")),
                "n_functions": v.get("n_functions")}
        if not a.get("reps"):
            cells.append({**base, "status": "abstained", "reason": a.get("status")})
            continue
        if a.get("status") == "genome_unavailable" or v.get("content") == "genome_unavailable":
            cells.append({**base, "status": "genome_unavailable"})
            continue
        uid = CELL_UNIT.get((g, arm))
        pred = rec_of(uid, cache) if uid else None
        if pred is None:
            cells.append({**base, "status": "model_missing", "unit": uid})
            continue
        base["unit"] = uid
        base["same_model_as_truth"] = uid == tuid
        okp, whyp = S.model_gates(pred)
        if not okp:
            cells.append({**base, "status": f"gated:{whyp}"})
            continue
        c = S.score_cell(truth, pred, {}, {})
        cells.append({**base, "status": "ok", **{k: c.get(k) for k in METRICS},
                      "rxn_jaccard_final": c.get("rxn_jaccard_final"),
                      "n_media_both_grow": c.get("n_media_both_grow")})
    return g, "ok", cells


def stats(xs, ci=False):
    import numpy as np
    xs = [x for x in xs if x is not None]
    n = len(xs)
    if not n:
        return {"n": 0}
    a = np.asarray(xs, dtype=float)
    out = {"n": n, "mean": float(a.mean()), "sd": float(a.std(ddof=1)) if n > 1 else None,
           "median": float(np.median(a)), "q1": float(np.percentile(a, 25)),
           "q3": float(np.percentile(a, 75))}
    if ci and n > 1:
        rng = np.random.default_rng(SEED)
        means = np.empty(BOOT)
        for i in range(0, BOOT, 100):
            idx = rng.integers(0, n, size=(min(100, BOOT - i), n))
            means[i:i + idx.shape[0]] = a[idx].mean(axis=1)
        out["mean_ci"] = [float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))]
    return out


def identity_control(main_orgs):
    """Panel truth record vs main-run truth record for the main-run organisms."""
    import identity_control as IC
    import score as S
    rows = []
    for g in main_orgs:
        p = os.path.join(MAIN, "rows", f"{g}.json")
        if not os.path.exists(p):
            continue
        r = json.load(open(p))
        if r.get("status") != "ok":
            continue
        mp = json.load(open(os.path.join(MAIN, "plan.json")))["organisms"][g]
        m_truth = r["models"].get(mp["arms"]["truth"]["fn_digest"])
        tuid = CELL_UNIT.get((g, "truth"))
        cache = {}
        p_truth = rec_of(tuid, cache) if tuid else None
        if m_truth is None or p_truth is None:
            rows.append({"genome_id": g, "status": "missing"})
            continue
        diffs = IC.compare(m_truth, p_truth)
        c = S.score_cell(m_truth, p_truth, {}, {})
        rows.append({"genome_id": g, "status": "ok", "diffs": diffs,
                     "biolog_jaccard": c.get("biolog_jaccard"), PRIMARY: c.get(PRIMARY)})
    ok = [r for r in rows if r["status"] == "ok"]
    return {"n": len(rows), "n_compared": len(ok),
            "structurally_identical": sum(1 for r in ok if not r["diffs"]),
            "diff_keys": dict(Counter(k for r in ok for k in r["diffs"])),
            "biolog_jaccard_1": sum(1 for r in ok if r["biolog_jaccard"] in (None, 1.0)),
            "solver_floor_" + PRIMARY: stats([r[PRIMARY] for r in ok]),
            "n_flux_equal_1": sum(1 for r in ok if r[PRIMARY] is not None and r[PRIMARY] >= 1 - 1e-9),
            "rows": rows}


def unit_results():
    """Log how each arms builder unit ended (systemd Result), FM locally and TF over ssh."""
    import subprocess
    cmd = "systemctl --user show -p Id -p Result -p ActiveState {}"
    for host, units in (("FM", ["gemflux-p10k-arms"]),
                        ("TF", ["gemflux-p10k-arms-s1", "gemflux-p10k-arms-s2"])):
        c = cmd.format(" ".join(units))
        try:
            out = subprocess.run(c.split() if host == "FM" else ["ssh", "-o", "ConnectTimeout=20", "TF", c],
                                 capture_output=True, text=True, timeout=60).stdout
        except Exception as e:  # noqa: BLE001
            out = f"(no answer: {e})"
        log(f"{host} builder units:", " ".join(out.split()))


def main():
    global UNITS, CELL_UNIT, ARMSV, PLAN, MODELS, RES
    ap = argparse.ArgumentParser()
    ap.add_argument("--units", default=os.path.join(OUT, "units_vote.json"))
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--allow-missing", action="store_true",
                    help="score even if some arms units have no record at all (default: stop, rc 1)")
    ap.add_argument("--models", default=MODELS, help="folder of unit records")
    ap.add_argument("--res", default=RES, help="folder for cells.csv, summary.json, identity_control.json")
    ap.add_argument("--complete", action="store_true",
                    help="stop (rc 1) unless every unit of --units has an ok record: for a run that builds all of them")
    ap.add_argument("--votes", default=os.path.join(OUT, "vote", "arms.json"),
                    help="arms.json of the vote that made --units (the rebuild: panel10k_fix/vote_strings/arms.json)")
    ap.add_argument("--unusable", nargs="*", default=[],
                    help="units known to fail every time, which --complete accepts without a record")
    a = ap.parse_args()
    first_run = samefile(a.models, MODELS)
    MODELS, RES = os.path.abspath(a.models), os.path.abspath(a.res)
    if not first_run and samefile(RES, OUT):
        sys.exit("--models is not the first run's folder: give --res too, or its results are overwritten")
    if first_run:
        unit_results()
    plan = json.load(open(os.path.join(os.environ.get("P10K_OUT") or OUT, "plan.json")))     # P10K_OUT: panel10k_mm
    PLAN = plan["organisms"]
    UNITS = json.load(open(a.units))
    CELL_UNIT = {(g, arm): uid for uid, u in UNITS.items() for g, arm in u["cells"]}
    if a.complete:
        bad = []
        for uid in UNITS:
            try:
                q = json.load(open(os.path.join(MODELS, f"{uid}.json")))
                if q.get("status") != "ok" or str(q["record"]["gapfill"].get("error") or "").startswith("gapfill_exception"):
                    bad.append(uid)
            except (OSError, ValueError):
                bad.append(uid)
        log(f"units without a sound record: {len(bad)} of {len(UNITS)} {bad[:5]}; known to fail: {a.unusable}")
        if set(bad) - set(a.unusable):
            sys.exit(1)
    if not first_run and samefile(a.votes, os.path.join(OUT, "vote", "arms.json")):
        sys.exit("--models is not the first run's folder: give the --votes that made its units")
    ARMSV = json.load(open(a.votes))["organisms"]
    import multiprocessing as mp
    t0 = time.time()
    cells, org_status = [], {}
    with mp.get_context("fork").Pool(a.workers) as pool:
        for i, (g, st, cs) in enumerate(pool.imap_unordered(score_org, sorted(PLAN), chunksize=20), 1):
            org_status[g] = st
            cells += cs
            if i % 2000 == 0:
                log(f"{i}/{len(PLAN)} organisms ({time.time() - t0:.0f}s)")
    # Gate: a cell whose unit has no record file at all means a builder died or never ran (an
    # OOM-killed shard, a lost rsync), not a model that failed to build. Scoring then would
    # report a partial panel as a result, so stop unless --allow-missing. A record with a
    # non-ok status is a real build failure and is scored as model_missing.
    no_file = sorted({c.get("unit") for c in cells if c["status"] == "model_missing"
                      and not (c.get("unit") and os.path.exists(os.path.join(MODELS,
                                                                             f"{c['unit']}.json")))},
                     key=str)
    log(f"model_missing cells: {sum(c['status'] == 'model_missing' for c in cells)}; "
        f"units with no record file: {len(no_file)} {no_file[:5]}")
    if no_file and not a.allow_missing:
        log("STOP: arms units without a record file; a builder did not finish (see unit results above)")
        sys.exit(1)
    keys = []
    for c in cells:
        for k in c:
            if k not in keys:
                keys.append(k)
    with open(os.path.join(RES, "cells.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(cells)
    by = defaultdict(list)
    for c in cells:
        by[c["arm"]].append(c)
    n_scoreable = sum(1 for s in org_status.values() if s == "ok")
    summ = {"organisms": dict(Counter(s.split(":")[0] if s.startswith("truth_gated") else s
                                      for s in org_status.values())),
            "truth_gated_reasons": dict(Counter(s.split(":", 1)[1] for s in org_status.values()
                                                if s.startswith("truth_gated"))),
            "n_scoreable": n_scoreable, "arms": {}}
    for arm in ARMS:
        cs = by.get(arm, [])
        st = Counter(c["status"] for c in cs)
        okc = [c for c in cs if c["status"] == "ok"]
        inp, reg = arm.rsplit("_", 1)
        d = {"input": INPUTS[inp], "regime": REGIMES[reg], "status": dict(st),
             "abstain_reasons": dict(Counter(c.get("reason") for c in cs if c["status"] == "abstained")),
             "answered": sum(1 for c in cs if c["status"] not in ("abstained",)),
             "answer_rate": (sum(1 for c in cs if c["status"] != "abstained") / len(cs)) if cs else None,
             "content": dict(Counter(c.get("content") for c in cs if c["status"] == "ok")),
             "vote_equals_union": dict(Counter(str(c.get("vote_equals_union")) for c in okc
                                               if c.get("content") == "vote")),
             "same_model_as_truth": sum(1 for c in okc if c.get("same_model_as_truth")),
             "metrics": {m: stats([c.get(m) for c in okc], ci=(m == PRIMARY)) for m in METRICS},
             "by_domain": {dom: stats([c.get(PRIMARY) for c in okc if c.get("domain") == dom])
                           for dom in ("Bacteria", "Archaea")}}
        summ["arms"][arm] = d
    # common population per input: organisms scored (PRIMARY defined) in every arm of the input
    common = {}
    for inp in INPUTS:
        arms = [x for x in ARMS if x.startswith(inp + "_")]
        val = defaultdict(dict)
        for x in arms:
            for c in by.get(x, []):
                if c["status"] == "ok" and c.get(PRIMARY) is not None:
                    val[c["genome_id"]][x] = c[PRIMARY]
        gs = [g for g, v in val.items() if len(v) == len(arms)]
        common[inp] = {"n": len(gs), "arms": {x: stats([val[g][x] for g in gs]) for x in arms}}
    summ["common_population"] = common
    main_orgs = sorted(json.load(open(os.path.join(MAIN, "plan.json")))["organisms"])
    ic = identity_control(main_orgs)
    summ["identity_control"] = {k: v for k, v in ic.items() if k != "rows"}
    json.dump(ic, open(os.path.join(RES, "identity_control.json"), "w"), indent=1)
    json.dump(summ, open(os.path.join(RES, "summary.json"), "w"), indent=1)
    log(f"{len(cells)} cells, {n_scoreable} scoreable organisms")
    for arm in ARMS:
        d = summ["arms"][arm]
        m = d["metrics"][PRIMARY]
        print(f"  {arm:15s} answered {d['answered']:5d}  scored {m.get('n', 0):5d}  "
              f"mean {m.get('mean', float('nan')):.3f} +- {m.get('sd') or float('nan'):.3f}  "
              f"median {m.get('median', float('nan')):.3f}  content {d['content']}")
    print("identity control", summ["identity_control"])


if __name__ == "__main__":
    main()
