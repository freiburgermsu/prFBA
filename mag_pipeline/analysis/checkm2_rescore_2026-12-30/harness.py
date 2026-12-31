"""harness.py [--rescored]: PLAN.md criterion 0 and, with --rescored, the per-output changes and decision flips.

Decisions are counted with the pipeline's own functions, imported from the frozen snapshot rescore_2026-12-30:
qc.qc_rows (per-iteration keep/HQ, pool and step-6 rows), qc.gate (refine and step-6 gates), qc.checkm1_floor
(keep_final/hq_final) and cluster_pool.outcome (pool outcomes). A QC row is built by qc_rows from a CheckM2 report
(stored, or the rescore's) and the stored GUNC (and CheckM1) of the same QC folder; the stored qc.tsv supplies the
CheckM1 columns. Without --rescored every report is the stored one, and every stored decision must come back
(criterion 0). Writes c0.json, or rescored.json with --rescored. Reads only, apart from a scratch folder of links."""
import argparse
import collections
import glob
import json
import os
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.abspath(os.path.join(HERE, "..", "..", "runs", "code_snapshots", "rescore_2026-12-30", "prFBA"))
sys.path.insert(0, CODE)
from mag_pipeline import cluster_pool as CP  # noqa: E402
from mag_pipeline import common as C  # noqa: E402
from mag_pipeline import qc as Q  # noqa: E402

assert Q.__file__.startswith(CODE), Q.__file__
W = "/mnt/hot/magp_checkm2_rescore_2026-12-30"
SCR = tempfile.mkdtemp(prefix="harness_", dir="/tmp/claude-1000/-home-freiburger-Documents-prFBA/"
                       "4c0d5a72-b877-56ba-9bbd-ce057d4825e6/scratchpad")
C2COLS = ("checkm2_model", "checkm2_completeness", "checkm2_contamination", "checkm2_general_completeness",
          "checkm2_specific_completeness")
CMPCOLS = C2COLS + ("gunc_pass", "gunc_css", "keep", "hq")
INV = json.load(open(os.path.join(HERE, "inventory.json")))["rows"]
BY = {(r["sample"], r["stage"]): r for r in INV}


def norm(v):
    """A cell or value for comparison: bools and 1/0/True/False alike, numbers as floats, '' as None."""
    if v is None or v == "":
        return None
    b = Q._bool(v)
    if b is not None and str(v) in ("True", "False", "1", "0") or isinstance(v, bool):
        return b
    try:
        return round(float(v), 6)
    except (TypeError, ValueError):
        return str(v)


class Reports:
    """The CheckM2 report to use for an output: the stored one, or (rescored) the rescore's when its job is done with
    rc 0, I1 and I2 passed; otherwise None (not evaluable)."""

    def __init__(self, rescored):
        self.rescored = rescored
        self.unusable = {}

    def get(self, sample, stage):
        r = BY[(sample, stage)]
        if not self.rescored:
            return os.path.join(r["dir"], "out", "quality_report.tsv")
        d = os.path.join(W, "jobs", f"{sample}__{stage}")
        try:
            done = json.load(open(os.path.join(d, "done.json")))
        except OSError:
            self.unusable[f"{sample}__{stage}"] = "not run"
            return None
        if done["rc"] != 0 or done["I2"] is not True or done["I1"] not in (True, "no stamp"):
            self.unusable[f"{sample}__{stage}"] = {k: done[k] for k in ("rc", "I1", "I2")}
            return None
        return os.path.join(d, "out", "out", "quality_report.tsv")


def rows_from(report, sample, stage, bins, mags, k, stored_rows=None):
    """{mag: QC row} from qc.qc_rows on a QC folder of links: checkm2/out/quality_report.tsv -> report, gunc and
    checkm1 -> the stored QC folder's. stored_rows (the stored qc.tsv) supplies the CheckM1 columns."""
    qd = os.path.dirname(BY[(sample, stage)]["dir"])
    tmp = tempfile.mkdtemp(dir=SCR)
    os.makedirs(os.path.join(tmp, "checkm2", "out"))
    os.symlink(report, os.path.join(tmp, "checkm2", "out", "quality_report.tsv"))
    for t in ("gunc", "checkm1"):
        if os.path.isdir(os.path.join(qd, t)):
            os.symlink(os.path.join(qd, t), os.path.join(tmp, t))
    out = {}
    for r in Q.qc_rows(k, bins, tmp, mags=sorted(mags)):
        if stored_rows is not None and r["mag"] in stored_rows:
            for c in ("checkm1_completeness", "checkm1_contamination"):
                r[c] = stored_rows[r["mag"]].get(c)
        out[r["mag"]] = r
    shutil.rmtree(tmp)
    return out


def adopted(sample):
    if sample == "SF2_C_D1":
        return os.path.join(C.PKG, "runs", "salterns_all", "SF2_C_D1.combined_031"), None
    run = os.path.join(C.PKG, "runs", "salterns_rf", f"{sample}.rf_merged")
    return run, os.path.realpath(C.read_json(os.path.join(run, "merge.json"))["production_run"])


def iteration_rows(sample, reports):
    """{k: {mag: row}} for every iteration the adopted run reads (production's and the prep's iter100), and
    {k: {mag: stored qc.tsv row}}; a k whose report is unusable maps to None."""
    built, stored = {}, {}
    for (s, stage), r in BY.items():
        if s != sample or not stage.startswith("iter"):
            continue
        k = int(stage[4:])
        qd = os.path.dirname(r["dir"])
        st = {x["mag"]: x for x in C.read_tsv(os.path.join(qd, "qc.tsv"))}
        stored[k] = st
        rep = reports.get(sample, stage)
        built[k] = None if rep is None else rows_from(rep, sample, stage, r["input_dir"], st, k, st)
    return built, stored


def run_sample(sample, reports, res):
    run, prod = adopted(sample)
    built, stored = iteration_rows(sample, reports)
    fin = os.path.join(run, "final")
    summary = {r["mag"]: r for r in C.read_tsv(os.path.join(fin, "refine_summary.tsv"))}
    adopted_mags = set(summary)
    sel = C.read_json(os.path.join(fin, "selection.json"))
    # F0: per-iteration rows (criterion 0: built from the stored report = the stored qc.tsv)
    for k, rows in built.items():
        if rows is None:
            res["not_evaluable"]["F0"].append(f"{sample} iter{k}")
            continue
        for m, row in rows.items():
            s = stored[k].get(m)
            diff = [c for c in CMPCOLS if s is None or norm(row.get(c)) != norm(s.get(c))]
            if diff:
                res["F0"].append({"sample": sample, "iteration": k, "mag": m, "columns": diff,
                                  "stored": {c: s.get(c) for c in diff} if s else None,
                                  "now": {c: row.get(c) for c in diff}})
            res["counts"]["F0_rows"] += 1
    # F1: refine gates of the production source (prep runs have none), replayed from k = 1
    src = prod or run
    diverged = {}
    for gp in sorted(glob.glob(os.path.join(src, "iter*", "gate.json")), key=lambda p: int(p.split("iter")[-1].split("/")[0])):
        g = C.read_json(gp)
        k = g["iteration"]
        for m, rec in g["gate"].items():
            j = rec["against_iteration"]
            res["counts"]["F1_decisions"] += 1
            if m in diverged:
                res["not_evaluable"]["F1"].append(f"{sample} iter{k} {m} (after a flip at iter{diverged[m]})")
                continue
            if built.get(j) is None or built.get(k) is None:
                res["not_evaluable"]["F1"].append(f"{sample} iter{k} {m} (report)")
                continue
            prev, new = built[j].get(m), built[k].get(m)
            ok = False if prev is None or new is None else Q.gate(prev, new, g.get("gate_params") or None)[0]
            if ok != rec["accepted"]:
                det = Q.gate(prev, new, g.get("gate_params") or None)[1] if prev and new else None
                res["F1"].append({"sample": sample, "iteration": k, "mag": m, "stored": rec["accepted"], "now": ok,
                                  "in_adopted_run": m in adopted_mags, "detail_now": det,
                                  "detail_stored": {x: rec.get(x) for x in ("d_completeness", "d_contamination", "d_q", "reason")}})
                diverged[m] = k
    # F2: keep_final / hq_final of the adopted summary (SF2_C_D1's production table predates the CheckM1 floor)
    c1f = Q.parse_checkm1(os.path.join(fin, "qc", "checkm1", "qa.tsv")) if os.path.isfile(os.path.join(fin, "qc", "checkm1", "qa.tsv")) else {}
    floor = None if sample == "SF2_C_D1" else Q.KEEP_MIN_CHECKM1_COMPLETENESS
    qf_rows = {}
    for m, srow in summary.items():
        j = int(sel[m].get("accepted_iteration", 0) or 0)
        res["counts"]["F2_mags"] += 1
        if m in diverged:
            res["not_evaluable"]["F2"].append(f"{sample} {m} (gate flip at iter{diverged[m]})")
            continue
        if built.get(j) is None or m not in built[j]:
            res["not_evaluable"]["F2"].append(f"{sample} {m} (iteration {j} report or row)")
            continue
        qf = built[j][m]
        qf_rows[m] = qf
        c1 = c1f[m]["completeness"] if m in c1f else Q._num(stored[j].get(m, {}).get("checkm1_completeness"))
        kf, hf = Q.checkm1_floor(Q._bool(qf["keep"]), Q._bool(qf["hq"]), c1, floor=floor)
        sk, sh = Q._bool(srow["keep_final"]), Q._bool(srow["hq_final"])
        res["totals"]["kept"] += kf is True
        res["totals"]["hq"] += hf is True
        if (kf, hf) != (sk, sh):
            res["F2"].append({"sample": sample, "mag": m, "stored": [srow["keep_final"], srow["hq_final"]],
                              "now": [kf, hf], "iteration": j,
                              "checkm2_now": {c: qf.get(c) for c in C2COLS}})
    # F3: step-6 gate (before = the final-iteration row, after = the step-6 QC row)
    rq = os.path.join(run, "recruit", "qc")
    g6 = C.read_json(os.path.join(rq, "gate.json"))
    changed = sorted(g6["detail"])
    rep6 = reports.get(sample, "step6_qc")
    stored6 = {x["mag"]: x for x in C.read_tsv(os.path.join(rq, "qc.tsv"))}
    rows6 = None if rep6 is None else rows_from(rep6, sample, "step6_qc", os.path.join(rq, "input"),
                                                 [m for m in changed if m in stored6 or True], "recruit", stored6)
    acc6 = set(g6["accepted"])
    for m in changed:
        res["counts"]["F3_decisions"] += 1
        if m in diverged:
            res["not_evaluable"]["F3"].append(f"{sample} {m} (gate flip at iter{diverged[m]})")
            continue
        if rows6 is None or m not in qf_rows:
            res["not_evaluable"]["F3"].append(f"{sample} {m} (report or final row)")
            continue
        a = rows6.get(m)
        ok = Q.gate(qf_rows[m], a, g6.get("gate") or None)[0] if a else False
        if ok != (m in acc6):
            res["F3"].append({"sample": sample, "mag": m, "stored": m in acc6, "now": ok,
                              "detail_now": Q.gate(qf_rows[m], a, g6.get("gate") or None)[1] if a else None,
                              "detail_stored": g6["detail"][m]})
    # F4: pool outcomes
    pool = os.path.join(run, "pool")
    bins = os.path.join(pool, "cluster_bins")
    crow = C.read_tsv(os.path.join(pool, "cluster_qc.tsv"))
    repp = reports.get(sample, "pool_qc")
    members = [os.path.basename(f)[:-3] for f in glob.glob(os.path.join(bins, "*.fa"))]
    rowsp = None if repp is None else rows_from(repp, sample, "pool_qc", bins, members, "clusters")
    for r in crow:
        res["counts"]["F4_clusters"] += 1
        if rowsp is None:
            res["not_evaluable"]["F4"].append(f"{sample} pool")
            break
        o = CP.outcome(int(r["n_contigs"] or 0), rowsp.get(r["genome_key"]))
        res["totals"]["pooled"] += o in ("POOLED_HQ", "POOLED_MQ")
        res["totals"]["pooled_hq"] += o == "POOLED_HQ"
        if o != r["outcome"]:
            res["F4"].append({"sample": sample, "cluster": r["genome_key"], "stored": r["outcome"], "now": o,
                              "row_now": {c: (rowsp.get(r["genome_key"]) or {}).get(c) for c in C2COLS}})


def changes(reports):
    """Per output: rows only on one side (must be none) and rows whose CheckM2 values differ."""
    out, n_rows, n_changed, maxd = {}, 0, 0, collections.defaultdict(float)
    for (s, stage), r in BY.items():
        rep = reports.get(s, stage)
        if rep is None:
            continue
        a = Q.parse_checkm2(os.path.join(r["dir"], "out", "quality_report.tsv"))
        b = Q.parse_checkm2(rep)
        only = sorted(set(a) ^ set(b))
        ch = {}
        for m in sorted(set(a) & set(b)):
            n_rows += 1
            d = {f: [a[m][f], b[m][f]] for f in a[m] if a[m][f] != b[m][f]}
            if d:
                ch[m] = d
                for f, (x, y) in d.items():
                    if isinstance(x, float) and isinstance(y, float):
                        maxd[f] = max(maxd[f], abs(y - x))
        n_changed += bool(ch) and len(ch)
        if only or ch:
            out[f"{s}__{stage}"] = {"only_one_side": only, "changed": ch}
    return {"rows_compared": n_rows, "rows_changed": n_changed, "max_abs_change": dict(maxd),
            "outputs_with_changes": len(out), "per_output": out}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rescored", action="store_true")
    ap.add_argument("--samples", nargs="*")
    a = ap.parse_args()
    reports = Reports(a.rescored)
    res = {"F0": [], "F1": [], "F2": [], "F3": [], "F4": [], "counts": collections.Counter(),
           "totals": collections.Counter(), "not_evaluable": collections.defaultdict(list)}
    samples = a.samples or sorted({r["sample"] for r in INV})
    res["per_sample"] = {}
    for s in samples:
        before = collections.Counter(res["totals"])
        run_sample(s, reports, res)
        res["per_sample"][s] = {k: res["totals"][k] - before[k] for k in ("kept", "hq", "pooled", "pooled_hq")}
    if a.rescored:
        res["changes"] = changes(reports)
        res["unusable_jobs"] = reports.unusable
    else:
        tot = C.read_json(os.path.join(HERE, "..", "refine_first_merge", "per_sample_totals", "per_sample_totals.json"))
        key = {"kept": "rf_mags", "hq": "rf_mags_hq", "pooled": "rf_pooled", "pooled_hq": "rf_pooled_hq"}
        want = {r["sample"]: {k: r[v] for k, v in key.items()} for r in tot["rows"]}
        # SF2_C_D1 keeps production's run on both sides: its rf_ columns are production's
        res["C0e"] = {"per_sample_mismatch": {x: {"now": res["per_sample"][x], "expected": want.get(x)}
                                              for x in res["per_sample"] if res["per_sample"][x] != want.get(x)},
                      "totals_now": dict(res["totals"]),
                      "totals_expected": {k: tot["total"][v] for k, v in key.items()}}
        res["C0_pass"] = (not any(res[f] for f in ("F0", "F1", "F2", "F3", "F4"))
                          and not res["C0e"]["per_sample_mismatch"] and not res["not_evaluable"]
                          and (samples != sorted({r["sample"] for r in INV})
                               or res["C0e"]["totals_now"] == res["C0e"]["totals_expected"]))
        print("C0e:", res["C0e"]["totals_now"], "expected", res["C0e"]["totals_expected"],
              "per-sample mismatches", len(res["C0e"]["per_sample_mismatch"]), "-> C0", "PASS" if res["C0_pass"] else "FAIL")
    shutil.rmtree(SCR, ignore_errors=True)
    out = os.path.join(HERE, "rescored.json" if a.rescored else "c0.json")
    json.dump(res, open(out, "w"), indent=1, default=str)
    print(json.dumps({k: (len(v) if isinstance(v, list) else v) for k, v in res.items()
                      if k in ("F0", "F1", "F2", "F3", "F4", "counts", "totals")}, default=str))
    print({k: len(v) for k, v in res["not_evaluable"].items()})


if __name__ == "__main__":
    main()
