"""What the rescore would change in the stored CheckM2 columns of the 39 adopted runs: final/refine_summary.tsv
(checkm2_model_0, checkm2_completeness_0, checkm2_contamination_0, checkm2_completeness_final,
checkm2_contamination_final) and pool/manifest.json (checkm2_* of every entry). Read only; writes
stored_columns_diff.tsv beside itself.

Each stored value is traced to the stored CheckM2 report that reproduces it, the way refine.py finalize builds it:
the _0 columns from the row of the MAG's first iteration (model0 = that row's model), the _final columns from the
accepted iteration's row with completeness read under model0 (qc._model_completeness). The same rule is then
applied to the rescored reports of the same outputs. A pool entry of a MAG copies the summary's _final columns
(cluster_pool._final_mags); a pooled cluster copies its pool QC row.
"""
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..")))
from mag_pipeline import adopted, common as C, qc as Q  # noqa: E402

W = "/mnt/hot/magp_checkm2_rescore_2026-12-30"
INV = {(r["sample"], r["stage"]): r for r in json.load(open(os.path.join(HERE, "inventory.json")))["rows"]}


def reports(sample):
    """{stage: (stored rows, rescored rows)} for one sample."""
    out = {}
    for (s, st), r in INV.items():
        if s == sample:
            a = Q.parse_checkm2(os.path.join(r["dir"], "out", "quality_report.tsv"))
            b = Q.parse_checkm2(os.path.join(W, "jobs", f"{s}__{st}", "out", "out", "quality_report.tsv"))
            out[st] = (a, b)
    return out


def comp(row, model):
    return Q._model_completeness({"checkm2_model": row["model"], "checkm2_completeness": row["completeness"],
                                  "checkm2_general_completeness": row["general_completeness"],
                                  "checkm2_specific_completeness": row["specific_completeness"]}, model)


def num(x):
    return None if x in (None, "", "None") else float(x)


def main():
    diffs, untraced, n = [], [], {"summary_rows": 0, "pool_entries": 0}
    for S in adopted.samples():
        run = adopted.run_dir(S)
        reps = reports(S)
        iters = sorted((int(st[4:]), st) for st in reps if st.startswith("iter"))
        sel = C.read_json(os.path.join(run, "final", "selection.json"))
        new_final = {}
        for row in C.read_tsv(os.path.join(run, "final", "refine_summary.tsv")):
            n["summary_rows"] += 1
            m = row["mag"]
            acc = (sel.get(m) or {}).get("accepted_iteration")
            # first iteration that holds the MAG and reproduces the stored _0 columns
            src0 = next((st for _, st in iters if m in reps[st][0]
                         and reps[st][0][m]["model"] == row["checkm2_model_0"]
                         and comp(reps[st][0][m], row["checkm2_model_0"]) == num(row["checkm2_completeness_0"])
                         and reps[st][0][m]["contamination"] == num(row["checkm2_contamination_0"])), None)
            srcf = f"iter{acc}" if acc is not None else None
            okf = (srcf in reps and m in reps[srcf][0]
                   and comp(reps[srcf][0][m], row["checkm2_model_0"]) == num(row["checkm2_completeness_final"])
                   and reps[srcf][0][m]["contamination"] == num(row["checkm2_contamination_final"]))
            if src0 is None or not okf:
                untraced.append((S, m, src0, srcf, okf))
                continue
            b0, bf = reps[src0][1][m], reps[srcf][1][m]
            model0 = b0["model"]
            new = {"checkm2_model_0": model0, "checkm2_completeness_0": comp(b0, model0),
                   "checkm2_contamination_0": b0["contamination"],
                   "checkm2_completeness_final": comp(bf, model0), "checkm2_contamination_final": bf["contamination"]}
            new_final[m] = (new["checkm2_completeness_final"], new["checkm2_contamination_final"])
            for col, v in new.items():
                old = row[col] if col == "checkm2_model_0" else num(row[col])
                if old != v:
                    diffs.append(dict(sample=S, file="final/refine_summary.tsv", key=m, column=col, stored=old, rescored=v,
                                      keep_final=row["keep_final"], hq_final=row["hq_final"],
                                      source=src0 if col.endswith("_0") else srcf))
        man = C.read_json(os.path.join(run, "pool", "manifest.json"))
        pool = {r["genome_key"]: r for r in C.read_tsv(os.path.join(run, "pool", "cluster_qc.tsv"))}
        for k, e in man.items():
            if k == "_meta":
                continue
            n["pool_entries"] += 1
            if e["source"] == "mag":
                if k not in new_final:
                    untraced.append((S, k, "pool", None, False))
                    continue
                new = dict(zip(("checkm2_completeness", "checkm2_contamination"), new_final[k]))
            else:
                b = reps["pool_qc"][1][k]
                new = {"checkm2_completeness": b["completeness"], "checkm2_contamination": b["contamination"],
                       "checkm2_model": b["model"]}
                assert pool[k]["outcome"] in ("POOLED_HQ", "POOLED_MQ"), k
            for col, v in new.items():
                if e.get(col) != v:
                    diffs.append(dict(sample=S, file="pool/manifest.json", key=k, column=col, stored=e.get(col),
                                      rescored=v, keep_final=int(bool(e.get("keep"))), hq_final=int(bool(e.get("hq"))),
                                      source=e["source"]))
    cols = ("sample", "file", "key", "column", "stored", "rescored", "keep_final", "hq_final", "source")
    with open(os.path.join(HERE, "stored_columns_diff.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(diffs)
    print(json.dumps({**n, "diff_lines": len(diffs), "untraced": untraced,
                      "summary_mags_changed": len({(d["sample"], d["key"]) for d in diffs
                                                   if d["file"] == "final/refine_summary.tsv"}),
                      "pool_entries_changed": len({(d["sample"], d["key"]) for d in diffs
                                                   if d["file"] == "pool/manifest.json"})}, indent=1, default=str))


if __name__ == "__main__":
    main()
