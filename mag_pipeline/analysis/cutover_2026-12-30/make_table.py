"""Write the cut-over table into mag_pipeline/adopted.py (PLAN.md, step 2).

For each of the 39 samples: the current run (38 runs/salterns_rf/<S>.rf_merged, SF2_C_D1's production run), the
sha256 of adopted.PINNED as they are now, and the pool counts (adopted.pool_counts). Refuses to write unless
  * every pinned file's sha256 equals its entry in the post-read-tie manifest
    (analysis/read_tie_2026-12-29/after_manifests/<S>.tsv.gz; sf2_c_d1_after/SF2_C_D1.tsv.gz), and
  * every sample's counts equal per_sample_totals.tsv (rf_mags, rf_mags_hq, rf_pooled, rf_pooled_hq), and
  * the sums equal adopted.TOTALS.
Usage: make_table.py [--check]   (--check: run every test, write nothing)"""
import csv
import gzip
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
MP = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.dirname(MP))
from mag_pipeline import adopted as A  # noqa: E402

TIE = os.path.join(MP, "analysis", "read_tie_2026-12-29")
TOT = os.path.join(MP, "analysis", "refine_first_merge", "per_sample_totals", "per_sample_totals.tsv")
TOT_KEYS = {"pool_mags": "rf_mags", "pool_mags_hq": "rf_mags_hq", "pooled": "rf_pooled", "pooled_hq": "rf_pooled_hq"}


def reference(sample):
    rel = (os.path.join("analysis", "read_tie_2026-12-29", "sf2_c_d1_after", "SF2_C_D1.tsv.gz") if sample == "SF2_C_D1"
           else os.path.join("analysis", "read_tie_2026-12-29", "after_manifests", f"{sample}.tsv.gz"))
    want = {}
    with gzip.open(os.path.join(MP, rel), "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["path"] in A.PINNED:
                want[r["path"]] = r["sha256"]
    return rel, want


def main(check):
    tot = {r["sample"]: r for r in csv.DictReader(open(TOT), delimiter="\t")}
    total = tot.pop("TOTAL", None)                    # the summed row; checked against the sums below
    rows, problems = [], []
    for s in sorted(tot):
        rf = os.path.join("runs", "salterns_rf", f"{s}.rf_merged")
        if os.path.isdir(os.path.join(MP, rf)):
            run, kind = rf, "rf_merged"
        else:
            run, kind = os.path.join("runs", "salterns_all", f"{s}.combined_031"), "production"
        if not tot[s]["rf_run"].startswith(os.path.basename(run)):
            problems.append(f"{s}: per_sample_totals names {tot[s]['rf_run']!r}, the table would use {run}")
        d = os.path.join(MP, run)
        ref, want = reference(s)
        sha = {rel: A.sha256_file(os.path.join(d, rel)) for rel in A.PINNED}
        for rel in A.PINNED:
            if want.get(rel) != sha[rel]:
                problems.append(f"{s}: {rel} sha256 {sha[rel][:16]} != post-read-tie manifest {str(want.get(rel))[:16]}")
        c = A.pool_counts(d)
        for k, tk in TOT_KEYS.items():
            if c[k] != int(tot[s][tk]):
                problems.append(f"{s}: {k} {c[k]} != per_sample_totals {tk} {tot[s][tk]}")
        rows.append({"sample": s, "run": run, "kind": kind, **c, "sha256": sha, "reference": ref})
    sums = {k: sum(r[k] for r in rows) for k in A.COUNT_KEYS}
    if len(rows) != 39 or [r["kind"] for r in rows].count("production") != 1:
        problems.append(f"{len(rows)} rows, {[r['kind'] for r in rows].count('production')} production rows")
    if total is None or {k: int(total[tk]) for k, tk in TOT_KEYS.items()} != sums:
        problems.append(f"per_sample_totals TOTAL row {total and {k: total[tk] for k, tk in TOT_KEYS.items()}} != sums {sums}")
    if sums != A.TOTALS:
        problems.append(f"sums {sums} != {A.TOTALS}")
    if problems:
        print(f"REFUSED: {len(problems)} problem(s)\n  " + "\n  ".join(problems))
        return 1
    print(f"OK: {len(rows)} rows ({sum(r['kind'] == 'rf_merged' for r in rows)} rf_merged, 1 production); {sums}")
    if check:
        return 0
    body = "ADOPTED = (\n" + "".join(f"    {r!r},\n" for r in rows) + ")\n"
    src = open(os.path.join(MP, "adopted.py")).read()
    new, n = re.subn(r"(# BEGIN TABLE[^\n]*\n).*?(# END TABLE)", lambda m: m.group(1) + body + m.group(2), src,
                     count=1, flags=re.S)
    if n != 1:
        print("REFUSED: TABLE markers not found in adopted.py")
        return 1
    with open(os.path.join(MP, "adopted.py"), "w") as fh:
        fh.write(new)
    print("wrote the table into adopted.py")
    return 0


if __name__ == "__main__":
    sys.exit(main("--check" in sys.argv[1:]))
