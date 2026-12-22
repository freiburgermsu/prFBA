"""Append a CheckM2 quality_report.tsv to PILOT/checkm2/all.tsv (union of columns; resume-mode reports lack the
genome-statistics columns). usage: cm2_append.py ALL_TSV REPORT_TSV (call under flock)."""
import os, sys
import pandas as pd
allf, rep = sys.argv[1], sys.argv[2]
r = pd.read_csv(rep, sep="\t")
a = pd.concat([pd.read_csv(allf, sep="\t"), r], ignore_index=True) if os.path.exists(allf) and os.path.getsize(allf) else r
a.to_csv(allf + ".part", sep="\t", index=False)
os.replace(allf + ".part", allf)
print(f"appended {len(r)} rows; all.tsv now {len(a)} rows")
