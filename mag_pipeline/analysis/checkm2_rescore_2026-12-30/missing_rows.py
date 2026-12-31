"""For each pool QC run whose CheckM2 report has fewer rows than its input FASTAs: which bins are missing, their length,
the size of their stored protein file, and whether any input FASTA is newer than the report. Read only; writes
missing_rows.json beside this script."""
import glob
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(HERE, "inventory.json")))
out = []
for r in d["rows"]:
    if r["stage"] != "pool_qc" or r["input_fastas"] == r["report_rows"]:
        continue
    rep = os.path.join(r["dir"], "out", "quality_report.tsv")
    names = {line.split("\t")[0] for line in open(rep).read().splitlines()[1:]}
    fas = glob.glob(os.path.join(r["input_dir"], "*.fa"))
    missing = sorted(os.path.basename(f)[:-3] for f in fas if os.path.basename(f)[:-3] not in names)
    bins = []
    for m in missing:
        fa = os.path.join(r["input_dir"], m + ".fa")
        faa = os.path.join(r["dir"], "out", "protein_files", m + ".faa")
        bins.append({"bin": m, "bp": sum(len(x.strip()) for x in open(fa) if not x.startswith(">")),
                     "protein_file_bytes": os.path.getsize(faa) if os.path.exists(faa) else None})
    log = open(os.path.join(r["dir"], "checkm2.log"), errors="replace").read()
    out.append({"sample": r["sample"], "missing": bins,
                "names_not_in_input": sorted(names - {os.path.basename(f)[:-3] for f in fas}),
                "inputs_newer_than_report": sum(os.stat(f).st_mtime > os.stat(rep).st_mtime for f in fas),
                "empty_mean_warnings_in_log": log.count("Mean of empty slice")})
json.dump(out, open(os.path.join(HERE, "missing_rows.json"), "w"), indent=1)
n = sum(len(x["missing"]) for x in out)
print(f"{len(out)} runs, {n} missing bins; max bp {max(b['bp'] for x in out for b in x['missing'])}; "
      f"all protein files empty: {all(b['protein_file_bytes'] == 0 for x in out for b in x['missing'])}; "
      f"inputs newer: {sum(x['inputs_newer_than_report'] for x in out)}; names not in input: {sum(len(x['names_not_in_input']) for x in out)}; "
      f"warnings = missing per run: {all(x['empty_mean_warnings_in_log'] == len(x['missing']) for x in out)}")
