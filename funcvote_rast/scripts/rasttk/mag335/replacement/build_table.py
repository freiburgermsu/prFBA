"""Replacement for mag_pipeline/runs/novel_mag_db/rast_functions.tsv: the local RASTtk names of 12-24 for the
proteins of the 335 self-annotated MAGs, the old names for every other row. Reads only; writes only in this folder.
883 proteins that exist only after re-calling genes with the right genetic code are left out (a separate choice)."""
import collections, csv, hashlib, json, os, sys
import pyarrow.parquet as pq
H = os.path.expanduser
sys.path.insert(0, H("~/Documents/prFBA"))
from mag_pipeline import common as C
OLD = H("~/Documents/prFBA/mag_pipeline/runs/novel_mag_db/rast_functions.tsv")
L = H("~/prfba_funcvote/mag335_local")
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
old = {r["protein_md5"]: r["function"] or "" for r in C.read_tsv(OLD)}
t = pq.read_table(f"{L}/out/functions.parquet")
new = {b.hex(): (f or "", s or "") for b, f, s in zip(t["sha256"].to_pylist(), t["function"].to_pylist(), t["stage"].to_pylist())}
m5, recalled = {}, 0
with open(f"{L}/proteins.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["set"] == "present": assert r["protein_md5"] not in m5; m5[r["protein_md5"]] = r["protein_sha256"]
        else: recalled += 1
missing = [m for m in m5 if m not in old]; nores = [m for m, s in m5.items() if s not in new]
assert not missing and not nores, (len(missing), len(nores))
rows, side, chg = [], [], collections.Counter()
for m in sorted(old):
    if m in m5:
        f, s = new[m5[m]]; src = "local RASTtk 2026-12-24"
        chg["same" if f == old[m] else "blank to name" if not old[m] else "name to blank" if not f else "name to other name"] += 1
        chg["stage " + (s or "none")] += 1
    else:
        f, s, src = old[m], "", "SEED server 2026-12-06"; chg["old rows kept"] += 1
    assert "\t" not in f and "\n" not in f
    rows.append({"protein_md5": m, "function": f}); side.append({"protein_md5": m, "stage": s, "source": src})
C.write_tsv("rast_functions.tsv", rows, ("protein_md5", "function"))
C.write_tsv("rast_functions_stage.tsv", side, ("protein_md5", "stage", "source"))
json.dump(dict(method="local RASTtk (rootless container on poplar, no network)", client=None, url=None,
    stages=[{"name": "annotate_proteins_kmer_v2"}, {"name": "annotate_proteins_kmer_v1"}],
    notes="kmer_v1 (FIGfam k-mers) only fills proteins that kmer_v2 left blank; the similarity step and the genus-specific step were not run",
    ids="protein sha256, translated to protein md5", updated="2026-12-24 02:14:30 CST", n_proteins=len(rows), n_local=len(m5),
    n_kept_from_seed_server=len(rows) - len(m5), stage_per_protein="rast_functions_stage.tsv"), open("rast_service.DRAFT.json", "w"), indent=1)
print(len(rows), "rows;", len(m5), "from the local run;", recalled, "re-called left out"); print(dict(chg)); print("old", sha(OLD)); print("new", sha("rast_functions.tsv"))
