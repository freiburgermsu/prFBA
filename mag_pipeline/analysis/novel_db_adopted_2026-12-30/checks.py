"""Q1 rebuild: criteria C2, C3 and C5 of PLAN.md, after `novel-db build`. Usage: checks.py
- C2: of the 335 old members (runs/novel_mag_db/db/manifest.tsv), those still in the adopted set (same sha256) keep their
  genome id, and their genome JSONs equal the old ones in features, CDSs, proteins, function names and taxonomy
  (scientific_name, taxonomy, domain). Every other top-level difference is listed, and so are CheckM2 differences
  (manifest columns), which may differ (they come from the adopted runs' summaries).
- C3: the old members not in the adopted set are not members; each is named with its refine-first merge action
  (runs/salterns_rf/<sample>.rf_plan/actions.tsv: withdraw or trim).
- C5: the tree hash of runs/novel_mag_db/ equals old_tree_before.tsv.gz, and `adopted verify` passes.
Writes runs/novel_mag_db_adopted/evidence/checks_c2_c5/{checks.json,c2_differences.tsv,c3_old_members_out.tsv}."""
import collections
import gzip
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", ".."))
from mag_pipeline import adopted, common as C, novel_db as N  # noqa: E402

OLD = N.OUT
NEW = os.path.join(os.path.dirname(OLD), "novel_mag_db_adopted")
EV = os.path.join(NEW, "evidence", "checks_c2_c5")
os.makedirs(EV, exist_ok=True)
old_man = {r["genome_id"]: r for r in C.read_tsv(os.path.join(OLD, "db", "manifest.tsv"))}
new_man = {r["genome_id"]: r for r in C.read_tsv(os.path.join(NEW, "db", "manifest.tsv"))}
adopted_sha = {r["sha256"]: r for r in C.read_tsv(os.path.join(NEW, "final", "queries.tsv"))}
SAME = ("features", "cdss", "scientific_name", "taxonomy", "domain")

# C2
kept = [g for g, r in old_man.items() if r["sha256"] in adopted_sha]
c2_rows, bad, other = [], [], collections.Counter()
for g in sorted(kept):
    if g not in new_man:
        bad.append((g, "not a member of the new database"))
        continue
    a = json.load(open(os.path.join(OLD, "db", "genomes", f"{g}.json")))
    b = json.load(open(os.path.join(NEW, "db", "genomes", f"{g}.json")))
    diff_same = [k for k in SAME if a.get(k) != b.get(k)]
    if diff_same:
        bad.append((g, ",".join(diff_same)))
    for k in sorted((set(a) | set(b)) - set(SAME)):
        if a.get(k) != b.get(k):
            other[k] += 1
            c2_rows.append(dict(genome_id=g, field=k, old=str(a.get(k))[:200], new=str(b.get(k))[:200]))
    for k in ("checkm2_completeness", "checkm2_contamination", "keep", "hq", "mag", "gtdbtk_r232", "n_features",
              "n_with_function", "n_function_kmer_v1"):
        if old_man[g][k] != new_man[g][k]:
            other[f"manifest:{k}"] += 1
            c2_rows.append(dict(genome_id=g, field=f"manifest:{k}", old=old_man[g][k], new=new_man[g][k]))
C.write_tsv(os.path.join(EV, "c2_differences.tsv"), c2_rows, ("genome_id", "field", "old", "new"))
c2 = dict(old_members=len(old_man), still_adopted=len(kept), same_id_and_content=len(kept) - len(bad),
          failures=bad[:20], n_failures=len(bad), other_differences=dict(other), passed=not bad and len(kept) == 289)

# C3
actions = {}
for d in sorted(os.listdir(os.path.join(OLD, "..", "salterns_rf"))):
    p = os.path.join(OLD, "..", "salterns_rf", d, "actions.tsv")
    if d.endswith(".rf_plan") and os.path.exists(p):
        for r in C.read_tsv(p):
            actions[(r["sample"], r["mag"])] = r["action"]
out_rows = []
for g, r in sorted(old_man.items()):
    if r["sha256"] in adopted_sha:
        continue
    out_rows.append(dict(genome_id=g, sample=r["sample"], mag=r["mag"], keep=r["keep"], hq=r["hq"],
                         merge_action=actions.get((r["sample"], r["mag"]), "not in a merge plan"),
                         member_now=int(g in new_man)))
C.write_tsv(os.path.join(EV, "c3_old_members_out.tsv"), out_rows,
            ("genome_id", "sample", "mag", "keep", "hq", "merge_action", "member_now"))
c3 = dict(n=len(out_rows), by_action=dict(collections.Counter(r["merge_action"] for r in out_rows)),
          members_now=sum(r["member_now"] for r in out_rows),
          passed=len(out_rows) == 46 and not any(r["member_now"] for r in out_rows))

# C5
after = os.path.join(EV, "old_tree_after.tsv.gz")
subprocess.run([sys.executable, os.path.join(HERE, "tree_hash.py"), OLD, after], check=True, capture_output=True)
before_rows = gzip.open(os.path.join(HERE, "old_tree_before.tsv.gz"), "rt").read()
after_rows = gzip.open(after, "rt").read()
try:
    ver = dict(ok=True, result=adopted.verify())       # raises AdoptedError listing every problem
except adopted.AdoptedError as exc:
    ver = dict(ok=False, result=str(exc))
c5 = dict(tree_entries=before_rows.count("\n") - 1, tree_equal=before_rows == after_rows, adopted_verify=ver,
          passed=before_rows == after_rows and ver["ok"])
res = dict(C2=c2, C3=c3, C5=c5, created=C.now_ct())
C.write_json(os.path.join(EV, "checks.json"), res)
print(json.dumps(res, indent=1, default=str)[:6000])
