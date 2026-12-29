"""E4 of the read-tie plan, full form: each merged run's manifest after the rerun (after_manifests/) against the final
manifest (refine_first_merge/final_manifests_2026-12-29/). Allowed: summary.json and reads/read_taxonomy.tsv changed;
the read-tie files and the pre_tiefix/ backup added (the backup equal to the final manifest's files). Anything else
added, removed or changed fails, in the run folder and in the two step-8 folders it does not link.

  ~/Documents/py_venv/bin/python compare_manifests.py [BEFORE_DIR AFTER_DIR OUT.json]
  default: the final manifests vs after_manifests/ -> compare_manifests.json; exit 1 on any failure
"""
import gzip
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
BEFORE = os.path.join(HERE, "..", "refine_first_merge", "final_manifests_2026-12-29")
AFTER = os.path.join(HERE, "after_manifests")
CHANGED_OK = {"clearinghouse/summary.json", "clearinghouse/reads/read_taxonomy.tsv"}
ADDED_OK = {f"clearinghouse/reads/{f}" for f in ("query_joint.tsv", "query_joint.json", "sylph_query_joint.log",
                                                 "ties.tsv")}
BACKUP = {"clearinghouse/reads/pre_tiefix/read_taxonomy.tsv": "clearinghouse/reads/read_taxonomy.tsv",
          "clearinghouse/reads/pre_tiefix/summary.json": "clearinghouse/summary.json",
          "clearinghouse/reads/pre_tiefix/contig_calls.tsv": "clearinghouse/contig_calls.tsv"}


def load(p):
    with gzip.open(p, "rt") as fh:
        head = next(fh).rstrip("\n").split("\t")
        return {r[0]: dict(zip(head, r)) for r in (line.rstrip("\n").split("\t") for line in fh)}


def main():
    global BEFORE, AFTER
    out_json = os.path.join(HERE, "compare_manifests.json")
    if len(sys.argv) == 4:
        BEFORE, AFTER, out_json = sys.argv[1:]
    out, bad = {}, []
    for f in sorted(os.listdir(BEFORE)):
        if not f.endswith(".tsv.gz"):
            continue
        a = os.path.join(AFTER, f)
        if not os.path.isfile(a):
            bad.append(f"{f}: no after manifest")
            continue
        b, n = load(os.path.join(BEFORE, f)), load(a)
        hot = "_hot_" in f
        removed = sorted(set(b) - set(n))
        added = sorted(set(n) - set(b))
        changed = sorted(p for p in set(b) & set(n) if b[p]["sha256"] != n[p]["sha256"])
        bad_added = [p for p in added if hot or (p not in ADDED_OK and p not in BACKUP)]
        bad_changed = [p for p in changed if hot or p not in CHANGED_OK]
        backup = {p: (p in n and n[p]["sha256"] == b[src]["sha256"]) for p, src in BACKUP.items()} if not hot else {}
        r = dict(files_before=len(b), files_after=len(n), removed=removed, added=added, changed=changed,
                 bad_added=bad_added, bad_changed=bad_changed, backup_equal_to_final=backup,
                 ok=not removed and not bad_added and not bad_changed and all(backup.values())
                 and (hot or set(added) == ADDED_OK | set(BACKUP)))
        out[f[:-len(".tsv.gz")]] = r
        if not r["ok"]:
            bad.append(f[:-len(".tsv.gz")])
    res = dict(manifests=len(out), ok=sum(1 for r in out.values() if r["ok"]), failed=bad, per_manifest=out)
    json.dump(res, open(out_json, "w"), indent=1)
    print(json.dumps({k: res[k] for k in ("manifests", "ok", "failed")}, indent=1))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
