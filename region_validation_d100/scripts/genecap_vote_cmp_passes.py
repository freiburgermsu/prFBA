"""Pass A (fetch-off, consensus_vote 4e047213 / PE f380dd27) vs pass B (fetch-on, the versions
edited at 10:52/11:01): on amplicons whose pass-A vote neighbours were all in the shared cache
(n_missing == 0, or abstained), the side file changes nothing, so every vote column must be equal
if the vote path did not change between the two code versions."""
import csv, gzip, json, sys
D = "/mnt/hot/prfba_taxfold_runs/vote_gates/genecap"
def rows(tag):
    with gzip.open(f"{D}/per_amplicon_{tag}.csv.gz", "rt") as fh:
        return {r["key"]: r for r in csv.DictReader(fh)}
A, B = rows("fetchoff"), rows("fetchon")
cols = ["outcome", "n", "n_selected", "status", "truth_size", "union_size", "tp_union", "f1_union",
        "vote_size", "tp_vote", "f1_vote", "f1_vote_sens", "n_voted", "n_voted_q_lt_0p55", "n_families_seen",
        "n_raw", "n_kept", "n_missing", "n_empty", "w_total", "w_missing", "w_empty", "excluded_share",
        "id1_kept", "nb_equal", "nb_fallback_reps", "abstained_nb_len"]
assert A.keys() == B.keys(), "key sets differ"
same = diff = 0
ex = []
union_diff = 0
for k, a in A.items():
    b = B[k]
    if any(a[c] != b[c] for c in ("outcome", "n", "n_selected", "truth_size", "union_size", "tp_union", "f1_union")):
        union_diff += 1
    if a["status"] == "abstained" or a["n_missing"] in ("0",):
        if all(a[c] == b[c] for c in cols):
            same += 1
        else:
            diff += 1
            if len(ex) < 5:
                ex.append({c: (a[c], b[c]) for c in cols if a[c] != b[c]} | {"key": k})
out = {"amplicons": len(A), "comparable_no_missing_in_A": same + diff, "identical": same,
       "differing": diff, "examples": ex, "union_columns_differ_anywhere": union_diff,
       "passB_rows_with_missing_neighbours": sum(1 for b in B.values() if b["n_missing"] not in ("", "0")),
       "passA_rows_with_missing_neighbours": sum(1 for a in A.values() if a["n_missing"] not in ("", "0"))}
json.dump(out, open(f"{D}/code_version_check.json", "w"), indent=1)
print(json.dumps(out, indent=1))
