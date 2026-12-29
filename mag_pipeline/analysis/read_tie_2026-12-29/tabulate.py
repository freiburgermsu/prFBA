"""Per-sample effect of the read-tie rule (PLAN.md, E3 and E5): from runs/<S>.json (rerun_runs.py) and each run's
summary.json and pre_tiefix/summary.json. Writes effect.tsv and effect.json next to this script.

  ~/Documents/py_venv/bin/python tabulate.py
"""
import collections
import csv
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
MP = os.path.abspath(os.path.join(HERE, "..", ".."))
COLS = ("sample", "run", "joint_rows", "tie_groups_detected", "kept_canonical", "moved", "canonical_present",
        "no_query_row", "share_moved_pct", "gtdb_r232_genomes_before", "gtdb_r232_genomes_after",
        "gtdb_r232_share_before", "gtdb_r232_share_after", "novel_twin_share_before", "novel_twin_share_after",
        "joint_share_pct", "gtdb_profile_moves", "other_kind_of_move", "ok")


def main():
    rows = []
    for f in sorted(os.listdir(os.path.join(HERE, "runs"))):
        r = json.load(open(os.path.join(HERE, "runs", f)))
        ch = os.path.realpath(os.path.join(MP, r["run"], "clearinghouse"))
        pre = json.load(open(os.path.join(ch, "reads", "pre_tiefix", "summary.json")))["reads"]["joint"]
        post = json.load(open(os.path.join(ch, "summary.json")))["reads"]["joint"]
        tr = post["tie_rule"]
        k = r["e3"]["ties_kinds"]
        assert post["share_pct"] == pre["share_pct"], f
        rows.append(dict(
            sample=r["sample"], run=os.path.basename(r["run"]), joint_rows=tr["rows"],
            tie_groups_detected=tr["kept_canonical"] + tr["rows_moved"] + tr["canonical_present"],
            kept_canonical=tr["kept_canonical"], moved=tr["rows_moved"], canonical_present=tr["canonical_present"],
            no_query_row=tr["no_query_row"], share_moved_pct=tr["share_moved_pct"],
            gtdb_r232_genomes_before=pre["by_db"]["gtdb_r232"]["genomes"],
            gtdb_r232_genomes_after=post["by_db"]["gtdb_r232"]["genomes"],
            gtdb_r232_share_before=pre["by_db"]["gtdb_r232"]["share_pct"],
            gtdb_r232_share_after=post["by_db"]["gtdb_r232"]["share_pct"],
            novel_twin_share_before=pre["r232_split"]["novel_reps_with_r232_twin"]["share_pct"],
            novel_twin_share_after=post["r232_split"]["novel_reps_with_r232_twin"]["share_pct"],
            joint_share_pct=post["share_pct"],
            gtdb_profile_moves=sum(v for kk, v in k.items() if kk.startswith("gtdb_r232:") and kk.endswith(":moved")),
            other_kind_of_move=len(r["e3"]["other_kind_of_move"]), ok=r["ok"]))
    tot = dict(samples=len(rows), ok=sum(x["ok"] for x in rows),
               samples_with_a_move=sum(1 for x in rows if x["moved"]),
               rows_moved=sum(x["moved"] for x in rows), tie_groups_detected=sum(x["tie_groups_detected"] for x in rows),
               kept_canonical=sum(x["kept_canonical"] for x in rows),
               canonical_present=sum(x["canonical_present"] for x in rows),
               no_query_row=sum(x["no_query_row"] for x in rows),
               max_share_moved_pct=max(x["share_moved_pct"] for x in rows),
               mean_share_moved_pct=round(math.fsum(x["share_moved_pct"] for x in rows) / len(rows), 4),
               gtdb_profile_moves=sum(x["gtdb_profile_moves"] for x in rows),
               other_kind_of_move=sum(x["other_kind_of_move"] for x in rows),
               above_1pct=[x["sample"] for x in rows if x["share_moved_pct"] > 1.0])
    comp = collections.Counter()                     # what the tie groups are made of (kind, canonical db, dbs, size)
    for x in rows:
        ch = os.path.realpath(os.path.join(MP, "runs", "salterns_rf" if x["run"].endswith(".rf_merged") else "salterns_all",
                                           x["run"], "clearinghouse"))
        for t in csv.DictReader(open(os.path.join(ch, "reads", "ties.tsv")), delimiter="\t"):
            if t["kind"] in ("kept_canonical", "moved", "canonical_present"):
                mem = t["group"].split(",")
                comp[f"{t['profile']}|{t['kind']}|canonical {t['to_db']}|"
                     f"{'+'.join(sorted({m.split(':')[0] for m in mem}))}|{len(mem)} members"] += 1
    tot["tie_group_composition"] = dict(sorted(comp.items()))
    moves = []
    for f in sorted(os.listdir(os.path.join(HERE, "runs"))):
        r = json.load(open(os.path.join(HERE, "runs", f)))
        moves += [dict(sample=r["sample"], **m) for m in r["e3"]["moves"]]
    with open(os.path.join(HERE, "effect.tsv"), "w") as fh:
        fh.write("\t".join(COLS) + "\n")
        for x in rows:
            fh.write("\t".join(str(x[c]) for c in COLS) + "\n")
    json.dump(dict(totals=tot, moves=moves, per_sample=rows), open(os.path.join(HERE, "effect.json"), "w"), indent=1)
    print(json.dumps(tot, indent=1))
    for m in moves:
        print(m["sample"], m["sylph_pick"], "->", m["credited"], m["seq_abundance"], m["expected_kind"])


if __name__ == "__main__":
    main()
