"""Mechanism check, part 1: classify archaeal truth cells whose F1 or answer changes (read-only inputs)."""
import gzip, json, os, sys
import orjson
import pandas as pd
B2 = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2")
OUT = os.path.join(B2, "verify", "mechanism")
SR = os.path.expanduser("~/Documents/prFBA/region_validation/shared_reference/data")

sel = {}
for f in range(5):
    d = orjson.loads(gzip.open(os.path.join(B2, "sel", "d100", f"f{f}.json.gz")).read())
    for m, q in d["queries"].items():
        q["fold"] = f
        sel[m] = q
print("stage-1 queries", len(sel))
cells = pd.read_parquet(os.path.join(B2, "out", "cells_joined_d100.parquet"))
pe = json.load(open(os.path.join(SR, "panel_eligible.json")))["genomes"]
plan = json.load(open(os.path.join(SR, "fold_plan.json")))
gg = plan["genome_group"]

arms = ["pgfam", "role", "cvmap"]
for a in arms:
    cells[f"d_{a}"] = cells[f"f1_ecf_{a}_f"] - cells[f"f1_ecf_{a}_w"]
for k in ("decision", "domain", "species_bacteria", "species_archaea", "bi_before", "bi_after",
          "tier_before", "tier_after", "abst_before", "abst_after", "rank1_gid", "rank1_domain",
          "rank1_dropped", "reps_before", "reps_after", "hits_dropped", "dropped_domain"):
    cells["q_" + k] = cells.md5.map(lambda m, k=k: sel[m].get(k))
# check consistency of the two sources
assert (cells.q_rank1_dropped.astype(bool) == cells.rank1_dropped.astype(bool)).all()
assert ((~cells.q_abst_before.astype(bool)) == cells.answered_w).all()
assert ((~cells.q_abst_after.astype(bool)) == cells.answered_f).all()

A = cells[cells.domain == "Archaea"].copy()
NA = len(A)
print("archaeal cells", NA, "Bacteria cells", (cells.domain == "Bacteria").sum())
pop = {a: A[f"d_{a}"].sum() / NA for a in arms}
print("archaeal population delta (recomputed):", pop)

touched = A[(A[[f"d_{a}" for a in arms]].abs().sum(axis=1) > 0) | (A.answered_w != A.answered_f)
            | A.reps_changed | A.nb_changed]
print("archaeal cells with any change (F1 any arm, answer, reps or neighbours):", len(touched),
      "; changed flag:", int(A.changed.sum()))


def klass(r):
    if r.q_decision == "filtered" and r.q_domain == "Archaea" and r.q_rank1_dropped:
        return "i_arch_decision_rank1_bact_dropped" + ("_abstains" if (r.answered_w and not r.answered_f) else "_answers")
    if r.q_decision == "filtered" and r.q_domain == "Bacteria" and r.q_rank1_dropped:
        return "ii_bact_decision_rank1_arch_dropped"
    if r.q_decision == "filtered" and r.q_domain == "Bacteria":
        return "iii_bact_decision_rank1_bact_kept_arch_neighbours_dropped"
    if r.q_decision == "filtered" and r.q_domain == "Archaea":
        return "iii_arch_decision_rank1_arch_kept_bact_neighbours_dropped"
    return "iii_other:" + str(r.q_decision)


touched = touched.copy()
touched["klass"] = touched.apply(klass, axis=1)
summ = {}
for k, g in touched.groupby("klass"):
    summ[k] = {
        "cells": len(g), "queries": g.md5.nunique(), "src_genomes": g.src.nunique(),
        "folds": sorted(map(int, g.fold.unique())),
        "cells_falling_any_arm": int((g[[f"d_{a}" for a in arms]].min(axis=1) < 0).sum()),
        "answered_w_to_f": {f"{a}->{b}": int(((g.answered_w == a) & (g.answered_f == b)).sum())
                            for a in (True, False) for b in (True, False)},
        "sum_delta": {a: round(float(g[f"d_{a}"].sum()), 5) for a in arms},
        "contribution_to_archaeal_pop_delta": {a: round(float(g[f"d_{a}"].sum()) / NA, 6) for a in arms},
        "wrong_rep_w_to_f": {f"{a}->{b}": int(((g.wrong_rep_w == a) & (g.wrong_rep_f == b)).sum())
                             for a in (True, False) for b in (True, False)},
        "correction": int(g.correction.sum()), "harm": int(g.harm.sum()),
    }
rest = A.drop(touched.index)
summ["_untouched_archaeal_cells"] = {"cells": len(rest), "sum_delta": {a: float(rest[f"d_{a}"].sum()) for a in arms}}
summ["_archaeal_pop_delta"] = {a: round(pop[a], 6) for a in arms}
summ["_check_sum_of_contributions"] = {a: round(sum(v["contribution_to_archaeal_pop_delta"][a]
                                                    for k, v in summ.items() if not k.startswith("_")), 6) for a in arms}
print(json.dumps(summ, indent=1))

cols = ["md5", "amplicon", "fold", "group_id", "region", "src", "rank1_identity", "q_decision", "q_domain",
        "q_species_bacteria", "q_species_archaea", "q_rank1_gid", "q_rank1_domain", "q_rank1_dropped",
        "q_bi_before", "q_bi_after", "q_tier_before", "q_tier_after", "answered_w", "answered_f",
        "q_reps_before", "q_reps_after", "wrong_rep_w", "wrong_rep_f", "d_pgfam", "d_role", "d_cvmap",
        "f1_ecf_pgfam_w", "f1_ecf_pgfam_f", "klass"]
t = touched[cols].copy()
t["src_organism"] = t.src.map(lambda g: pe.get(str(g), {}).get("species"))
t["src_lineage"] = t.src.map(lambda g: " / ".join(str(pe.get(str(g), {}).get(r)) for r in ("phylum", "class", "order", "family", "genus")))
t["rank1_organism"] = t.q_rank1_gid.map(lambda g: pe.get(str(g), {}).get("species"))
t["rank1_lineage"] = t.q_rank1_gid.map(lambda g: " / ".join(str(pe.get(str(g), {}).get(r)) for r in ("phylum", "class", "order", "family", "genus")))
t["q_reps_before"] = t.q_reps_before.map(lambda x: ";".join(x))
t["q_reps_after"] = t.q_reps_after.map(lambda x: ";".join(x))
t.sort_values(["klass", "fold", "src", "region"]).to_csv(os.path.join(OUT, "archaeal_touched_cells.tsv"), sep="\t", index=False)
json.dump(summ, open(os.path.join(OUT, "archaeal_class_summary.json"), "w"), indent=1)

# (2) archaeal cells wrong-domain in both conditions
wb = A[A.wrong_rep_w & A.wrong_rep_f].copy()
print("archaeal wrong-domain both:", len(wb), "queries", wb.md5.nunique(), "src genomes", wb.src.nunique())
print(wb.apply(lambda r: f"{sel[r.md5]['decision']}:{sel[r.md5]['domain']}", axis=1).value_counts().to_dict())
wb.to_parquet(os.path.join(OUT, "archaeal_wrong_both_cells.parquet"))
