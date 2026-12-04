#!/usr/bin/env python3
"""Clade-mass profile of the leftover reads that align to NO MAG (the 'Unassigned' remainder under
the sheet's any-alignment convention). A Kaiju leaf call is not credited to the MAG (the leave-one-
MAG-out test shows it cannot be, at controlled error); it is demoted to the MAG's genus node.
Internal-node calls stay at their node. Each genus is compared with the reads its MAGs recovered
at nucleotide level.  usage: clade_profile.py WORKDIR OUTDIR"""
import sys, csv, json, collections
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from analyze_pilot import load_kaiju, load_taxa, ancestors, lbin, SCORE_BINS
W, OUT = sys.argv[1], sys.argv[2]
parent, rank, name, mag2tid = load_taxa(f"{W}/db/full/taxa.tsv")
tid2mag = {t: m for m, t in mag2tid.items()}
gen = {t: next(x for x in ancestors(t, parent) if rank[x] == "genus") for t in tid2mag}
split = list(csv.DictReader(open(f"{W}/out/reads_split.tsv"), delimiter="\t"))
kj = load_kaiju(f"{W}/out/kaiju_full.out")
N = len(split)
noaln = [r for r in split if r["status"] == "leftover" and not r["sub_mag"]]
sub = [r for r in split if r["status"] == "leftover" and r["sub_mag"]]
rec = [r for r in split if r["status"] == "recovered"]
nt_genus = collections.Counter(name[gen[mag2tid[r["best_mag"]]]] for r in rec)
calls = collections.Counter(); node = collections.Counter(); by_len = collections.defaultdict(collections.Counter)
scores_leaf = []
for r in noaln:
    ok, t, s, nt, ml = kj.get(r["read_id"], (False, 0, 0, 0, 0))
    L = lbin(int(r["read_len"]))
    if not ok:
        calls["unclassified"] += 1; by_len[L]["unclassified"] += 1; continue
    by_len[L]["classified"] += 1
    if rank[t] == "species":
        calls["leaf call (demoted to genus)"] += 1; scores_leaf.append(s)
        node[("genus", name[gen[t]])] += 1
    else:
        calls[f"internal: {rank[t]}"] += 1
        node[(rank[t], name[t])] += 1
genus_rows = []
for (rk, nm), c in node.most_common():
    if rk != "genus": continue
    genus_rows.append({"genus": nm, "clade_reads": c, "pct_of_all_reads": 100 * c / N,
                       "nt_recovered_reads_of_genus_MAGs": nt_genus.get(nm, 0),
                       "clade_over_nt": c / nt_genus[nm] if nt_genus.get(nm) else None})
fam_of = {}
for t in tid2mag:
    fam_of[name[gen[t]]] = name[parent[gen[t]]]
fam = collections.Counter(); fam_nt = collections.Counter()
for (rk, nm), c in node.items():
    if rk == "genus": fam[fam_of[nm]] += c
    elif rk == "family": fam[nm] += c
for g, c in nt_genus.items(): fam_nt[fam_of[g]] += c
family_rows = [{"family": f, "clade_reads": c, "pct_of_all_reads": 100 * c / N, "nt_recovered_reads_of_family_MAGs": fam_nt[f],
                "clade_over_nt": c / fam_nt[f] if fam_nt[f] else None} for f, c in fam.most_common()]
higher = [{"node": f"{rk}:{nm}", "reads": c} for (rk, nm), c in node.most_common() if rk != "genus"]
scores_leaf.sort()
out = {"n_reads": N, "leftover_no_mag_alignment": len(noaln), "pct_of_all": 100 * len(noaln) / N,
       "leftover_subthreshold_alignment": len(sub),
       "kaiju_calls": dict(calls.most_common()),
       "classified_frac": 1 - calls["unclassified"] / len(noaln),
       "leaf_call_score_quartiles": [scores_leaf[int(q * (len(scores_leaf) - 1))] for q in (0.25, 0.5, 0.75)],
       "by_read_length": {k: dict(v) for k, v in sorted(by_len.items())},
       "clade_mass_pct_of_all_reads": 100 * sum(node.values()) / N,
       "genus_nodes": genus_rows, "family_rollup": family_rows, "higher_nodes": higher[:25]}
json.dump(out, open(f"{OUT}/clade_profile_noaln.json", "w"), indent=1)
with open(f"{OUT}/clade_profile_noaln_genus.tsv", "w") as fo:
    fo.write("genus\tclade_reads\tpct_of_all_reads\tnt_recovered_reads_of_genus_MAGs\tclade_over_nt\n")
    for g in genus_rows:
        fo.write(f"{g['genus']}\t{g['clade_reads']}\t{g['pct_of_all_reads']:.3f}\t{g['nt_recovered_reads_of_genus_MAGs']}\t"
                 f"{'' if g['clade_over_nt'] is None else round(g['clade_over_nt'], 3)}\n")
print(json.dumps({k: v for k, v in out.items() if k not in ("genus_nodes", "higher_nodes", "family_rollup")}, indent=1))
for f in family_rows[:10]: print(f)
for g in genus_rows[:20]: print(g)
print(higher[:12])
