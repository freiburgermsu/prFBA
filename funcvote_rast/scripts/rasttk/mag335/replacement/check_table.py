"""Independent check: read the 335 genomes' protein files as the pipeline does, look the names up in the old and new table."""
import collections, glob, json, os, statistics as st, sys
sys.path.insert(0, os.path.expanduser("~/Documents/prFBA"))
from mag_pipeline import common as C, novel_db as N
B = os.path.expanduser("~/Documents/prFBA/mag_pipeline/runs/novel_mag_db")
man = C.read_tsv(f"{B}/db/manifest.tsv"); print(len(man), "genomes in the manifest;", [c for c in man[0]][:30])
old, new = N.read_rast_cache(f"{B}/rast_functions.tsv"), N.read_rast_cache("rast_functions.tsv")
stage = {r["protein_md5"]: r["stage"] for r in C.read_tsv("rast_functions_stage.tsv")}
assert old.keys() == new.keys()
kc = [c for c in man[0] if "sha" in c.lower()][0]; tot = collections.Counter(); fo, fn, bad = [], [], []; lost = 0; so, sn = [], []
hyp = lambda f: "hypothetical protein" in f.lower()
seen = set()
for r in man:
    P = N.proteins(f"{B}/annot/{r[kc]}/genes.faa"); c = collections.Counter()
    for _, s in P:
        h = N.md5(s); seen.add(h)
        if h not in new: bad.append(h); continue
        a, b = old[h], new[h]; lost += bool(a) and not b
        c["n"] += 1; c["oname"] += bool(a) and not hyp(a); c["ohyp"] += bool(a) and hyp(a); c["nname"] += bool(b) and not hyp(b); c["nhyp"] += bool(b) and hyp(b)
        c["any_o"] += bool(a); c["any_n"] += bool(b); c["v1"] += stage[h] == "kmer_v1"
    if int(r["n_with_function"]) != c["any_o"]: bad.append(r["genome_id"])
    tot += c; fo.append(c["oname"]/c["n"]); fn.append(c["nname"]/c["n"]); so.append(c["any_o"]/c["n"]); sn.append(c["any_n"]/c["n"])
n = tot["n"]; pc = lambda k: round(100*tot[k]/n, 2)
print("genes", n, "| missing or unequal to the manifest", len(bad), bad[:3], "| names lost", lost)
print("old: informative", pc("oname"), "hyp", pc("ohyp"), "blank", round(100-pc("any_o"), 2), "median genome", round(100*st.median(fo), 1), "median any", round(st.median(so), 4))
print("new: informative", pc("nname"), "hyp", pc("nhyp"), "blank", round(100-pc("any_n"), 2), "median genome", round(100*st.median(fn), 1), "median any", round(st.median(sn), 4), "| kmer_v1 genes", tot["v1"], pc("v1"))
diff = [m for m in old if old[m] != new[m]]; print("rows that differ", len(diff), "outside the 335:", sum(m not in seen for m in diff), collections.Counter(stage[m] for m in diff))
print("build.final.json:", {k: v for k, v in json.load(open(f"{B}/db/build.final.json")).items() if "func" in k})
