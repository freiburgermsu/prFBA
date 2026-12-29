"""Step 0 of PLAN.md: classify the lines that differ between two DIAMOND outfmt-6 files (one best hit per query).
python classify.py A.tsv B.tsv OUT.json [label]: per query present in either file, compare its hit lines:
  only_a / only_b: the query has a hit on one side only (a threshold class)
  tie: same bitscore, another subject (a tie-break)
  score: another bitscore or alignment
Columns: qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore."""
import collections, json, sys
def load(p):
    d = collections.defaultdict(list)
    for line in open(p):
        f = line.rstrip("\n").split("\t"); d[f[0]].append(f)
    return d
a, b = load(sys.argv[1]), load(sys.argv[2])
cls = collections.Counter(); ex = collections.defaultdict(list)
for q in sorted(set(a) | set(b)):
    la, lb = a.get(q, []), b.get(q, [])
    if la == lb: continue
    if not la: k = "only_b"
    elif not lb: k = "only_a"
    elif [x[11] for x in la] == [x[11] for x in lb] and [x[1] for x in la] != [x[1] for x in lb]: k = "tie"
    else: k = "score"
    cls[k] += 1
    if len(ex[k]) < 5: ex[k].append({"query": q, "a": [x[1] + " bits " + x[11] for x in la], "b": [x[1] + " bits " + x[11] for x in lb]})
genomes = collections.Counter(q.split("\u03a9")[0] for q in set(a) | set(b) if a.get(q, []) != b.get(q, []))
out = {"label": sys.argv[4] if len(sys.argv) > 4 else "", "queries_a": len(a), "queries_b": len(b),
       "queries_differing": sum(cls.values()), "classes": dict(cls), "per_genome": dict(genomes.most_common()), "examples": ex}
json.dump(out, open(sys.argv[3], "w"), indent=1)
print(out["label"], out["queries_differing"], dict(cls), len(genomes), "genomes")
