"""Clearinghouse capture pilot, contigs: the per-query outcomes of analyze_contigs.py split by contig length and by
step-6 status (fragments/pool.tsv), for step 7's r226 search and for all clearinghouse representatives (r232 + novel)."""
import csv, gzip, json, sys, collections
RUN = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/R2A_B_H2O.v2/fragments"
pool = {r["fragment"]: r for r in csv.DictReader(open(f"{RUN}/pool.tsv"), delimiter="\t")}
queries = [l[1:].split()[0] for l in open(f"{RUN}/queries_e2.fa") if l.startswith(">")]
def load(*paths):
    best = {}
    for path in paths:
        op = gzip.open if path.endswith(".gz") else open
        with op(path, "rt") as f:
            next(f)
            for line in f:
                p = line.rstrip("\n").split("\t"); ani, afq, q = float(p[2]), float(p[4]), p[6]
                b = best.setdefault(q, [0.0, 0.0])
                if afq >= 50.0: b[0] = max(b[0], ani)
                b[1] = max(b[1], ani)
    return best
def outcome(b):
    if b is None: return "no_hit"
    if b[0] == 0.0: return "low_coverage"
    return "species" if b[0] >= 95 else "genus" if b[0] >= 85 else "family"
T = {"r226": load(sys.argv[1]), "clearinghouse": load(sys.argv[2], sys.argv[3])}
bins = [(2000, 3000), (3000, 5000), (5000, 10000), (10000, 20000), (20000, 10**9)]
lab = lambda lo, hi: f"{lo // 1000}-{hi // 1000} kb" if hi < 10**9 else f">= {lo // 1000} kb"
L = {q: int(pool[q]["length"]) for q in queries}
out = {}
def table(name, groups):
    print(f"\n== by {name}")
    print(f"{'group':>22} {'n':>7} {'bp Mbp':>7} | {'r226 sp%':>8} {'nohit%':>7} | {'CH sp%':>7} {'nohit%':>7} {'nohit bp%':>9}")
    for g, qs in groups:
        if not qs: continue
        n = len(qs); bp = sum(L[q] for q in qs); row = {"n": n, "bp": bp}
        for k in T:
            c = collections.Counter(outcome(T[k].get(q)) for q in qs)
            nh_bp = sum(L[q] for q in qs if outcome(T[k].get(q)) == "no_hit")
            row[k] = dict(c, no_hit_bp=nh_bp)
        out.setdefault(name, {})[g] = row
        r, c = row["r226"], row["clearinghouse"]
        print(f"{g:>22} {n:>7,} {bp / 1e6:>7.1f} | {100 * r.get('species', 0) / n:>8.1f} {100 * r.get('no_hit', 0) / n:>7.1f} | "
              f"{100 * c.get('species', 0) / n:>7.1f} {100 * c.get('no_hit', 0) / n:>7.1f} {100 * c['no_hit_bp'] / bp:>9.1f}")
table("length", [(lab(lo, hi), [q for q in queries if lo <= L[q] < hi]) for lo, hi in bins] + [("all", queries)])
st = collections.Counter(pool[q]["step6_status"] for q in queries)
table("step-6 status", [(s, [q for q in queries if pool[q]["step6_status"] == s]) for s, _ in st.most_common()])
json.dump(out, open(sys.argv[4], "w"), indent=1)
