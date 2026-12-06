"""Clearinghouse capture pilot, contigs: per-query outcome under step 7's E2 knobs (cov_min 0.5 on the query's
aligned fraction, tiers by ANI: species >= 95, genus >= 85, family >= 80), for each skani hit table and for unions.
Self-check: the r226 table must reproduce step 7's own outcome counts (fragments/summary.json routing)."""
import gzip, json, sys, collections
RUN = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/R2A_B_H2O.v2/fragments"
queries = [l[1:].split()[0] for l in open(f"{RUN}/queries_e2.fa") if l.startswith(">")]
qlen = {}
for q in queries:
    try: qlen[q] = int(q.split("_length_")[1].split("_")[0])
    except Exception: qlen[q] = None
def load(path):
    op = gzip.open if path.endswith(".gz") else open
    best = {}   # query -> (best ANI with AF_q >= 50, any hit flag, best ANI any AF)
    with op(path, "rt") as f:
        next(f)
        for line in f:
            p = line.rstrip("\n").split("\t")
            ani, afq, q = float(p[2]), float(p[4]), p[6]
            b = best.setdefault(q, [0.0, 0.0])
            if afq >= 50.0 and ani > b[0]: b[0] = ani
            if ani > b[1]: b[1] = ani
    return best
def outcome(b):
    if b is None: return "no_hit"
    if b[0] == 0.0: return "low_coverage"
    return "species" if b[0] >= 95 else "genus" if b[0] >= 85 else "family" if b[0] >= 80 else "low_identity"
tables = {k: load(v) for k, v in [a.split("=", 1) for a in sys.argv[1:]]}
def merge(*ts):
    out = {}
    for t in ts:
        for q, b in t.items():
            o = out.setdefault(q, [0.0, 0.0]); o[0] = max(o[0], b[0]); o[1] = max(o[1], b[1])
    return out
if "gtdb_r232" in tables and "novel_reps" in tables:
    tables["r232+novel"] = merge(tables["gtdb_r232"], tables["novel_reps"])
if "r226" in tables and "gtdb_r232" in tables:
    tables["r226+r232"] = merge(tables["r226"], tables["gtdb_r232"])
if all(k in tables for k in ("r226", "gtdb_r232", "novel_reps")):
    tables["all three"] = merge(tables["r226"], tables["gtdb_r232"], tables["novel_reps"])
res = {}
n = len(queries); bp = sum(v for v in qlen.values() if v)
print(f"{n:,} E2 queries (>= 2 kb), {bp/1e6:.1f} Mbp")
hdr = ["table", "species", "genus", "family", "low_cov", "no_hit", "resolved", "species_bp%"]
print("  ".join(f"{h:>12}" for h in hdr))
for k, t in tables.items():
    c = collections.Counter(outcome(t.get(q)) for q in queries)
    sbp = sum(qlen[q] or 0 for q in queries if outcome(t.get(q)) == "species")
    res[k] = dict(c, species_bp=sbp, n=n, bp=bp)
    row = [k, c["species"], c["genus"], c["family"], c["low_coverage"], c["no_hit"], c["species"] + c["genus"] + c["family"]]
    print("  ".join(f"{x:>12,}" if isinstance(x, int) else f"{x:>12}" for x in row) + f"  {100*sbp/bp:>11.1f}")
# transitions vs r226 at species level
if "r226" in tables:
    for k in [x for x in tables if x != "r226"]:
        tr = collections.Counter((outcome(tables["r226"].get(q)), outcome(tables[k].get(q))) for q in queries)
        gained = sum(v for (a, b), v in tr.items() if a != "species" and b == "species")
        lost = sum(v for (a, b), v in tr.items() if a == "species" and b != "species")
        print(f"{k}: vs r226, species gained {gained:,}, lost {lost:,}; from no_hit to any tier: "
              f"{sum(v for (a, b), v in tr.items() if a == 'no_hit' and b in ('species','genus','family')):,}")
        res[k]["vs_r226"] = {f"{a}->{b}": v for (a, b), v in tr.items()}
json.dump(res, open(sys.argv[0].replace(".py", ".json"), "w"), indent=1)
