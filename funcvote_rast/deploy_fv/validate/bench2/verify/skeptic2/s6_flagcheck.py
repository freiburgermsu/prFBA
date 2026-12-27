"""skeptic2: for every cleanly flagged archaeon (s5), the nearest UNFLAGGED archaeal 16S computed directly over all
archaea (no top-10 truncation), against its nearest bacterial 16S excluding the two archaeal-16S bacteria."""
import json, os
import edlib
SR = os.path.expanduser("~/Documents/prFBA/region_validation/shared_reference/data")
OUT = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2/verify/skeptic2")
pe = json.load(open(os.path.join(SR, "panel_eligible.json")))["genomes"]
seqs = json.load(open(os.path.join(SR, "panel_md5_seq.json")))
s5 = json.load(open(os.path.join(OUT, "s5_clean.json")))
flag = set(s5["clean_flagged_list"])
recs = {json.loads(l)["genome"]: json.loads(l) for l in open(os.path.join(OUT, "s2_16s_exhaustive.jsonl"))}
arc = [g for g in pe if pe[g]["domain"] == "Archaea" and g not in flag]
def ident(a, b):
    x, y = seqs[pe[a]["md5"]], seqs[pe[b]["md5"]]
    q, t = (x, y) if len(x) <= len(y) else (y, x)
    return round(1 - edlib.align(q, t, mode="HW", task="distance")["editDistance"] / len(q), 4)
rows = {}
for g in sorted(flag):
    bestA = max((ident(g, h), h) for h in arc)
    B = [x for x in recs[g]["top10_Bacteria"] if x[1] not in ("3024410.26", "2080303.83")][0]
    rows[g] = {"species": pe[g].get("species"), "nearest_unflagged_archaeon": bestA, "nearest_bacterium": B, "bacterial_minus_archaeal": round(B[0] - bestA[0], 4)}
out = {"n": len(rows), "bacterial_nearer_vs_unflagged_archaea": sum(r["bacterial_minus_archaeal"] > 0 for r in rows.values()),
       "min_margin": min(r["bacterial_minus_archaeal"] for r in rows.values()), "max_unflagged_archaeal": max(r["nearest_unflagged_archaeon"][0] for r in rows.values()),
       "rows": rows}
json.dump(out, open(os.path.join(OUT, "s6_flagcheck.json"), "w"), indent=1)
print({k: v for k, v in out.items() if k != "rows"})
for g, r in sorted(rows.items(), key=lambda kv: kv[1]["bacterial_minus_archaeal"])[:8]:
    print(g, r)
