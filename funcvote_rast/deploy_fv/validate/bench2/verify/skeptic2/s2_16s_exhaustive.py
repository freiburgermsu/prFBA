"""skeptic2: exhaustive (no prefilter) nearest archaeal / bacterial full-length 16S for every archaeal panel genome,
the two dropped class-(i) bacterial genomes, and 200 random bacterial controls. edlib HW, shorter sequence as query,
identity = 1 - edits/len(query). Records top-10 per domain over the whole panel and over the genome's fold's references."""
import json, os, random, sys
from multiprocessing import Pool
import edlib
SR = os.path.expanduser("~/Documents/prFBA/region_validation/shared_reference/data")
OUT = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2/verify/skeptic2")
pe = json.load(open(os.path.join(SR, "panel_eligible.json")))["genomes"]
seqs = json.load(open(os.path.join(SR, "panel_md5_seq.json")))
plan = json.load(open(os.path.join(SR, "fold_plan.json")))
gfold = {g: f["fold"] for f in plan["folds"] for g in f["test_genomes"]}
refs = {f["fold"]: set(map(str, f["reference_genomes"])) for f in plan["folds"]}
G = sorted(pe)
S = {g: seqs[pe[g]["md5"]] for g in G}
DOM = {g: pe[g]["domain"] for g in G}

def one(g):
    q0 = S[g]; res = []
    for h in G:
        if h == g: continue
        t0 = S[h]
        a, b = (q0, t0) if len(q0) <= len(t0) else (t0, q0)
        ed = edlib.align(a, b, mode="HW", task="distance")["editDistance"]
        res.append((round(1 - ed / len(a), 4), h))
    res.sort(reverse=True)
    fr = refs.get(gfold.get(g), set())
    out = {"genome": g, "domain": DOM[g], "fold": gfold.get(g), "len16s": len(q0)}
    for d in ("Archaea", "Bacteria"):
        allx = [x for x in res if DOM[x[1]] == d]
        inf = [x for x in allx if x[1] in fr]
        out[f"top10_{d}"] = allx[:10]
        out[f"top10_{d}_infold"] = inf[:10]
    return out

if __name__ == "__main__":
    random.seed(20261225)
    arc = [g for g in G if DOM[g] == "Archaea"]
    bac = [g for g in G if DOM[g] == "Bacteria"]
    targets = arc + ["3024410.26", "2080303.83"] + random.sample(sorted(set(bac) - {"3024410.26", "2080303.83"}), 200)
    with Pool(3) as p, open(os.path.join(OUT, "s2_16s_exhaustive.jsonl"), "w") as fh:
        for i, r in enumerate(p.imap_unordered(one, targets, chunksize=4)):
            fh.write(json.dumps(r) + "\n")
            if i % 100 == 0:
                print(i, flush=True)
    print("done", len(targets))
