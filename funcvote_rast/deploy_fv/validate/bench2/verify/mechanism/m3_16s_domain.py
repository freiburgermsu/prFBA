"""Mechanism check, part 3: is a genome's own full-length 16S archaeal-like or bacterial-like?
edlib (HW, the shorter sequence as query; identity = 1 - edits / query length) of each target genome's
panel 16S against every other panel genome's 16S, after an 8-mer prefilter (top 80 per domain).
Reports the nearest archaeal and nearest bacterial 16S over the whole panel and over the genome's own
fold's reference set (what the benchmark could hit). Read-only inputs; CPU only."""
import json, os, random, sys
import edlib
import pandas as pd
B2 = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2")
OUT = os.path.join(B2, "verify", "mechanism")
SR = os.path.expanduser("~/Documents/prFBA/region_validation/shared_reference/data")
pe = json.load(open(os.path.join(SR, "panel_eligible.json")))["genomes"]
seqs = json.load(open(os.path.join(SR, "panel_md5_seq.json")))
plan = json.load(open(os.path.join(SR, "fold_plan.json")))
gfold = {g: f["fold"] for f in plan["folds"] for g in f["test_genomes"]}
refs = {f["fold"]: set(map(str, f["reference_genomes"])) for f in plan["folds"]}
gs = [g for g in pe if pe[g].get("md5") in seqs]
print("panel genomes with a 16S", len(gs), {d: sum(pe[g]["domain"] == d for g in gs) for d in ("Bacteria", "Archaea")})
K = 8


def kset(s):
    return {s[i:i + K] for i in range(len(s) - K + 1)}


ks = {g: kset(seqs[pe[g]["md5"]]) for g in gs}
cells = pd.read_parquet(os.path.join(B2, "out", "cells_joined_d100.parquet"))
wb = pd.read_parquet(os.path.join(OUT, "archaeal_wrong_both_cells.parquet"))
touched = pd.read_csv(os.path.join(OUT, "archaeal_touched_cells.tsv"), sep="\t", dtype={"src": str, "q_rank1_gid": str})
targets = {}
for g in sorted(set(wb.src.astype(str))):
    targets[g] = "wrong_both_src"
for g, k in zip(touched.src, touched.klass):
    targets.setdefault(g, "touched_src:" + k.split("_")[0])
for g in ("3024410.26", "2080303.83", "1507183.4"):
    targets[g] = "dropped_rank1_genome"
for g in set(touched.q_rank1_gid.dropna()):
    targets.setdefault(g, "rank1_of_touched")
# controls: archaeal genomes whose cells are all answered with an archaeal genome and decided Archaea (sole_domain)
random.seed(1729)
sel_dec = {}
import gzip, orjson
for f in range(5):
    d = orjson.loads(gzip.open(os.path.join(B2, "sel", "d100", f"f{f}.json.gz")).read())["queries"]
    for m, q in d.items():
        sel_dec[m] = (q["decision"], q["domain"])
A = cells[cells.domain == "Archaea"].copy()
A["dec"] = A.md5.map(lambda m: f"{sel_dec[m][0]}:{sel_dec[m][1]}")
ok_arch = A.groupby("src").dec.apply(lambda s: (s == "sole_domain:Archaea").all())
pool = sorted(g for g in ok_arch[ok_arch].index.astype(str) if g not in targets)
for g in random.sample(pool, 60):
    targets[g] = "control_archaeal_sole_domain_Archaea"
B = cells[cells.domain == "Bacteria"]
bpool = sorted(set(B.src.astype(str)) - set(targets))
for g in random.sample(bpool, 30):
    targets[g] = "control_bacterial"
print("targets", len(targets), pd.Series(targets).value_counts().to_dict(), flush=True)

rows = []
for g, why in targets.items():
    if g not in ks:
        rows.append({"genome": g, "why": why, "note": "no panel 16S"})
        continue
    q = seqs[pe[g]["md5"]]
    kq = ks[g]
    best = {}
    for dom in ("Archaea", "Bacteria"):
        cand = [(len(kq & ks[h]), h) for h in gs if h != g and pe[h]["domain"] == dom]
        cand.sort(reverse=True)
        res = []
        for _, h in cand[:80]:
            t = seqs[pe[h]["md5"]]
            a, b = (q, t) if len(q) <= len(t) else (t, q)
            ed = edlib.align(a, b, mode="HW", task="distance")["editDistance"]
            res.append((1 - ed / len(a), h))
        res.sort(reverse=True)
        best[dom] = res
    fr = refs.get(gfold.get(g), set())
    r = {"genome": g, "why": why, "domain_label": pe[g]["domain"], "species": pe[g].get("species"),
         "phylum": pe[g].get("phylum"), "class": pe[g].get("class"), "genus": pe[g].get("genus"),
         "len16s": len(q), "fold": gfold.get(g), "group": plan["genome_group"].get(g)}
    for dom in ("Archaea", "Bacteria"):
        top = best[dom][0]
        r[f"best_{dom}_id"] = round(top[0], 4)
        r[f"best_{dom}_genome"] = top[1]
        r[f"best_{dom}_species"] = pe[top[1]].get("species")
        inf = [x for x in best[dom] if x[1] in fr]
        r[f"best_{dom}_id_infold_refs"] = round(inf[0][0], 4) if inf else None
        r[f"best_{dom}_genome_infold_refs"] = inf[0][1] if inf else None
    r["own_label_domain_is_nearest"] = (r["best_Archaea_id"] > r["best_Bacteria_id"]) == (pe[g]["domain"] == "Archaea")
    rows.append(r)
    print(why, g, pe[g].get("species"), r["best_Archaea_id"], r["best_Bacteria_id"], r["best_Bacteria_species"], flush=True)
df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT, "own16s_nearest_domain.tsv"), sep="\t", index=False)
print(df.groupby("why").agg(n=("genome", "size"), label_domain_nearest=("own_label_domain_is_nearest", "sum"),
                             med_best_arc=("best_Archaea_id", "median"), med_best_bac=("best_Bacteria_id", "median")).to_string())
