"""Credit agreement and MAG duplicates for the MQ+ DAS bins of the pilot (skani 0.3.2, the pipeline's binary).
usage: agree.py S THREADS        reads eval/bins.tsv; writes eval/agree_pairs.tsv, eval/agree_bins.tsv,
eval/agree_cells.tsv. Reference FASTAs are found directly in the REFDB source directories (no manifest call).
Credit target per contig: S7_OWN -> its own-genome BV-BRC gid; S8_GREEDY -> its references (s8_refs);
S8_UNCLUSTERED -> its MAG-or-reference target (mt_best_mag); S6_RECRUITED -> s6_mag; RESIDUAL_A1 -> a1_target.
Tier of a contig: best ANI of the bin to any of its targets >= 95 species, >= 85 genus, else none/no skani row.
"""
import os, re, subprocess, sys
import pandas as pd

S, TH = sys.argv[1], sys.argv[2]
P = f"/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/{S}"
RUN = os.path.expanduser(f"~/Documents/prFBA/mag_pipeline/runs/salterns_all/{S}.combined_031")
DOCS = os.path.expanduser("~/Documents")
SKANI = f"{DOCS}/prFBA/bin/skani"
SRC = [f"{DOCS}/prFBA/mag_validation/contigs", f"{DOCS}/prFBA/mag_pipeline/cache/ref_contigs",
       f"{DOCS}/sludge_genomes"]
W = f"{P}/agree"
os.makedirs(W, exist_ok=True)

bins = pd.read_csv(f"{P}/eval/bins.tsv", sep="\t")
mqp = bins[bins.tier.isin(["MQ", "HQ"])]
uh = mqp.drop_duplicates("hash")[["hash", "bp", "completeness", "contamination"]]
L = pd.read_parquet(f"{P}/labels.parquet").set_index("contig")


def targets(c):
    if c not in L.index:
        return []
    r = L.loc[c]
    k = r.category
    if k == "S7_OWN":
        m = re.search(r"frag\.(\d+\.\d+)", str(r.s7_genome_key))
        return [m.group(1)] if m else []
    if k == "S8_GREEDY":
        return [x for x in str(r.s8_refs).split(";") if x and x != "nan"]
    if k == "S8_UNCLUSTERED":
        return [str(r.mt_best_mag)] if pd.notna(r.mt_best_mag) else []
    if k == "S6_RECRUITED":
        return [str(r.s6_mag)] if pd.notna(r.s6_mag) else []
    if k == "RESIDUAL_A1":
        return [str(r.a1_target)] if pd.notna(r.a1_target) else []
    return []


mags = {os.path.basename(f)[:-3]: f"{RUN}/final/bins/{f}" for f in os.listdir(f"{RUN}/final/bins") if f.endswith(".fa")}


def ref_path(t):
    if t in mags:
        return mags[t]
    for d in SRC:
        for ext in (".fna", ".fa", ".fasta", ".fna.gz"):
            p = f"{d}/{t}{ext}"
            if os.path.exists(p):
                return p
    return None


rows = []
for h in uh.hash:
    with open(f"{P}/bins/fa/{h}.fa") as f:
        cs = [l[1:].split()[0] for l in f if l.startswith(">")]
    for c in cs:
        for t in targets(c):
            rows.append((h, c, L.at[c, "category"], int(L.at[c, "length"]), t))
ct = pd.DataFrame(rows, columns=["hash", "contig", "category", "length", "target"])
need = sorted(set(ct.target) | set(mags))
paths = {t: ref_path(t) for t in need}
miss = [t for t, p in paths.items() if p is None]
open(f"{W}/qlist.txt", "w").write("".join(f"{P}/bins/fa/{h}.fa\n" for h in uh.hash))
open(f"{W}/rlist.txt", "w").write("".join(f"{p}\n" for p in paths.values() if p))
subprocess.run([SKANI, "dist", "--ql", f"{W}/qlist.txt", "--rl", f"{W}/rlist.txt", "-t", TH, "-o", f"{W}/skani.tsv"],
               check=True, stderr=open(f"{W}/skani.log", "w"))
sk = pd.read_csv(f"{W}/skani.tsv", sep="\t")
p2t = {p: t for t, p in paths.items() if p}
sk["hash"] = sk.Query_file.map(lambda x: os.path.basename(x)[:-3])
sk["target"] = sk.Ref_file.map(p2t)
sk.to_csv(f"{W}/agree_pairs.tsv", sep="\t", index=False)
ani = sk.set_index(["hash", "target"])["ANI"].to_dict()

ct["ani"] = [ani.get((h, t)) for h, t in zip(ct.hash, ct.target)]
ct["target_found"] = ct.target.map(lambda t: paths.get(t) is not None)
best = ct.groupby(["hash", "contig", "category", "length"]).agg(ani=("ani", "max"),
                                                               found=("target_found", "max")).reset_index()
best["tier"] = ["species" if a >= 95 else "genus" if a >= 85 else "none" if f else "target_missing"
                for a, f in zip(best.ani.fillna(0), best.found)]
best.to_csv(f"{W}/agree_contigs.tsv", sep="\t", index=False)

lin = pd.read_csv(f"{DOCS}/prFBA/mag_pipeline/cache/refdb/lineages.tsv", sep="\t", dtype=str).set_index("gid")
out = []
for h, g in best.groupby("hash"):
    tot = g.length.sum()
    r = dict(hash=h, credited_contigs=len(g), credited_bp=int(tot))
    for tname in ("species", "genus", "none", "target_missing"):
        r[f"bp_{tname}"] = int(g.loc[g.tier == tname, "length"].sum())
    out.append(r)
ag = pd.DataFrame(out) if out else pd.DataFrame(columns=["hash"])
# MAG duplicates
mk = sk[sk.target.isin(mags)].sort_values("ANI", ascending=False).drop_duplicates("hash")
dup = mk.set_index("hash")[["target", "ANI", "Align_fraction_query", "Align_fraction_ref"]]
dup.columns = ["best_mag", "mag_ani", "af_bin", "af_mag"]
res = uh.set_index("hash").join(ag.set_index("hash"), how="left").join(dup, how="left").reset_index()


def dupclass(r):
    if pd.isna(r.mag_ani) or r.mag_ani < 95:
        return "distinct"
    if r.af_bin >= 50 and r.af_mag >= 50:
        return "duplicate"
    return "overlap_or_split"


res["mag_relation"] = res.apply(dupclass, axis=1)
# best BV-BRC reference of the bin among its credited references, with NCBI genus / species
rk = sk[~sk.target.isin(mags)].sort_values("ANI", ascending=False).drop_duplicates("hash").set_index("hash")
res["best_ref"] = res.hash.map(rk["target"])
res["best_ref_ani"] = res.hash.map(rk["ANI"])
res["best_ref_genus"] = res.best_ref.map(lambda g: lin.at[g, "Genus"] if isinstance(g, str) and g in lin.index else None)
res["best_ref_species"] = res.best_ref.map(lambda g: lin.at[g, "Species"] if isinstance(g, str) and g in lin.index else None)
res.to_csv(f"{W}/agree_bins.tsv", sep="\t", index=False)
cells = mqp[["cell", "hash", "bin", "new"]].merge(res, on="hash", how="left")
cells.to_csv(f"{P}/eval/agree_bins_by_cell.tsv", sep="\t", index=False)
cs = cells.groupby("cell").agg(mqp=("hash", "size"), credited_bp=("credited_bp", "sum"),
                              bp_species=("bp_species", "sum"), bp_genus=("bp_genus", "sum"),
                              bp_none=("bp_none", "sum"), bp_target_missing=("bp_target_missing", "sum"),
                              dup_of_mag=("mag_relation", lambda x: int((x == "duplicate").sum())),
                              overlap_split=("mag_relation", lambda x: int((x == "overlap_or_split").sum())),
                              distinct=("mag_relation", lambda x: int((x == "distinct").sum())))
cs.to_csv(f"{P}/eval/agree_cells.tsv", sep="\t")
print(cs.to_string())
print("targets without FASTA:", len(miss), miss[:10])
