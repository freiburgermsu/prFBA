"""make_table.py: join the local RASTtk result (out/functions.parquet) back to BV-BRC's genes (genes.tsv). FM only, reads files, no network.
Writes:
  table/genes.tsv.gz    targets only: genome_id, patric_id, aa_sequence_md5, protein_sha256, has_sequence, function, step, hits, bvbrc_product
  table/genomes.tsv     per target genome: n_rows_own, n_no_sequence, n_blank, n_named, n_kmer_v2, n_kmer_v1, n_functions (distinct, any),
                        n_functions_informative (distinct, not ending in 'hypothetical protein'), n_bvbrc_named_not_used, still_near_empty
  control.json          the 8 pilot genomes: RASTtk name identical to BV-BRC's, over genes BV-BRC names (the pilot's 'exact' measure), against the pilot's own value
Unnamed = empty or ending in 'hypothetical protein' (the pilot's rule). still_near_empty = the store rule after re-annotation: < 100 distinct functions."""
import json, os, sys
import pandas as pd, pyarrow.parquet as pq
W = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
hyp = lambda s: (not isinstance(s, str)) or (not s.strip()) or s.strip().lower().endswith("hypothetical protein")
G = pd.read_csv(f"{W}/genes.tsv", sep="\t", dtype=str, keep_default_na=False).replace({"": None})
t = pq.read_table(f"{W}/out/functions.parquet").to_pydict()
F = pd.DataFrame(dict(protein_sha256=[b.hex() for b in t["sha256"]], function=t["function"], step=t["stage"], hits=t["hits"]))
assert F.protein_sha256.is_unique
need = set(G.protein_sha256.dropna()); have = set(F.protein_sha256); miss = need - have
if miss: sys.exit(f"{len(miss)} proteins of genes.tsv have no result row: the run is incomplete")
X = G.merge(F, on="protein_sha256", how="left"); X["has_sequence"] = X.protein_sha256.notna()
X["function"] = X.function.where(X.function.notna() & (X.function.astype(str).str.strip() != ""), None)
X.loc[X.function.isna(), ["step", "hits"]] = None; X["hits"] = X.hits.astype("Int64")
T = X[X.role == "target"]; os.makedirs(f"{W}/table", exist_ok=True)
cols = ["genome_id", "patric_id", "aa_sequence_md5", "protein_sha256", "has_sequence", "function", "step", "hits", "bvbrc_product"]
T[cols].to_csv(f"{W}/table/genes.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "compresslevel": 9, "mtime": 0})
def per(g):
    f = g.function.dropna()
    return pd.Series(dict(n_rows_own=len(g), n_no_sequence=int((~g.has_sequence).sum()), n_blank=int((g.has_sequence & g.function.isna()).sum()),
        n_named=int(f.notna().sum()), n_kmer_v2=int((g.step == "kmer_v2").sum()), n_kmer_v1=int((g.step == "kmer_v1").sum()),
        n_functions=f.nunique(), n_functions_informative=f[~f.map(hyp)].nunique(), n_bvbrc_named_not_used=int((~g.bvbrc_product.map(hyp)).sum())))
P = T.groupby("genome_id").apply(per, include_groups=False); P["still_near_empty"] = P.n_functions < 100; P.to_csv(f"{W}/table/genomes.tsv", sep="\t")
pil = json.load(open(os.path.expanduser("~/prfba_funcvote/venue_pilot/local_rasttk/scores_local.json")))["per_genome"]; ctl = {}
for g, d in X[X.role == "control"].groupby("genome_id"):
    k = d[~d.bvbrc_product.map(hyp) & d.has_sequence]; same = int((k.function == k.bvbrc_product).sum())
    ctl[g] = dict(n=len(k), identical=same, share=round(same / len(k), 4), pilot_share=pil[g]["local_proteins_vs_bvbrc"]["exact"], pilot_n=pil[g]["local_proteins_vs_bvbrc"]["n"])
n = sum(v["n"] for v in ctl.values()); s = sum(v["identical"] for v in ctl.values())
json.dump(dict(per_genome=ctl, pooled=dict(n=n, identical=s, share=round(s / n, 4))), open(f"{W}/control.json", "w"), indent=1)
print("targets", T.genome_id.nunique(), "genes", len(T), "named", int(T.function.notna().sum()), "| still near-empty", int(P.still_near_empty.sum()), "| control pooled", round(s / n, 4))
print(P.describe().round(1).T[["mean", "50%", "min", "max"]].to_string())
