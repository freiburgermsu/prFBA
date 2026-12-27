#!/usr/bin/env python
"""Targets and ordered relative candidates for the borrowing test (BORROW_PREDECLARE.md, Sample). No network."""
import json, os, random
import pandas as pd
B = os.path.expanduser("~/prfba_funcvote/borrow")
SEED = 20261221
META = os.path.expanduser("~/Documents/prFBA/region_validation/picrust2_comparison/data/mag_arm/gtdb/")
CR = "/mnt/hot/prfba_funcvote/clearinghouse_rast/"
cols = ["accession", "checkm2_completeness", "checkm2_contamination", "contig_count", "gtdb_taxonomy", "ncbi_biosample",
        "ncbi_genome_category", "ncbi_translation_table", "genome_size"]
m = pd.concat([pd.read_csv(META + f, sep="\t", usecols=cols, low_memory=False) for f in
               ("bac120_metadata_r232.tsv.gz", "ar53_metadata_r232.tsv.gz")], ignore_index=True)
pg = pd.read_parquet(CR + "per_genome.parquet", columns=["genome_id", "source_catalog", "tier", "bvbrc_genome_id", "genome_hash"])
pg = pg[(pg.source_catalog == "GTDB") & pg.tier.isin(["exact", "pair_same_version"])]
bare = lambda s: s.str.replace(r"^(RS_|GB_)", "", regex=True)
m["acc"] = bare(m.accession); pg = pg.assign(acc=bare(pg.genome_id.astype(str)))
d = m.merge(pg[["acc", "bvbrc_genome_id", "genome_hash"]], on="acc").drop_duplicates("bvbrc_genome_id")
bv = pd.read_csv(CR + "inputs/bvbrc_prok_genomes.tsv", sep="\t", dtype={"genome_id": str}, low_memory=False)
bv = bv[bv.genome_status.isin(["WGS", "Complete"]) & (bv.patric_cds > 0)]
d = d.merge(bv[["genome_id", "patric_cds", "genome_length", "assembly_accession"]], left_on="bvbrc_genome_id", right_on="genome_id")
lin = d.gtdb_taxonomy.str.split(";", expand=True)
d["family"], d["genus"], d["species"] = lin[4], lin[5], lin[6]
d = d[(d.species.str.len() > 3) & (d.genus.str.len() > 3) & (d.family.str.len() > 3)]
d["mag"] = d.ncbi_genome_category.astype(str).str.contains("metagenome|environmental", case=False)
print("frame", len(d), "genera", d.genus.nunique(), "mag", int(d.mag.sum()))
q = d[(d.checkm2_completeness >= 70) & (d.checkm2_contamination <= 5) & (d.contig_count <= 1000)]
q = q[q.mag | (q.contig_count <= 200)]
nsp = d.groupby("species").genome_id.nunique(); ngs = d.groupby("genus").species.nunique()
q = q[(q.species.map(nsp) >= 2) & (q.genus.map(ngs) >= 3)]
print("eligible targets", len(q), "mag", int(q.mag.sum()), "genera", q.genus.nunique())
import pickle
sets = pickle.load(open(os.path.expanduser("~/Documents/prFBA/region_validation/shared_reference/picrust2_matching_review/consensus/work/pgfam_sets.pkl"), "rb"))["sets"]
q = q[q.genome_id.isin([g for g in sets if len(sets[g])])]
seen_gen = {x["lineage"].split(";")[5] for x in json.load(open(os.path.join(B, "data", "candidates.json")))}
q = q[~q.genus.isin(seen_gen)]
print("eligible voters", len(q), "mag", int(q.mag.sum()), "genera", q.genus.nunique())
rng = random.Random(f"{SEED}|vote")
by_sp = {k: v for k, v in d.groupby("species").genome_id}
by_gn = {k: v for k, v in d.groupby("genus")[["genome_id", "species"]]}
by_fm = {k: v for k, v in d.groupby("family")[["genome_id", "genus"]]}
info = d.set_index("genome_id")
out, used = [], set()
for cat in (True, False):
    gen = sorted(q[q.mag == cat].genus.unique()); rng.shuffle(gen)
    n = 0
    for g in gen:
        if n >= 45 or g in used:           # 3x the 30 needed: the fetch step takes the first that pass
            if n >= 45: break
            continue
        t = rng.choice(sorted(q[(q.mag == cat) & (q.genus == g)].genome_id))
        T = info.loc[t]
        def ok(x):
            X = info.loc[x]
            return x != t and X.ncbi_biosample != T.ncbi_biosample and X.genome_hash != T.genome_hash and X.acc[4:13] != T.acc[4:13]
        sp = [x for x in sorted(by_sp[T.species]) if ok(x)]; rng.shuffle(sp)
        G = by_gn[T.genus]; G = G[G.species != T.species]
        osp = sorted(G.species.unique()); rng.shuffle(osp)
        gn = [rng.choice(sorted(G[G.species == s].genome_id)) for s in osp]; gn = [x for x in gn if ok(x)]
        F = by_fm[T.family]; F = F[F.genus != T.genus]
        ogn = sorted(F.genus.unique()); rng.shuffle(ogn)
        fm = [rng.choice(sorted(F[F.genus == s].genome_id)) for s in ogn]; fm = [x for x in fm if ok(x)]
        if len(sp) < 1 or len(gn) < 2:
            continue
        used.add(g); n += 1
        out.append(dict(target=t, mag=bool(cat), acc=T.acc, lineage=T.gtdb_taxonomy, comp=float(T.checkm2_completeness),
                        cont=float(T.checkm2_contamination), contigs=int(T.contig_count), patric_cds=int(T.patric_cds),
                        length=int(T.genome_length), table=str(T.ncbi_translation_table), species=sp[:12], genus=gn[:12], family=fm[:8]))
    print("candidates", "metagenome" if cat else "isolate", n)
json.dump(out, open(os.path.join(B, "data", "candidates_vote.json"), "w"), indent=0)
c = pd.DataFrame(out); print(c.groupby("mag")[["comp", "cont", "contigs", "patric_cds"]].median()); print(c.lineage.str.split(";").str[1].value_counts().head(8))
