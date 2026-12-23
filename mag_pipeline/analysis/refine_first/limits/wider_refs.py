#!/usr/bin/env python
"""How much a wider competitor panel could add, from the stored skani hits (top 100 against all GTDB r226 species representatives; public genomes only, so no
genome built from these samples). Production's panel takes hits with >= 1% of the bin aligned, one per genus, at most 8 genera. Per failing bin: DNA aligned to hits
left out of the panel (sum of the best left-out hit per genus, an upper bound), and to hits dropped because they have no BV-BRC genome.
-> <OUT>/wider_refs.tsv"""
from lim_common import *
d = summary(); d = d[d.serious & ~d.keep_final]; R = []
for run, g in d.groupby("run"):
    H = tj(f"{run}/iter0/hits_mapped.json"); S = tj(f"{run}/iter0/selection.json"); P = pd.read_csv(f"{run}/iter0/audit/panel.tsv", sep="\t", dtype={"gid": str}); panel = set(P.gid)
    for m in g.mag:
        h = [x for x in H[m]["top20"]]; gen = lambda x: (x.get("lineage") or {}).get("Genus") or x["genome_id"]; ing = {gen(x) for x in h if str(x["genome_id"]) in panel}; out = {}
        for x in h:
            if str(x["genome_id"]) not in panel and gen(x) not in ing: out[gen(x)] = max(out.get(gen(x), 0), x["af_query"] or 0)
        R.append(dict(set=g["set"].iloc[0], mag=m, hits=len(h), hits_ge1=sum((x["af_query"] or 0) >= 1 for x in h), left_genera=len(out), left_af=sum(out.values()), left_af_ge1=sum(v for v in out.values() if v >= 1), unmapped=len(H[m].get("unmapped_hits", [])), unmapped_af=max([x.get("af_query") or 0 for x in H[m].get("unmapped_hits", [])] or [0]), ref=S[m]["n_selected"] > 0))
x = pd.DataFrame(R); x.to_csv(f"{OUT}/wider_refs.tsv", sep="\t", index=False); print(x.groupby("ref")[["hits", "hits_ge1", "left_genera", "left_af", "left_af_ge1", "unmapped", "unmapped_af"]].describe(percentiles=[.5, .9]).T.unstack().round(2).to_string())
