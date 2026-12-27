"""skeptic1 step 2: stream one fold's stored hit file (ijson), keep compact top-100 for chosen md5s."""
import sys, os, json, gzip
import ijson
import pandas as pd
fold = int(sys.argv[1])
B = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2")
OUT = os.path.join(B, "verify", "skeptic1", "hits")
os.makedirs(OUT, exist_ok=True)
BD = os.path.expanduser("~/Documents/prFBA/region_validation/shared_reference/data")
df = pd.read_parquet(os.path.join(B, "out", "cells_joined_d100.parquet"),
                     columns=["md5", "fold", "src", "domain", "region", "wrong_rep_w", "wrong_rep_f", "rank1_domain"])
df = df[df.fold == fold]
focal = {"3024410.26", "2080303.83", "2250530.17", "2830916.16", "1507183.4", "2691038.6", "35749.83",
         "2480821.142", "2234.7", "2014372.8", "2013767.3", "2599821.18", "3037984.259", "3045160.94", "2026764.511"}
keep = df[(df.domain == "Archaea") | df.wrong_rep_w | df.wrong_rep_f | (df.rank1_domain != df.domain) |
          df.src.isin(focal) | ((df.region == "FullLength16S"))]
want = set(keep.md5)
print(fold, "want", len(want), flush=True)
out = {}
p = os.path.join(BD, "prfba", f"f{fold:02d}_d100", "hits", "asv_top20_alignment_hits.json")
with open(p, "rb") as fh:
    for m, rec in ijson.kvitems(fh, "", use_float=True):
        if m not in want or not isinstance(rec, dict):
            continue
        top = rec.get("top20") or []
        ranks = [h.get("rank") for h in top]
        assert all(a < b for a, b in zip(ranks, ranks[1:])), m
        top = top[:100]
        out[m] = {"asv_len": rec.get("asv_len"), "best_identity": rec.get("best_identity"),
                  "hits": [[h.get("rank"), h.get("identity"), h.get("edlib_identity"), str(h.get("genome_id")),
                            h.get("taxon_id"), h.get("organism"), h.get("aligned_len"), h.get("align_score"),
                            (h.get("lineage") or {}).get("Phylum"), (h.get("lineage") or {}).get("Class")] for h in top]}
print(fold, "got", len(out), flush=True)
with gzip.open(os.path.join(OUT, f"f{fold}.json.gz"), "wt") as fh:
    json.dump(out, fh)
