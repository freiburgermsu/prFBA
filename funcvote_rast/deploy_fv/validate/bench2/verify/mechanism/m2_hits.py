"""Mechanism check, part 2: stream one fold's stored hit file (ijson) and keep compact records for the
archaeal-truth queries and for the queries of a few focus genomes. Read-only inputs.
  python m2_hits.py FOLD"""
import gzip, json, os, sys
import ijson, orjson
import pandas as pd
fold = int(sys.argv[1])
B2 = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2")
OUT = os.path.join(B2, "verify", "mechanism", "hits")
os.makedirs(OUT, exist_ok=True)
SR = os.path.expanduser("~/Documents/prFBA/region_validation/shared_reference/data")
FOCUS = {"3024410.26", "2080303.83", "1507183.4", "2250530.17", "2830916.16", "3037984.259", "3045160.94",
         "2026764.511"}
dmap = {str(k): v for k, v in json.load(open(os.path.join(B2, "..", "out", "domain_map.json")))["taxids"].items()}
cells = pd.read_parquet(os.path.join(B2, "out", "cells_joined_d100.parquet"), columns=["md5", "fold", "domain", "src", "amplicon"])
cells = cells[cells.fold == fold]
want = set(cells.md5[(cells.domain == "Archaea") | cells.src.astype(str).isin(FOCUS)])
print(fold, "target md5s", len(want), flush=True)


def taxid(h):
    t = h.get("taxon_id")
    if t is None:
        t = str(h.get("genome_id", "")).split(".")[0]
    try:
        return int(t)
    except (TypeError, ValueError):
        return None


out = {}
path = os.path.join(SR, "prfba", f"f{fold:02d}_d100", "hits", "asv_top20_alignment_hits.json")
with open(path, "rb") as fh:
    for m, rec in ijson.kvitems(fh, "", use_float=True):
        if m not in want or not isinstance(rec, dict):
            continue
        hs = []
        for h in rec.get("top20") or []:
            tx = taxid(h)
            dm = dmap.get(str(tx))
            hs.append([h.get("rank"), str(h.get("genome_id")), round(float(h["identity"]), 4),
                       dm[0] if dm else None, dm[1] if dm else None, h.get("organism"),
                       round(min(h["aligned_len"] / rec["asv_len"], 1.0), 4) if rec.get("asv_len") else None])
        out[m] = {"best_identity": rec.get("best_identity"), "asv_len": rec.get("asv_len"), "hits": hs}
with gzip.open(os.path.join(OUT, f"f{fold}.json.gz"), "wb") as fo:
    fo.write(orjson.dumps(out))
print(fold, "kept", len(out), "missing", len(want - set(out)), flush=True)
