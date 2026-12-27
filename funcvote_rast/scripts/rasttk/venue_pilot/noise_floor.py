#!/usr/bin/env python
"""BV-BRC noise floor, part 2: a seeded sample of 500 non-hypothetical protein MD5s from the pilot
genomes' BV-BRC CDSs, each queried across all BV-BRC genomes (PATRIC CDS rows, up to 100 per MD5;
read-only). Writes out/noise_md5_rows.json.gz {md5: [{genome_id, product, pgfam_id}]}."""
import gzip, json, os, random, sys
sys.path.insert(0, os.path.expanduser("~/prfba_funcvote/scripts"))
import fetch_fv1 as F
B = os.path.expanduser("~/prfba_funcvote/venue_pilot")
ids = [l.split("\t")[0] for l in open(os.path.join(B, "inputs/sample.tsv")).read().splitlines()[1:]]
pool = set()
for g in ids:
    p = os.path.join(B, "inputs", f"{g}.proteins.json.gz")
    if not os.path.exists(p): continue
    for r in json.load(gzip.open(p))["rows"]:
        pr = (r.get("product") or "").strip().lower()
        if r.get("aa_sequence_md5") and pr and not pr.endswith("hypothetical protein"):
            pool.add(r["aa_sequence_md5"])
pool = sorted(pool); rng = random.Random(20261220); pick = rng.sample(pool, min(500, len(pool)))
out = {}
for m in pick:
    q = (f"eq(aa_sequence_md5,{m})&eq(feature_type,CDS)&eq(annotation,PATRIC)"
         f"&select(genome_id,patric_id,product,pgfam_id)&limit(100)&http_accept=application/json")
    page, tot, _ = F.get("https://www.bv-brc.org/api/genome_feature/?" + q)
    out[m] = {"total": tot, "rows": page}
with gzip.open(os.path.join(B, "out/noise_md5_rows.json.gz"), "wt") as fh: json.dump(out, fh)
print("md5s", len(out), "pool", len(pool), "rows", sum(len(v["rows"]) for v in out.values()))
