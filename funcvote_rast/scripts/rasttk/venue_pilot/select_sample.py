#!/usr/bin/env python
"""40-genome stratified sample (VENUE_VALIDATION_DESIGN.md): PGFam row share >= 0.90 or < 0.75,
BV-BRC date_inserted < 2021 or >= 2024; 10 per stratum; seed 20261220; n_rows 1..8000; the two
record_status genomes excluded. Writes inputs/sample.tsv."""
import gzip, json, os, random, sys
sys.path.insert(0, os.path.expanduser("~/prfba_funcvote/scripts"))
import fetch_fv1 as F
D = os.path.expanduser("~/prfba_funcvote/function_cache/fv1")
OUT = os.path.expanduser("~/prfba_funcvote/venue_pilot/inputs/sample.tsv")
ids = open(os.path.join(D, "benchmark_snapshot_set_14137.txt")).read().split()
bad = set(json.load(open(os.path.join(D, "record_status.json")))["records"])
rng = random.Random(20261220)
rng.shuffle(ids)
want = {(s, d): [] for s in ("hi", "lo") for d in ("old", "new")}
i = 0
while any(len(v) < 10 for v in want.values()) and i < len(ids):
    chunk = []
    while len(chunk) < 100 and i < len(ids):
        g = ids[i]; i += 1
        if g in bad: continue
        r = json.load(gzip.open(os.path.join(D, "records", f"{g}.json.gz")))
        if not (0 < r["n_rows"] <= 8000): continue
        sh = r["n_rows_with_pgfam"] / r["n_rows"]
        s = "hi" if sh >= 0.90 else ("lo" if sh < 0.75 else None)
        if s: chunk.append((g, s, round(sh, 3), r["n_rows"]))
    if not chunk: continue
    q = f"in(genome_id,({','.join(c[0] for c in chunk)}))&select(genome_id,date_inserted)&limit(200)&http_accept=application/json"
    page, _, _ = F.get("https://www.bv-brc.org/api/genome/?" + q)
    di = {p["genome_id"]: p.get("date_inserted", "") for p in page}
    for g, s, sh, n in chunk:
        y = di.get(g, "")[:4]
        if not y.isdigit(): continue
        d = "old" if int(y) < 2021 else ("new" if int(y) >= 2024 else None)
        if d and len(want[(s, d)]) < 10:
            want[(s, d)].append((g, s, d, sh, n, di[g][:10]))
with open(OUT, "w") as fh:
    fh.write("genome_id\tpgfam_stratum\tdate_stratum\tpgfam_row_share\tn_cds\tdate_inserted\n")
    for k in sorted(want):
        for row in want[k]:
            fh.write("\t".join(map(str, row)) + "\n")
print({f"{k[0]}/{k[1]}": len(v) for k, v in want.items()}, "scanned", i)
