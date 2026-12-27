#!/usr/bin/env python
"""Read-only: a genome's BV-BRC PATRIC CDS rows (patric_id, aa_sequence_md5, product, pgfam_id,
start, end, strand, accession) and the protein sequence for every md5. Writes
inputs/<gid>.proteins.json.gz {gid, fetched_at, rows: [...], seq: {md5: aa}}. Generic User-Agent."""
import gzip, json, os, sys, time, urllib.request
sys.path.insert(0, os.path.expanduser("~/prfba_funcvote/scripts"))
import fetch_fv1 as F
API = "https://www.bv-brc.org/api/"
FIELDS = ("feature_id", "patric_id", "aa_sequence_md5", "product", "pgfam_id", "start", "end",
          "strand", "accession", "na_length", "aa_length")

def rows_for(gid):
    F.FIELDS = FIELDS
    rows, _, _ = F.fetch_rows(gid)
    pre = f"fig|{gid}."
    return [r for r in rows if (r.get("patric_id") or "").startswith(pre)]

def seqs_for(md5s):
    out = {}
    md5s = sorted(set(m for m in md5s if m))
    for i in range(0, len(md5s), 200):
        chunk = md5s[i:i + 200]
        q = f"in(md5,({','.join(chunk)}))&select(md5,sequence)&limit({len(chunk) + 10})&http_accept=application/json"
        page, _, _ = F.get(API + "feature_sequence/?" + q)
        for r in page:
            out[r["md5"]] = r["sequence"]
    return out

def main(gid, outdir):
    p = os.path.join(outdir, f"{gid}.proteins.json.gz")
    if os.path.exists(p):
        return p
    rows = rows_for(gid)
    seq = seqs_for(r.get("aa_sequence_md5") for r in rows)
    miss = sum(1 for r in rows if r.get("aa_sequence_md5") and r["aa_sequence_md5"] not in seq)
    rec = {"genome_id": gid, "fetched_at": F.now(), "rows": rows, "seq": seq, "n_md5_missing_seq": miss}
    with gzip.open(p + ".tmp", "wt") as fh:
        json.dump(rec, fh)
    os.replace(p + ".tmp", p)
    return p

if __name__ == "__main__":
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.expanduser("~/prfba_funcvote/venue_pilot/inputs")
    for g in sys.argv[1].split(","):
        t = time.time(); p = main(g, out)
        r = json.load(gzip.open(p)); print(g, len(r["rows"]), len(r["seq"]), "missing", r["n_md5_missing_seq"], f"{time.time()-t:.1f}s")
