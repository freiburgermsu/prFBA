"""Fetch own PATRIC CDS rows and protein sequences from BV-BRC for the near-empty genomes in list.tsv (n_rows > 0).
Uses venue_pilot/scripts/bvbrc_proteins.py (production guards of fetch_fv1; generic User-Agent). 3 genomes at a time."""
import concurrent.futures as cf, csv, json, gzip, os, sys, time
W = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.expanduser("~/prfba_funcvote/venue_pilot/scripts"))
import bvbrc_proteins as B
L = [r for r in csv.DictReader(open(f"{W}/list.tsv"), delimiter="\t") if int(r["n_rows"]) > 0]
def one(r):
    g = r["genome_id"]
    for k in range(4):
        try:
            t = time.time(); p = B.main(g, f"{W}/inputs"); d = json.load(gzip.open(p))
            return g, len(d["rows"]), len(d["seq"]), d["n_md5_missing_seq"], round(time.time() - t, 1), ""
        except Exception as e:
            err = f"{type(e).__name__}: {str(e)[:200]}"; time.sleep(30 * (k + 1))
    return g, None, None, None, None, err
with cf.ThreadPoolExecutor(3) as X, open(f"{W}/fetch.log", "a") as log:
    for i, res in enumerate(X.map(one, L), 1):
        log.write("\t".join(map(str, res)) + "\n"); log.flush()
        if i % 20 == 0: print(i, "of", len(L), flush=True)
print("DONE", len(L))
