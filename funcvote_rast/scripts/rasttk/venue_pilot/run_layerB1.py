#!/usr/bin/env python
"""Layer B1 pilot: SEED full default workflow on each sample genome's BV-BRC contigs, 2 at a time,
with the genome's own BV-BRC name and superkingdom."""
import os, sys, time
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.expanduser("~/prfba_funcvote/scripts"))
import seed_full as SF, fetch_fv1 as F
B = os.path.expanduser("~/prfba_funcvote/venue_pilot")
ids = [l.split("\t")[0] for l in open(os.path.join(B, "inputs/sample.tsv")).read().splitlines()[1:]]
page, _, _ = F.get("https://www.bv-brc.org/api/genome/?in(genome_id,(" + ",".join(ids) +
                   "))&select(genome_id,genome_name,superkingdom)&limit(100)&http_accept=application/json")
info = {p["genome_id"]: p for p in page}
log = open(os.path.join(B, "out/layerB1.log"), "a", buffering=1)
def one(g):
    if os.path.exists(os.path.join(B, "STOP")): return
    sk = (info.get(g, {}).get("superkingdom") or "Bacteria")
    for attempt in range(3):
        try:
            t = time.time(); SF.run(g, sci=info.get(g, {}).get("genome_name", "pilot genome"), domain=sk)
            log.write(f"{time.strftime('%H:%M:%S')} {g} B1 ok {time.time()-t:.0f}s domain={sk}\n"); return
        except Exception as e:
            log.write(f"{time.strftime('%H:%M:%S')} {g} B1 attempt{attempt} ERROR {type(e).__name__}: {str(e)[:300]}\n")
            time.sleep(60 * (attempt + 1))
log.write(f"{time.strftime('%Y-%m-%d %H:%M:%S %Z')} start n={len(ids)} domains={sorted(set((v.get('superkingdom') or '?') for v in info.values()))}\n")
with ThreadPoolExecutor(2) as ex: list(ex.map(one, ids))
log.write(f"{time.strftime('%Y-%m-%d %H:%M:%S %Z')} done\n")
