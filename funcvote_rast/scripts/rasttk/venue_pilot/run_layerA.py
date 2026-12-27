#!/usr/bin/env python
"""Layer A pilot: per sample genome, BV-BRC proteins (read-only) then SEED routes A1 and A2. 2 at a time."""
import os, sys, time, traceback
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bvbrc_proteins as BP, seed_proteins as SP
B = os.path.expanduser("~/prfba_funcvote/venue_pilot")
rows = [l.split("\t")[0] for l in open(os.path.join(B, "inputs/sample.tsv")).read().splitlines()[1:]]
log = open(os.path.join(B, "out/layerA.log"), "a", buffering=1)
def one(g):
    if os.path.exists(os.path.join(B, "STOP")): return
    for step in ("proteins", "A1", "A2"):
        for attempt in range(3):
            try:
                t = time.time()
                if step == "proteins": BP.main(g, os.path.join(B, "inputs"))
                else: SP.run(g, step)
                log.write(f"{time.strftime('%H:%M:%S')} {g} {step} ok {time.time()-t:.1f}s\n"); break
            except Exception as e:
                log.write(f"{time.strftime('%H:%M:%S')} {g} {step} attempt{attempt} ERROR {type(e).__name__}: {str(e)[:300]}\n")
                time.sleep(20 * (attempt + 1))
log.write(f"{time.strftime('%Y-%m-%d %H:%M:%S %Z')} start n={len(rows)}\n")
with ThreadPoolExecutor(2) as ex: list(ex.map(one, rows))
log.write(f"{time.strftime('%Y-%m-%d %H:%M:%S %Z')} done\n")
