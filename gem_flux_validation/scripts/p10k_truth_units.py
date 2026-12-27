#!/usr/bin/env python
"""Panel-10k (PANEL10K_DESIGN.md): the truth units alone, so the truth phase can start before the
arm plan exists. Fetches the panel genomes the shared genome cache lacks (gf_core.source_genome,
8 threads), then writes data/panel10k/units_truth.json with the same unit ids p10k_plan.py gives
(<template>_<fn_digest>), so the truth records built from it are the plan's."""
import json
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import plan as PL  # noqa: E402
import gf_core as G  # noqa: E402

OUT = os.path.join(os.path.dirname(HERE), "data", "panel10k")


def main():
    import phenotype_arm as pa
    recs = {g["genome_id"]: g for g in json.load(open(f"{PL.RV}/data/selection_10k.json"))["genomes"]}
    cached = {f[:-5] for f in os.listdir(G.GENOME_CACHE) if f.endswith(".json")}
    miss = sorted(g for g in recs if g not in cached)
    t, failed = time.time(), {}

    def fetch(x):
        try:
            G.source_genome(x)
            return x, None
        except Exception as exc:  # noqa: BLE001
            return x, f"{type(exc).__name__}: {exc}"
    with ThreadPoolExecutor(8) as ex:
        for i, (x, err) in enumerate(ex.map(fetch, miss), 1):
            if err:
                failed[x] = err
            if i % 250 == 0:
                print(time.strftime("%H:%M:%S"), f"fetched {i}/{len(miss)} ({time.time() - t:.0f}s, "
                      f"{len(failed)} failed)", flush=True)
    units = {}
    for g, r in recs.items():
        if g in failed:
            continue
        tk = pa.template_for(r)
        fns = G.function_set(G.source_genome(g))
        d = G.fn_digest(fns)
        u = units.setdefault(f"{tk}_{d}", {"template": tk, "digest": d, "reps": [g], "n_functions": len(fns),
                                           "truth_of": [], "cells": []})
        u["truth_of"].append(g)
        u["cells"].append([g, "truth"])
    json.dump(units, open(os.path.join(OUT, "units_truth.json"), "w"))
    json.dump(failed, open(os.path.join(OUT, "truth_fetch_failed.json"), "w"), indent=1)
    print(time.strftime("%H:%M:%S"), f"{len(units)} truth units for {len(recs) - len(failed)} genomes; "
          f"{len(failed)} fetch failures", flush=True)


if __name__ == "__main__":
    main()
