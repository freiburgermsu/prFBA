"""Fetch the gene DNA of each lane run's source genomes ahead of its genome build (2026-12-11).

Step 7 fetches a missing source inside the build, one key at a time (synth.build -> gene_seqs.ensure), at about 13 s
per genome when BV-BRC is quick and about 2 min when it is slow (R2_C_D2: 126 of 982 sources were still missing after
an hour of building). This helper reads each run's fragments/selection.json.gz as soon as step 7 writes it and
fetches every selected source not yet in the store, 6 at a time (gene_seqs.ensure: one retry, fetch_log.jsonl).
Writes only into the shared store (atomic per genome, as the build does); the build then finds the files there.

    python analysis/step78_launch/prefetch_dna.py <run list> [<run list> ...]      (a systemd-run --user unit)

It loops over the runs every 2 min and exits once every listed run has a written fragments/synth/manifest.json, or
after 7 days.
"""
from __future__ import annotations

import gzip
import json
import os
import sys
import time

sys.path.insert(0, "/home/freiburger/Documents/prFBA")
from mag_pipeline import common as C  # noqa: E402
from mag_pipeline import gene_seqs as G  # noqa: E402

RUNS = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_all"


def sources(sel_path):
    d = json.load(gzip.open(sel_path, "rt"))
    return {str(g) for f, o in d.items() if f != "_meta" and isinstance(o, dict) for g in o.get("selected") or []}


def main(lists):
    samples = []
    for lst in lists:
        samples += [s.strip() for s in open(lst) if s.strip() and s.strip() not in samples]
    store = C.GENE_SEQS_STORE
    t_end = time.time() + 7 * 86400
    seen = {}                                   # sample -> selection mtime handled
    while time.time() < t_end:
        pending = 0
        for S in samples:
            fd = os.path.join(RUNS, f"{S}.combined_031", "fragments")
            sel, man = os.path.join(fd, "selection.json.gz"), os.path.join(fd, "synth", "manifest.json")
            if os.path.isfile(man) and os.path.isfile(sel) and os.path.getmtime(man) >= os.path.getmtime(sel):
                continue                        # built after its selection: nothing to fetch ahead
            pending += 1
            if not os.path.isfile(sel) or seen.get(S) == os.path.getmtime(sel):
                continue
            mt = os.path.getmtime(sel)
            try:
                want = sources(sel)
            except (OSError, ValueError, EOFError):
                continue                        # being written: next round
            todo = sorted(g for g in want if not os.path.exists(G.store_path(store, g)))
            t0 = time.time()
            err = G.ensure(store, todo) if todo else {}
            seen[S] = mt
            print(f"[{C.now_ct()}] {S}: {len(want)} sources, {len(todo)} fetched ahead, {len(err)} failed "
                  f"({round(time.time() - t0)} s)", flush=True)
        if not pending:
            print(f"[{C.now_ct()}] every listed run is built", flush=True)
            return
        time.sleep(120)


if __name__ == "__main__":
    main(sys.argv[1:])
