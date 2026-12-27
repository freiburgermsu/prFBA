#!/usr/bin/env python
"""Validation of seed_annotate.py against the venue pilot's route A3n: send 5 pilot genomes'
BV-BRC proteins through SeedClient with the module's own stage list and the real organism name,
and compare every gene's function string with ~/prfba_funcvote/venue_pilot/out/A3n/<gid>.json.gz.

Read-only on the pilot directories; everything this writes goes under its own directory.
Two calls at a time (the SEED etiquette), which SeedClient enforces on its own.
    ~/Documents/py_venv/bin/python validate_a3n.py [--write-record GID]
"""
import argparse
import gzip
import json
import os
import resource
import sys
import time
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.expanduser("~/Documents/prFBA-fv"))
import function_strings as F  # noqa: E402
import seed_annotate as SA  # noqa: E402

PILOT = os.path.expanduser("~/prfba_funcvote/venue_pilot")
HERE = os.path.dirname(os.path.abspath(__file__))
GIDS = ["1974417.3", "1974862.3", "1979368.3", "2026809.121", "2498121.3"]   # the 5 smallest


def proteins(gid):
    """{patric_id: protein} as the pilot sent them (rows whose md5 has a sequence)."""
    with gzip.open(os.path.join(PILOT, "inputs", f"{gid}.proteins.json.gz")) as fh:
        inp = json.load(fh)
    return {r["patric_id"]: inp["seq"][r["aa_sequence_md5"]] for r in inp["rows"]
            if r.get("aa_sequence_md5") in inp["seq"]}, inp["rows"]


def pilot_a3n(gid):
    with gzip.open(os.path.join(PILOT, "out", "A3n", f"{gid}.json.gz")) as fh:
        r = json.load(fh)
    return {f["id"]: (f.get("function") or None) for f in r["features"]}, r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write-record", help="also write a 'fv1-seed' record for this genome")
    ap.add_argument("--gids", default=",".join(GIDS))
    a = ap.parse_args()
    gids = a.gids.split(",")
    names = json.load(open(os.path.join(PILOT, "local_rasttk", "names.json")))
    client = SA.SeedClient(calls_dir=os.path.join(HERE, "calls"),
                           log=lambda *x: print(*x, flush=True))

    def one(gid):
        prot, rows = proteins(gid)
        nm = names[gid]
        t0 = time.time()
        run = client.run(gid, prot, organism_name=nm["genome_name"],
                         domain=nm.get("superkingdom") or "Bacteria", genetic_code=11)
        want, praw = pilot_a3n(gid)
        got = {g["id"]: g["function"] for g in run.genes}
        same = sum(1 for k in want if got.get(k) == want[k])
        diff = [(k, want[k], got.get(k)) for k in want if got.get(k) != want[k]]
        q = SA.check_quality(gid, run.n_sent, run.n_blank, run.events, run.organism_name,
                             expected_stages=run.stages)
        return {"genome_id": gid, "organism_name": nm["genome_name"], "n_sent": run.n_sent,
                "pilot_features": len(want), "identical": same,
                "share_identical": round(same / len(want), 6) if want else None,
                "n_blank": run.n_blank, "pilot_blank": sum(1 for v in want.values() if not v),
                "seconds": run.seconds, "pilot_seconds": praw["seconds"],
                "wall_seconds": round(time.time() - t0, 2), "attempts": run.attempts,
                "reused_calls": sum(1 for c in run.calls if c["reused"]),
                "genus_database": q.genus_database, "flags": list(q.flags),
                "differences": diff[:10], "n_differences": len(diff)}

    t0 = time.time()
    with ThreadPoolExecutor(2) as ex:
        out = list(ex.map(one, gids))
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    summary = {"ran_at": F.now_ct(), "genomes": len(out), "wall_seconds": round(time.time() - t0, 1),
               "maxrss_mb": round(rss, 1), "stages": SA.stages(),
               "url": client.url, "client_stats": client.stats,
               "total_features": sum(r["pilot_features"] for r in out),
               "total_identical": sum(r["identical"] for r in out),
               "per_genome": out}
    summary["share_identical"] = round(summary["total_identical"] / summary["total_features"], 6)
    if a.write_record:
        gid = a.write_record
        prot, _ = proteins(gid)
        nm = names[gid]
        recs = os.path.join(HERE, "records")
        os.makedirs(recs, exist_ok=True)
        # the record needs ids of our own: 'fig|...' is BV-BRC's and function_strings refuses it
        ours = {k.replace("fig|", ""): v for k, v in prot.items()}
        rep = SA.annotate(gid, client=client, records_dir=recs, proteins=ours,
                          organism_name=nm["genome_name"],
                          domain=nm.get("superkingdom") or "Bacteria", genetic_code=11,
                          overwrite=True, log=lambda *x: print(*x, flush=True))
        st = F.FunctionStore([recs], index=os.path.join(HERE, "records", "index.sqlite"),
                             log=lambda *x: None)
        rep["keys"] = {k: len(st.keys(gid, k)) for k in ("string", "role")}
        rep["provenance"] = st.provenance(gid)
        summary["record"] = {k: v for k, v in rep.items() if k != "calls"}
    with open(os.path.join(HERE, "validate_a3n.json"), "w") as fh:
        json.dump(summary, fh, indent=1, default=str)
    print(json.dumps({k: v for k, v in summary.items() if k != "per_genome"}, indent=1,
                     default=str))
    for r in out:
        print(f"{r['genome_id']}\t{r['share_identical']}\t{r['identical']}/{r['pilot_features']}"
              f"\tblank {r['n_blank']} (pilot {r['pilot_blank']})\t{r['seconds']}s "
              f"(pilot {r['pilot_seconds']}s)\t{','.join(r['flags']) or '-'}")
        for d in r["differences"]:
            print("   ", d)
    return 0


if __name__ == "__main__":
    sys.exit(main())
