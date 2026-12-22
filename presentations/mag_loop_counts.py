#!/usr/bin/env python
"""Counts for the overview deck's refinement-loop slide, from the refine records of the 39
production salterns runs (mag_pipeline/runs/salterns_all/*.combined_031/iter<k>/refine.json):
MAGs audited, MAGs and contigs flagged, and proposals undone by the QC gate, per round, and the
loop's final statuses. Writes mag_loop_counts.json beside this file."""
import collections
import glob
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, "..", "mag_pipeline", "runs", "salterns_all")
rounds = collections.defaultdict(collections.Counter)
status = collections.Counter()
runs = sorted(glob.glob(os.path.join(RUNS, "*.combined_031")))
for run in runs:
    for p in glob.glob(os.path.join(run, "iter*", "refine.json")):
        j, k = json.load(open(p)), int(os.path.basename(os.path.dirname(p))[4:])
        c = rounds[k]
        c["audited"] += len(j["audited"])
        c["mags_flagged"] += len(j["removed"])
        c["contigs_flagged"] += sum(len(v) for v in j["removed"].values())
        c["undone"] += sum(not v["accepted"] for v in (j.get("gate") or {}).values())
        status.update(j["statuses"].values())
out = {"runs": len(runs), "rounds": [dict(rounds[k], round=k) for k in sorted(rounds)],
       "status": dict(status), "mags": rounds[0]["audited"]}
assert sum(status.values()) == out["mags"], "every MAG finishes exactly once"
assert sum(r["undone"] for r in out["rounds"]) == status["FROZEN_QC"]
json.dump(out, open(os.path.join(HERE, "mag_loop_counts.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
