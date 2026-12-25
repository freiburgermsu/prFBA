#!/usr/bin/env python
"""check_excl_vs_prfba.py: E's in-record part must agree with prFBA's own self-exclusion.

For each key and tau: n_rec_<tau> (record hits removed by the genome / taxon / identity rule, from
excl_<panel>.npz) against self_modes[exclude_<tau>].n_removed_self in prFBA's exact-tie
taxacc_per_record.jsonl, and emptied_<tau> against prFBA's records left with nothing.
Usage: check_excl_vs_prfba.py EXCL_NPZ TAXACC_JSONL
"""
import collections
import json
import sys

import numpy as np

ex = np.load(sys.argv[1])
pos = {k: i for i, k in enumerate(ex["keys"])}
stats = collections.Counter()
examples = []
with open(sys.argv[2]) as fh:
    for line in fh:
        d = json.loads(line)
        i = pos[d["amplicon"]]
        for tau in ("0.987", "0.995"):
            sm = d["self_modes"].get(f"exclude_{tau}")
            if sm is None:
                stats[f"{tau} no prFBA mode"] += 1
                continue
            ours, theirs = int(ex[f"n_rec_{tau}"][i]), sm.get("n_removed_self")
            stats[f"{tau} n_rec equal" if ours == theirs else f"{tau} n_rec differ"] += 1
            if ours != theirs and len(examples) < 8:
                examples.append((d["amplicon"], tau, ours, theirs, sm.get("n_selected"), sm.get("abstention_reason")))
            emp_p = (theirs == 100)
            stats[f"{tau} emptied agree" if emp_p == bool(ex[f"emptied_{tau}"][i]) else f"{tau} emptied differ"] += 1
            if theirs == 100:
                stats[f"{tau} prFBA record emptied"] += 1
                stats[f"{tau} emptied abstention={sm.get('abstention_reason')}"] += 1
for k in sorted(stats):
    print(f"{k}: {stats[k]}")
for e in examples:
    print("  differs:", e)
