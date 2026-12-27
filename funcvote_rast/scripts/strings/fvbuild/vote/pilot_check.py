#!/usr/bin/env python
"""Does consensus_vote's string-keyed vote give the pilot's FV_K1 set?

200 in-pilot answered cells (fold 0 of the EC benchmark, ~/prfba_funcvote/fv_pilot/cells.parquet,
groups from pilot_groups.json). For each cell's ASV:
  * neighbours: pfunc_estimator.neighbours_from_hits(hits[md5], reps=<exact-tie reps>,
    dedup='species', reps_first=False) -- the pilot's own call;
  * PILOT: the fv_pilot rule recomputed here from the records, independently of the pilot's
    numpy indexing (keep a relative with at least one string, q = weight share, q >= 0.5 - 1e-12);
  * MINE: consensus_vote.keep_filter + consensus_vote.vote over function_strings'
    store.view('string') -- the two functions vote_strings() calls.
Reported: exact set equality, agreement with the pilot's stored n_FV_K1, and the EC-digit split of
the role key (how many role keys share an EC-stripped base with another, and what merging them
would change), per Andrew's 2026-12-22 note. Nothing is tuned and nothing but the pilot groups is
read.

    ~/Documents/py_venv/bin/python pilot_check.py OUT.json
"""
import gzip
import json
import os
import resource
import sys
import time
from collections import Counter

import orjson
import pandas as pd

ROOT = "/home/freiburger/Documents/prFBA-fv"
sys.path.insert(0, ROOT)
import consensus_vote as CV      # noqa: E402
import function_strings as F     # noqa: E402
import pfunc_estimator as PE     # noqa: E402

assert os.path.dirname(os.path.abspath(CV.__file__)) == ROOT
PILOT = os.path.expanduser("~/prfba_funcvote/fv_pilot")
RECORDS = os.path.expanduser("~/prfba_funcvote/function_cache/fv1/records")
DATA = "/home/freiburger/Documents/prFBA/region_validation/shared_reference/data"
FOLD = int(os.environ.get("FV_FOLD", 0))
N_CELLS = int(os.environ.get("FV_CELLS", 200))
THR = CV.THR


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def pilot_record(g):
    """The pilot's reader (fv_pilot.rec)."""
    p = f"{RECORDS}/{g}.json.gz"
    return json.load(gzip.open(p)) if os.path.exists(p) else None


def pilot_vote(nb, recs):
    """fv_pilot's FV_K1 arm: vote over whole strings of the relatives that have a record with at
    least one string."""
    kept = [(g, w) for g, w in nb if recs.get(g) and recs[g]["fn"]]
    tot = sum(w for _g, w in kept)
    num = Counter()
    for g, w in kept:
        for s in recs[g]["fn"]:
            num[s] += w
    return {s for s, v in num.items() if v / tot >= THR}, kept


def main(out_path):
    t0 = time.time()
    d = pd.read_parquet(os.path.join(PILOT, "cells.parquet"))
    groups = set(json.load(open(os.path.join(PILOT, "pilot_groups.json"))))
    d = d[(d.fold == FOLD) & d.group_id.isin(groups)].sort_values(["group_id", "md5", "src"])
    # one cell per ASV, spread evenly over the fold's pilot groups (the vote set is the ASV's)
    uniq = d.drop_duplicates("md5")
    cells = uniq.iloc[:: max(1, len(uniq) // N_CELLS)].head(N_CELLS).reset_index(drop=True)
    md5s = list(cells.md5)
    log(f"{len(md5s)} cells (one per ASV) of fold {FOLD}, from "
        f"{cells.group_id.nunique()} of the fold's {d.group_id.nunique()} pilot groups")

    pr = orjson.loads(open(os.path.join(DATA, "prfba", f"f{FOLD:02d}_d100",
                                        "predictions.json"), "rb").read())["pred"]["exact_tie"]
    reps = {m: [str(r) for r in (pr.get(m) or {}).get("reps") or []] for m in md5s}
    del pr
    log("predictions read")
    hits = orjson.loads(open(os.path.join(DATA, "prfba", f"f{FOLD:02d}_d100", "hits",
                                          "asv_top20_alignment_hits.json"), "rb").read())
    hr = {m: hits[m] for m in md5s}
    del hits
    log(f"hits read (rss {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.1f} GB)")

    nbs = {m: [(str(g), float(w)) for g, w in
               PE.neighbours_from_hits(hr[m], reps=reps[m], dedup="species", reps_first=False)]
           for m in md5s}
    need = sorted({g for v in nbs.values() for g, _w in v})
    del hr

    store = F.FunctionStore(dirs=[RECORDS], index=os.path.expanduser(
        "~/prfba_funcvote/fvbuild/vote/fv_index_pilot.sqlite"), log=log)
    rep = store.ensure(need)
    view = store.view("string")
    roles = store.view("role")
    log(f"store: {rep['wanted']} genomes, {len(rep['absent'])} absent, {rep['seconds']}s")

    recs = {g: pilot_record(g) for g in need}
    log("pilot records read")

    # role keys -> EC-stripped base, memoized over the strings of the kept relatives
    base_of, base_cache = {}, {}

    def bases(gid):
        """The EC-stripped bases of a genome's role keys, and the key -> base map it adds."""
        if gid not in base_cache:
            out = set()
            for s in recs[gid]["fn"]:
                for r in F.roles(s):
                    b = base_of.get(r.key)
                    if b is None:
                        b = base_of[r.key] = F.normalize_role(F.EC_RE.sub("", r.raw)) or r.key
                    out.add(b)
            base_cache[gid] = frozenset(out)
        return base_cache[gid]

    rows, t1 = [], time.time()
    for i, m in enumerate(md5s, 1):
        nb = nbs[m]
        p_set, p_kept = pilot_vote(nb, recs)
        kept, diag = CV.keep_filter(nb, view)
        q, voted = CV.vote(kept, view)
        m_set = set(voted)
        # the role vote and its EC-merged counterfactual over the same kept relatives
        qr, voted_r = CV.vote(kept, roles)
        W = sum(w for _g, w in kept)
        num_b = Counter()
        for g, w in kept:
            for b in bases(g):
                num_b[b] += w
        voted_b = {b for b, v in num_b.items() if v / W >= THR}
        seen_bases = Counter(base_of[k] for k in qr)
        voted_bases_of_keys = {base_of[k] for k in voted_r}
        rows.append({
            "md5": m, "n_neighbours_raw": len(nb), "n_kept_pilot": len(p_kept),
            "n_kept_mine": len(kept), "same_kept": [g for g, _w in p_kept] == [g for g, _w in kept],
            "n_pilot": len(p_set), "n_mine": len(m_set), "equal": p_set == m_set,
            "n_only_pilot": len(p_set - m_set), "n_only_mine": len(m_set - p_set),
            "n_stored_FV_K1": int(cells.n_FV_K1.iloc[i - 1]),
            "store_sets_equal_records": all(
                store.keys(g, "string") == frozenset(recs[g]["fn"]) for g, _w in kept),
            # the EC-digit split of the role key (reported, not changed)
            "n_role_keys": len(qr), "n_role_voted": len(voted_r),
            "n_role_keys_with_ec_sibling": sum(n for b, n in seen_bases.items() if n > 1),
            "n_bases": len(num_b), "n_bases_voted": len(voted_b),
            "n_bases_voted_no_key_voted": len(voted_b - voted_bases_of_keys),
            "n_keys_voted_base_not_voted": len({k for k in voted_r
                                                if base_of[k] not in voted_b}),
        })
        if i % 25 == 0 or i == len(md5s):
            log(f"{i}/{len(md5s)} cells, {(time.time() - t1) / i:.2f}s each")

    R = pd.DataFrame(rows)
    out = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S %Z"),
        "fold": FOLD, "cells": len(R), "groups": int(cells.group_id.nunique()),
        "groups_in_fold": int(d.group_id.nunique()),
        "genomes_needed": len(need), "genomes_absent": len(rep["absent"]),
        "equality": {
            "cells_with_equal_vote_sets": int(R.equal.sum()),
            "cells_with_the_same_kept_relatives": int(R.same_kept.sum()),
            "cells_whose_store_sets_equal_the_records": int(R.store_sets_equal_records.sum()),
            "total_strings_voted_pilot": int(R.n_pilot.sum()),
            "total_strings_voted_mine": int(R.n_mine.sum()),
            "total_only_pilot": int(R.n_only_pilot.sum()),
            "total_only_mine": int(R.n_only_mine.sum())},
        "against_the_stored_pilot_numbers": {
            "cells_with_n_FV_K1_equal": int((R.n_mine == R.n_stored_FV_K1).sum()),
            "median_difference": float((R.n_mine - R.n_stored_FV_K1).median()),
            "mean_abs_difference": float((R.n_mine - R.n_stored_FV_K1).abs().mean()),
            "max_abs_difference": int((R.n_mine - R.n_stored_FV_K1).abs().max()),
            "note": "the store has gained records since the pilot ran; a cell whose neighbour had "
                    "no record then and has one now votes over more relatives"},
        "ec_digit_split_of_the_role_key": {
            "median_role_keys_seen": float(R.n_role_keys.median()),
            "median_role_keys_voted": float(R.n_role_voted.median()),
            "median_share_of_seen_keys_with_an_ec_sibling":
                float((R.n_role_keys_with_ec_sibling / R.n_role_keys).median()),
            "total_seen_keys_with_an_ec_sibling": int(R.n_role_keys_with_ec_sibling.sum()),
            "median_values_voted_only_after_merging_ec_variants":
                float(R.n_bases_voted_no_key_voted.median()),
            "mean_values_voted_only_after_merging_ec_variants":
                float(R.n_bases_voted_no_key_voted.mean()),
            "mean_voted_keys_whose_merged_base_is_not_voted":
                float(R.n_keys_voted_base_not_voted.mean()),
            "note": "measurement only: the key keeps EC digits (the model builder's own rule)"},
        "resources": {
            "seconds_total": round(time.time() - t0, 1),
            "seconds_per_cell_vote": round((time.time() - t1) / len(R), 3),
            "max_rss_gb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 2),
            "threads": 1},
        "store_report": {k: (v if not isinstance(v, (list, dict)) else len(v))
                         for k, v in store.report().items()},
    }
    R.to_csv(out_path.replace(".json", "_cells.csv.gz"), index=False)
    with open(out_path, "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))
    return 0 if int(R.equal.sum()) == len(R) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "pilot_check.json"))
