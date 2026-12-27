"""Smoke checks of stage-1 files: schema of every Q, nb lists only when nb_changed, and the
before-fields against the earlier driver's out/sel/f{fold}.json.gz (same code without the filter,
200 hits). The after-fields of the earlier driver came from an earlier filter version: compared
for information only.  python -B smoke_checks.py FILE.json.gz [FILE ...]"""
import sys
sys.dont_write_bytecode = True
import gzip  # noqa: E402
import os  # noqa: E402
from collections import Counter  # noqa: E402

import orjson  # noqa: E402

OLD = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/out/sel")
KEYS = ("abst_before abst_after reps_before reps_after tier_before tier_after bi_before bi_after decision domain "
        "dropped_domain species_bacteria species_archaea hits_in hits_dropped rank1_gid rank1_domain rank1_dropped "
        "rep_domains_before rep_domains_after nbw_before nbw_after nb_changed reps_changed fallback_before "
        "fallback_after").split()
for path in sys.argv[1:]:
    d = orjson.loads(gzip.open(path).read())
    meta, Q = d["meta"], d["queries"]
    c = Counter()
    for m, q in Q.items():
        c["missing_keys"] += any(k not in q for k in KEYS)
        c["nb_lists_iff_changed_bad"] += (("nb_after" in q) != q["nb_changed"]) or (("nb_before" in q) != q["nb_changed"])
        c["abst_vs_reps_bad"] += (q["abst_before"] != (not q["reps_before"])) or (q["abst_after"] != (not q["reps_after"]))
        c["reps_changed_bad"] += q["reps_changed"] != (q["reps_before"] != q["reps_after"])
        c["rep_domains_len_bad"] += len(q["rep_domains_before"]) != len(q["reps_before"]) or len(q["rep_domains_after"]) != len(q["reps_after"])
        for side in ("before", "after"):
            w = q[f"nbw_{side}"]
            c["nbw_sum_bad"] += bool(w) and abs(sum(w.values()) - 1) > 1e-9
        if q["nb_changed"]:
            c["nb_changed_but_equal"] += q["nb_before"] == q["nb_after"]
        c["wrong_domain_rep_after_vs_decided"] += bool(q["domain"]) and any(x not in (None, q["domain"]) for x in q["rep_domains_after"])
        c["rank1_dropped"] += q["rank1_dropped"]
    print(f"== {path}: {len(Q)} queries, meta n_queries {meta['n_queries']}, depth {meta['depth']}")
    print("   checks (all should be 0 except rank1_dropped):", dict(c))
    print("   empty fv1:", meta["empty_fv1_genomes"])
    old_path = os.path.join(OLD, f"f{meta['fold']}.json.gz")
    old = orjson.loads(gzip.open(old_path).read())["queries"]
    o = Counter()
    for m, q in Q.items():
        p = old.get(m)
        if p is None:
            o["not_in_old"] += 1
            continue
        if meta["depth"] == 200:
            o["before_reps_equal"] += q["reps_before"] == p["reps_before"]
            o["before_tier_equal"] += q["tier_before"] == p["tier_before"]
            o["before_bi_equal"] += q["bi_before"] == p["best_identity_before"]
            o["before_abst_equal"] += q["abst_before"] == p["abstained_before"]
            if "nb_before" in q and "nb_before" in p:
                o["before_nb_equal_where_both_stored"] += [list(x) for x in p["nb_before"]] == q["nb_before"]
        o["info_after_reps_equal_old_filter"] += q["reps_after"] == p["reps_after"]
        o["info_decision_equal_old_filter"] += q["decision"] == p["decision"]
    print("   vs earlier driver:", dict(o))
