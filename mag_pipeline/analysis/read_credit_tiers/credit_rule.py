"""The read-credit rule of the P and L tiers (analysis/read_credit_tiers/README.md §2, E0; Andrew 2026-12-08: "the
reads go to the best fitting MAG among all of the hits").

A classified pair (mag_read_lca reads.tsv, status C) is credited at threshold t to target MAG m when
  * best_identity >= t, and
  * the best genome and every tied genome lie on one leaf (a truncated tie list ',...' counts as not one leaf), and
  * that leaf is a target MAG's leaf: the MAG's own contigs or its grouped reference (plan.json `targets`; an
    IDENTITY_CONFLICT MAG is a decoy).
At t = 0.995 this reproduces step 6's RECRUITED pair for pair on all 39 salterns runs (E0, e0_emulation.tsv).
"""
import csv, gzip, json, os

import numpy as np


def leaf_maps(db_dir, plan_json):
    """(genome -> leaf taxid, leaf taxid -> target MAG) from a mag_read_lca DB's genomes.tsv and its plan.json."""
    g = list(csv.DictReader(open(os.path.join(db_dir, "genomes.tsv")), delimiter="\t"))
    targets = set(json.load(open(plan_json))["targets"])
    leaf = {r["genome"]: r["leaf_taxid"] for r in g}
    mag_of_leaf = {r["leaf_taxid"]: r["genome"] for r in g if r["kind"] == "mag" and r["genome"] in targets}
    return leaf, mag_of_leaf


def iter_calls(reads_tsv, leaf, mag_of_leaf):
    """Yield (read ordinal, best_identity, target MAG or None, reason) for every status-C row with an identity.
    reason: 'mag' (credited at any t <= identity), 'multi_leaf', 'tied_truncated' or 'non_target'."""
    with gzip.open(reads_tsv, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] != "C" or not f[4]:
                continue
            o, ident = int(f[1]), float(f[4])
            if f[10].endswith(",..."):
                yield o, ident, None, "tied_truncated"
                continue
            tied = [x for x in f[10].split(",") if x and x != "..."]
            leaves = {leaf.get(x) for x in tied + [f[14]]}
            if len(leaves) != 1:
                yield o, ident, None, "multi_leaf"
                continue
            m = mag_of_leaf.get(leaves.pop())
            yield o, ident, m, ("mag" if m else "non_target")


def call_table(reads_tsv, leaf, mag_of_leaf):
    """Arrays (ordinal int64, identity float64, mag object) of the pairs whose unique leaf is a target MAG's; a pair
    is credited at t when identity >= t."""
    o, i, m = [], [], []
    for a, b, c, _ in iter_calls(reads_tsv, leaf, mag_of_leaf):
        if c:
            o.append(a)
            i.append(b)
            m.append(c)
    return np.array(o, np.int64), np.array(i, np.float64), np.array(m, dtype=object)
