#!/usr/bin/env python
"""Driver of cluster_sim, the validation of steps 8-9 (README.md in this directory).

    cd ~/Documents/prFBA
    PY=~/Documents/py_venv/bin/python
    $PY -m mag_pipeline.validation.cluster_sim.sim prepare --work W [--pilot [--n-groups 1]]
    $PY -m mag_pipeline.validation.cluster_sim.sim preregister   (sign-off of the full design)
    $PY -m mag_pipeline.validation.cluster_sim.sim cluster --work W --threads 4 \
        --split-index 4G [--build]
    $PY -m mag_pipeline.validation.cluster_sim.sim score   --work W
  poplar variant (mapping on poplar, the rest here; run_full_poplar.sh):
    ... cluster --work W --stop-after pool ; ... poplar-jobs --work W ; bash W/poplar/<job>.sh ;
    (fetch) ; ... cluster --work W --from-poplar ; ... score --work W
  pilot-only checks:
    $PY -m mag_pipeline.validation.cluster_sim.sim check-split --work W
        (reads: one index vs split)
    $PY -m mag_pipeline.validation.cluster_sim.sim emulate-poplar --work W
        (the poplar job bodies run here)
  plan only (sources, targets, allocation; nothing simulated):
    $PY -m mag_pipeline.validation.cluster_sim.sim prepare --work W --plan-only
  tuning study (TUNING.md; run_tune_fm.sh runs I = 1, 2, 3):
    $PY -m mag_pipeline.validation.cluster_sim.sim prepare --work WI --tune I
    $PY -m mag_pipeline.validation.cluster_sim.sim cluster --work WI --stop-after ani \
        --threads 8 --split-index 4G
    $PY -m mag_pipeline.validation.cluster_sim.sim tune    --work WI --threads 8
    $PY -m mag_pipeline.validation.cluster_sim.sim tune-select --works W1 W2 W3 \
        --out mag_pipeline/validation/cluster_sim/TUNE_DECISION.json

Stages and files (all under --work, except preregister's record and score's verdict log):
  prepare  config.json (parameters, the criterion, strata, stamped inputs, the
           pre-registration check, provenance), sources.tsv (role, group, related flag),
           exclusion.tsv (literal reasons plus ani95_rev), lineages.json (whole panel),
           targets.txt, truth/pairs.tsv.gz, truth/fragments.tsv, and the fake run directory run/
           (run.json, inputs/assembly.fa, inputs/reads_{1,2}.fq.gz,
           recruit/contig_assignments.tsv, recruit/read_assignments.parquet,
           fragments/routing.tsv). A full (non-pilot) prepare refuses unless
           PREREGISTRATION.json exists and matches (README section 2, A6).
  preregister  validation/cluster_sim/PREREGISTRATION.json (prereg.py); --supersede keeps the
           old record in PREREGISTRATION_HISTORY.jsonl. Running it is the sign-off.
  cluster  run/clusters/ through mag_pipeline.cluster.run (the production code path) with the
           explicit targets and lineages; --build also builds the cluster genomes (genome cache
           under W/cache unless --shared-genome-cache).
  score    score.json, REPORT.md (score.py); a full run also appends its verdict to
           validation/cluster_sim/VERDICTS.jsonl, and a passing one that matches the record
           writes validation/cluster_sim/CALIBRATION.json.
  tune     W/tune/<rule>/<seed>/{clusters.tsv, fragment_clusters.parquet, summary.json,
           score.json, REPORT.md, run.json} and W/tune/{results.json, results.tsv, cells.tsv}
           (tune designs only, prepared under the current TUNING.md and tune.py; never a
           verdict, never CALIBRATION.json); results.json records the code it ran.
  tune-select  the decision JSON (tune.py: TUNING.md section 4) with the sha256 of TUNING.md,
           tune.py, the code every design was tuned with (the same for all three and the
           current files) and every results.json; preregister binds it (README section 2,
           A7 (ii)) and refuses unless the code is unchanged up to cluster.DEFAULT_RULE.
"""
from __future__ import annotations

import argparse
import collections
import hashlib
import itertools
import json
import math
import os
import shutil
import subprocess
import sys
import time
import types
import zlib

import numpy as np

from mag_pipeline import cluster as CL
from mag_pipeline import common as C
from mag_pipeline import fragsearch as F
from mag_pipeline.validation.cluster_sim import prereg as PR
from mag_pipeline.validation.cluster_sim import simulate as SIM
from mag_pipeline.validation.length_study import scorer as S
from mag_pipeline.validation.length_study import study as ST

HERE = os.path.dirname(os.path.abspath(__file__))
SEED_KEY = "clustersim-v1"
SAMPLE = "sim"
#: the criterion as fixed at 14:07 CST (README section 2 before A1-A6); still computed and
#: reported by score.py, never gating a run prepared under CRITERION
CRITERION_V1 = dict(
    fixed="2026-12-03 14:07 CST, before any simulation was run",
    C1="paired conditional gene-capture F1 (representative-cluster consensus - V4 exclude_0.987, "
       "d100 union) over sources where both answered: scorer.paired_stats n >= 10 and holds "
       "(95% bootstrap CI of the mean difference above -0.02; B 2000, seed 1729)",
    C2="fragment-weighted purity of the clusters with a consensus genome >= 0.80",
    C3="adjusted Rand index over clustered fragments >= 0.50",
    min_pairs=10, margin=S.MARGIN, purity_min=0.80, ari_min=0.50)
#: the amended criterion (README section 2, A1-A6): fixed after the pilot and the reviewers'
#: findings and before any full-run simulation; thresholds unchanged except C1's min_pairs
#: (10 -> 20); design grounds in the README. Since A7 it is computed and reported (score.json
#: verdicts.v2), never gating a run prepared under CRITERION (version 3).
CRITERION_V2 = dict(
    version=2,
    amended="2026-12-03 17:33 CST, after the pilot (14:46-14:49 CST) and the reviewers' findings, "
            "before any full-run simulation; design grounds in README section 2 (A1-A6); C1's "
            "min_pairs changes from 10 to 20",
    gate_kinds=["read_pair"],
    C1="related stratum (sources with an 80-95% ANI, AF_query >= 15 relative among the targets, "
       "fixed at prepare): paired conditional gene-capture F1, representative-cluster consensus "
       "- V4 exclude_0.987 (d100 union), over read pairs; a source answers only when it holds a "
       "strict majority (> 0.5) of its representative cluster's read pairs and the cell is ok; "
       "scorer.paired_stats with min_pairs 20, B 2000, seed 1729: n >= 20 and the 95% CI of the "
       "mean difference above -0.02",
    C2="fragment-weighted purity of the clusters with a consensus genome, read pairs, >= 0.80",
    C3="adjusted Rand index over clustered read pairs >= 0.50",
    C4="confusable stratum: a group is separated when each member with clustered read pairs has "
       "more than half of them in clusters it leads (plurality source) and at least 2 members "
       "have clustered read pairs; >= 80% of the evaluable groups are separated, with >= 5 "
       "evaluable groups",
    tier="not certified: tier calibration is reported (score.json tier_calibration), never "
         "gating; CALIBRATION.json says tier not_certified",
    majority=0.5, min_pairs=20, margin=S.MARGIN, B=S.B_BOOT, seed=S.SEED, purity_min=0.80,
    ari_min=0.50, sep_share=0.5, sep_groups_frac=0.80, sep_groups_min=5,
    original=CRITERION_V1)
#: the criterion in force (README section 2, A7, 2026-12-03 CST, before any full-run simulation
#: and before the sign-off): C1, C2 and C3 of version 2 gate, unchanged; C4 is computed with
#: version 2's thresholds and reported, never gating; version 2 (C1-C4) and version 1 are
#: computed and reported beside it (score.json verdicts). Design grounds in the README (A7 (i)).
CRITERION = dict(
    {k: v for k, v in CRITERION_V2.items() if k not in ("version", "C4")},
    version=3,
    amended_a7="2026-12-03 7:54 PM CST (README section 2, A7), before any full-run simulation "
               "and before the sign-off: C4 becomes a reported diagnostic, not gating (the "
               "full plan's confusable members share their nearest targets, groups_nearest.tsv); "
               "the step-8 clustering rule is chosen on the tune designs by TUNING.md's rule and "
               "bound by cluster.rule_binding(); A5 updated (length study done, reads not routed "
               "in step 7)",
    gating=["C1", "C2", "C3"], reported=["C4"],
    C4="reported, not gating (A7): " + CRITERION_V2["C4"],
    PASS="C1, C2 and C3 hold (C4 reported)",
    v2_PASS="C1, C2, C3 and C4 hold (17:33 amendment; computed and reported)")
#: strata of the amended design (README section 1, A2); the related flag and groups are
#: fixed at prepare from hits_n500 and the final targets, never from outputs
STRATA = dict(related_ani=[80.0, 95.0], related_af_query=15.0, related_min=2, group_rank="Genus",
              group_min=2, group_max=3, ani95_rev=ST.TAU_ANI)
PILOT = dict(n_sources=8, n_related=0, n_groups=0, n_pairs=50_000, n_frags=2_000,
             max_target_bp=0.4e9, nbrs=5, max_source_bp=6.0e6, n_isolated=1)
FULL = dict(n_sources=60, n_related=40, n_groups=8, n_pairs=2_000_000, n_frags=20_000)
#: the tuning designs (TUNING.md section 2): the full design's strata machinery scaled down, on
#: sources disjoint from the full plan (its sources, exclusion union and protected relatives)
#: and from the earlier tune designs; targets = every relative of the design's sources plus a
#: phylum-stratified sample of the rest up to target_gbp
TUNE_DESIGNS = (1, 2, 3)
TUNE_TARGET_GBP = 6.0
TUNE = dict(n_sources=20, n_related=12, n_groups=3, n_pairs=300_000, n_frags=3_000,
            target_gbp=TUNE_TARGET_GBP)
#: the harness pilot of a tune design (--tune I --pilot; correctness only, TUNING.md section 2)
TUNE_PILOT = dict(n_sources=6, n_related=3, n_groups=1, n_pairs=50_000, n_frags=500,
                  target_gbp=0.4, max_source_bp=6.0e6)
TUNING_MD = os.path.join(HERE, "TUNING.md")
#: the rule `sim cluster --stop-after ani` runs the ani stage under when none is given (the ani
#: stage's settings do not include the rule: one skani table serves every nbhd rule)
ANI_STAGE_RULE = "nbhd-pre-85"
SIGMA = 1.5
SOURCE_COLS = ("gid", "role", "group", "related", "n_rel_targets", "phylum", "genus", "family",
               "species", "genome_bp", "abundance", "weight", "n_pairs", "n_fragments",
               "n_nbrs_80_95", "n_excluded", "v4_outcome", "v4_f1", "v4_truth_size")
PAIR_TRUTH_COLS = ("ordinal", "src", "contig", "start", "insert", "strand")
FRAG_TRUTH_COLS = ("fragment", "src", "contig", "start", "end", "L", "strand")
CA_COLS = ("contig", "length", "mag", "identity", "aln_frac", "runner_up_identity", "tnf_z",
           "cov_z", "status", "reason")
RT_COLS = ("fragment", "length", "engine", "resolved", "tier", "n_selected", "genome_key",
           "route", "reason")


def wpath(work, *parts):
    return os.path.join(work, *parts)


def crc(*parts):
    return zlib.crc32("|".join(map(str, parts)).encode())


# ================================================================================= sources
def neighbours(n500, g, sizes, lo=STRATA["related_ani"][0], hi=STRATA["related_ani"][1],
               af=STRATA["related_af_query"]):
    """Panel neighbours of g at lo <= ANI < hi with AF_query >= af, best first."""
    return [r for r in sorted(n500.get(g, []), key=lambda r: (-r[1], r[0]))
            if r[0] != g and lo <= r[1] < hi and r[2] >= af and r[0] in sizes]


def read_rev95(n500, tau=ST.TAU_ANI):
    """{ref: [(query, ani, af_query, af_ref)]}: the hits_n500 c100 rows at ANI >= tau indexed
    by reference, i.e. the direction study.exclusion_table does not read (README section 1, A1)."""
    rev = collections.defaultdict(list)
    for q, rows in n500.items():
        for ref, ani, afq, afr in rows:
            if ref != q and ani >= tau:
                rev[ref].append((q, ani, afq, afr))
    return rev


def exclusion_rows(srcs, n500, rev95, lineages, panel_set):
    """cluster_sim's physical exclusion (README section 1): the rows of study.exclusion_table
    that carry a literal reason (self, ani95, species, taxid), with only those reasons kept (its
    'genus' and 'v4' rows widen the length study's variants and are not applied here), plus
    'ani95_rev': a panel genome whose own c100 row against the source has ANI >= 95, any AF
    (A1). A reverse-only row carries that row's ANI, af_query = the source's AF and af_ref = the
    genome's AF."""
    rows = []
    for r in ST.exclusion_table(srcs, n500, lineages, panel_set):
        lit = [x for x in r["reasons"] if x in ST.LITERAL_REASONS]
        if lit:
            rows.append(dict(r, reasons=lit))
    by_src = collections.defaultdict(list)
    for r in rows:
        by_src[r["src"]].append(r)
    out = []
    for s in sorted(srcs):
        cur = by_src.get(s, [])
        have = {r["gid"]: r for r in cur}
        for q, ani, afq, afr in sorted(rev95.get(s, ()), key=lambda r: (-r[1], r[0])):
            if q == s or q not in panel_set:
                continue
            r = have.get(q)
            if r is None:
                r = dict(src=s, gid=q, reasons=[], ani=ani, af_query=afr, af_ref=afq,
                         v4_identity=None)
                have[q] = r
                cur.append(r)
            if "ani95_rev" not in r["reasons"]:
                r["reasons"].append("ani95_rev")
        out += cur
    return out


class Selector:
    """Sequential source picking under the physical exclusion. excl(g) is the gid set of
    exclusion_rows([g]) (computed directly; prepare asserts equality for every chosen source).
    A candidate conflicts when it is picked or excluded by a pick, when it excludes a pick (same
    species, ANI >= 95 either way), or when its exclusion would remove a protected genome (a
    relative that a related or confusable source was chosen for)."""

    def __init__(self, n500, rev95, lineages, panel_set, sizes):
        self.n500, self.rev95, self.lineages = n500, rev95, lineages
        self.panel_set, self.sizes = panel_set, sizes
        self.by_sp, self.by_tid = collections.defaultdict(set), collections.defaultdict(set)
        for g in panel_set:
            sp = (lineages.get(g) or {}).get("Species")
            if sp:
                self.by_sp[sp].add(g)
            self.by_tid[F.taxon_of(g)].add(g)
        self.picked, self.union, self.protected = [], set(), set()
        self._excl = {}

    def excl(self, g):
        if g not in self._excl:
            e = {g}
            for ref, ani, _afq, _afr in self.n500.get(g, ()):
                if ref != g and ani >= ST.TAU_ANI and ref in self.panel_set:
                    e.add(ref)
            sp = (self.lineages.get(g) or {}).get("Species")
            if sp:
                e |= self.by_sp[sp]
            e |= self.by_tid[F.taxon_of(g)]
            for q, _ani, _afq, _afr in self.rev95.get(g, ()):
                if q in self.panel_set:
                    e.add(q)
            self._excl[g] = e
        return self._excl[g]

    def conflict(self, g):
        eg = self.excl(g)
        return (g in self.union or any(h in eg for h in self.picked)
                or bool(eg & self.protected))

    def relatives(self, g, extra_excluded=()):
        """g's 80-95% ANI neighbours (AF_query >= 15) that no pick, g itself or extra_excluded
        excludes and that are not sources."""
        eg = self.excl(g)
        return [r[0] for r in neighbours(self.n500, g, self.sizes)
                if r[0] not in self.union and r[0] not in eg and r[0] not in extra_excluded
                and r[0] not in self.picked]

    def add(self, g, protect=()):
        self.picked.append(g)
        self.union |= self.excl(g)
        self.protected |= set(protect)


def choose_pilot_sources(eligible, phylum_of, sel, *, n, n_isolated, max_source_bp, seed_key):
    """Round-robin over phyla (largest first): n - n_isolated sources with >= 2 neighbours at
    80-95% ANI (AF >= 15) and n_isolated without one, <= max_source_bp, distinct species, none
    in another's exclusion set. Returns the sources (sel holds their exclusion sets)."""
    byp = collections.defaultdict(list)
    for g in eligible:
        if sel.sizes.get(g, 9e12) <= max_source_bp:
            byp[phylum_of(g) or "unknown"].append(g)
    for p in byp:
        byp[p].sort(key=lambda g: crc(seed_key, "pilot", g))
    phyla = sorted(byp, key=lambda p: (-len(byp[p]), p))
    picked = []
    want_iso = n_isolated
    pi = 0
    while len(picked) < n and pi < 50 * n:
        p = phyla[pi % len(phyla)]
        pi += 1
        iso_turn = len(picked) >= n - want_iso
        for g in byp[p]:
            if g in picked:
                continue
            k = len(neighbours(sel.n500, g, sel.sizes))
            if (iso_turn and k != 0) or (not iso_turn and k < 2):
                continue
            if sel.conflict(g):
                continue
            picked.append(g)
            sel.add(g)
            break
    return sorted(picked)


def choose_full_sources(eligible, phylum_of, sel, *, n, seed_key):
    """The breadth stratum: the length study's phylum-stratified sample
    (study.stratified_sample, own seed key); a pick that conflicts with an earlier one (same
    species, or in its exclusion set) is replaced by the next CRC-ordered genome of its
    phylum."""
    first, alloc = ST.stratified_sample(eligible, phylum_of, n, seed_key)
    byp = collections.defaultdict(list)
    for g in eligible:
        byp[phylum_of(g) or "unknown"].append(g)
    for p in byp:
        byp[p].sort(key=lambda g: crc(seed_key, g))
    picked = []
    for g in first:
        cand = [g] + [h for h in byp[phylum_of(g) or "unknown"] if h not in first]
        for h in cand:
            if h in picked or sel.conflict(h):
                continue
            picked.append(h)
            sel.add(h)
            break
    return sorted(picked), alloc


def group_shared(sel, members):
    """{'a|b': shared relatives} for every pair of a candidate group, after the group's own
    exclusions; None when two members exclude each other."""
    eg = set().union(*(sel.excl(m) for m in members))
    rel = {m: set(sel.relatives(m, extra_excluded=eg)) - set(members) for m in members}
    out = {}
    for x, y in itertools.combinations(members, 2):
        if x in sel.excl(y) or y in sel.excl(x):
            return None
        out[f"{x}|{y}"] = sorted(rel[x] & rel[y])
    return out


def choose_groups(eligible, sel, lineages, *, n_groups, group_max, seed_key, rank="Genus",
                  max_source_bp=None):
    """The confusable stratum (README section 1, A2): groups of 2..group_max sources of one
    genus, of distinct species, at ANI < 95 to each other (neither in the other's exclusion
    set) and with every pair sharing at least one 80-95% ANI (AF_query >= 15) relative among
    the targets. Genera and members are taken in CRC order of the seed key; nothing about
    clustering is consulted. Members are added greedily; a group's shared relatives and the
    members' relatives are protected from later picks."""
    if n_groups <= 0:
        return []
    by = collections.defaultdict(list)
    for g in eligible:
        G = (lineages.get(g) or {}).get(rank)
        if G and (max_source_bp is None or sel.sizes.get(g, 9e12) <= max_source_bp):
            by[G].append(g)
    groups = []
    for G in sorted(by, key=lambda x: crc(seed_key, "confusable", x)):
        if len(groups) >= n_groups:
            break
        group = []
        for g in sorted(by[G], key=lambda h: crc(seed_key, "confusable", G, h)):
            if len(group) >= group_max:
                break
            if sel.conflict(g) or not sel.relatives(g):
                continue
            sh = group_shared(sel, group + [g])
            if sh is not None and all(sh.values()):
                group.append(g)
        if len(group) < 2:
            continue
        sh = group_shared(sel, group)
        eg = set().union(*(sel.excl(m) for m in group))
        keep = set().union(*map(set, sh.values()))
        for m in group:
            keep |= set(sel.relatives(m, extra_excluded=eg)) - set(group)
        for m in group:
            sel.add(m, protect=keep)
        groups.append(dict(id=f"g{len(groups) + 1}", rank=rank, taxon=G, members=sorted(group),
                           shared=sh))
    return groups


def choose_related(eligible, phylum_of, sel, *, n, seed_key, min_rel, max_source_bp=None):
    """The related stratum (A2): a phylum-stratified sample (study.stratified_sample, seed key
    '<key>|related') of eligible genomes with >= min_rel relatives (80-95% ANI, AF_query >= 15)
    that no earlier pick excludes; conflicts are replaced by the next CRC-ordered candidate of
    the phylum, as in choose_full_sources. Each pick's relatives are protected."""
    if n <= 0:
        return [], {}
    cands = [g for g in eligible
             if (max_source_bp is None or sel.sizes.get(g, 9e12) <= max_source_bp)
             and not sel.conflict(g) and len(sel.relatives(g)) >= min_rel]
    if not cands:
        return [], {}
    first, alloc = ST.stratified_sample(cands, phylum_of, n, f"{seed_key}|related")
    byp = collections.defaultdict(list)
    for g in cands:
        byp[phylum_of(g) or "unknown"].append(g)
    for p in byp:
        byp[p].sort(key=lambda g: crc(seed_key, "related", g))
    picked = []
    for g in first:
        for h in [g] + [x for x in byp[phylum_of(g) or "unknown"] if x not in first]:
            if h in sel.picked or sel.conflict(h):
                continue
            rel = sel.relatives(h)
            if len(rel) < min_rel:
                continue
            picked.append(h)
            sel.add(h, protect=rel)
            break
    return sorted(picked), alloc


# ================================================================================= prepare
SIZE_KEYS = ("n_sources", "n_related", "n_groups", "n_pairs", "n_frags")
GROUPS_NEAREST_COLS = ("group", "taxon", "valid", "member", "species", "n_target_rows",
                       "nearest", "nearest_species", "ani", "af_query", "af_ref",
                       "nearest_af15", "nearest_af15_species", "ani_af15", "af_query_af15",
                       "af_ref_af15", "n_members_same_nearest", "n_members_same_nearest_af15")


def tune_seed_key(i, pilot=False):
    """Seed key of tune design i (TUNING.md section 2); the harness pilot adds '|pilot'."""
    return f"{SEED_KEY}|tune|{int(i)}" + ("|pilot" if pilot else "")


def kind_of(a):
    """'tune', 'pilot' or 'full' for prepare's arguments (a tune pilot is 'tune')."""
    return "tune" if getattr(a, "tune", None) else "pilot" if a.pilot else "full"


def sizes_for(a):
    if getattr(a, "tune", None):
        over = [k for k in SIZE_KEYS if getattr(a, k, None) is not None]
        if over:
            raise SystemExit("--tune fixes the design's sizes (TUNING.md section 2): drop "
                             + ", ".join("--" + k.replace("_", "-") for k in over))
        return dict(TUNE_PILOT if a.pilot else TUNE)
    P = dict(PILOT if a.pilot else FULL)
    for k in SIZE_KEYS:
        if getattr(a, k, None) is not None:
            P[k] = getattr(a, k)
    return P


def tune_stamps():
    """What `prepare --tune` stamps into config.json `tune` before any tuning data exist: the
    path and sha256 of TUNING.md (TUNING.md section 2) and of tune.py (since the W6c-A review,
    2026-12-03 about 10:15 PM CST: the code that applies the selection rule is frozen with the
    design; `sim tune` and tune-select refuse a design prepared under another tune.py).
    SystemExit without TUNING.md."""
    from mag_pipeline.validation.cluster_sim import tune as T
    if not os.path.isfile(TUNING_MD):
        raise SystemExit(f"{TUNING_MD} missing: the tuning study's rule must be fixed before "
                         f"any tuning design is prepared")
    return dict(tuning_md=TUNING_MD, tuning_md_sha256=C.sha256_file(TUNING_MD),
                tune_py=T.TUNE_PY, tune_py_sha256=T.tune_py_sha256())


def check_tune_stamps(tun):
    """SystemExit unless a tune design (config.json `tune`) was prepared under the current
    TUNING.md and tune.py (tune_stamps); a change of either after the prepare voids it."""
    from mag_pipeline.validation.cluster_sim import tune as T
    for what, stamp, now in (("TUNING.md", tun.get("tuning_md_sha256"), T.tuning_sha256()),
                             ("tune.py", tun.get("tune_py_sha256"), T.tune_py_sha256())):
        if stamp != now:
            raise SystemExit(f"{what} changed since tune{tun.get('index')} was prepared, or the "
                             f"design was prepared before {what} was stamped "
                             f"({str(stamp)[:12]} != {now[:12]}): the design is void")


def seed_key_of(a):
    """The design's seed key; a tune design's is fixed (TUNING.md section 2)."""
    if getattr(a, "tune", None):
        if a.seed_key != SEED_KEY:
            raise SystemExit("--tune fixes the seed key ('clustersim-v1|tune|I'): drop --seed-key")
        return tune_seed_key(a.tune, a.pilot)
    return a.seed_key


def simulator_constants():
    return dict(read_len=SIM.READ_LEN, insert_mean=SIM.INSERT_MEAN, insert_sd=SIM.INSERT_SD,
                insert_min=SIM.INSERT_MIN, sub_rate=SIM.SUB_RATE, frag_min=SIM.FRAG_MIN,
                frag_max=SIM.FRAG_MAX)


def design_of(a, P, key=None):
    return PR.design_entry(criterion=CRITERION, sizes=P, strata=STRATA,
                           seed_key=key or a.seed_key, sigma=a.sigma, sample=SAMPLE,
                           simulator=simulator_constants())


def input_paths(a):
    return dict(v4_cells=a.v4_cells, truth=a.truth, pgfams=a.pgfams,
                contig_counts=a.contig_counts, hits_n500=a.hits_n500, contigs=a.contigs)


def preregistration_check(a, P, inputs):
    """None for a pilot or a tune design (TUNING.md: tune designs need no record). For a full
    design: the record's path, sha256 and the differences of this prepare from it; a real
    (non --plan-only) prepare refuses on a missing record or any difference (README section 2,
    A6)."""
    if a.pilot or getattr(a, "tune", None):
        return None
    path = os.path.abspath(a.prereg)
    rec = PR.load_record(path)
    if rec is None:
        if not a.plan_only:
            raise SystemExit(f"no pre-registration record {path}: the full design is not signed "
                             f"off; run `sim preregister` first (README section 2, A6)")
        return dict(path=path, sha256=None, matches=False, differences=["no record"])
    bad = PR.check_against(rec, design=design_of(a, P), inputs=inputs)
    if bad and not a.plan_only:
        raise SystemExit(f"{path}: this prepare differs from the pre-registration in {len(bad)} "
                         f"place(s): " + "; ".join(bad[:12]))
    return dict(path=path, sha256=PR.record_sha256(path), created=rec.get("created"),
                matches=not bad, differences=bad[:50])


def cmd_preregister(a):
    """Write the pre-registration record of the full design (FULL, STRATA, CRITERION, seed key,
    sigma, input stamps, code, the tune decision). Running it is the sign-off (README section 2,
    A6, A7). It refuses while README section 2 holds the A7 (ii) placeholder, and unless the tune
    decision (sim tune-select; --tune-decision) is bindable, was made under the current
    TUNING.md and tune.py, and chose cluster.DEFAULT_RULE, and (W6c-A review) unless its designs
    were tuned with the current code (tune.CODE_KEYS; cluster.py up to its DEFAULT_RULE line)."""
    from mag_pipeline.validation.cluster_sim import tune as T
    a.pilot, a.tune = False, None
    P = sizes_for(a)
    if P != FULL:
        raise SystemExit("preregister records sim.FULL; size overrides are not registrable")
    try:
        tuning = PR.tuning_entry(os.path.abspath(a.tune_decision))
    except FileNotFoundError:
        raise SystemExit(f"no tune decision {a.tune_decision}: run `sim tune-select` on the three "
                         f"tune designs first (README A7 (ii), TUNING.md)") from None
    now = T.code_now()
    why = PR.tuning_problems(tuning, default_rule=CL.DEFAULT_RULE,
                             readme_rule=PR.readme_chosen_rule(PR.README),
                             tuning_md_sha256=T.tuning_sha256(),
                             tune_py_sha256=T.tune_py_sha256(),
                             code={k: now[k] for k in T.CODE_KEYS})
    if why:
        raise SystemExit("cannot pre-register: " + "; ".join(why))
    rec = PR.build_record(design=design_of(a, P), inputs=PR.inputs_entry(input_paths(a)),
                          tuning=tuning)
    path = PR.write_record(rec, os.path.abspath(a.record), supersede=a.supersede)
    C.log(f"pre-registered the full design in {path} (sha256 {PR.record_sha256(path)[:12]}; "
          f"clustering rule {tuning['chosen']})", "clustersim")


def load_inputs(a):
    """The panel tables every design is chosen from (README section 1): V4 cells, lineages, the
    panel genome list, hits_n500 c100 rows (and their reverse ANI >= 95 index), contig sizes,
    and the eligible sources (scorable V4 cell, in the panel and in the PGFam index)."""
    v4 = S.load_v4_cells(a.v4_cells)
    truth_lin = ST.load_truth_lineages(a.truth)
    panel = sorted(C.fasta_stem(p) for p in C.list_fastas(a.contigs))
    panel_set = set(panel)
    pg_keys = S.panel_index_keys(a.pgfams)
    eligible = sorted(g for g, c in v4.items() if c["outcome"] in S.POP_OUTCOMES
                      and g in panel_set and g in pg_keys)
    lineages = ST.resolve_lineages(panel, truth_lin)
    n500 = ST.read_n500_c100(a.hits_n500)
    inp = types.SimpleNamespace(
        v4=v4, panel=panel, panel_set=panel_set, eligible=eligible, lineages=lineages,
        unresolved=[g for g in panel if not (lineages.get(g) or {}).get("Species")],
        n500=n500, rev95=read_rev95(n500), sizes=ST.contig_bp(a.contig_counts))
    inp.phylum_of = lambda g: (lineages.get(g) or {}).get("Phylum")
    return inp


def select_design(inp, P, *, kind, seed_key, exclude=frozenset()):
    """The sources of one design (README section 1, A2), through one Selector: base (pilot:
    choose_pilot_sources; full and tune: choose_full_sources), the base sources' relatives
    protected, the confusable groups, the related stratum. exclude: genomes that may not be
    sources (a tune design: tune_ineligible). Sources above P['max_source_bp'] are skipped
    (pilots). Returns a namespace (sel, base, alloc, groups, related, alloc_rel, role,
    sources)."""
    sel = Selector(inp.n500, inp.rev95, inp.lineages, inp.panel_set, inp.sizes)
    eligible = [g for g in inp.eligible if g not in exclude] if exclude else inp.eligible
    msb = P.get("max_source_bp") if kind != "full" else None
    if kind == "pilot":
        base = choose_pilot_sources(eligible, inp.phylum_of, sel, n=P["n_sources"],
                                    n_isolated=P["n_isolated"], max_source_bp=msb,
                                    seed_key=seed_key)
        alloc = {}
    else:
        el = eligible if msb is None else [g for g in eligible
                                           if inp.sizes.get(g, 9e12) <= msb]
        base, alloc = choose_full_sources(el, inp.phylum_of, sel, n=P["n_sources"],
                                          seed_key=seed_key)
    for s in base:                       # keep the base sources' relatives among the targets
        sel.protected |= set(sel.relatives(s))
    groups = choose_groups(eligible, sel, inp.lineages, n_groups=P.get("n_groups", 0),
                           group_max=STRATA["group_max"], seed_key=seed_key,
                           rank=STRATA["group_rank"], max_source_bp=msb)
    related, alloc_rel = choose_related(eligible, inp.phylum_of, sel, n=P.get("n_related", 0),
                                        seed_key=seed_key, min_rel=STRATA["related_min"],
                                        max_source_bp=msb)
    role = {s: "base" for s in base}
    role.update({m: "confusable" for grp in groups for m in grp["members"]})
    role.update({s: "related" for s in related})
    sources = sorted(role)
    if len(sources) != len(sel.picked):
        raise AssertionError("a source was picked twice")
    return types.SimpleNamespace(sel=sel, base=base, alloc=alloc, groups=groups, related=related,
                                 alloc_rel=alloc_rel, role=role, sources=sources)


def _gid_digest(gids):
    return hashlib.sha256("\n".join(sorted(gids)).encode()).hexdigest()


def tune_ineligible(inp, index):
    """Genomes that may not be sources of tune design `index` (TUNING.md section 2): the full
    plan's sources, its exclusion union and the relatives it protects, recomputed from SEED_KEY,
    FULL and STRATA (no stored plan is read), plus the sources of the tune designs before
    `index` (recomputed the same way, each excluding the ones before it). Returns (set,
    record of the counts and digests)."""
    full = select_design(inp, dict(FULL), kind="full", seed_key=SEED_KEY)
    e_full = set().union(*(full.sel.excl(s) for s in full.sources))
    prot = set(full.sel.protected)
    inel = set(full.sources) | e_full | prot
    elig = set(inp.eligible)
    rec = dict(full_plan=dict(seed_key=SEED_KEY, sizes=FULL, n_sources=len(full.sources),
                              roles=dict(collections.Counter(full.role.values())),
                              n_groups=len(full.groups), sources_sha256=_gid_digest(full.sources)),
               full_sources=len(full.sources), full_exclusion_union=len(e_full),
               full_protected=len(prot), full_ineligible=len(inel),
               full_ineligible_among_eligible=len(inel & elig))
    earlier = {}
    for j in range(1, int(index)):
        prev = set().union(*map(set, earlier.values())) if earlier else set()
        earlier[j] = select_design(inp, dict(TUNE), kind="tune", seed_key=tune_seed_key(j),
                                   exclude=inel | prev).sources
    prev = set().union(*map(set, earlier.values())) if earlier else set()
    total = inel | prev
    rec.update(earlier_tune_sources={str(j): len(v) for j, v in earlier.items()},
               earlier_tune_sources_sha256={str(j): _gid_digest(v) for j, v in earlier.items()},
               n_ineligible=len(total), n_eligible=len(elig),
               n_eligible_left=len(elig - total))
    return total, rec


def stratified_fill(gids, stratum_of, sizes, budget_bp, seed_key):
    """The phylum-stratified sample of gids (study.stratified_sample with seed_key) with the
    largest n whose total size is <= budget_bp (TUNING.md section 2). The allocation is
    evaluated for every n with study.stratified_sample's largest-remainder rule (the totals are
    not monotone in n); the chosen n is then drawn by study.stratified_sample itself. Returns
    (sample, n, allocation, bp)."""
    gids = sorted(gids)
    if budget_bp <= 0 or not gids:
        return [], 0, {}, 0
    groups = collections.defaultdict(list)
    for g in gids:
        groups[stratum_of(g) or "unknown"].append(g)
    order = {p: sorted(v, key=lambda g: zlib.crc32(f"{seed_key}|{g}".encode()))
             for p, v in groups.items()}
    cum = {p: np.concatenate([[0], np.cumsum([int(sizes[g]) for g in v], dtype=np.int64)])
           for p, v in order.items()}
    N = len(gids)

    def total(n):
        quota = {p: n * len(v) / N for p, v in groups.items()}
        al = {p: int(math.floor(q)) for p, q in quota.items()}
        rest = n - sum(al.values())
        for p in sorted(groups, key=lambda p: (-(quota[p] - al[p]), -len(groups[p]), p))[:rest]:
            al[p] += 1
        return sum(int(cum[p][k]) for p, k in al.items())
    best = max((n for n in range(N + 1) if total(n) <= budget_bp), default=0)
    sample, alloc = ST.stratified_sample(gids, stratum_of, best, seed_key)
    bp = int(sum(int(sizes[g]) for g in sample))
    if bp != total(best):
        raise AssertionError("stratified_fill's allocation differs from study.stratified_sample")
    return sample, best, alloc, bp


def tune_targets(inp, sources, groups, E, P, seed_key, *, pilot):
    """Targets of a tune design (TUNING.md section 2), the candidates (panel genomes with a
    size) minus the exclusion union E: every relative of the sources (80 <= ANI < 95,
    AF_query >= 15) plus stratified_fill of the others up to P['target_gbp'] in total (seed key
    '<design key>|targets'). Pilot: the groups' shared relatives (2 per pair), then the sources'
    relatives round-robin by ANI rank, while they fit, then the fill. Returns (targets,
    record)."""
    budget = float(P["target_gbp"]) * 1e9
    cand = [g for g in inp.panel if g in inp.sizes and g not in E]
    ranked = {s: [r[0] for r in neighbours(inp.n500, s, inp.sizes) if r[0] not in E]
              for s in sources}
    if pilot:
        chosen, bp = [], 0
        for g in [g for grp in groups for sh in grp["shared"].values() for g in sh[:2]] + [
                ranked[s][k] for k in range(max(map(len, ranked.values()), default=0))
                for s in sources if k < len(ranked[s])]:
            if g in E or g in chosen or g not in inp.sizes or bp + inp.sizes[g] > budget:
                continue
            chosen.append(g)
            bp += inp.sizes[g]
        rels = chosen
    else:
        rels = sorted({g for v in ranked.values() for g in v})
    rel_bp = int(sum(inp.sizes[g] for g in rels))
    rset = set(rels)
    others = [g for g in cand if g not in rset]
    sample, n, alloc, sbp = stratified_fill(others, inp.phylum_of, inp.sizes, budget - rel_bp,
                                            f"{seed_key}|targets")
    targets = sorted(rset | set(sample))
    n_rel_all = len({g for v in ranked.values() for g in v})
    return targets, dict(
        budget_gbp=float(P["target_gbp"]), n_relatives=len(rels), n_relatives_all=n_rel_all,
        relatives_bp=rel_bp, relatives_over_budget=bool(rel_bp > budget), n_sample=len(sample),
        sample_n=n, sample_bp=sbp, sample_seed_key=f"{seed_key}|targets",
        n_others=len(others), allocation=alloc, target_bp=rel_bp + sbp,
        note=("pilot: relatives taken while they fit (groups' shared first, then round-robin by "
              "ANI rank)" if pilot else "every relative kept")
             + ("; the relatives alone exceed the budget: no sample" if rel_bp > budget else ""))


def groups_nearest(groups, n500, tset, lineages):
    """Each confusable member's nearest target (README A7 (i)): its hits_n500 c100 rows against
    the targets, nearest = highest ANI (ties: higher AF_query, then gid), any AF; and the
    nearest among rows with AF_query >= 15 (the relative rule's AF). n_members_same_nearest
    counts the group's members (itself included) whose nearest is the same genome."""
    rows = []
    afmin = STRATA["related_af_query"]
    for grp in groups:
        best, best15 = {}, {}
        for m in grp["members"]:
            rr = sorted((r for r in n500.get(m, ()) if r[0] != m and r[0] in tset),
                        key=lambda r: (-r[1], -r[2], r[0]))
            best[m] = (rr[0] if rr else None, len(rr))
            r15 = [r for r in rr if r[2] >= afmin]
            best15[m] = r15[0] if r15 else None
        for m in grp["members"]:
            top, n = best[m]
            t15 = best15[m]
            sp = lambda g: (lineages.get(g) or {}).get("Species") if g else None  # noqa: E731
            rows.append(dict(
                group=grp["id"], taxon=grp.get("taxon"), valid=grp.get("valid"), member=m,
                species=sp(m), n_target_rows=n,
                nearest=top[0] if top else None, nearest_species=sp(top[0] if top else None),
                ani=top[1] if top else None, af_query=top[2] if top else None,
                af_ref=top[3] if top else None,
                nearest_af15=t15[0] if t15 else None,
                nearest_af15_species=sp(t15[0] if t15 else None),
                ani_af15=t15[1] if t15 else None, af_query_af15=t15[2] if t15 else None,
                af_ref_af15=t15[3] if t15 else None,
                n_members_same_nearest=sum(1 for x in grp["members"] if top and best[x][0]
                                           and best[x][0][0] == top[0]),
                n_members_same_nearest_af15=sum(1 for x in grp["members"] if t15 and best15[x]
                                                and best15[x][0] == t15[0])))
    return rows


def groups_nearest_summary(rows):
    """Per group: members, the most members sharing one nearest target (any AF; AF >= 15),
    the distinct nearest targets and the largest AF_query among them."""
    out = []
    for gid in sorted({r["group"] for r in rows}, key=lambda x: (len(x), x)):
        rr = [r for r in rows if r["group"] == gid]
        out.append(dict(
            group=gid, taxon=rr[0]["taxon"], n_members=len(rr),
            max_sharing_nearest=max(r["n_members_same_nearest"] for r in rr),
            distinct_nearest=sorted({r["nearest"] for r in rr if r["nearest"]}),
            max_af_query_nearest=max((r["af_query"] for r in rr if r["af_query"] is not None),
                                     default=None),
            max_sharing_nearest_af15=max(r["n_members_same_nearest_af15"] for r in rr),
            distinct_nearest_af15=sorted({r["nearest_af15"] for r in rr if r["nearest_af15"]})))
    return out


def cmd_prepare(a):
    work = os.path.abspath(a.work)
    os.makedirs(work, exist_ok=True)
    t0 = time.time()
    kind = kind_of(a)
    P = sizes_for(a)
    key = seed_key_of(a)
    stamps = tune_stamps() if kind == "tune" else None
    # README sections 1-2 as this prepare saw them (review W6c-A: a dated trail of their text's
    # sha256, which the pre-registration hashes)
    readme_sha = PR.readme_sections()
    inputs = PR.inputs_entry(input_paths(a))
    prereg = preregistration_check(a, P, inputs)
    inp = load_inputs(a)
    v4, panel, sizes, n500, rev95 = inp.v4, inp.panel, inp.sizes, inp.n500, inp.rev95
    lineages, eligible, phylum_of = inp.lineages, inp.eligible, inp.phylum_of
    tune_rec, exclude = None, frozenset()
    if kind == "tune":
        exclude, tune_rec = tune_ineligible(inp, a.tune)
        tune_rec = dict(index=int(a.tune), pilot=bool(a.pilot), seed_key=key, **stamps,
                        sizes=P, ineligible=tune_rec)
    D = select_design(inp, P, kind=kind, seed_key=key, exclude=exclude)
    sel, alloc, groups = D.sel, D.alloc, D.groups
    alloc_rel, role, sources = D.alloc_rel, D.role, D.sources
    if exclude and set(sources) & set(exclude):
        raise AssertionError("a tune source is ineligible")
    phyla = sorted({phylum_of(g) or "unknown" for g in sources})
    if len(phyla) < 5:
        raise SystemExit(f"sources span {len(phyla)} phyla (< 5): {phyla}")
    ex_rows = exclusion_rows(sources, n500, rev95, lineages, inp.panel_set)
    by_src = collections.defaultdict(set)
    for r in ex_rows:
        by_src[r["src"]].add(r["gid"])
    for s in sources:
        if by_src[s] != sel.excl(s):
            raise AssertionError(f"{s}: Selector.excl differs from exclusion_rows")
    E = {r["gid"] for r in ex_rows}
    C.write_tsv(wpath(work, "exclusion.tsv"), ex_rows, ST.EXCL_COLS)
    # ---- targets
    target_rec = None
    if kind == "pilot":
        chosen, bp = [], 0

        def take(g):
            nonlocal bp
            if g in E or g in chosen or g not in sizes or bp + sizes[g] > P["max_target_bp"]:
                return
            chosen.append(g)
            bp += sizes[g]
        for grp in groups:                       # the groups' shared relatives first
            for sh in grp["shared"].values():
                for g in sh[:2]:
                    take(g)
        for s in sources:
            for r in neighbours(n500, s, sizes)[:P["nbrs"]]:
                take(r[0])
        bg = sorted((g for g in panel if g not in E and g not in chosen and g in sizes),
                    key=lambda g: crc(key, "background", g))
        for g in bg:
            if bp + sizes[g] > P["max_target_bp"]:
                continue
            chosen.append(g)
            bp += sizes[g]
            if bp > 0.97 * P["max_target_bp"]:
                break
        targets = sorted(chosen)
    elif kind == "tune":
        targets, target_rec = tune_targets(inp, sources, groups, E, P, key, pilot=a.pilot)
        tune_rec["targets"] = target_rec
    else:
        targets = sorted(g for g in panel if g not in E)
    assert not (set(targets) & E)
    tset = set(targets)
    tpaths = [os.path.join(a.contigs, g + ".fna") for g in targets]
    with C.atomic_open(wpath(work, "targets.txt")) as fh:
        for p in tpaths:
            fh.write(p + "\n")
    C.write_json(wpath(work, "lineages.json"), {g: lineages.get(g) or {} for g in panel})
    # ---- strata on the final targets (A2): fixed here, before anything is simulated
    rel_t = {s: [r[0] for r in neighbours(n500, s, sizes) if r[0] in tset] for s in sources}
    for grp in groups:
        sh = {f"{x}|{y}": sorted(set(rel_t[x]) & set(rel_t[y]))
              for x, y in itertools.combinations(grp["members"], 2)}
        grp.update(shared_in_targets=sh, valid=bool(sh) and all(sh.values()))
    group_of = {m: grp["id"] for grp in groups for m in grp["members"]}
    near_rows = groups_nearest(groups, n500, tset, lineages)
    near_sum = groups_nearest_summary(near_rows)
    if groups:
        C.write_tsv(wpath(work, "groups_nearest.tsv"), near_rows, GROUPS_NEAREST_COLS)
    # ---- abundance and counts
    rng = SIM.rng_for(key, "abundance")
    ab = np.exp(rng.normal(0.0, a.sigma, len(sources)))
    gbp = np.array([sizes[g] for g in sources], dtype=np.float64)
    wgt = ab * gbp / (ab * gbp).sum()
    n_pairs = rng.multinomial(P["n_pairs"], wgt)
    n_frags = rng.multinomial(P["n_frags"], wgt)
    rel_ok = [i for i, s in enumerate(sources) if rel_t[s] and v4[s]["outcome"] == "ok"]
    strata = dict(
        params=STRATA, roles=dict(collections.Counter(role.values())),
        related=[s for s in sources if rel_t[s]], n_related=sum(1 for s in sources if rel_t[s]),
        n_related_v4_ok=len(rel_ok), pairs_related_v4_ok=int(sum(n_pairs[i] for i in rel_ok)),
        pairs_share_not_related=float(sum(n_pairs[i] for i, s in enumerate(sources)
                                          if not rel_t[s]) / max(1, int(n_pairs.sum()))),
        groups=groups, n_groups_valid=sum(1 for grp in groups if grp["valid"]),
        allocation=dict(base=alloc, related=alloc_rel))
    exn = collections.Counter(r["src"] for r in ex_rows)
    extra = {}
    if kind == "tune":
        extra["tune"] = tune_rec
    if a.plan_only:
        plan_rows = [dict(gid=s, role=role[s], group=group_of.get(s, ""),
                          related=int(bool(rel_t[s])), n_rel_targets=len(rel_t[s]),
                          phylum=(lineages.get(s) or {}).get("Phylum"),
                          genus=(lineages.get(s) or {}).get("Genus"),
                          species=(lineages.get(s) or {}).get("Species"), genome_bp=int(gbp[i]),
                          weight=float(wgt[i]), n_pairs=int(n_pairs[i]),
                          n_fragments=int(n_frags[i]),
                          n_nbrs_80_95=len(neighbours(n500, s, sizes)), n_excluded=exn[s],
                          v4_outcome=v4[s]["outcome"]) for i, s in enumerate(sources)]
        C.write_tsv(wpath(work, "plan_sources.tsv"), plan_rows, tuple(plan_rows[0]))
        tbp = int(sum(sizes[g] for g in targets))
        C.write_json(wpath(work, "plan.json"), dict(
            created=C.now_ct(), pilot=a.pilot, design_kind=kind, seed_key=key, sizes=P,
            n_sources=len(sources), phyla=phyla, n_phyla=len(phyla), n_eligible=len(eligible),
            n_excluded=len(E), n_targets=len(targets), target_bp=tbp,
            n_index_parts_4G=math.ceil(tbp / 4e9), n_pairs=int(n_pairs.sum()),
            n_fragments=int(n_frags.sum()), max_pairs_one_source=int(n_pairs.max()),
            min_pairs_one_source=int(n_pairs.min()),
            sources_without_80_95_neighbour=sum(1 for r in plan_rows if not r["n_nbrs_80_95"]),
            strata={k: v for k, v in strata.items() if k != "related"},
            exclusion_reasons=dict(collections.Counter(x for r in ex_rows for x in r["reasons"])),
            groups_nearest=dict(summary=near_sum, rows=near_rows,
                                file=wpath(work, "groups_nearest.tsv") if groups else None),
            preregistration=prereg, readme_sections_sha256=readme_sha,
            seconds=round(time.time() - t0, 1),
            note="plan only: no reads, fragments or run directory were written", **extra))
        C.log(f"plan ({kind}{', pilot' if a.pilot and kind == 'tune' else ''}): {len(sources)} "
              f"sources ({dict(collections.Counter(role.values()))}) over "
              f"{len(phyla)} phyla; related {strata['n_related']} ({len(rel_ok)} V4 ok, "
              f"{strata['pairs_related_v4_ok']} pairs); groups {strata['n_groups_valid']}/"
              f"{len(groups)} valid; {len(targets)} targets ({tbp / 1e9:.3f} Gbp), "
              f"{len(E)} excluded", "clustersim")
        return
    # ---- simulate
    r1_all, r2_all, ptruth, frags = [], [], [], []
    for i, s in enumerate(sources):
        fa = os.path.join(a.contigs, s + ".fna")
        contigs = F.load_contigs(fa)
        r1, r2, t = SIM.simulate_pairs(contigs, int(n_pairs[i]),
                                       SIM.rng_for(key, "reads", s))
        r1_all += r1
        r2_all += r2
        for j in range(len(r1)):
            ptruth.append((s, contigs[t["contig"][j]][0], int(t["start"][j]), int(t["insert"][j]),
                           "-" if t["strand"][j] else "+"))
        for fr in SIM.simulate_fragments(fa, contigs, int(n_frags[i]), f"{key}|frag|{s}",
                                         SIM.rng_for(key, "frags", s)):
            frags.append(dict(fr, src=s))
        C.log(f"{s}: {len(r1)} pairs, {int(n_frags[i])} fragments", "clustersim")
    N = len(r1_all)
    perm = SIM.rng_for(key, "shuffle_pairs").permutation(N)
    fperm = SIM.rng_for(key, "shuffle_frags").permutation(len(frags))
    run_dir = wpath(work, "run")
    os.makedirs(wpath(run_dir, "inputs"), exist_ok=True)
    os.makedirs(wpath(work, "truth"), exist_ok=True)
    r1p, r2p = wpath(run_dir, "inputs", "reads_1.fq.gz"), wpath(run_dir, "inputs", "reads_2.fq.gz")
    C.check_writable(r1p)
    SIM.write_fastq_pairs(r1p, r2p, [r1_all[k] for k in perm], [r2_all[k] for k in perm],
                          [f"sim{o}" for o in range(N)])
    C.write_tsv(wpath(work, "truth", "pairs.tsv.gz"),
                (dict(zip(PAIR_TRUTH_COLS, (o, *ptruth[k]))) for o, k in enumerate(perm)),
                PAIR_TRUTH_COLS)
    asm, frows, ca, rt = [], [], [], []
    for o, k in enumerate(fperm):
        fr = frags[k]
        orig = f"frag{o:06d}"
        name = C.contig_name(f"{SAMPLE}{C.MAG_SEP}{C.UNBINNED}", orig)
        asm.append((orig, fr["seq"]))
        frows.append(dict(fragment=name, src=fr["src"], contig=fr["contig"], start=fr["start"],
                          end=fr["end"], L=fr["L"], strand=fr["strand"]))
        h = crc(key, "credit", name) % 100
        status = {0: "RECRUITED", 1: "CLUSTER_CREDIT"}.get(h, "UNCLASSIFIED")
        ca.append(dict(contig=name, length=len(fr["seq"]), status=status, reason="cluster_sim"))
        if status != "UNCLASSIFIED":
            continue                   # step 7's pool leaves out what step 6 credited
        own = h == 2
        rt.append(dict(fragment=name, length=len(fr["seq"]), engine="e1", resolved=int(own),
                       tier="genus" if own else "below", n_selected=int(own),
                       genome_key=f"{SAMPLE}__frag.{o:06d}" if own else "",
                       route="own_genome" if own else "pool", reason="cluster_sim"))
    C.write_fasta(wpath(run_dir, "inputs", "assembly.fa"), asm)
    C.write_tsv(wpath(work, "truth", "fragments.tsv"), frows, FRAG_TRUTH_COLS)
    C.write_tsv(wpath(run_dir, "recruit", "contig_assignments.tsv"), ca, CA_COLS)
    C.write_tsv(wpath(run_dir, "fragments", "routing.tsv"), rt, RT_COLS)
    import pyarrow as pa
    import pyarrow.parquet as pq
    rst = ["RECRUITED" if crc(key, "credit_pair", o) % 100 == 0 else "UNCLASSIFIED"
           for o in range(N)]
    tmp = wpath(run_dir, "recruit", "read_assignments.parquet")
    C.check_writable(tmp)
    pq.write_table(pa.table({"read_ordinal": pa.array(np.arange(N), pa.int64()),
                             "mag": pa.array([None] * N, pa.string()),
                             "identity": pa.array([None] * N, pa.float64()),
                             "tier": pa.array([None] * N, pa.string()),
                             "status": pa.array(rst, pa.string())}), tmp + ".tmp")
    os.replace(tmp + ".tmp", tmp)
    C.write_json(wpath(run_dir, "run.json"), {
        "run_id": "cluster_sim", "sample": SAMPLE, "created": C.now_ct(),
        "inputs": {"sample": SAMPLE, "assembly": wpath(run_dir, "inputs", "assembly.fa"),
                   "reads1": r1p, "reads2": r2p, "read_platform": "sim_illumina_pe150"},
        "note": "cluster_sim fake run (validation/cluster_sim/sim.py prepare)"})
    # ---- tables and config
    srows = []
    for i, s in enumerate(sources):
        lin = lineages.get(s) or {}
        c = v4[s]
        srows.append(dict(gid=s, role=role[s], group=group_of.get(s, ""),
                          related=int(bool(rel_t[s])), n_rel_targets=len(rel_t[s]),
                          phylum=lin.get("Phylum"), genus=lin.get("Genus"),
                          family=lin.get("Family"), species=lin.get("Species"),
                          genome_bp=int(gbp[i]), abundance=float(ab[i]), weight=float(wgt[i]),
                          n_pairs=int(n_pairs[i]), n_fragments=int(n_frags[i]),
                          n_nbrs_80_95=len(neighbours(n500, s, sizes)), n_excluded=exn[s],
                          v4_outcome=c["outcome"], v4_f1=c["f1"], v4_truth_size=c["truth_size"]))
    C.write_tsv(wpath(work, "sources.tsv"), srows, SOURCE_COLS)
    cfg = dict(created=C.now_ct(), work=work, pilot=a.pilot, design_kind=kind, seed_key=key,
               sample=SAMPLE, sizes=P, sigma=a.sigma, n_sources=len(sources), sources=sources,
               phyla=phyla, allocation=alloc, strata=strata, n_eligible=len(eligible),
               n_excluded=len(E),
               exclusion_reasons=dict(collections.Counter(x for r in ex_rows
                                                          for x in r["reasons"])),
               n_targets=len(targets), target_bp=int(sum(sizes[g] for g in targets)),
               n_pairs=int(N), n_fragments=len(frags), lineage_unresolved=len(inp.unresolved),
               simulator=simulator_constants(), criterion=CRITERION, inputs=inputs,
               design=design_of(a, P, key), preregistration=prereg,
               readme_sections_sha256=readme_sha,
               groups_nearest=dict(summary=near_sum, rows=near_rows),
               seconds=round(time.time() - t0, 1),
               provenance=C.code_provenance(extra=[__file__, SIM.__file__, ST.__file__,
                                                   S.__file__, PR.__file__]), **extra)
    C.write_json(wpath(work, "config.json"), cfg)
    C.log(f"prepared ({kind}{', pilot' if a.pilot and kind == 'tune' else ''}) {len(sources)} "
          f"sources over {len(phyla)} phyla, {N} pairs, {len(frags)} "
          f"fragments, {len(targets)} targets ({cfg['target_bp'] / 1e9:.3f} Gbp), "
          f"{len(E)} genomes excluded", "clustersim")


# ================================================================================= cluster
def cluster_rule(a):
    """The rule `sim cluster` runs: --rule, else ANI_STAGE_RULE for --stop-after ani (the ani
    stage runs only under an nbhd rule, and its settings do not include the rule), else
    cluster.DEFAULT_RULE. --stop-after ani with a rule that needs no ANI is refused (it would
    stop without computing anything)."""
    rule = a.rule or (ANI_STAGE_RULE if a.stop_after == "ani" else CL.DEFAULT_RULE)
    if a.stop_after == "ani" and not CL.rule_spec(rule)["ani"]:
        raise SystemExit(f"--stop-after ani under rule {rule!r} computes nothing: the ani stage "
                         f"runs for the nbhd rules only (omit --rule, or pass {ANI_STAGE_RULE})")
    return rule


def cmd_cluster(a):
    work = os.path.abspath(a.work)
    cfg = C.read_json(wpath(work, "config.json"))
    targets = [x.strip() for x in open(wpath(work, "targets.txt")) if x.strip()]
    lineages = C.read_json(wpath(work, "lineages.json"))
    rule = cluster_rule(a)
    if a.build and not a.shared_genome_cache:
        C.GENOME_CACHE = wpath(work, "cache", "genomes")    # keep the sim's fetches local
    pafs = {"contigs": a.contigs_paf, "reads": a.reads_paf}
    if a.from_poplar:
        J = C.read_json(wpath(work, "poplar", "jobs.json"))
        for k, j in J["jobs"].items():
            if not os.path.isfile(os.path.join(j["local_out"], "done.json")):
                raise SystemExit(f"{j['local_out']}/done.json missing: fetch the finished poplar "
                                 f"job {j['name']} first")
            if C.sha256_file(j["query"]) != j["query_sha256"]:
                raise SystemExit(f"{j['query']} changed since the poplar job was written")
            pafs[k] = j["paf"]
    from mag_pipeline.validation.cluster_sim import score as SC
    res = CL.run(wpath(work, "run"), targets=targets, lineage_fn=lineages.get,
                 threads=a.threads, split_index=a.split_index or None, tmp_dir=a.tmp_dir,
                 build=a.build, redo=a.redo, targets_source=wpath(work, "targets.txt"),
                 stop_after=a.stop_after, contigs_paf=pafs["contigs"], reads_paf=pafs["reads"],
                 rule=rule)
    C.log(f"cluster ({SC.design_kind(cfg)}{', pilot' if cfg.get('pilot') else ''}; rule "
          f"{rule}): "
          f"{res.get('stopped_after') and 'stopped after ' + res['stopped_after'] or 'done'}",
          "clustersim")


# ================================================================= poplar variant (mapping)
POPLAR_KINDS = (("reads", "read_pair", "sr"), ("contigs", "contig", "map-ont"))
#: what refdb.poplar_script's fetch line copies back (run_full_poplar.sh stage c, emulate-poplar);
#: targets.json binds the PAF to its targets (cluster.bind_import_targets)
POPLAR_FETCH = ("hits.paf.gz", "done.json", "minimap2.log", "minimap2.version", "targets.json")


def cmd_poplar_jobs(a):
    """Poplar variant, stage B: one refdb.poplar_script launcher per query kind of a pool written
    by `cluster --stop-after pool`, against exactly targets.txt (checked: refdb.targets of its
    genome ids are the same files in the same order) with this module's minimap2 flags. Writes
    W/poplar/<name>.sh, <name>.sh.targets.tsv and jobs.json (query sha256s, checked again before
    the import). Running a launcher (bash W/poplar/<name>.sh) checks `ssh -O check poplar`,
    poplar's free memory and our magp_* tmux jobs (<= 5), rsyncs and starts the job under nice."""
    from mag_pipeline import refdb
    work = os.path.abspath(a.work)
    cw = wpath(work, "run", "clusters", "work")
    stop = C.read_json(wpath(cw, "stopped_after_pool.json"))
    targets = [x.strip() for x in open(wpath(work, "targets.txt")) if x.strip()]
    gids = [C.fasta_stem(t) for t in targets]
    via = refdb.targets(gids=gids)
    if [os.path.realpath(x) for x in via] != [os.path.realpath(x) for x in targets]:
        raise SystemExit("refdb.targets(gids) is not targets.txt (other copies or order): the "
                         "poplar job would map against other files")
    out = wpath(work, "poplar")
    os.makedirs(out, exist_ok=True)
    jobs = {}
    for k, kind, preset in POPLAR_KINDS:
        q = stop["queries"].get(k)
        if not q:
            continue
        sha = C.sha256_file(q)
        if sha != stop["queries"][f"{k}_sha256"]:
            raise SystemExit(f"{q} changed since `cluster --stop-after pool`")
        name = f"clustersim_{a.tag}_{k}"
        script = os.path.join(out, f"{name}.sh")
        local_out = os.path.join(out, f"{name}_out")
        extra = CL.READ_MM_EXTRA if kind == "read_pair" else CL.CONTIG_MM_EXTRA
        refdb.poplar_script(q, name, script, preset=preset, threads=a.threads,
                            index_size=a.index_size, gids=gids, remote_root=a.remote_root,
                            local_out=local_out, extra=extra)
        jobs[k] = dict(kind=kind, preset=preset, extra=list(extra), name=name, script=script,
                       local_out=local_out, paf=os.path.join(local_out, "hits.paf.gz"), query=q,
                       query_sha256=sha, remote_job=f"{a.remote_root}/jobs/{name}",
                       threads=a.threads, index_size=a.index_size)
    C.write_json(os.path.join(out, "jobs.json"), dict(
        created=C.now_ct(), work=work, remote_root=a.remote_root, n_targets=len(targets),
        jobs=jobs))
    for j in jobs.values():
        C.log(f"poplar launcher {j['script']} (fetch into {j['local_out']})", "clustersim")


def cmd_emulate_poplar(a):
    """Pilot check of the poplar variant: each launcher's job body (its REMOTE_JOB heredoc) runs
    here as poplar would run it (same awk target stream, minimap2 flags, tag stripping), on
    the local target files, with the targets.tsv and targets.json the launcher rsyncs into the
    job, and the files of its fetch line (POPLAR_FETCH) are copied where the fetch puts them.
    Pilot scale only (<= 0.5 Gbp of targets, jobs written with --remote-root inside W)."""
    work = os.path.abspath(a.work)
    cfg = C.read_json(wpath(work, "config.json"))
    J = C.read_json(wpath(work, "poplar", "jobs.json"))
    root = os.path.abspath(J["remote_root"])
    if not cfg.get("pilot") or cfg["target_bp"] > 0.5e9 or not root.startswith(work + os.sep):
        raise SystemExit("emulate-poplar is a pilot-scale check with --remote-root inside W")
    os.makedirs(os.path.join(root, "bin"), exist_ok=True)
    mm = os.path.join(root, "bin", "minimap2")
    if not os.path.lexists(mm):
        os.symlink(C.MINIMAP2, mm)
    for k, j in J["jobs"].items():
        text = open(j["script"]).read()
        body = text.split("<<'REMOTE_JOB'\n", 1)[1].split("\nREMOTE_JOB\n", 1)[0] + "\n"
        jd = j["remote_job"]
        os.makedirs(os.path.join(jd, "tmp"), exist_ok=True)
        with open(os.path.join(jd, "targets.tsv"), "w") as fh:
            for r in C.read_tsv(j["script"] + ".targets.tsv"):
                fh.write(f"{r['gid']}\t{r['path']}\n")
        shutil.copy2(j["script"] + ".targets.json", os.path.join(jd, "targets.json"))
        qd = os.path.join(jd, "query.gz" if j["query"].endswith(".gz") else "query")
        if os.path.lexists(qd):
            os.remove(qd)
        os.symlink(j["query"], qd)
        with open(os.path.join(jd, "run.sh"), "w") as fh:
            fh.write(body)
        t0 = time.time()
        with open(os.path.join(jd, "run.log"), "w") as lh:
            subprocess.run(["nice", "-n", "10", "bash", os.path.join(jd, "run.sh")], check=True,
                           stdout=lh, stderr=subprocess.STDOUT)
        os.makedirs(j["local_out"], exist_ok=True)
        for f in POPLAR_FETCH:
            shutil.copy2(os.path.join(jd, f), os.path.join(j["local_out"], f))
        C.log(f"emulated {j['name']} in {time.time() - t0:.1f} s", "clustersim")


def cmd_check_split(a):
    """Pilot check: the read queries mapped with one in-memory index against the same targets;
    PAF blocks and top-hit decisions compared with the split-index run."""
    work = os.path.abspath(a.work)
    cw = wpath(work, "run", "clusters", "work")
    targets = [x.strip() for x in open(wpath(work, "targets.txt")) if x.strip()]
    out = wpath(work, "check_split", "reads_single.paf.gz")
    s = CL.map_queries(wpath(cw, "queries_reads.fa.gz"), targets, out, kind="read_pair",
                       threads=a.threads, split_index=None)
    res = ST.compare_pafs(wpath(cw, "reads.paf.gz"), out)
    pool = CL.load_pool(cw)
    nr = len(pool["read_ordinal"])
    t1 = CL.tophits_from_pafs(0, nr, None, wpath(cw, "reads.paf.gz"))
    t2 = CL.tophits_from_pafs(0, nr, None, out)

    def sets(th):
        v = th["vocab"]
        return [frozenset(v[th["gidx"][th["indptr"][i]:th["indptr"][i + 1]]]) for i in range(nr)]
    s1, s2 = sets(t1), sets(t2)
    res.update(single=s, n_pairs=nr,
               status_equal=int((t1["status"] == t2["status"]).sum()),
               tophit_sets_equal=int(sum(x == y for x, y in zip(s1, s2))))
    C.write_json(wpath(work, "check_split", "compare.json"), res)
    C.log(f"split vs single (reads): {res['identical']}/{res['n_queries']} queries identical, "
          f"top-hit sets equal {res['tophit_sets_equal']}/{nr}", "clustersim")


def cmd_score(a):
    from mag_pipeline.validation.cluster_sim import score as SC
    SC.score(os.path.abspath(a.work), pgfams=a.pgfams, write_calibration=not a.no_calibration,
             allow_truth_mismatch=a.allow_truth_mismatch, prereg=a.prereg)


# ===================================================================== tuning (TUNING.md)
TUNE_RESULT_COLS = ("design", "rule", "seed", "status", "reused", "k0", "k", "n_clusters",
                    "n_consensus", "n_neighbourhoods", "silhouette_full", "silhouette_subsample",
                    "n_informative", "clustered_fraction_read_pairs", "C2", "C3", "completeness",
                    "completeness_macro", "C1_n", "C1_mean_diff", "C1_ci_lo", "C1_ci_hi",
                    "C1_answer_rate", "C1_not_majority", "C4_n_evaluable", "C4_n_separated",
                    "seconds_cluster", "seconds_consensus", "seconds_write", "seconds_score",
                    "seconds_total", "peak_rss_gb", "error")


def tune_inputs(work):
    """What every run of a tune design's grid starts from (TUNING.md section 2): the top-hit
    arrays, the pool and the ANI edges of `sim cluster --stop-after ani`, with the stage
    records. Refused without the tophits or ani stage, or when the ani table belongs to other
    top hits or no longer has its recorded sha256."""
    cw = wpath(work, "run", "clusters", "work")
    for f in ("pool.json", "pool.npz", "map.json", "tophits.json", "tophits.npz"):
        if not os.path.isfile(wpath(cw, f)):
            raise SystemExit(f"{wpath(cw, f)} missing: run `sim cluster --work {work} "
                             f"--stop-after ani` first (pool, map, tophits and ani)")
    ani_p = wpath(cw, "ani.json")
    if not os.path.isfile(ani_p):
        raise SystemExit(f"{ani_p} missing: the grid needs the ani stage; run `sim cluster --work "
                         f"{work} --stop-after ani` (it runs the stage under {ANI_STAGE_RULE})")
    th_rec, ani_rec = C.read_json(wpath(cw, "tophits.json")), C.read_json(ani_p)
    if (ani_rec.get("params") or {}).get("tophits") != th_rec.get("fingerprint"):
        raise SystemExit(f"{ani_p}: the ANI table belongs to other top hits "
                         f"(rerun `sim cluster --work {work} --stop-after ani --redo ani`)")
    out = ani_rec.get("output") or {}
    if not out.get("path") or not os.path.isfile(out["path"]) \
            or C.sha256_file(out["path"]) != out.get("sha256"):
        raise SystemExit(f"{ani_p}: its table {out.get('path')} is missing or changed")
    th = CL._load_npz(wpath(cw, "tophits.npz"))
    th["vocab"] = np.asarray([str(x) for x in th["vocab"]], dtype=object)
    return dict(cw=cw, th=th, th_rec=th_rec, ani_rec=ani_rec,
                edges=CL.parse_skani_triangle(out["path"]), pool=CL.load_pool(cw),
                map_rec=C.read_json(wpath(cw, "map.json")))


def tune_fingerprint(ins, rule, seed, cfg_sha):
    """What a tuning run's outputs depend on: the top hits, the ANI table (nbhd rules), the
    rule, its constants, the seed, cluster.py, sim.py, score.py, the length study's scorer and
    config.json. A stored run with the same fingerprint is reused."""
    from mag_pipeline.validation.cluster_sim import score as SC

    def sha(mod_file):
        return C.sha256_file(mod_file.replace(".pyc", ".py"))
    p = dict(tophits=ins["th_rec"]["fingerprint"],
             ani=ins["ani_rec"]["fingerprint"] if CL.rule_spec(rule)["ani"] else None,
             rule=rule, seed=int(seed), constants=CL.rule_constants(rule),
             cluster_py=CL.code_sha256(), sim_py=sha(__file__), score_py=sha(SC.__file__),
             scorer_py=sha(S.__file__), config=cfg_sha)
    blob = json.dumps(p, sort_keys=True, default=str).encode()
    return hashlib.sha256(blob).hexdigest()[:20]


CLUSTERING_KEYS = ("n_informative", "n_genomes", "k0", "k0_min_best", "curve", "k",
                   "n_subsample", "silhouette_subsample", "silhouette_full", "n_zero_idf_fallback",
                   "n_clusters", "idf", "n_unclustered", "not_clustered_reason", "seconds", "rule",
                   "rule_params", "n_neighbourhoods", "neighbourhoods", "merge", "n_tied_keys")


def tune_rule_record(rule, seed):
    """(settings, rule binding) of a tuning run's summary.json: cluster.rule_constants(rule)
    and cluster.rule_binding(rule) with `seed` set to the run's seed (what clustered; production
    runs cluster.SEED = 1729), so a seed-1730 run is not labelled 1729 (review W6c-A)."""
    settings = dict(CL.rule_constants(rule), seed=int(seed))
    return settings, dict(CL.rule_binding(rule), constants=dict(settings))


def tune_truth_check(ctx):
    """SystemExit when a source's panel PGFam set size differs from its V4 cell's truth_size
    (score.py's refusal, here once before the grid: it holds for the design, so every run would
    fail in score.py). ctx: score.load_context(work, want=...) (the sources' sets loaded)."""
    if ctx.get("allow_truth_mismatch"):
        return
    bad = S.check_truth_sizes(sorted(ctx["sources"]), ctx["pgf"], ctx["v4"])
    if bad:
        raise SystemExit(f"{len(bad)} source(s) whose panel PGFam set size differs from the V4 "
                         f"cell's truth_size, e.g. {bad[:3]}: every run would fail in score.py; "
                         f"no run was made")


def tune_one(work, cfg, ctx, ins, rule, seed, d, fp, threads):
    """One run of the grid: cluster.cluster_tophits under (rule, seed) on the design's top hits
    (and ANI edges), step 9 as `cluster --no-build` (consensus_with_status), clusters.tsv,
    fragment_clusters.parquet and a summary.json under d (settings and rule binding carry the
    run's seed: tune_rule_record), scored by score.score on d (never recorded). Returns the run
    record (status ok, or failed with the error: a failed run is kept and reported, never
    dropped; that includes a refusal raised as SystemExit, e.g. by score.py, but not
    KeyboardInterrupt)."""
    import resource
    import traceback
    from mag_pipeline.validation.cluster_sim import score as SC
    os.makedirs(d, exist_ok=True)
    th, pool = ins["th"], ins["pool"]
    t0 = time.time()
    tm = {}
    try:
        rec, arr = CL.cluster_tophits(th, rule=rule, seed=int(seed), threads=threads,
                                      ani_edges=ins["edges"] if CL.rule_spec(rule)["ani"] else None)
        t1 = time.time()
        rows, labels, sil = arr["rows"], np.asarray(arr["labels"], dtype=np.int64), arr["sil"]
        lengths = np.concatenate([pool["contig_len"], pool["read_len"]])
        cls = CL.consensus_with_status(th, rows, labels, lengths)
        t2 = time.time()
        statuses = {cl["cluster"]: cl["status"] for cl in cls}
        crow = CL.cluster_rows(cls, rec.get("k0"), CL.cluster_silhouettes(labels, sil), statuses,
                               {})
        C.write_tsv(wpath(d, "clusters.tsv"), crow, CL.CLUSTER_COLUMNS)
        CL.write_fragment_table(wpath(d, "fragment_clusters.parquet"), pool, th, rows, labels,
                                cfg["sample"])
        ar = ins["ani_rec"]
        settings, binding = tune_rule_record(rule, seed)
        summary = dict(
            stage="cluster_sim tune run: cluster.cluster_tophits + consensus_with_status "
                  "(as `cluster --no-build`), no remapping", created=C.now_ct(),
            run_dir=wpath(work, "run"), sample=cfg["sample"],
            tune=dict(design=int(cfg["tune"]["index"]), pilot=bool(cfg.get("pilot")), rule=rule,
                      seed=int(seed),
                      note=f"settings.seed and rule.constants.seed are this run's seed; "
                           f"production clusters with cluster.SEED = {CL.SEED}"),
            tophits=ins["th_rec"].get("counts"),
            ani=(dict(needed=True, fingerprint=ar.get("fingerprint"),
                      n_genomes=ar.get("n_genomes"), n_pairs=ar.get("n_pairs"),
                      output=ar.get("output"), ani=ar.get("ani"))
                 if CL.rule_spec(rule)["ani"] else dict(needed=False, rule=rule)),
            clustering={k: rec.get(k) for k in CLUSTERING_KEYS},
            consensus=dict(n_clusters=len(crow),
                           status_counts=dict(collections.Counter(r["status"] for r in crow))),
            mapping={k: ins["map_rec"].get(k) for k in ("targets", "split_index", "threads",
                                                         "contigs", "reads")},
            settings=settings, rule=binding, seconds=round(t2 - t0, 1))
        C.write_json(wpath(d, "summary.json"), summary)
        t3 = time.time()
        res = SC.score(work, clusters_dir=d, out_dir=d, summary=summary, context=ctx,
                       label=f"tune{cfg['tune']['index']} {rule} seed {seed}")
        t4 = time.time()
        metrics = SC.tune_metrics(res)
        metrics.update(n_neighbourhoods=rec.get("n_neighbourhoods"),
                       n_consensus=sum(1 for c in cls if c["status"] in SC.HAS_CONSENSUS),
                       n_tied_keys=rec.get("n_tied_keys"),
                       n_merged_from=(rec.get("merge") or {}).get("n_clusters_kmeans"))
        tm.update(cluster=round(t1 - t0, 2), consensus=round(t2 - t1, 2),
                  write=round(t3 - t2, 2), score=round(t4 - t3, 2), total=round(t4 - t0, 2))
        return dict(rule=rule, seed=int(seed), status="ok", dir=d, fingerprint=fp,
                    created=C.now_ct(), metrics=metrics, cells=SC.tune_cells(res), timings=tm,
                    peak_rss_gb=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                                      / 1048576, 3),
                    score_json_sha256=C.sha256_file(wpath(d, "score.json")))
    except (Exception, SystemExit) as exc:  # noqa: BLE001 - recorded, the grid goes on
        C.log(f"tune {rule}/{seed} FAILED: {type(exc).__name__}: {exc}", "clustersim")
        return dict(rule=rule, seed=int(seed), status="failed", dir=d, fingerprint=fp,
                    created=C.now_ct(), error=f"{type(exc).__name__}: {exc}",
                    traceback=traceback.format_exc()[-4000:],
                    timings=dict(tm, total=round(time.time() - t0, 2)))


def _csv_list(text, cast=str):
    return [cast(x) for x in str(text).replace(",", " ").split() if x]


def cmd_tune(a):
    """The tuning grid of one tune design (TUNING.md sections 1 and 3): every rule x seed with
    cluster.py's functions on the design's top hits and ANI edges (no remapping), each run's
    clusters.tsv, fragment_clusters.parquet, summary.json, score.json and REPORT.md under
    W/tune/<rule>/<seed>/ (refset: seed 1729 only), then W/tune/results.json, results.tsv and
    cells.tsv. A run whose stored run.json has the same fingerprint is reused (--redo: rerun
    all). Exit status 3 when a run failed (it stays in results.json as failed). Refused for a
    design prepared under another TUNING.md or tune.py (check_tune_stamps) and, before any run,
    when score.py would refuse every run (tune_truth_check). results.json `code` records the
    code at the start (tune.code_now()), which tune-select and preregister compare."""
    from mag_pipeline.validation.cluster_sim import score as SC
    from mag_pipeline.validation.cluster_sim import tune as T
    work = os.path.abspath(a.work)
    cfg_path = wpath(work, "config.json")
    cfg = C.read_json(cfg_path)
    if SC.design_kind(cfg) != "tune":
        raise SystemExit("sim tune runs on tune designs only (prepare --tune I): the full design "
                         "and the pilots are never tuned on (TUNING.md section 5)")
    tun = cfg["tune"]
    check_tune_stamps(tun)
    code = dict(T.code_now(), tune_py=T.tune_py_sha256())      # what this process runs
    rules = _csv_list(a.rules) if a.rules else list(T.RULE_ORDER)
    seeds = _csv_list(a.seeds, int) if a.seeds else list(T.SEEDS)
    bad = [r for r in rules if r not in CL.RULES]
    if bad or not rules or not seeds:
        raise SystemExit(f"unknown rule(s) {bad} (cluster.RULES {CL.RULES}) or no seed")
    t_start = time.time()
    ins = tune_inputs(work)
    cfg_sha = C.sha256_file(cfg_path)
    ctx = SC.load_context(work, want=[str(g) for g in ins["th"]["vocab"]])
    tune_truth_check(ctx)
    t_ctx = time.time() - t_start
    C.log(f"tune{tun['index']}{' (pilot)' if cfg.get('pilot') else ''}: {len(rules)} rules, "
          f"seeds {seeds}; context {t_ctx:.1f} s ({len(ctx['pgf'])} PGFam sets)", "clustersim")
    runs = []
    for rule in rules:
        for seed in T.seeds_of(rule, seeds, T.REFSET_SEEDS):
            d = wpath(work, "tune", rule, str(seed))
            fp = tune_fingerprint(ins, rule, seed, cfg_sha)
            rj = wpath(d, "run.json")
            if not a.redo and os.path.isfile(rj):
                old = C.read_json(rj)
                if old.get("status") == "ok" and old.get("fingerprint") == fp:
                    C.log(f"tune {rule}/{seed}: reusing {rj}", "clustersim")
                    runs.append(dict(old, reused=True))
                    continue
            run = tune_one(work, cfg, ctx, ins, rule, seed, d, fp, a.threads)
            C.write_json(rj, run)
            runs.append(dict(run, reused=False))
            m = run.get("metrics") or {}
            C.log(f"tune {rule}/{seed}: {run['status']}; k0 {m.get('k0')} k {m.get('k')} "
                  f"clusters {m.get('n_clusters')} C2 {m.get('C2')} C3 {m.get('C3')} "
                  f"({(run.get('timings') or {}).get('total')} s)", "clustersim")
    failed = [f"{r['rule']}/{r['seed']}" for r in runs if r["status"] != "ok"]
    ar = ins["ani_rec"]
    results = dict(
        kind=T.RESULTS_KIND, created=C.now_ct(), work=work,
        design=dict(kind="tune", index=int(tun["index"]), pilot=bool(cfg.get("pilot")),
                    seed_key=cfg["seed_key"], tuning_md_sha256=tun.get("tuning_md_sha256"),
                    tune_py_sha256=tun.get("tune_py_sha256")),
        config_sha256=cfg_sha, tuning_md_sha256=T.tuning_sha256(),
        tune_py_sha256=T.tune_py_sha256(),
        grid=dict(rules=rules, seeds=seeds, refset_seeds=list(T.REFSET_SEEDS)),
        tophits=dict(fingerprint=ins["th_rec"].get("fingerprint"),
                     counts=ins["th_rec"].get("counts")),
        ani=dict(fingerprint=ar.get("fingerprint"), n_genomes=ar.get("n_genomes"),
                 n_pairs=ar.get("n_pairs"), seconds=ar.get("seconds"),
                 peak_rss_gb=ar.get("peak_rss_gb"), output=ar.get("output"), ani=ar.get("ani")),
        threads=a.threads, n_runs=len(runs), failed=failed,
        n_reused=sum(1 for r in runs if r.get("reused")),
        seconds=dict(context=round(t_ctx, 1), total=round(time.time() - t_start, 1)),
        runs=[{k: v for k, v in r.items() if k != "traceback"} for r in runs],
        code=code,
        provenance=C.code_provenance(extra=[__file__, SC.__file__, T.__file__, PR.__file__]))
    C.write_json(wpath(work, "tune", "results.json"), results)
    rows, cells = [], []
    for r in runs:
        m, tmg = r.get("metrics") or {}, r.get("timings") or {}
        rows.append(dict({k: m.get(k) for k in TUNE_RESULT_COLS if k in m},
                         design=tun["index"], rule=r["rule"], seed=r["seed"], status=r["status"],
                         reused=bool(r.get("reused")), peak_rss_gb=r.get("peak_rss_gb"),
                         error=r.get("error"),
                         **{f"seconds_{k}": tmg.get(k) for k in ("cluster", "consensus", "write",
                                                                 "score", "total")}))
        for c in r.get("cells") or ():
            cells.append(dict(c, design=tun["index"], rule=r["rule"], seed=r["seed"]))
    C.write_tsv(wpath(work, "tune", "results.tsv"), rows, TUNE_RESULT_COLS)
    C.write_tsv(wpath(work, "tune", "cells.tsv"), cells,
                ("design", "rule", "seed", *SC.TUNE_CELL_KEYS, "diff"))
    C.log(f"tune{tun['index']}: {len(runs)} runs ({results['n_reused']} reused, "
          f"{len(failed)} failed) in {results['seconds']['total']} s -> "
          f"{wpath(work, 'tune', 'results.json')}", "clustersim")
    if failed:
        C.log(f"failed runs: {failed} (rerun `sim tune --work {work}`; tune-select refuses until "
              f"they are ok)", "clustersim")
        return 3
    return 0


def cmd_tune_select(a):
    """TUNING.md section 4 over the three tune designs (tune.select): the decision JSON with the
    sha256 of TUNING.md, tune.py, the code the designs were tuned with and every results.json.
    Pilot results give a pilot decision, written only inside the pilot's work directory and
    never bindable."""
    from mag_pipeline.validation.cluster_sim import tune as T
    T.select([os.path.abspath(w) for w in a.works], os.path.abspath(a.out), pilot=None)


# ===================================================================================== CLI
def main(argv=None):
    ap = argparse.ArgumentParser(prog="cluster_sim", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    def add(name, fn, help_):
        p = sub.add_parser(name, help=help_)
        p.add_argument("--work", required=True)
        p.set_defaults(fn=fn)
        return p

    def add_design(p):
        p.add_argument("--sigma", type=float, default=SIGMA)
        p.add_argument("--seed-key", default=SEED_KEY)
        p.add_argument("--contigs", default=F.PANEL_CONTIGS)
        p.add_argument("--hits-n500", default=ST.HITS_N500)
        p.add_argument("--truth", default=ST.TRUTH)
        p.add_argument("--v4-cells", default=S.V4_CELLS)
        p.add_argument("--pgfams", default=S.PGFAM_PANEL)
        p.add_argument("--contig-counts", default=ST.CONTIG_COUNTS)

    p = add("prepare", cmd_prepare, "sources, exclusion, targets, simulated reads/fragments, run")
    p.add_argument("--pilot", action="store_true",
                   help="the pilot design; with --tune, the tune design's harness pilot")
    p.add_argument("--tune", type=int, choices=TUNE_DESIGNS,
                   help="tune design I (TUNING.md section 2): seed key 'clustersim-v1|tune|I', "
                        "sources disjoint from the full plan and from tune designs < I; no "
                        "pre-registration; never records a verdict")
    p.add_argument("--n-sources", type=int)
    p.add_argument("--n-related", type=int)
    p.add_argument("--n-groups", type=int,
                   help="confusable groups (pilot default 0; the pilot2 variant uses 1)")
    p.add_argument("--n-pairs", type=int)
    p.add_argument("--n-frags", type=int)
    add_design(p)
    p.add_argument("--prereg", default=PR.RECORD,
                   help="pre-registration record a full (non-pilot) prepare must match")
    p.add_argument("--plan-only", action="store_true",
                   help="choose sources, strata, exclusion and targets and allocate reads, then "
                        "stop (plan.json, plan_sources.tsv; nothing is simulated)")

    p = sub.add_parser("preregister", help="sign-off: write the full design's pre-registration "
                                           "record (README section 2, A6)")
    p.set_defaults(fn=cmd_preregister)
    add_design(p)
    p.add_argument("--record", default=PR.RECORD)
    p.add_argument("--supersede", action="store_true",
                   help="replace an existing record (the old one goes to *_HISTORY.jsonl)")
    p.add_argument("--tune-decision", default=PR.TUNE_DECISION,
                   help="the tune decision to bind (sim tune-select over tune1-3; README A7 (ii))")

    p = add("cluster", cmd_cluster, "mag_pipeline.cluster.run on the fake run")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--split-index", default="4G")
    p.add_argument("--tmp-dir")
    p.add_argument("--build", action="store_true", help="also build the cluster genomes")
    p.add_argument("--shared-genome-cache", action="store_true",
                   help="use the pipeline's genome cache instead of W/cache/genomes")
    p.add_argument("--redo", choices=CL.STAGES)
    p.add_argument("--stop-after", choices=CL.STAGES,
                   help="stop after this stage (tune designs: ani, then `sim tune`)")
    p.add_argument("--rule", choices=CL.RULES, default=None,
                   help=f"step-8 clustering rule (default cluster.DEFAULT_RULE "
                        f"{CL.DEFAULT_RULE!r}; with --stop-after ani: {ANI_STAGE_RULE!r}, whose "
                        f"ani stage serves every nbhd rule)")
    p.add_argument("--contigs-paf")
    p.add_argument("--reads-paf")
    p.add_argument("--from-poplar", action="store_true",
                   help="import the fetched PAFs of W/poplar/jobs.json (poplar variant, stage C)")

    p = add("poplar-jobs", cmd_poplar_jobs, "poplar variant: refdb.poplar_script launchers")
    p.add_argument("--threads", type=int, default=32)
    p.add_argument("--index-size", default="4G")
    p.add_argument("--remote-root", default="/scratch1/afreiburger/magp_refdb")
    p.add_argument("--tag", default="full")

    p = add("emulate-poplar", cmd_emulate_poplar, "pilot: run the poplar job bodies locally")

    p = add("check-split", cmd_check_split, "pilot: reads mapped with one index vs split")
    p.add_argument("--threads", type=int, default=4)

    p = add("score", cmd_score, "metrics, gene capture vs V4, verdict")
    p.add_argument("--pgfams", help="PGFam panel index (default: config.json's stamped path; "
                                    "its sha256 must match the stamp either way)")
    p.add_argument("--allow-truth-mismatch", action="store_true",
                   help="score although a source's panel PGFam set size differs from its V4 "
                        "cell's truth_size (recorded in score.json)")
    p.add_argument("--prereg", default=PR.RECORD,
                   help="record to check the run against; only the default (canonical) record "
                        "can write CALIBRATION.json; verdicts always go to VERDICTS.jsonl")
    p.add_argument("--no-calibration", action="store_true",
                   help="never write CALIBRATION.json (a pilot never does)")

    p = add("tune", cmd_tune, "tune design: every rule x seed on its top hits and ANI edges "
                              "(TUNING.md sections 1 and 3)")
    p.add_argument("--seeds", help="comma-separated k-means seeds (default 1729,...,1733; "
                                   "refset always runs once, seed 1729)")
    p.add_argument("--rules", help="comma-separated rules (default: all of cluster.RULES)")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--redo", action="store_true",
                   help="rerun every run, even one whose stored run.json has the same "
                        "fingerprint")

    p = sub.add_parser("tune-select", help="TUNING.md section 4 over tune1-3: the decision JSON")
    p.set_defaults(fn=cmd_tune_select)
    p.add_argument("--works", nargs="+", required=True,
                   help="the work directories of tune1, tune2 and tune3")
    p.add_argument("--out", required=True,
                   help="decision JSON (the binding one: validation/cluster_sim/"
                        "TUNE_DECISION.json; a pilot's must lie inside its work directory)")
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main() or 0)
