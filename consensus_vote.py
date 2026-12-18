#!/usr/bin/env python
"""
consensus_vote.py -- the consensus vote (CV): prFBA's identity-weighted PGFam vote over an ASV's
16S neighbours, as a gene-content rule for the 16S synthetic-genome builders
(build_synthetic_genomes.py / build_synthetic_genomes_parallel.py --content vote).

The rule is the benchmarked one, ported from the reference implementation
region_validation/shared_reference/picrust2_matching_review/consensus/ec_run.py (EC benchmark)
and flux_gem.py (genome build, stages hoods + genomes), Andrew's decisions of 2026-12-16/17:

  0. Abstention is the selector's (n_selected == 0); the vote runs only for answered ASVs.
  1. Neighbours (D3): pfunc_estimator.neighbours_from_decisions(rec, dedup='species',
     reps_first=False) over the first HITS_USED = 100 hits of the selection audit: stage 0
     (coverage >= 0.90, |SW - edlib| <= 0.02, identity >= 0.865), sorted (-identity,
     -align_score), one neighbour per species (before the K = 100 cap), w = exp(-(id1 - id)/tau),
     tau = 0.02, id1 = the best stage-0 survivor; no survivor -> the selected reps at w = 1.
     The benchmark called neighbours_from_hits(rec, reps=<exact-tie reps>, dedup='species',
     reps_first=False) on the raw hit record; build_for_asv holds the audit, and the two are
     equal on the d100 record shape (tests/test_consensus_vote.py T2).
  2. Keep filter: neighbours absent from the PGFam store or with an empty PGFam set are dropped
     and q is renormalised over the kept ones (flux_gem.py:98-99; ec_run.py:343). The dropped
     weight share is recorded, and the share of the kept weight whose PGFam set was fetched
     from BV-BRC for this run (D4: missing sets are fetched unless --pfunc-no-fetch).
  3. Vote: q_p = sum_j w_j 1[p in PGF(j)] / sum_j w_j over the kept neighbours (no prior, no
     shrinkage, no clamp); a family is voted when q_p >= THR = 0.5 - 1e-12 (D2). The numerator
     is accumulated per family in neighbour order and the denominator is numpy's sum of the
     weights, as np.bincount(...)/w.sum() does in the reference (flux_gem.py:107-110).
  4. Carriers: per voted family, the kept neighbours carrying it in -w order (stable: list order
     breaks ties), at most TOPC = 8 (flux_gem.py:123-130).
  5. Donor: the FIRST carrier, in that order, whose BV-BRC PATRIC genome dict has a feature
     with that pgfam_id; the family contributes the function strings of ALL of that donor's
     features in the family (flux_gem.py:201-212, 247-256). The reference fetched only rank 0;
     production walks down ranks 0..7, loading or fetching each carrier's dict as needed, and
     counts the fall-throughs. A family with no donor among its carriers is dropped and
     counted (D5).
  6. F2: function strings found only on PGFam-less features of a BUILT rep (per rep: functions
     of PGFam-less features minus functions of its PGFam features; union over the reps) are
     added (flux_gem.py:262-264).
  7. Initial probability: a voted function gets the max q over the families that donate it;
     an F2 function gets k/n over the built reps (the union build's value); a function that is
     both gets the max of the two (the reference combines by max, flux_gem.py:260-264).
     The released E3 then overrides it wherever E3 is nonzero, at EVERY selection size, n = 1
     included (Andrew, 2026-12-17 "proceed with E3 even for n=1"; pfunc_estimator.MIN_N = 1).
     A feature with no PGFam, no estimate or an E3 of 0 keeps its initial probability.

The genome object (rewrite_features) keeps the union merge's header (scientific_name, taxonomy,
source_id ...: the reps' taxonomic call) and replaces its features: one feature per function
of the vote, built exactly as codiffusion_bioreactor/bvbrc_to_kbase_genome.py's
create_synthetic_genome builds one (the first occurrence's type and aliases; ids {asv}_{i},
i = 1..N in order: the reps' kept functions in merge order, then the donor-only functions).
Pricing (D1) is done by the builder (build_synthetic_genomes.ContentContext.apply).

Interpreter: ~/Documents/py_venv/bin/python
"""
from __future__ import annotations

import hashlib
import json
import os
import threading
from collections import Counter

import numpy as np

import pfunc_estimator as P

# --------------------------------------------------------------------------- constants
K = P.K                    # 100 neighbours (frozen with tau; RULE:60)
TAU = P.TAU                # 0.02
HITS_USED = P.HITS_USED    # first 100 hits
DEDUP = "species"
REPS_FIRST = False
THR = 0.5 - 1e-12          # membership q >= THR (ec_run.py:44; flux_gem.py:47)
TOPC = 8                   # carriers kept per voted family (flux_gem.py:49)

RULE_NAME = "VOTE"
# The released pricing tails (Andrew, 2026-12-17 "proceed with E3 even for n=1"): E3 prices the
# vote genome at EVERY selection size, n = 1 included, and --pfunc kn leaves the vote's initial p
# everywhere. Up to that decision the tails were 'p=E3(n>=2)/1(n=1)' and 'p=initial(n>=2)/1(n=1)'.
PRICING_IDS = {"e3": "p=E3(n>=1)", "kn": "p=initial(n>=1)"}   # the defaults


def pricing_id(pricing="e3", min_n=P.MIN_N, dedup="species"):
    """The pricing tail of the rule id, from the run's settings: --pfunc ('e3' or 'kn'), and for
    e3 its --pfunc-min-n and --pfunc-dedup. The released settings (min_n 1, species dedup) give
    PRICING_IDS exactly; E3 with min_n m > 1 leaves n < m at the initial p; a non-species
    E3 dedup is named."""
    if pricing not in PRICING_IDS:
        raise ValueError(f"pricing must be one of {sorted(PRICING_IDS)}, not {pricing!r}")
    if pricing == "kn":
        return PRICING_IDS["kn"]
    m = max(1, int(min_n))
    e3 = "E3" if dedup == "species" else f"E3[dedup={dedup}]"
    if m == 1:
        return f"p={e3}(n>=1)"
    return f"p={e3}(n>={m})/initial(n<{m})"


def rule_id(pricing="e3", min_n=P.MIN_N, dedup="species"):
    """The manifest _meta.content stamp of a vote build. pricing: the build's --pfunc ('e3', the
    default: E3 on the vote genome at every n; 'kn': the vote's initial p at every n); min_n,
    dedup: the e3 run's --pfunc-min-n and --pfunc-dedup (pricing_id)."""
    return (f"{RULE_NAME}|K={K}|tau={TAU}|{DEDUP}|reps_first={REPS_FIRST}|THR=0.5-1e-12|PGFam|"
            f"TOPC={TOPC}|F2=reps|{pricing_id(pricing, min_n, dedup)}")


RULE_ID = rule_id("e3")
assert RULE_ID.endswith(PRICING_IDS["e3"]) and rule_id("kn").endswith(PRICING_IDS["kn"])
REFERENCE = ("region_validation/shared_reference/picrust2_matching_review/consensus/"
             "{ec_run.py, flux_gem.py} (benchmark of 2026-12-11, committed 19ea8ac)")


is_vote_content = P.is_vote_content   # True for a manifest _meta.content stamp 'VOTE|...'
assert is_vote_content(RULE_ID) and is_vote_content(rule_id("kn"))


# =========================================================================== neighbours
def vote_neighbours(rec, info=None):
    """The vote's neighbour list [(gid, w)] from a selection-audit record (D3)."""
    return P.neighbours_from_decisions(rec, dedup=DEDUP, K=K, tau=TAU, reps_first=REPS_FIRST,
                                       info=info, hits_used=HITS_USED)


def required_genomes(rec):
    """Genome ids whose PGFam sets a vote build of this ASV can look up: the vote's neighbours
    (reps_first=False) and E3's neighbours (reps_first=True; the vote genome is priced by E3 at
    every selection size). Both lists are needed: with reps_first=False a conspecific assembly can replace a
    rep's species slot (pfunc_estimator.required_genomes(..., reps_first=False) is the same
    neighbour set plus clade members). [] for a record without reps."""
    if not rec or not rec.get("selected"):
        return set()
    out = {g for g, _ in vote_neighbours(rec)}
    out |= {g for g, _ in P.neighbours_from_decisions(rec, dedup=DEDUP, K=K, tau=TAU,
                                                      reps_first=True, hits_used=HITS_USED)}
    return out


def _get(sets, gid):
    if sets is None:
        return None
    return sets.get(str(gid))


def keep_filter(neighbours, sets, fetched=None):
    """Drop neighbours absent from `sets` (PGFamStore or {gid: set}) or with an empty set
    (flux_gem.py:98-99). Returns (kept [(gid, w)], diag). fetched: ids whose set was fetched from
    BV-BRC for this run (their share of the kept weight is recorded)."""
    kept, n_missing, n_empty, w_drop = [], 0, 0, 0.0
    for g, w in neighbours:
        s = _get(sets, g)
        if s is None:
            n_missing += 1
            w_drop += float(w)
        elif not len(s):
            n_empty += 1
            w_drop += float(w)
        else:
            kept.append((str(g), float(w)))
    wall = sum(float(w) for _, w in neighbours)
    wkept = sum(w for _, w in kept)
    wf = sum(w for g, w in kept if fetched and g in fetched)
    # id1's neighbour is fixed BEFORE the filter: the (first) neighbour of the largest weight,
    # w = 1 (the best stage-0 survivor, or the first rep in the no-survivor fallback); it may
    # itself be dropped, so the first kept neighbour is recorded separately
    id1 = None
    if neighbours:
        wmax = max(float(w) for _, w in neighbours)
        id1 = next(str(g) for g, w in neighbours if float(w) == wmax)
    diag = {"n_raw": len(neighbours), "n_neighbours": len(kept), "n_missing": n_missing,
            "n_empty": n_empty,
            "excluded_weight_share": (wall - wkept) / wall if wall else 0.0,
            "fetched_weight_share": wf / wkept if wkept else 0.0,
            "id1_neighbour": id1,
            "id1_neighbour_kept": bool(id1 is not None and any(g == id1 for g, _ in kept)),
            "first_kept_neighbour": kept[0][0] if kept else None}
    return kept, diag


# =========================================================================== vote
def vote(kept, sets):
    """q over the kept neighbours: {pgfam: q} (every family some kept neighbour carries), and
    the voted families [p with q >= THR] in sorted order."""
    if not kept:
        return {}, []
    w = np.array([x for _, x in kept], dtype=np.float64)
    num = {}
    for (g, wj) in kept:
        for p in _get(sets, g):
            num[p] = num.get(p, 0.0) + wj
    tot = w.sum()
    q = {p: float(v / tot) for p, v in num.items()}
    voted = sorted(p for p, x in q.items() if x >= THR)
    return q, voted


def carriers(kept, sets, voted, topc=TOPC):
    """{voted family: [carrier gids in -w order, at most topc]} (flux_gem.py:123-130)."""
    order = sorted(range(len(kept)), key=lambda j: -kept[j][1])
    vs = set(voted)
    cs = {p: [] for p in voted}
    for j in order:
        g = kept[j][0]
        for p in _get(sets, g):
            if p in vs and len(cs[p]) < topc:
                cs[p].append(g)
    return cs


# =========================================================================== genome dicts
def fam_fns(gd):
    """({pgfam: set of function strings}, function strings found only on PGFam-less features)
    of one genome dict (flux_gem.py:201-212: the top-level pgfam_id, empty strings skipped)."""
    by, with_pg, without = {}, set(), set()
    for ft in gd.get("features", []):
        fns = [f for f in (ft.get("functions") or []) if f]
        p = ft.get("pgfam_id")
        if p:
            by.setdefault(p, set()).update(fns)
            with_pg.update(fns)
        else:
            without.update(fns)
    return by, without - with_pg


def f2_functions(rep_dicts):
    """Function strings found only on PGFam-less features of a built rep, unioned over reps."""
    out = set()
    for gd in rep_dicts:
        out |= fam_fns(gd)[1]
    return out


def choose_donors(carrier_lists, load):
    """Walk each voted family's carriers (rank 0..) to the first whose dict (load(gid) -> dict
    or None) has a feature with that pgfam_id. Returns (donors {p: (gid, rank, sorted fns)},
    no_donor [p], diag). Genome dicts are loaded once per call."""
    ff, failed = {}, set()

    def fams_of(g):
        if g not in ff:
            gd = load(g)
            if gd is None:
                failed.add(g)
                ff[g] = None
            else:
                ff[g] = fam_fns(gd)[0]
        return ff[g]

    donors, no_donor, ranks = {}, [], Counter()
    for p in sorted(carrier_lists):
        found = None
        for rank, g in enumerate(carrier_lists[p]):
            by = fams_of(g)
            if by and by.get(p):
                found = (g, rank, sorted(by[p]))
                break
        if found is None:
            no_donor.append(p)
            continue
        donors[p] = found
        ranks[found[1]] += 1
    diag = {"n_no_donor": len(no_donor), "n_fallthrough": sum(v for r, v in ranks.items() if r > 0),
            "donor_rank_counts": {str(r): ranks[r] for r in sorted(ranks)},
            "carriers_unavailable": sorted(failed)}
    return donors, no_donor, diag


def vote_function_weights(q, donors, f2, kn):
    """The vote's function set with its initial probability (step 7): {fn: p0}, and
    {fn: 'vote' | 'f2' | 'vote+f2'} (which route brought it in)."""
    w, route = {}, {}
    for p, (_g, _r, fns) in donors.items():
        for fn in fns:
            w[fn] = max(w.get(fn, 0.0), q[p])
            route[fn] = "vote"
    for fn in f2:
        w[fn] = max(w.get(fn, 0.0), kn.get(fn, 0.0))
        route[fn] = "vote+f2" if route.get(fn) == "vote" else "f2"
    return w, route


def fn_digest(fns):
    """gem_flux_validation/scripts/gf_core.fn_digest: sha256 of the sorted function strings
    (one per line), first 16 hex digits. The benchmark's cons_digest."""
    h = hashlib.sha256()
    for f in sorted(fns):
        h.update(f.encode())
        h.update(b"\n")
    return h.hexdigest()[:16]


# =========================================================================== genome object
def _new_feature(asv, idx, source_feature, function):
    """One merged feature + its CDS exactly as bvbrc_to_kbase_genome.LocalGenomeConverter.
    create_synthetic_genome makes it (lines 1437-1490 at d1d167c) for a function first met on
    source_feature; feature id {asv}_{idx}."""
    feature_id = f"{asv}_{idx}"
    dna_length = len(source_feature.get("dna_sequence", ""))
    protein_seq = source_feature.get("protein_translation", "")
    protein_md5 = hashlib.md5(protein_seq.encode()).hexdigest() if protein_seq else ""
    ontology_terms = json.loads(json.dumps(source_feature.get("ontology_terms", {})))
    if "RAST" not in ontology_terms:
        ontology_terms["RAST"] = []
    if function not in ontology_terms["RAST"]:
        ontology_terms["RAST"].append(function)
    feat = {
        "id": feature_id,
        "type": source_feature.get("type", "gene"),
        "aliases": [list(a) if isinstance(a, list) else a
                    for a in (source_feature.get("aliases", []) or [])],
        "cdss": [f"{feature_id}.CDS"],
        "functions": [function],
        "dna_sequence": source_feature.get("dna_sequence", ""),
        "dna_sequence_length": dna_length,
        "location": [[f"{feature_id}.contig", 1, "+", dna_length]],
        "md5": hashlib.md5(source_feature.get("dna_sequence", "").encode()).hexdigest(),
        "ontology_terms": ontology_terms,
        "protein_md5": protein_md5,
        "protein_translation": protein_seq,
        "protein_translation_length": len(protein_seq),
        "warnings": [],
    }
    cds = dict(feat)
    del cds["cdss"]
    cds["id"] = f"{feature_id}.CDS"
    cds["type"] = "CDS"
    cds["parent_gene"] = feature_id
    return feat, cds, dna_length, protein_md5


def rewrite_features(genome, asv, items, probability):
    """Replace the merged genome's features (in place) by one feature per (function,
    source_feature) in `items` (order = feature ids {asv}_1..N), with feature and CDS
    'probability' = probability[function]; contig_ids/contig_lengths/num_contigs/dna_size,
    cdss, feature_counts and md5 are rebuilt as the merge builds them. Every other key (the
    reps' taxonomy, scientific_name, source_id, gc_content, warnings ...) is kept."""
    genome["features"], genome["cdss"] = [], []
    genome["contig_ids"], genome["contig_lengths"] = [], []
    genome["num_contigs"], genome["dna_size"] = 0, 0
    md5s = []
    for i, (fn, src) in enumerate(items, 1):
        feat, cds, dl, pmd5 = _new_feature(asv, i, src, fn)
        genome["contig_ids"].append(f"{feat['id']}.contig")
        genome["contig_lengths"].append(dl)
        genome["num_contigs"] += 1
        genome["dna_size"] += dl
        if pmd5:
            md5s.append(pmd5)
        feat["probability"] = probability[fn]
        cds["probability"] = probability[fn]
        genome["features"].append(feat)
        genome["cdss"].append(cds)
    genome["feature_counts"] = {
        "CDS": len(genome["cdss"]), "gene": len(genome["features"]),
        "protein_encoding_gene": len(genome["features"]),
        "non_coding_features": len(genome.get("non_coding_features", [])),
    }
    md5s.sort()
    genome["md5"] = hashlib.md5(";".join(md5s).encode()).hexdigest()
    return genome


def first_occurrences(dicts):
    """{function: first source feature carrying it} over genome dicts in order (the merge's
    first-occurrence rule), and the functions in first-occurrence order."""
    first, order = {}, []
    for gd in dicts:
        for ft in gd.get("features", []):
            if not ft.get("functions"):
                continue
            for fn in ft["functions"]:
                if fn not in first:
                    first[fn] = ft
                    order.append(fn)
    return first, order


def vote_items(rep_dicts, donor_dicts, donors, weights):
    """[(function, source feature)] of the vote genome: the reps' functions that are in the vote
    (in merge order, first occurrence among the reps), then the donor-only functions (families
    in sorted order, functions sorted within a family; source = the donor's first feature of
    that family carrying the function)."""
    first, order = first_occurrences(rep_dicts)
    items = [(fn, first[fn]) for fn in order if fn in weights]
    have = {fn for fn, _ in items}
    for p in sorted(donors):
        g, _rank, fns = donors[p]
        gd = donor_dicts[g]
        for fn in fns:
            if fn in have:
                continue
            src = next(ft for ft in gd.get("features", [])
                       if ft.get("pgfam_id") == p and fn in (ft.get("functions") or []))
            items.append((fn, src))
            have.add(fn)
    missing = set(weights) - have
    if missing:   # cannot happen: every weight comes from a rep (F2) or a donor feature
        raise RuntimeError(f"{len(missing)} vote functions without a source feature")
    return items


# =========================================================================== donor dicts
def atomic_cache_loader(cache_dir, builder, fetch, load_source_genome, fetch_source_genome,
                        log=None):
    """load(gid) -> the BV-BRC PATRIC-only source genome dict of a carrier, or None: read from
    cache_dir/{gid}.json when present (load_source_genome: the PATRIC filter on read); else,
    when fetch, built with fetch_source_genome and cached atomically ({gid}.json.tmp.<pid>.
    <thread>, then os.replace, as deployment_d100/build_d100.py does), so two workers fetching
    the same carrier never leave a partial file. A cached file that cannot be read (e.g. a
    truncated file left by a non-atomic writer) is logged and, when fetch, fetched again and
    replaced atomically, so the walk does not fall past a carrier because of a damaged cache
    file. A failed fetch gives None (the walk moves to the next carrier); its temp file is
    removed."""
    def fetch_atomic(gid, path):
        g = fetch_source_genome(str(gid), builder)
        os.makedirs(cache_dir, exist_ok=True)
        tmp = f"{path}.tmp.{os.getpid()}.{threading.get_ident()}"
        try:
            with open(tmp, "w") as f:
                json.dump(g, f)
            os.replace(tmp, path)
        finally:
            if os.path.exists(tmp):
                try:
                    os.remove(tmp)
                except OSError:
                    pass
        return g

    def load(gid):
        path = os.path.join(cache_dir, f"{gid}.json")
        try:
            if os.path.exists(path):
                try:
                    return load_source_genome(path)
                except Exception as exc:  # noqa: BLE001
                    if log:
                        log(f"[vote] carrier {gid}: cached {path} unreadable "
                            f"({type(exc).__name__}: {str(exc)[:120]})"
                            + ("; fetching it again" if fetch else "; skipped (no fetch)"))
                    if not fetch:
                        return None
                    return fetch_atomic(gid, path)
            if not fetch:
                return None
            return fetch_atomic(gid, path)
        except Exception as exc:  # noqa: BLE001
            if log:
                log(f"[vote] carrier {gid} unavailable: {type(exc).__name__}: {str(exc)[:120]}")
            return None
    return load


# =========================================================================== one ASV
class NoUsableNeighbour(Exception):
    """D6: an answered ASV whose neighbours are all absent from the PGFam store or empty."""


def vote_content(rec, rep_dicts, sets, load, fetched=None):
    """The vote for one answered ASV, up to the function set (no genome object, no pricing).

    rec: the selection-audit record; rep_dicts: the BUILT reps' dicts (build order); sets: the
    PGFam store; load: gid -> genome dict or None (donor walk-down).
    Returns {'weights': {fn: p0}, 'route': {fn: route}, 'donors': {p: (gid, rank, fns)},
    'donor_dicts': {gid: dict}, 'diag': {...}}. Raises NoUsableNeighbour (D6)."""
    info = {}
    nb = vote_neighbours(rec, info=info)
    kept, kd = keep_filter(nb, sets, fetched)
    if not kept:
        raise NoUsableNeighbour(
            f"no usable neighbour ({kd['n_raw']} neighbours, {kd['n_missing']} absent from the "
            f"PGFam store, {kd['n_empty']} with an empty PGFam set)")
    q, voted = vote(kept, sets)
    cs = carriers(kept, sets, voted)
    cache = {}

    def load_once(g):
        if g not in cache:
            cache[g] = load(g)
        return cache[g]
    donors, no_donor, dd = choose_donors(cs, load_once)
    n = len(rep_dicts)
    prev = Counter()
    for gd in rep_dicts:
        prev.update({fn for ft in gd.get("features", []) for fn in (ft.get("functions") or [])})
    kn = {fn: c / n for fn, c in prev.items()} if n else {}
    f2 = f2_functions(rep_dicts)
    weights, route = vote_function_weights(q, donors, f2, kn)
    donor_ids = list(dict.fromkeys(g for p in sorted(donors) for g in [donors[p][0]]))
    diag = {"rule_id": None, "neighbour_build": info, **kd,
            "neighbours": [[g, w] for g, w in kept],
            "n_families_seen": len(q), "n_voted_families": len(voted),
            "voted_families": {p: q[p] for p in voted},
            "donors": {p: [g, r] for p, (g, r, _f) in sorted(donors.items())},
            "no_donor_families": no_donor, **dd,
            "donor_genomes": donor_ids,
            "f2_functions": sorted(f2), "n_f2": len(f2),
            "n_functions": len(weights),
            "n_functions_by_route": dict(Counter(route.values()))}
    return {"weights": weights, "route": route, "donors": donors,
            "donor_dicts": {g: cache[g] for g in donor_ids}, "diag": diag}


_SUMMARY_KEYS = ("applied", "reason", "rule_id", "n_built", "n_raw", "n_neighbours", "n_missing", "n_empty",
                 "excluded_weight_share", "fetched_weight_share", "n_voted_families",
                 "n_no_donor", "n_fallthrough", "n_f2", "n_functions", "n_donor_genomes",
                 "pricing", "pricing_error")


def summary(diag):
    """The compact per-ASV record for the manifest entry (full diagnostics: provenance)."""
    out = {k: diag[k] for k in _SUMMARY_KEYS if k in diag}
    if "donor_genomes" in diag:
        out["n_donor_genomes"] = len(diag["donor_genomes"])
    return out


def counts(entries):
    """Run-level counts over manifest entries' 'content' summaries (for _meta['content_run']).
    n_pricing_errors: vote genomes kept at their initial p because E3 raised (the vote itself
    stands; Andrew, 2026-12-17)."""
    applied, reasons, nd, nf, nfa, npe = 0, Counter(), 0, 0, 0, 0
    pricing = Counter()
    for e in entries:
        c = (e or {}).get("content")
        if not c:
            continue
        if c.get("applied"):
            applied += 1
            nd += int(c.get("n_no_donor") or 0)
            nfa += int(c.get("n_fallthrough") or 0)
            nf += 1 if c.get("n_no_donor") else 0
            npe += 1 if c.get("pricing_error") else 0
            pricing.update(c.get("pricing") or {})
        else:
            r = str(c.get("reason"))
            reasons["error" if r.startswith("error:") else
                    ("no usable neighbour" if r.startswith("no usable neighbour") else r)] += 1
    return {"n_applied": applied, "not_applied_by_reason": dict(reasons),
            "n_no_donor_families": nd, "n_asvs_with_no_donor_family": nf,
            "n_donor_fallthroughs": nfa, "n_pricing_errors": npe,
            "pricing_feature_counts": dict(pricing)}
