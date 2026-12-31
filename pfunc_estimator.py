#!/usr/bin/env python
"""
pfunc_estimator.py -- production E3 feature probabilities for prFBA synthetic genomes.

The shipped feature probability is k/n: the share of an ASV's n built source genomes that
carry the merged feature's BV-BRC product string (codiffusion_bioreactor/
bvbrc_to_kbase_genome.py:1105-1197). Stage E (region_validation/shared_reference) selected
a better estimator, E3 (`E3|K=100|tau=0.02|genome|family|alpha=2`, no isotonic map), and
Stage O showed it lowers truth-absent flux for multi-genome selections (n >= 2). This module
is the production port of E3, in the PGFam namespace, per the integration spec
(scratchpad INTEGRATION_SPEC.md, 2026-11-11).

Sources (abbreviations used in the docstrings below):
  PE = region_validation/shared_reference/scripts/pfunc_estimators.py (sha256 47d5b6c1...)
       PE:332-361  stage0_lists  (stage-0 filter, identity sort, genome dedup)
       PE:562-591  clade back-off and members (family -> order, MIN_CLADE, pi = mean)
       PE:679-745  compute_Q     (weights, fallback to reps, formula, clamping)
  OT = region_validation/shared_reference/scripts/objective_tuning.py
       OT:244-269  est_role_probabilities (q of a set-valued function from a weights record)

What E3 does, for one ASV:
  1. Neighbours: the selected reps first, then the stage-0 survivors of the (first 100) hits
     sorted by (-identity, -align_score) (stable), one per species (production default;
     the benchmark's genome dedup was a species dedup because its panel held one genome per
     species), K = 100 in total, weighted w_j = exp(-(id_1 - id_j)/tau), tau = 0.02.
  2. Clade prior: the anchor's (the first BUILT selected rep, normally selected[0]) NCBI
     family, else order, with >= 3 member
     species among the PGFam-cached genomes (one genome per species, <= 100 species);
     pi_c(f) = share of members carrying f; none admissible -> no prior.
  3. q_f = (sum_j w_j x_jf + alpha*has*pi_c(f)) / (sum_j w_j + alpha*has), alpha = 2,
     x_jf = 1[PGFams(f) & PGFams(g_j) non-empty]; q >= 1-1e-9 -> 1, q <= 1e-12 -> 0.
  4. For every selection size: n >= MIN_N = 1 built source genomes, n = 1 included (Andrew,
     2026-12-17). Stage O established E3's gain at n >= 2; MIN_N was 2 until then, and n = 1
     kept k/n = 1.0. `--pfunc-min-n 2` restores that, and every build records the min_n it ran
     with (manifest _meta.pfunc.min_n, per-ASV 'pfunc' diagnostics), so the shipped n >= 2 builds
     and their texts are unchanged.
     The BUILDERS' CLI (since 2026-12-30, Andrew's decision 5) does not run E3 on a genome built
     from ONE source genome: --e3-n1 off (the default) gives every feature of it p = 1
     (N1_UNIFORM_REASON), arm A of gem_flux_validation/E3_N1_FLUX_PREDECLARE.md, whose test found
     E3 at n = 1 worse on full-length 16S. The library keeps E3_N1_DEFAULT 'on' (every caller
     that builds the contexts itself is unchanged); the stamps name 'off' (E3_N1_MODES).

Memory / IO contract. The shared PGFam cache (bvbrc_cache/genome_gene_families.json, ~5 GB,
genome_id -> sorted PGFam list) is NEVER json.load-ed and NEVER rewritten here. PGFamStore
streams it ONCE per batch with ijson (call `required_genomes` for every ASV of a run, union
the ids, then one `PGFamStore.ensure(all_ids, ...)`); missing genomes can be fetched from
BV-BRC into a per-run side file (failures are never stored).

Public API (see each docstring):
  constants K, TAU, ALPHA, MIN_CLADE, MIN_N, HITS_USED, COV_MIN, SWED_MAX, FAMILY_FLOOR,
            MAX_CLADE_SPECIES, CLADE_RANKS
  species_key(species, genome_id)
  neighbours_from_decisions(rec, dedup='species', K=K, tau=TAU, reps_first=True, info=None,
                            hits_used=HITS_USED)
  neighbours_from_hits(hit_record, reps=None, dedup='genome', K=K, tau=TAU,
                       hits_used=HITS_USED, reps_first=True, info=None)
  load_taxdb(nodes_dmp=None, names_dmp=None, merged_dmp=None)   (ncbi_taxdump.load_taxdb)
  resolve_taxid(taxid, taxdb) ; taxdump_of(taxdb)
  build_clade_catalogue(cache_path=..., taxdb=None, out_path=..., log=print)
  load_clade_catalogue(path=...) -> CladeCatalogue ; catalogue_is_current(cat, cache_path)
  catalogue_meta(path) ; catalogue_meta_is_current(meta, cache_path)
  catalogue_taxonomy_ok(meta) ; catalogue_taxonomy_message(...) ; CatalogueTaxonomyError
  catalogue_rebuild_command(cache_path, out_path)   (CLI: `pfunc_estimator.py build-catalogue`)
  clade_members(anchor_gid, catalogue, exclude_species=None, exclude_genomes=None,
                taxdb=None, min_clade=MIN_CLADE, max_species=MAX_CLADE_SPECIES)
  excluded_species_ids(exclude_species, meta=None, species_keys=None)   (clade_members'
        exclusions: species keys as given, any other id with its current id)
  CladeCatalogue.species_keys
  PGFamStore (ensure / fetch_missing / save / load / get)
  prior_anchor(rec, built_ids=None)
  required_genomes(rec, catalogue, dedup='species', K=K, tau=TAU, taxdb=None,
                   hits_used=HITS_USED, anchors=None)
  e3_probabilities(feature_pgfams, neighbours, members, store, alpha=ALPHA, ...)
  resolve_feature_pgfams(genome_obj, sources)
  source_digest(src) ; source_digests(genome_ids, sources)
  apply_to_genome(genome_obj, q_by_fid)
  reweight_asv(genome_obj, rec, sources, store, catalogue, n_built, mode='e3', ...,
               built_ids=None)
  estimator_metadata(dedup='species', mode='e3', min_n=MIN_N)
  probability_description(pfunc_meta=None, entry_pfunc=None)   (metadata text)
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import sys
import time
from collections import Counter

import ncbi_taxdump as NT
import select_references as S

ROOT = os.path.dirname(os.path.abspath(__file__))
DEFAULT_PGFAM_CACHE = os.path.join(ROOT, "bvbrc_cache", "genome_gene_families.json")
# PRGR_PGFAM_CATALOGUE names another clade catalogue for every step that reads the default (as
# PRGR_FUNCTION_CATALOGUE does for the function namespace): the way to give a whole run, including
# steps with no catalogue option, the file rebuilt after a merged.dmp refusal
# (rebuilt_catalogue_path; catalogue_taxonomy_message says so).
DEFAULT_CATALOGUE = os.path.abspath(os.environ.get("PRGR_PGFAM_CATALOGUE") or
                                    os.path.join(ROOT, "bvbrc_cache", "e3_clade_catalogue.json"))
# How a run is given another PGFam catalogue (NEW is replaced by the path when it is known)
GIVE_CATALOGUE = ("--pfunc-catalogue NEW, or PRGR_PGFAM_CATALOGUE=NEW for every step that reads "
                  "the default; deployment_d100/d100_pipeline.sh: CATALOGUE=NEW")
# This tree's own copies of the NCBI taxdump (git-ignored, so absent in the worktrees). They are
# the first place ncbi_taxdump.taxdump_paths() looks after PRGR_TAXDUMP_DIR, not the dump in use:
# load_taxdb() and build_clade_catalogue() take the three files of ONE dump from taxdump_paths()
# (the live checkout's when this tree has none), merged.dmp included (2026-12-28).
TAXDUMP_NODES = os.path.join(ROOT, "nodes.dmp")
TAXDUMP_NAMES = os.path.join(ROOT, "names.dmp")
TAXDUMP_MERGED = os.path.join(ROOT, "merged.dmp")

# --------------------------------------------------------------------------- constants
K = 100                 # neighbours kept (PE:136 K3 = 100; selected.json families.E3)
TAU = 0.02              # identity-decay length scale (PE:135 TAU3; selected tau)
ALPHA = 2.0             # clade-prior pseudo-count, in units of neighbour weight (selected alpha)
MIN_CLADE = 3           # admissible clade: >= 3 member species (PE:144)
MIN_N = 1               # E3 prices EVERY selection size, n = 1 included (Andrew, 2026-12-17:
#                         "proceed with E3 even for n=1"). Up to then it was 2 (Stage O's gain is
#                         established only at n >= 2) and n = 1 kept k/n = 1.0. A build still
#                         records its own min_n (manifest _meta.pfunc.min_n, per-ASV diagnostics),
#                         and --pfunc-min-n 2 reproduces the earlier released behaviour exactly.
# E3 on a genome built from ONE source genome (n = 1). 'on' = E3 prices it like any other n
# (2026-12-17 to 2026-12-30, the library default, so every caller that builds the contexts itself
# keeps that); 'off' = no E3 at n = 1: every feature of such a genome has p = 1 (arm A of
# gem_flux_validation/E3_N1_FLUX_PREDECLARE.md). The builders' --e3-n1 defaults to 'off' since
# 2026-12-30 (Andrew's decision 5: the test found E3 at n = 1 worse on full-length 16S, BH q 0.0006,
# and no arm better). A manifest without _meta.pfunc 'e3_n1' was built 'on'.
E3_N1_MODES = ("off", "on")
E3_N1_DEFAULT = "on"
N1_UNIFORM_REASON = ("single source genome: p = 1 on every feature, E3 not applied at n = 1 "
                     "(--e3-n1 off)")
HITS_USED = 100         # first 100 hits (PE:129 HITS_USED); d100 records hold exactly 100
MAX_CLADE_SPECIES = 100  # production prior: at most 100 member species (sha1-ordered cap)
CLADE_RANKS = ("family", "order")   # Stage E start = family, back off to order (PE:569-583)
# stage-0 knobs: calibrate_pfunc.STAGE0 == select_references.DEFAULT_KNOBS (PE:128)
COV_MIN = S.DEFAULT_KNOBS["cov_min"]            # 0.90
SWED_MAX = S.DEFAULT_KNOBS["swed_max"]          # 0.02
FAMILY_FLOOR = S.DEFAULT_KNOBS["family_floor"]  # 0.865
Q_ONE = 1 - 1e-9        # PE:743  q >= 1-1e-9 -> 1.0
Q_ZERO = 1e-12          # PE:744  q <= 1e-12  -> 0.0

ESTIMATOR_NAME = "E3"
ESTIMATOR_ID = "E3|K=100|tau=0.02|family->order|alpha=2|PGFam"


# =========================================================================== neighbours
def species_key(species, genome_id) -> str:
    """Production species-dedup key: select_references._norm(species), or 'genome:<id>' when
    the BV-BRC species is blank (decisions carry no taxon_id, so PE:356-357's 'taxon:<id>'
    fallback is not available; spec 'Amendments')."""
    return S._norm(species) or f"genome:{genome_id}"


def _weights(ids, tau):
    """w_j = exp(-(id_1 - id_j)/tau), id_1 = the best identity in the list (PE:706-711;
    PE uses ids[0], which is the maximum because the list is identity-sorted; with reps
    first the maximum is taken explicitly, and the exact-tie reps get w = 1)."""
    if not ids:
        return []
    id1 = max(ids)
    return [math.exp(-(id1 - x) / tau) for x in ids]


def _assemble(reps, survivors, dedup, K, tau, reps_first, info):
    """reps: [(gid, identity|None, species)], survivors: [(gid, identity, species)] already
    sorted. Returns [(gid, w)]. Shared by both neighbour builders."""
    if dedup not in ("species", "genome"):
        raise ValueError(f"dedup must be 'species' or 'genome', not {dedup!r}")

    def key(g, sp):
        return species_key(sp, g) if dedup == "species" else g

    out, seen, seen_g = [], set(), set()
    if reps_first:
        for g, x, sp in reps:
            if g in seen_g:
                continue
            seen_g.add(g)
            seen.add(key(g, sp))
            out.append([g, x])
    for g, x, sp in survivors:
        if len(out) >= K:
            break
        if g in seen_g:          # a rep, or (genome mode) an already-kept genome
            continue
        k = key(g, sp)
        if k in seen:            # species (or genome) already represented
            continue
        seen.add(k)
        seen_g.add(g)
        out.append([g, x])
    out = out[:K]
    if info is not None:
        info["n_reps"] = len(reps)
        info["n_stage0"] = len(survivors)
        info["n_neighbours"] = len(out)
        info["fallback_reps"] = False
    if not out:
        # PE:702-704: no stage-0 survivor in the first 100 hits -> the reps, each w = 1
        fb, seen_fb = [], set()
        for g, _x, _sp in reps:
            if g not in seen_fb:
                seen_fb.add(g)
                fb.append((g, 1.0))
        if info is not None:
            info["fallback_reps"] = bool(fb)
            info["n_neighbours"] = len(fb[:K])
        return fb[:K]
    known = [x for _, x in out if x is not None]
    if not known:
        return [(g, 1.0) for g, _ in out]
    id1 = max(known)
    # a rep whose identity is unknown is treated as an exact tie (w = 1)
    ids = [id1 if x is None else x for _, x in out]
    return list(zip([g for g, _ in out], _weights(ids, tau)))


def neighbours_from_decisions(rec, dedup="species", K=K, tau=TAU, reps_first=True, info=None,
                              hits_used=HITS_USED):
    """E3 neighbour list from a select_references audit record (what build_for_asv has).

    rec['selected'] : reps, anchor first (genome_id, identity, species, ...)
    rec['decisions']: every hit in rank order with identity (4 dp), align_score, coverage
                      (round(min(aligned_len/asv_len, 1), 4), the stage-0 formula),
                      edlib_agreement (round(|SW-edlib|, 4) from raw identities, None passes),
                      genome_id, species, stage.
    Only the first `hits_used` (100) decisions by rank enter, as PE's top[:100] (PE:409) and
    neighbours_from_hits; every d100 audit holds exactly 100, so the cap matters only for an
    audit made at a deeper record depth.
    Stage 0 (PE:332-347, select_references DEFAULT_KNOBS): coverage >= 0.90, agreement
    <= 0.02 (None passes), identity >= 0.865. Decisions store identity rounded to 4 dp, so a
    raw identity in [0.86495, 0.865) would pass on the field alone; such a hit carries
    stage == 'identity_floor' (select_references l.311-313 tests the raw identity), and is
    rejected here too, so the survivor set equals select_references' stage-0 survivors.
    Survivors are sorted by (-identity, -align_score) (stable over rank order, PE:349) and
    deduplicated (dedup='species': species_key; dedup='genome': genome_id, PE:350-355),
    after the reps (reps_first=True: production rule, reps' species/genomes are skipped),
    K in total. Weights: exp(-(id_1 - id_j)/tau). Fallback (no neighbour at all): the reps
    at w = 1 (PE:702-704). Identities are the audit's 4-dp values (raw identities are not in
    the audit); the hit identities are themselves 4-dp in both the benchmark and the d100
    deployments, so this equals neighbours_from_hits(reps first) there (fidelity review).

    Returns [(genome_id, w)]. `info` (dict, optional) receives n_reps, n_stage0,
    n_neighbours, fallback_reps.
    """
    reps = []
    for s in rec.get("selected") or []:
        reps.append((str(s["genome_id"]), s.get("identity"), s.get("species")))
    decs = list(rec.get("decisions") or [])
    # first `hits_used` by rank (stable: decisions are stored in rank order; a missing rank
    # keeps its stored position)
    order = sorted(range(len(decs)), key=lambda i: (decs[i].get("rank")
                                                    if decs[i].get("rank") is not None else i, i))
    decs = [decs[i] for i in order[:hits_used]]
    surv = []
    for d in decs:
        cov = d.get("coverage")
        agree = d.get("edlib_agreement")
        ident = d.get("identity")
        if cov is None or ident is None or cov < COV_MIN:
            continue
        if agree is not None and agree > SWED_MAX:
            continue
        if ident < FAMILY_FLOOR or d.get("stage") == "identity_floor":
            continue
        surv.append(d)
    surv.sort(key=lambda d: (-d["identity"], -d["align_score"]))
    survivors = [(str(d["genome_id"]), float(d["identity"]), d.get("species")) for d in surv]
    return _assemble(reps, survivors, dedup, K, tau, reps_first, info)


def stage0_hits(top, asv_len):
    """select_references stage 0 applied to raw hits exactly as PE:337-348:
    coverage = round(min(aligned_len/L, 1), 4) >= cov_min; agree = round(|identity -
    edlib_identity|, 4) <= swed_max when edlib_identity is not None; identity >=
    family_floor. Returns the survivors sorted by (-identity, -align_score) (stable)."""
    L = asv_len or 1
    surv = []
    for h in top:
        ident = h["identity"]
        cov = round(min(h["aligned_len"] / L, 1.0), 4)
        ei = h.get("edlib_identity")
        agree = None if ei is None else round(abs(ident - ei), 4)
        if cov < COV_MIN:
            continue
        if agree is not None and agree > SWED_MAX:
            continue
        if ident < FAMILY_FLOOR:
            continue
        surv.append(h)
    surv.sort(key=lambda h: (-h["identity"], -h["align_score"]))
    return surv


def neighbours_from_hits(hit_record, reps=None, dedup="genome", K=K, tau=TAU,
                         hits_used=HITS_USED, reps_first=True, info=None):
    """E3 neighbour list from a raw alignment-hit record (align_hits / fold hits format:
    asv_len, top20 = [{rank, genome_id, identity, edlib_identity, aligned_len, align_score,
    lineage{Species}}...]). Used by the panel gate, where reps come from a re-selection.

    Stage 0 exactly as PE:332-361 on top20[:hits_used] (stage0_hits), sort (-identity,
    -align_score) stable, dedup by genome_id (dedup='genome', PE:350-355, the Stage E/O
    configuration) or by species_key(lineage.Species, genome_id) (dedup='species', the
    production rule), K total, w = exp(-(id_1 - id_j)/tau).

    reps: optional list of genome ids or dicts with 'genome_id' (and optionally 'species',
    'identity'). With reps_first=True they lead the list (production rule); with
    reps_first=False the list is PE's pure identity order and the reps serve only as the
    fallback when nothing survives stage 0 (PE:702-704, w = 1). A rep's identity is its best
    identity among this record's hits (else the dict's identity, else treated as a tie);
    its species is the dict's 'species', else its hit lineage Species.
    """
    top = (hit_record.get("top20") or [])
    surv = stage0_hits(top[:hits_used], hit_record.get("asv_len"))
    # a rep's identity: its first (= best) stage-0 survivor copy, else its best hit copy
    best_id, best_sp = {}, {}
    for h in surv:
        g = str(h["genome_id"])
        if g not in best_id:
            best_id[g] = float(h["identity"])
            best_sp[g] = (h.get("lineage") or {}).get("Species")
    for h in top:
        g = str(h["genome_id"])
        if g in best_id and g in best_sp:
            continue
        x = float(h["identity"])
        if g not in best_id or x > best_id[g]:
            best_id[g] = x
        best_sp.setdefault(g, (h.get("lineage") or {}).get("Species"))
    rep_list = []
    for r in reps or []:
        if isinstance(r, dict):
            g = str(r["genome_id"])
            x = best_id.get(g, r.get("identity"))
            sp = r.get("species") if r.get("species") is not None else best_sp.get(g)
        else:
            g = str(r)
            x = best_id.get(g)
            sp = best_sp.get(g)
        rep_list.append((g, None if x is None else float(x), sp))
    survivors = [(str(h["genome_id"]), float(h["identity"]),
                  (h.get("lineage") or {}).get("Species")) for h in surv]
    return _assemble(rep_list, survivors, dedup, K, tau, reps_first, info)


# =========================================================================== taxonomy
def load_taxdb(nodes_dmp=None, names_dmp=None, merged_dmp=None):
    """taxopy TaxDb WITH merged.dmp: ncbi_taxdump.load_taxdb, the one loader of PrGR's taxdump
    (keep_files=True, so the dump files are never deleted; cached per process and per dump).
    Without arguments the dump is ncbi_taxdump.taxdump_paths() (PRGR_TAXDUMP_DIR, else this
    tree's root, else the live checkout); a positional (nodes, names) pair keeps working and takes
    merged.dmp from beside nodes.dmp (or beside its real path), never from another dump
    (MergedDmpMissing when there is none). Several GB of RAM and about a minute to load.
    Because ncbi_taxdump keeps the TaxDb it returns, dropping one's own reference frees nothing:
    a caller done with the taxonomy also calls ncbi_taxdump.release_taxdb()."""
    return NT.load_taxdb(nodes_dmp, names_dmp, merged_dmp)


def _taxid_of(genome_id):
    try:
        return int(str(genome_id).split(".")[0])
    except (TypeError, ValueError):
        return None


def resolve_taxid(taxid, taxdb):
    """(species_taxid, family_name, order_name) for an NCBI taxid via taxopy; missing ranks
    are None (the production analogue of the panel's 'unclassified_*' placeholders, spec
    'Amendments'); an unknown taxid (a deleted taxon, or any taxopy failure) -> (None, None, None).

    A retired id is first mapped to its current id through the TaxDb's own merged.dmp map
    (ncbi_taxdump.current_taxid_in; a TaxDb without one, or a test double, maps nothing). taxopy
    loaded with merged.dmp keeps the OLD id as the first element of a retired id's lineage, so
    without the mapping a species-rank retired id would be its own species taxid: a second
    'species' beside its current id in the clade index. The species taxid returned is therefore
    always a current id."""
    import taxopy
    if taxid is None:
        return (None, None, None)
    try:
        t = taxopy.Taxon(NT.current_taxid_in(taxdb, int(taxid)), taxdb)
        rn = t.rank_name_dictionary
        rt = t.rank_taxid_dictionary
        sp = rt.get("species")
        return (int(sp) if sp is not None else None, rn.get("family") or None,
                rn.get("order") or None)
    except Exception:
        return (None, None, None)


def taxdump_of(taxdb=None, default=None):
    """(nodes.dmp, names.dmp, merged.dmp) of the dump a clade catalogue is resolved with: what
    its _meta.taxdump stamp (ncbi_taxdump.taxdump_stamp) names.

    A taxopy TaxDb gives the files it was read from (taxopy keeps them as _nodes_dmp, _names_dmp
    and _merged_dmp). One read WITHOUT merged.dmp (or whose files taxopy does not record) is
    refused with ValueError: its retired ids would resolve to nothing while the stamp claimed the
    fix's rule. Anything else -- None (the builder then loads this very dump itself) or a test
    double such as object() -- gives `default()`, by default ncbi_taxdump.taxdump_paths(): the
    default dump, whose stamp then describes what a real load would have read. That raises
    TaxdumpNotFound or MergedDmpMissing when the dump cannot be found; the builders call this
    before they read or write anything, so a catalogue is never written without a stamp naming
    its dump (a _meta with no 'taxdump' key would pass catalogue_taxonomy_ok as hand-built)."""
    import taxopy
    if isinstance(taxdb, taxopy.TaxDb):
        files = tuple(getattr(taxdb, a, None) for a in ("_nodes_dmp", "_names_dmp", "_merged_dmp"))
        if not all(files) or getattr(taxdb, "oldtaxid2newtaxid", None) is None:
            raise ValueError(
                f"[catalogue] the TaxDb given was read without merged.dmp (its files: {files}): "
                f"genomes filed under a retired taxon id would get no species, family or order. "
                f"Load it with pfunc_estimator.load_taxdb() (ncbi_taxdump.load_taxdb), or pass no "
                f"taxdb. Nothing was written.")
        return files
    return (default or NT.taxdump_paths)()


def build_clade_catalogue(cache_path=DEFAULT_PGFAM_CACHE, taxdb=None, out_path=DEFAULT_CATALOGUE,
                          log=print):
    """Precompute genome -> (species taxid, family, order) for every genome in the shared
    PGFam cache, the universe of clade members for the E3 prior (spec decision 3).

    Streams the cache with ijson.kvitems (one pass; values are only measured for emptiness,
    never kept) -- the cache is never loaded or written. Each genome's taxid is its
    genome_id prefix (as edlib_biopython_hits.py:144); species/family/order come from taxopy
    on the NCBI taxdump WITH merged.dmp (ncbi_taxdump.taxdump_paths(), loaded by load_taxdb),
    and resolve_taxid maps a retired prefix taxid to its current id first, so a genome filed
    under a retired id gets its current species (never a species of its own).
    Genomes whose cached PGFam list is empty (16S-only assemblies or stored failures) are
    excluded from 'genomes' (they would count as members lacking every function) and
    counted in _meta. Genomes with an unknown taxid or no species rank are kept with None
    fields; clade_members never selects them.

    _meta.taxdump is ncbi_taxdump.taxdump_stamp of the dump used (taxdump_of): the three files
    (path, size, mtime_ns) and the marker taxid_rule, which catalogue_taxonomy_ok requires. With
    `taxdb` None that is the default dump, loaded here. A taxopy TaxDb passed in stamps the files
    it was read from (one read without merged.dmp is refused); any other object passed in (the
    tests' object() with a patched resolve_taxid) stamps the default dump, which must then exist.
    The dump is looked up before the cache is read, so a missing dump writes nothing.

    Output JSON (compact): {"_meta": {...}, "genomes": {gid: [species_taxid|null,
    family|null, order|null]}, "taxa": {taxid: [species_taxid|null, family|null,
    order|null]}}; 'taxa' covers every prefix taxid seen (keyed by the prefix as it is, a
    retired id included), for anchors outside the cache.
    Written atomically (tmp + os.replace). Returns the _meta dict.
    """
    import ijson
    t0 = time.time()
    dump = taxdump_of(taxdb)            # before anything is read or written
    stamp = NT.taxdump_stamp(dump)
    st = os.stat(cache_path)
    gids, empty = [], []
    with open(cache_path, "rb") as fh:
        for gid, fams in ijson.kvitems(fh, "", use_float=True):
            if fams:
                gids.append(gid)
            else:
                empty.append(gid)
            if log and (len(gids) + len(empty)) % 20000 == 0:
                log(f"[catalogue] streamed {len(gids) + len(empty)} keys "
                    f"({time.time() - t0:.0f}s)")
    t_stream = time.time() - t0
    if log:
        log(f"[catalogue] {len(gids)} non-empty + {len(empty)} empty keys in {t_stream:.0f}s")
    if taxdb is None:
        if log:
            log(f"[catalogue] loading the taxdump {dump[0]} with merged.dmp ...")
        taxdb = load_taxdb(*dump)
    taxa = {}
    for g in list(gids) + list(empty):
        t = _taxid_of(g)
        if t is not None and t not in taxa:
            taxa[t] = resolve_taxid(t, taxdb)
    merged = NT.load_merged(dump[2])    # the counts below: merged.dmp alone (1.9 MB)
    genomes = {}
    n_bad_id = n_unres = n_nosp = n_nofam = n_noord = 0
    for g in gids:
        t = _taxid_of(g)
        if t is None:
            n_bad_id += 1
            genomes[g] = [None, None, None]
            continue
        sp, fam, order = taxa[t]
        if sp is None and fam is None and order is None:
            n_unres += 1
        if sp is None:
            n_nosp += 1
        if fam is None:
            n_nofam += 1
        if order is None:
            n_noord += 1
        genomes[g] = [sp, fam, order]
    meta = {
        "what": "E3 clade catalogue: PGFam-cached genome -> NCBI species taxid, family, order",
        "source_cache": os.path.abspath(cache_path),
        "source_cache_size": st.st_size,
        "source_cache_mtime": time.strftime("%Y-%m-%dT%H:%M:%S%z", time.localtime(st.st_mtime)),
        "taxdump": stamp,
        "taxid_rule_text": NT.TAXID_RULE_TEXT,
        "n_taxa_retired": sum(1 for t in taxa if t in merged),
        "n_genomes_retired_taxid": sum(1 for g in genomes if _taxid_of(g) in merged),
        "n_cache_keys": len(gids) + len(empty),
        "n_genomes": len(genomes),
        "n_empty_pgfam_lists_excluded": len(empty),
        "empty_pgfam_genomes": sorted(empty),
        "n_genome_id_without_numeric_taxid": n_bad_id,
        "n_unresolved_taxid": n_unres,
        "n_without_species_rank": n_nosp,
        "n_without_family": n_nofam,
        "n_without_order": n_noord,
        "n_taxa": len(taxa),
        "seconds_stream": round(t_stream, 1),
        "seconds_total": round(time.time() - t0, 1),
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "generator": "pfunc_estimator.build_clade_catalogue",
    }
    obj = {"_meta": meta, "genomes": genomes, "taxa": {str(k): list(v) for k, v in taxa.items()}}
    tmp = out_path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, separators=(",", ":"))
    os.replace(tmp, out_path)
    if log:
        log(f"[catalogue] wrote {out_path}: {len(genomes)} genomes, {len(taxa)} taxa "
            f"({time.time() - t0:.0f}s)")
    return meta


class CatalogueTaxonomyError(RuntimeError):
    """A clade catalogue built before the NCBI merged.dmp fix (catalogue_taxonomy_ok False) was
    asked for an anchor's ranks or a clade."""


class CladeCatalogue:
    """In-memory clade catalogue: genomes {gid: (species_taxid, family, order)} (the clade
    member universe = non-empty PGFam-cached genomes) and taxa {taxid: (...)} (anchor
    lookup for genomes outside the cache). Build from build_clade_catalogue's JSON
    (load_clade_catalogue) or directly from dicts (tests). The per-rank species index is
    built lazily on first use.

    A catalogue whose _meta says it was built before the merged.dmp fix (catalogue_taxonomy_ok
    False) can be loaded and inspected (its _meta, its genome count, catalogue_is_current), but
    every reader of its taxonomy -- ranks_for (its genomes, then its stored 'taxa') and the
    species index behind clade_members -- raises CatalogueTaxonomyError instead of answering:
    its rows give a genome filed under a retired taxon id no species (no clade member, no prior
    as an anchor) or the retired id as a species of its own. A catalogue built from dicts with
    no _meta, or a _meta without a 'taxdump' key (hand-built), is answered as before."""

    def __init__(self, genomes, taxa=None, meta=None):
        self.genomes = {str(g): tuple(v) for g, v in genomes.items()}
        self.taxa = {int(t): tuple(v) for t, v in (taxa or {}).items()}
        self.meta = meta or {}
        self.path = None
        self._index = None
        self._species = None
        self.n_taxdb_lookups = 0

    @property
    def taxonomy_ok(self):
        """catalogue_taxonomy_ok(self.meta), read at every call (a test may set .meta)."""
        return catalogue_taxonomy_ok(self.meta)

    @property
    def species_keys(self):
        """Every species taxid this catalogue answers with: those of its genomes and of its stored
        'taxa' (collected with the species index), plus the species of each taxopy lookup that
        ranks_for has stored since. excluded_species_ids excludes such an id as it is, reading no
        dump. CatalogueTaxonomyError for a catalogue built before the merged.dmp fix."""
        if self._species is None:
            self._build_index()
        return self._species

    def require_taxonomy(self):
        """Raise CatalogueTaxonomyError (with the rebuild command) when this catalogue was built
        before the merged.dmp fix. The message makes no claim about what the caller wrote."""
        if not self.taxonomy_ok:
            raise CatalogueTaxonomyError(catalogue_taxonomy_message(
                f"the clade catalogue {self.path or '(given in memory)'}",
                catalogue_rebuild_command(self.meta.get("source_cache") or DEFAULT_PGFAM_CACHE,
                                          rebuilt_catalogue_path(self.path or DEFAULT_CATALOGUE)),
                tail=None, new_path=rebuilt_catalogue_path(self.path or DEFAULT_CATALOGUE)))

    def _build_index(self):
        self.require_taxonomy()
        # rank -> label -> species_taxid -> sorted genome ids (string order)
        idx = {r: {} for r in CLADE_RANKS}
        for g, (sp, fam, order) in self.genomes.items():
            if sp is None:
                continue
            for r, lab in (("family", fam), ("order", order)):
                if lab is None:
                    continue
                idx[r].setdefault(lab, {}).setdefault(sp, []).append(g)
        self._index = {}
        for r, labs in idx.items():
            self._index[r] = {}
            for lab, sps in labs.items():
                # species in the deterministic cap order: smallest sha1(str(species_taxid))
                order_sp = sorted(sps, key=lambda s: hashlib.sha1(str(s).encode()).hexdigest())
                self._index[r][lab] = [(s, sorted(sps[s])) for s in order_sp]
        self._species = {v[0] for v in (*self.genomes.values(), *self.taxa.values())
                         if v[0] is not None}

    def ranks_for(self, genome_id, taxdb=None):
        """(species_taxid, family, order) of a genome: its catalogue entry, else its prefix
        taxid in 'taxa', else a taxopy lookup when `taxdb` is given (a TaxDb, or 'auto' to
        load the default taxdump, with merged.dmp, once), else (None, None, None).
        CatalogueTaxonomyError for a catalogue built before the merged.dmp fix (class doc)."""
        self.require_taxonomy()
        g = str(genome_id)
        v = self.genomes.get(g)
        if v is not None:
            return v
        t = _taxid_of(g)
        if t is not None and t in self.taxa:
            return self.taxa[t]
        if taxdb is not None and t is not None:
            if isinstance(taxdb, str) and taxdb == "auto":
                taxdb = _auto_taxdb()
            v = resolve_taxid(t, taxdb)
            self.taxa[t] = v
            if self._species is not None and v[0] is not None:
                self._species.add(v[0])
            self.n_taxdb_lookups += 1
            return v
        return (None, None, None)


_TAXDB = None


def _auto_taxdb():
    """load_taxdb() once per process: the default dump (ncbi_taxdump.taxdump_paths()) with
    merged.dmp. A caller done with the taxonomy frees it in two steps: it sets
    `pfunc_estimator._TAXDB = None` AND calls ncbi_taxdump.release_taxdb(), because the TaxDb
    also stays in ncbi_taxdump.load_taxdb's per-process cache (clearing _TAXDB alone frees no
    memory)."""
    global _TAXDB
    if _TAXDB is None:
        _TAXDB = load_taxdb()
    return _TAXDB


def load_clade_catalogue(path=DEFAULT_CATALOGUE) -> CladeCatalogue:
    """Load build_clade_catalogue's JSON (tens of MB) into a CladeCatalogue (its `path`
    attribute records where it came from). A catalogue built before the merged.dmp fix loads,
    but refuses every taxonomy lookup (CladeCatalogue); its `taxonomy_ok` says so up front."""
    with open(path) as f:
        obj = json.load(f)
    cat = CladeCatalogue(obj["genomes"], obj.get("taxa"), obj.get("_meta"))
    cat.path = os.path.abspath(path)
    return cat


def catalogue_meta(path=DEFAULT_CATALOGUE):
    """The catalogue's _meta only, streamed with ijson (build_clade_catalogue writes _meta
    first, so this reads a few hundred bytes, not the whole file). {} when absent."""
    import ijson
    with open(path, "rb") as fh:
        for k, v in ijson.kvitems(fh, "", use_float=True):
            if k == "_meta":
                return v or {}
    return {}


def catalogue_taxonomy_ok(meta):
    """Whether a clade catalogue's taxonomy is usable: True for a catalogue made by this fix
    (its _meta.taxdump carries ncbi_taxdump's marker: merged.dmp read, retired ids mapped to
    their current id), and for a hand-built catalogue whose _meta has no 'taxdump' key at all.
    False for a catalogue made before the fix (merged None, or no marker): its species keys keep
    retired ids as their own species and its stored 'taxa' answer before taxopy. This is NOT the
    staleness test (catalogue_meta_is_current) and --pfunc-allow-stale-catalogue does not bypass
    it: rebuild with catalogue_rebuild_command()."""
    import ncbi_taxdump as NT
    m = meta or {}
    return "taxdump" not in m or NT.stamp_is_current_rule(m.get("taxdump"))


def rebuilt_catalogue_ok(path):
    """Whether `path` (a rebuilt_catalogue_path) holds a catalogue whose _meta passes
    catalogue_taxonomy_ok: False when it is missing or its _meta cannot be read."""
    if not path or not os.path.isfile(path):
        return False
    try:
        return catalogue_taxonomy_ok(catalogue_meta(path))
    except Exception:                       # ijson / OS errors: a file that cannot be vouched for
        return False


def catalogue_taxonomy_message(source="the clade catalogue", rebuild=None,
                               tail="Nothing was written.", new_path=None, give=None):
    """The refusal text for a catalogue that fails catalogue_taxonomy_ok. `rebuild` is the command
    to print; callers build it with --out rebuilt_catalogue_path(<the refused file>), so the old
    catalogue is kept, and pass that path as `new_path`. Without `rebuild` the default
    catalogue's command and path are used. `give` says how a run is given the new file
    (GIVE_CATALOGUE; NEW stands for the path). When `new_path` already holds a catalogue that
    passes (rebuilt_catalogue_ok), the text names it instead of the rebuild command, so a
    second refused run does not rebuild it again. `tail` closes it: the default suits a refusal
    made before anything is written (the builders' preflight); a refusal at the moment of use
    (CladeCatalogue.require_taxonomy) passes None, as it cannot know what its caller wrote
    before."""
    if rebuild is None:
        new_path = rebuilt_catalogue_path(DEFAULT_CATALOGUE)
        rebuild = catalogue_rebuild_command(out_path=new_path)
    give = give or GIVE_CATALOGUE
    head = (f"[pfunc] refusing {source}: it was built before the NCBI merged.dmp fix "
            f"(ncbi_taxdump.{__import__('ncbi_taxdump').TAXID_RULE}), so genomes filed under a "
            f"retired taxon id are missing from its clades or counted as a second species. ")
    if rebuilt_catalogue_ok(new_path):
        body = (f"A catalogue rebuilt by the fix already exists beside it, {new_path}: give the "
                f"run that file ({give.replace('NEW', new_path)}).")
    else:
        body = (f"Rebuild it to a new file, keeping this one (builds made from it name it in "
                f"their provenance), then give the run the new file "
                f"({give.replace('NEW', new_path) if new_path else give}): {rebuild}.")
    return head + body + (f" {tail}" if tail else "")


def catalogue_meta_is_current(meta, cache_path=DEFAULT_PGFAM_CACHE):
    """catalogue_is_current on a catalogue's _meta dict: the size and mtime (to the second,
    local time, as build_clade_catalogue records them) of `cache_path` now equal the ones the
    catalogue was built from."""
    m = meta or {}
    try:
        st = os.stat(cache_path)
    except OSError:
        return False
    mt = time.strftime("%Y-%m-%dT%H:%M:%S%z", time.localtime(st.st_mtime))
    return m.get("source_cache_size") == st.st_size and m.get("source_cache_mtime") == mt


def catalogue_is_current(catalogue, cache_path=DEFAULT_PGFAM_CACHE):
    """True when the catalogue was built from the shared cache as it is now (same size and
    mtime as recorded in _meta). In a stale catalogue, genomes added to the cache since (e.g.
    newly prefetched reps) are not clade members, and anchors among them resolve through
    'taxa' / taxopy instead; the builders therefore refuse a stale catalogue unless
    --pfunc-allow-stale-catalogue. Rebuild with catalogue_rebuild_command()."""
    return catalogue_meta_is_current(_as_catalogue(catalogue).meta, cache_path)


def taxdump_env_flag():
    """'-E PRGR_TAXDUMP_DIR=<dir> ' for a systemd-run command when the variable is set (systemd-run
    does not pass the caller's environment on), else ''. The rebuild commands carry it, so a
    catalogue is rebuilt from the dump the refused run reads."""
    import shlex
    v = os.environ.get("PRGR_TAXDUMP_DIR")
    return f"-E {shlex.quote('PRGR_TAXDUMP_DIR=' + os.path.abspath(v))} " if v else ""


def rebuilt_catalogue_path(path):
    """Where to rebuild a catalogue refused as made before the merged.dmp fix: beside it, with
    '.ncbi-merged-v1' before the extension (e3_clade_catalogue.json ->
    e3_clade_catalogue.ncbi-merged-v1.json). The old file stays where it is, because builds made
    from it name it in their provenance; the run is then given the new file. '.json.gz' counts as
    one extension. A path that already carries the marker (a file at that name refused all the
    same, e.g. written there by code from before the fix) gets '.2' after it, so the rebuild
    never overwrites the refused file."""
    import ncbi_taxdump as NT
    p = os.path.abspath(path)
    tag = "." + NT.TAXID_RULE
    if p.endswith(".json.gz"):
        stem, ext = p[:-len(".json.gz")], ".json.gz"
    else:
        stem, ext = os.path.splitext(p)
    if stem.endswith(tag):
        return f"{stem}.2{ext or '.json'}"
    return f"{stem}{tag}{ext or '.json'}"


def catalogue_rebuild_command(cache_path=DEFAULT_PGFAM_CACHE, out_path=DEFAULT_CATALOGUE):
    """The shell command that rebuilds the clade catalogue (this module's CLI, wrapped in
    systemd-run as the shared machine requires; measured 2026-11-11: 45 s, 2.7 GB peak RSS).
    Carries PRGR_TAXDUMP_DIR when it is set (taxdump_env_flag). Paths are shell-quoted."""
    from shlex import quote as q
    py = os.path.expanduser("~/Documents/py_venv/bin/python")
    return (f"systemd-run --user --unit=e3-catalogue-$(date +%s) --collect -p MemoryMax=8G "
            f"-p MemorySwapMax=0 -p {q('WorkingDirectory=' + ROOT)} {taxdump_env_flag()}--wait "
            f"--pipe {q(py)} {q(os.path.join(ROOT, 'pfunc_estimator.py'))} "
            f"build-catalogue --cache {q(os.path.abspath(cache_path))} "
            f"--out {q(os.path.abspath(out_path))}")


def _as_catalogue(catalogue):
    if isinstance(catalogue, CladeCatalogue):
        return catalogue
    if isinstance(catalogue, dict) and "genomes" in catalogue:
        return CladeCatalogue(catalogue["genomes"], catalogue.get("taxa"), catalogue.get("_meta"))
    return CladeCatalogue(catalogue)


def excluded_species_ids(exclude_species, meta=None, species_keys=None):
    """The species taxids clade_members leaves out (pfunc_strings.clade_members too): every id of
    `exclude_species` as given (int(), so a non-integer id still raises), and for each id that is
    NOT one of the catalogue's `species_keys` (CladeCatalogue.species_keys) also its current NCBI
    id (ncbi_taxdump.current_taxid). The species keys of a catalogue made by the merged.dmp fix are
    current ids (resolve_taxid), while a caller may hold a source's retired id; compared raw, that
    id would keep the source's own species in its clade.

    An id that is one of the species keys is excluded as it is, with no dump read: in a catalogue
    of the fix it is current in the catalogue's own dump, so its mapping is itself. A call whose
    ids are all species keys (the held-out callers pass the source's species as ranks_for gives
    it) therefore reads no dump and answers exactly as before the fix, with or without a dump on
    the machine. merged.dmp is read only when some id is not a species key, and only such ids are
    mapped; `species_keys` None (a caller with no catalogue) treats every id that way.

    The merged.dmp of the mapping, from the catalogue's `meta` (_exclusion_merged):
      - stamped (_meta.taxdump, a catalogue of the fix): the merged.dmp its stamp names, when that
        file is here with the size and mtime_ns the stamp records (ncbi_taxdump.file_stamp, the
        same_dump rule; a stamp that records a bare path matches by the path). Otherwise the
        default dump's (ncbi_taxdump.taxdump_paths()), said ONCE per process on stderr for each
        pair of files, naming both; with no default dump either, ncbi_taxdump.TaxdumpNotFound
        that says to set PRGR_TAXDUMP_DIR (MergedDmpMissing for a dump without merged.dmp) --
        never a quiet unmapped comparison;
      - hand-built (no 'taxdump' key): the default dump's. Where none is found, select_references.
        _dedup_taxon's rule: PRGR_TAXDUMP_DIR set (an explicit directory without a dump is a
        misconfiguration) re-raises TaxdumpNotFound; unset, the raw ids are kept and that is said
        ONCE per process on stderr. MergedDmpMissing always raises.
    The raw id of a mapped id stays beside its current id: a dump other than the catalogue's own
    may have retired one of the catalogue's current ids since. An empty `exclude_species` reads no
    dump."""
    raw = {int(s) for s in (exclude_species or ()) if s is not None}
    keys = species_keys if species_keys is not None else ()
    todo = [s for s in raw if s not in keys]
    if not todo:
        return raw
    merged = _exclusion_merged(meta or {})
    return raw | {NT.current_taxid(s, merged) for s in todo}


#: the stderr notices excluded_species_ids has printed in this process (each key once)
_EXCLUSION_NOTICES: set = set()


def _exclusion_notice(key, text):
    if key not in _EXCLUSION_NOTICES:
        _EXCLUSION_NOTICES.add(key)
        print(text, file=sys.stderr, flush=True)


def _stamped_merged_mismatch(m):
    """Why the merged.dmp a catalogue's stamp names (`m`: the stamp's 'merged' entry) cannot be
    used here, or None when it can: the file exists and, for a stamp that records its size and
    mtime_ns (ncbi_taxdump.file_stamp), still has them."""
    path = m.get("path") if isinstance(m, dict) else m
    if not path:
        return "is not recorded in the catalogue's stamp"
    if not os.path.exists(path):
        return "is not on this machine"
    if isinstance(m, dict):
        try:
            now = NT.file_stamp(path)
        except OSError as exc:
            return f"cannot be read ({exc})"
        if (now["size"], now["mtime_ns"]) != (m.get("size"), m.get("mtime_ns")):
            return (f"is not the file the catalogue was built with (size {now['size']}, mtime_ns "
                    f"{now['mtime_ns']} now; stamped {m.get('size')}, {m.get('mtime_ns')}): it was "
                    f"replaced or modified since")
    return None


def _exclusion_merged(meta):
    """{retired id: current id} for excluded_species_ids (its docstring says which merged.dmp)."""
    if "taxdump" not in meta:                       # hand-built
        try:
            return NT.load_merged()
        except NT.TaxdumpNotFound as exc:
            if os.environ.get("PRGR_TAXDUMP_DIR"):
                raise
            _exclusion_notice(("no_dump",), (
                f"[clade] no NCBI taxdump on this machine ({exc}): exclude_species of a hand-built "
                f"clade catalogue (no _meta.taxdump) is compared as given, so a retired NCBI id "
                f"there does not exclude its current id's species"))
            return {}
    m = (meta.get("taxdump") or {}).get("merged")
    path = m.get("path") if isinstance(m, dict) else m
    why = _stamped_merged_mismatch(m)
    if why is None:
        return NT.load_merged(path)
    try:
        dflt = NT.taxdump_paths()[2]
    except NT.TaxdumpNotFound as exc:
        raise NT.TaxdumpNotFound(
            f"[clade] exclude_species cannot be mapped to current NCBI taxon ids: the catalogue's "
            f"merged.dmp ({path}) {why}, and no default dump was found ({exc}). Set "
            f"PRGR_TAXDUMP_DIR to a directory holding nodes.dmp, names.dmp and merged.dmp of the "
            f"catalogue's NCBI dump") from exc
    now = NT.file_stamp(dflt)
    same = isinstance(m, dict) and ((now["size"], now["mtime_ns"])
                                    == (m.get("size"), m.get("mtime_ns")))
    _exclusion_notice(("stamp", path, os.path.realpath(dflt)), (
        f"[clade] the clade catalogue's merged.dmp {path} {why}: exclude_species is mapped through "
        f"the default dump's {dflt} instead ("
        + ("its size and mtime_ns match the stamp" if same else
           "not the stamped file's size and mtime_ns: another NCBI release may retire other ids")
        + ")"))
    return NT.load_merged(dflt)


def clade_members(anchor_gid, catalogue, exclude_species=None, exclude_genomes=None,
                  taxdb=None, min_clade=MIN_CLADE, max_species=MAX_CLADE_SPECIES):
    """The anchor's E3 clade: (rank | None, [member genome ids]).

    Back-off (PE:569-583, start at family): family, then order. A rank is skipped when the
    anchor's label is None (production analogue of the panel's placeholders, PE:262-263) or
    fewer than `min_clade` member species remain. Members (spec decision 3, production
    substitute for the ~7k species-dereplicated fold reference): catalogue genomes with the
    anchor's label and a species taxid, minus `exclude_genomes` and every genome of a species
    in `exclude_species` (panel gate: the source genome and its species); then ONE genome per
    species, the smallest genome_id (string order); then at most `max_species` species, those
    with the smallest sha1(str(species_taxid)). Unlike PE (where the members were exactly
    the fold reference), the anchor and the reps are members when their clade contains them.
    No admissible rank -> (None, []), i.e. no prior (alpha dropped).

    `exclude_species` may hold retired NCBI ids (excluded_species_ids): an id that is one of the
    catalogue's species keys is excluded as it is, with no dump read (so ids taken from ranks_for
    answer as before the fix, with or without a dump); any other id is excluded together with its
    current id, through the merged.dmp of the catalogue's stamped dump when that file is here
    unchanged, else the default dump's (said once on stderr; TaxdumpNotFound with neither). So a
    source filed under a retired id loses its own species, whose key in the catalogue is the
    current id. A hand-built catalogue maps a non-key id with the default dump; with none found it
    raises when PRGR_TAXDUMP_DIR is set and compares the raw id (said once) when it is not.
    """
    cat = _as_catalogue(catalogue)
    if cat._index is None:
        cat._build_index()
    _sp, fam, order = cat.ranks_for(anchor_gid, taxdb=taxdb)
    exs = excluded_species_ids(exclude_species, cat.meta, cat.species_keys)
    exg = {str(g) for g in (exclude_genomes or ())}
    for rank, lab in (("family", fam), ("order", order)):
        if lab is None:
            continue
        members = []
        for sp, gl in cat._index[rank].get(lab, ()):
            if sp in exs:
                continue
            g = next((x for x in gl if x not in exg), None)
            if g is None:
                continue
            members.append(g)
            if len(members) >= max_species:
                break
        if len(members) >= min_clade:
            return rank, members
    return None, []


# =========================================================================== PGFam store
class PGFamStore:
    """Slim in-memory PGFam sets for the genomes one run needs: {genome_id: frozenset of
    interned PGFam strings} (pattern: region_validation_d100/scripts/genecap_tau0995.py
    Provider / fill_provider). Fill it ONCE per batch with ensure(); do not call ensure()
    per ASV (each call that needs the shared cache streams all ~5 GB of it).

    Absent genomes: get() returns None. Genomes fetched from BV-BRC go to a per-run side
    JSON (never the shared cache; a failed fetch is never stored). save()/load() persist the
    whole store as a slim per-run cache file.
    """

    def __init__(self, sets=None):
        self._sets = {}
        self._intern = {}
        self.missing = set()        # genomes asked for and found nowhere
        self.stats = Counter()
        for g, fams in (sets or {}).items():
            self.add(g, fams)

    # -- core
    def add(self, gid, fams):
        it = self._intern
        self._sets[str(gid)] = frozenset(it.setdefault(f, f) for f in fams)
        self.missing.discard(str(gid))

    def get(self, gid):
        return self._sets.get(str(gid))

    def __contains__(self, gid):
        return str(gid) in self._sets

    def __len__(self):
        return len(self._sets)

    def genome_ids(self):
        return set(self._sets)

    # -- filling
    def ensure(self, gids, cache_path=DEFAULT_PGFAM_CACHE, side_path=None, fetch=False,
               workers=8, log=print):
        """Make every genome in `gids` available if possible: side file first, then ONE
        streaming pass over the shared cache (ijson.kvitems, stops early once every wanted
        genome is found), then (fetch=True) BV-BRC fetch of the rest into `side_path`.
        Returns a stats dict; ids still absent are added to self.missing."""
        want = {str(g) for g in gids} - set(self._sets)
        st = Counter(wanted=len(want))
        if want and side_path and os.path.exists(side_path):
            with open(side_path) as f:
                side = json.load(f)
            for g in list(want):
                if g in side:
                    self.add(g, side[g])
                    want.discard(g)
                    st["from_side_file"] += 1
        if want and cache_path:
            import ijson
            t0 = time.time()
            n = 0
            with open(cache_path, "rb") as fh:
                for g, fams in ijson.kvitems(fh, "", use_float=True):
                    n += 1
                    if g in want:
                        self.add(g, fams)
                        want.discard(g)
                        st["from_shared_cache"] += 1
                        if not want:
                            break
            st["cache_keys_streamed"] = n
            if log:
                log(f"[pgfam] streamed {n} cache keys in {time.time() - t0:.0f}s, "
                    f"{st['from_shared_cache']} wanted genomes found, {len(want)} absent")
        if want and fetch:
            if not side_path:
                raise ValueError("fetch=True needs side_path (never the shared cache)")
            got, err = self.fetch_missing(want, side_path, workers=workers, log=log)
            st["fetched"] = len(got)
            st["fetch_failed"] = err
            want -= set(got)
        self.missing |= want
        st["absent"] = len(want)
        self.stats.update(st)
        return dict(st)

    def fetch_missing(self, gids, side_path, workers=8, log=print):
        """Fetch PGFam sets with prefetch_gene_families.fetch_pgfams (BV-BRC API) into the
        store and merge the successes into `side_path` atomically. An exception is a failure
        and is never stored; an empty list from a successful call is stored (as the shared
        cache does) but counts as unusable in e3_probabilities. Returns (got, n_failed)."""
        from concurrent.futures import ThreadPoolExecutor
        import prefetch_gene_families as PF

        def one(g):
            try:
                return g, PF.fetch_pgfams(g)
            except Exception:
                return g, None
        got, err = {}, 0
        with ThreadPoolExecutor(max(1, int(workers))) as ex:
            for i, (g, fams) in enumerate(ex.map(one, sorted({str(x) for x in gids})), 1):
                if fams is None:
                    err += 1
                else:
                    got[g] = fams
                if log and i % 200 == 0:
                    log(f"[pgfam] fetched {i}/{len(gids)} (failed {err})")
        for g, fams in got.items():
            self.add(g, fams)
        if got:
            side = {}
            if os.path.exists(side_path):
                with open(side_path) as f:
                    side = json.load(f)
            side.update(got)
            _atomic_json(side, side_path)
        return got, err

    # -- persistence
    def save(self, path):
        """Write the slim per-run cache {gid: sorted PGFam list} atomically."""
        _atomic_json({g: sorted(s) for g, s in self._sets.items()}, path)

    @classmethod
    def load(cls, path):
        with open(path) as f:
            return cls(json.load(f))


def _atomic_json(obj, path):
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, separators=(",", ":"))
    os.replace(tmp, path)


def _store_get(store, gid):
    if store is None:
        return None
    return store.get(str(gid))


# =========================================================================== estimator
def e3_probabilities(feature_pgfams, neighbours, members, store, alpha=ALPHA,
                     min_clade=MIN_CLADE, empty_as_missing=True):
    """E3 q for each feature (PE:742-745 semantics; set-valued features as OT:244-269 with
    'any of the feature's PGFams' in place of 'all of the role's ECs', spec amendment):

        q_f = (sum_j w_j 1[S_f & PGF(g_j)] + alpha*has*pi(S_f)) / (sum_j w_j + alpha*has)
        pi(S_f) = share of members m with S_f & PGF(m) non-empty
        q >= 1-1e-9 -> 1.0 ; q <= 1e-12 -> 0.0

    feature_pgfams: {fid: set of PGFam ids}; features with an empty set get no q.
    neighbours: [(gid, w)]; members: [gid] (clade_members output; [] = no clade).
    store: PGFamStore or a plain {gid: set} mapping. Neighbours/members absent from the
    store (or with an empty PGFam set when empty_as_missing, the default: an empty set is a
    16S-only assembly or a stored fetch failure, and counting it would assert that the
    genome lacks every function; 1,802 of the shared cache's 159,753 keys were empty on
    2026-11-11) are excluded and counted. The
    prior needs >= min_clade usable members (the admission rule, re-applied after the
    exclusions), else has = 0 and alpha leaves numerator and denominator (E3 = E1, as PE
    and the Stage O file's alpha = 0 for null clades). If no neighbour is usable and there
    is no prior, no q can be formed: returns {} (the caller keeps k/n) with
    diagnostics['no_estimate'] = True.

    Returns (q_by_fid, diagnostics).
    """
    nb, nb_missing, nb_empty, w_missing = [], 0, 0, 0.0
    for g, w in neighbours:
        s = _store_get(store, g)
        if s is None:
            nb_missing += 1
            w_missing += float(w)
        elif not s and empty_as_missing:
            nb_empty += 1
            w_missing += float(w)
        else:
            nb.append((s, float(w)))
    mem, m_missing, m_empty = [], 0, 0
    for g in members or ():
        s = _store_get(store, g)
        if s is None:
            m_missing += 1
        elif not s and empty_as_missing:
            m_empty += 1
        else:
            mem.append(s)
    has = 1.0 if (mem and len(mem) >= min_clade) else 0.0
    wsum = sum(w for _, w in nb)
    a = float(alpha) * has
    den = wsum + a
    diag = {
        "n_neighbours": len(neighbours), "n_neighbours_used": len(nb),
        "n_neighbours_missing": nb_missing, "n_neighbours_empty": nb_empty,
        "weight_total": round(wsum + w_missing, 6), "weight_missing": round(w_missing, 6),
        "n_members": len(members or ()), "n_members_used": len(mem) if has else 0,
        "n_members_missing": m_missing, "n_members_empty": m_empty,
        "clade_used": bool(has), "clade_dropped_after_missing": bool(members) and not has,
        "alpha_effective": a, "no_estimate": False,
    }
    if den <= 0:
        diag["no_estimate"] = True
        diag["n_features_estimated"] = 0
        return {}, diag
    # carriers: PGFam -> neighbour indices / member indices, restricted to the features' union
    U = set()
    for S_f in feature_pgfams.values():
        if S_f:
            U.update(S_f)
    cn, cm = {}, {}
    for j, (s, _w) in enumerate(nb):
        for p in (U & s if len(U) < len(s) else s & U):
            cn.setdefault(p, []).append(j)
    if has:
        for i, s in enumerate(mem):
            for p in (U & s if len(U) < len(s) else s & U):
                cm.setdefault(p, []).append(i)
    wv = [w for _, w in nb]
    nm = len(mem)
    q = {}
    for fid, S_f in feature_pgfams.items():
        if not S_f:
            continue
        if len(S_f) == 1:
            p = next(iter(S_f))
            num = sum(wv[j] for j in cn.get(p, ()))
            km = len(cm.get(p, ())) if has else 0
        else:
            js, ms = set(), set()
            for p in S_f:
                js.update(cn.get(p, ()))
                if has:
                    ms.update(cm.get(p, ()))
            num = sum(wv[j] for j in js)
            km = len(ms)
        if has:
            num += a * (km / nm)
        x = num / den
        if x >= Q_ONE:
            x = 1.0
        elif x <= Q_ZERO:
            x = 0.0
        q[fid] = x
    diag["n_features_estimated"] = len(q)
    return q, diag


# =========================================================================== genome objects
def _pgfam_aliases(feature):
    out = set()
    for a in feature.get("aliases") or ():
        if isinstance(a, (list, tuple)) and len(a) >= 2 and a[0] == "PGFAM" and a[1]:
            out.add(str(a[1]))
    v = feature.get("pgfam_id")
    if v:
        out.add(str(v))
    return out


def _functions(feature):
    fs = feature.get("functions")
    if fs:
        return [f for f in fs if f]
    f = feature.get("function")
    return [f] if f else []


def resolve_feature_pgfams(genome_obj, sources):
    """Feature -> PGFam set for a merged synthetic genome (spec 'Amendments'):
      (1) own_alias:      the feature's own ['PGFAM', id] alias(es) (copied by the merge from
                          the CDS that introduced the product string);
      (2) product_match:  else the pgfam ids (top-level 'pgfam_id' and PGFAM aliases) of every
                          source-genome CDS whose function string equals the feature's
                          function string (the merge key, functions[0]);
      (3) unresolved:     else no set -- the feature keeps k/n.
    sources: the ASV's built source genome dicts (build_for_asv's `sources`).
    Returns ({fid: set}, counts{own_alias, product_match, unresolved, features}).
    """
    by_product = {}
    for src in sources or ():
        for f in src.get("features") or ():
            pg = _pgfam_aliases(f)
            if not pg:
                continue
            for fn in _functions(f):
                by_product.setdefault(fn, set()).update(pg)
    out, counts = {}, Counter()
    for f in genome_obj.get("features") or ():
        fid = f.get("id")
        counts["features"] += 1
        own = _pgfam_aliases(f)
        if own:
            out[fid] = own
            counts["own_alias"] += 1
            continue
        pm = set()
        for fn in _functions(f):
            pm |= by_product.get(fn, set())
        if pm:
            out[fid] = pm
            counts["product_match"] += 1
        else:
            counts["unresolved"] += 1
    for k in ("own_alias", "product_match", "unresolved", "features"):
        counts.setdefault(k, 0)
    return out, dict(counts)


SOURCE_DIGEST_METHOD = ("sha256 of the JSON list (compact, ensure_ascii=False) of sorted "
                        "[function string, PGFam id or ''] pairs over the genome's features "
                        "(one pair per function x PGFam: the feature's PGFAM alias(es) and "
                        "top-level pgfam_id)")


def source_digest(src):
    """Digest of what E3 reads from one source genome dict: every (function, PGFam) pair
    (SOURCE_DIGEST_METHOD). Feature order does not matter; a changed product string or PGFAM
    alias does. Every build writes it per built source genome to OUT/pfunc/source_digests.json;
    reweight_build_e3.py recomputes it from the genome cache and compares, to catch a cache
    file re-fetched since the build (a changed alias alone leaves function_prevalence
    unchanged)."""
    pairs = []
    for f in src.get("features") or ():
        fams = sorted(_pgfam_aliases(f)) or [""]
        for fn in _functions(f):
            for pg in fams:
                pairs.append([fn, pg])
    pairs.sort()
    blob = json.dumps(pairs, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(blob).hexdigest()


def source_digests(genome_ids, sources):
    """{genome_id: source_digest} for the built source genomes, in build order."""
    return {str(g): source_digest(s) for g, s in zip(genome_ids, sources)}


def apply_to_genome(genome_obj, q_by_fid):
    """Write q into features[i]['probability'] and the matching cdss '{fid}.CDS'
    'probability' (both are written by the merge, bvbrc_to_kbase_genome.py:1185-1197; cdss
    entries are copies, so both are set). No feature or CDS is added or removed; features
    not in q_by_fid are untouched. Returns the replaced values {fid: old feature
    probability} (k/n, for the provenance sidecar). Raises KeyError for an unknown fid."""
    feats = {f.get("id"): f for f in genome_obj.get("features") or ()}
    cdss = {c.get("id"): c for c in genome_obj.get("cdss") or ()}
    missing = [fid for fid in q_by_fid if fid not in feats]
    if missing:
        raise KeyError(f"{len(missing)} feature ids not in the genome, e.g. {missing[:3]}")
    old = {}
    for fid, q in q_by_fid.items():
        f = feats[fid]
        old[fid] = f.get("probability")
        f["probability"] = float(q)
        c = cdss.get(f"{fid}.CDS")
        if c is not None:
            c["probability"] = float(q)
    return old


# =========================================================================== per ASV
def prior_anchor(rec, built_ids=None):
    """The genome that anchors the clade prior: the first selected rep that was BUILT
    (selected order; selected[0] when it built, which is the usual case). built_ids None
    (unknown) -> selected[0]. A rep that failed to build stays a neighbour (its PGFam set is
    real 16S-hit evidence) but does not anchor the prior. None for a record without reps."""
    reps = [str(s["genome_id"]) for s in (rec or {}).get("selected") or []]
    if not reps:
        return None
    if built_ids is not None:
        b = {str(g) for g in built_ids}
        for g in reps:
            if g in b:
                return g
    return reps[0]


def required_genomes(rec, catalogue, dedup="species", K=K, tau=TAU, taxdb=None,
                     hits_used=HITS_USED, anchors=None, reps_first=True):
    """Genome ids reweight_asv will look up for this ASV (neighbours + clade members), for
    one batch PGFamStore.ensure() over a whole run. [] for a record without reps.

    anchors: the genome ids that may anchor the clade prior (prior_anchor); default
    [selected[0]]. A builder that cannot know before the merge which reps will build passes
    every rep (build_synthetic_genomes.anchor_candidates) so the store holds the clade members
    of whichever rep turns out to be the first built one.

    reps_first: the neighbour order (default True, E3's production rule, unchanged). The
    consensus vote's neighbours use reps_first=False (consensus_vote.py), where a conspecific
    assembly of a rep can take the rep's species slot, so a store for the vote needs that list
    too (consensus_vote.required_genomes unions both)."""
    if not rec or not rec.get("selected"):
        return set()
    nb = neighbours_from_decisions(rec, dedup=dedup, K=K, tau=tau, hits_used=hits_used,
                                   reps_first=reps_first)
    out = {g for g, _ in nb}
    for a in (anchors if anchors else [str(rec["selected"][0]["genome_id"])]):
        _rank, mem = clade_members(str(a), catalogue, taxdb=taxdb)
        out |= set(mem)
    return out


def reweight_asv(genome_obj, rec, sources, store, catalogue, n_built, mode="e3", min_n=MIN_N,
                 dedup="species", K=K, tau=TAU, alpha=ALPHA, taxdb=None, built_ids=None,
                 hits_used=HITS_USED, digests=None):
    """Replace k/n by E3 on one built synthetic genome, in place (spec decisions 1-4).

    No-op (returns ({'applied': False, 'reason': ...}, {})) when mode == 'kn', when
    n_built < min_n (n = successfully built source genomes, the n of k/n; Stage O's gain is
    established only at n >= 2), when the record has no reps, when no feature resolves to a
    PGFam ('no feature resolved to a PGFam'), or when no estimate can be formed ('no
    estimate (no usable neighbour, no clade)'). Otherwise: neighbours_from_decisions(rec,
    dedup) -> clade_members(anchor = prior_anchor(rec, built_ids)) ->
    resolve_feature_pgfams(genome_obj, sources) -> e3_probabilities -> apply_to_genome.
    Features without a PGFam keep k/n.

    built_ids: the genome ids of `sources` (the reps that built, in build order). The reps
    are neighbours from the PGFam store whether or not they built (a rep that failed to
    build is still a 16S hit with a real PGFam set); the clade prior is anchored on the
    first BUILT rep. Diagnostics record 'reps_not_built' (selected reps absent from
    built_ids) and 'anchor_built' (selected[0] built; None when built_ids is not given), and
    'source_digests' ({gid: source_digest} of the built sources; the `digests` argument
    when the caller already computed them on the dicts as loaded, else computed here). The
    builders also write them, in every mode, to OUT/pfunc/source_digests.json, which is what
    reweight_build_e3.py checks for genome-cache drift.

    Returns (diagnostics, kn_by_fid): kn_by_fid = {fid: replaced k/n} for the provenance
    sidecar (key 'probability_kn'); diagnostics records the estimator, the parameters, the
    resolution counts, the neighbour/member coverage and the clade rank.
    """
    if mode not in ("e3", "kn"):
        raise ValueError(f"mode must be 'e3' or 'kn', not {mode!r}")
    base = {"estimator": ESTIMATOR_NAME if mode == "e3" else "kn", "mode": mode,
            "n_built": int(n_built), "min_n": int(min_n)}
    if mode == "kn":
        return {**base, "applied": False, "reason": "mode kn"}, {}
    if n_built < min_n:
        return {**base, "applied": False, "reason": f"n_built {n_built} < min_n {min_n}"}, {}
    if not rec or not rec.get("selected"):
        return {**base, "applied": False, "reason": "no selected reps"}, {}
    ninfo = {}
    nb = neighbours_from_decisions(rec, dedup=dedup, K=K, tau=tau, info=ninfo,
                                   hits_used=hits_used)
    reps = [str(s["genome_id"]) for s in rec["selected"]]
    if built_ids is not None:
        built = [str(g) for g in built_ids]
        bset = set(built)
        reps_not_built = [g for g in reps if g not in bset]
        anchor_built = reps[0] in bset
    else:
        built = [str((s or {}).get("id")) for s in sources or ()]
        reps_not_built, anchor_built = None, None
    anchor = prior_anchor(rec, built_ids)
    cat = _as_catalogue(catalogue)
    rank, mem = clade_members(anchor, cat, taxdb=taxdb)
    a_sp, a_fam, a_ord = cat.ranks_for(anchor)
    a_tid = _taxid_of(anchor)
    fpg, counts = resolve_feature_pgfams(genome_obj, sources)
    q, ediag = e3_probabilities(fpg, nb, mem, store, alpha=alpha)
    diag = {**base, "dedup": dedup, "K": K, "tau": tau, "alpha": alpha,
            "anchor": anchor, "anchor_selected": reps[0], "anchor_built": anchor_built,
            "reps_not_built": reps_not_built,
            "anchor_in_catalogue": anchor in cat.genomes,
            "anchor_taxid_in_catalogue_taxa": a_tid in cat.taxa,
            "anchor_family": a_fam, "anchor_order": a_ord,
            "clade_rank": rank if ediag["clade_used"] else None,
            "clade_rank_before_store": rank, "neighbour_build": ninfo,
            "feature_resolution": counts, **ediag,
            "source_digests": (dict(digests) if digests is not None
                               else source_digests(built, sources or ()))}
    if not fpg:
        return {**diag, "applied": False, "reason": "no feature resolved to a PGFam"}, {}
    if not q:
        return {**diag, "applied": False, "reason": "no estimate (no usable neighbour, no clade)"}, {}
    # A merged feature is carried by at least one BUILT source genome, so its probability must
    # stay > 0. An E3 of exactly 0 means no neighbour and no clade member in the PGFam store
    # carries its family, i.e. the genome-dict cache (which resolved the feature's PGFam) and the
    # PGFam cache disagree about the carrier (e.g. an empty or differing PGFam list). Such a
    # feature keeps k/n (found on 67 features of 6 genomes of the two d100 deployments, 2026-11-12).
    zero = sorted(f for f, v in q.items() if v <= 0.0)
    if zero:
        q = {f: v for f, v in q.items() if v > 0.0}
    diag["n_zero_kept_kn"] = len(zero)
    if not q:
        return {**diag, "applied": False, "reason": E3_ALL_ZERO_REASON}, {}
    kn = apply_to_genome(genome_obj, q)
    changed = sum(1 for f, v in kn.items() if v is None or abs(float(v) - q[f]) > 1e-12)
    diag.update(applied=True, reason=None, n_features_changed=changed,
                mean_kn=round(sum(float(v or 0) for v in kn.values()) / len(kn), 6),
                mean_e3=round(sum(q.values()) / len(q), 6))
    return diag, kn


UNPRICED = ("features without a PGFam, or whose estimate is 0 although a "
            "built source genome carries them")

# reweight_asv's reason when every estimate is 0. It names k/n, which is what a UNION genome
# keeps; a consensus-vote genome keeps the vote's initial p instead, so the vote path records
# (and the description writers print) E3_ALL_ZERO_REASON_VOTE (vote_e3_reason).
E3_ALL_ZERO_REASON = "every estimate was 0 (kept k/n)"
E3_ALL_ZERO_REASON_VOTE = "every estimate was 0 (the vote's initial probability is kept)"

# the clause the vote gating rules end with: a genome where the vote was not applied is the
# union genome, whose base probability is k/n (review 2026-12-17: the run-level stamp is uploaded
# as EVERY object's provenance 'feature_probability', fallback genomes included)
VOTE_FALLBACK_CLAUSE = ("; in a genome where the vote was not applied (the union genome kept: no "
                        "usable neighbour, an empty vote or an error in the vote) that base "
                        "probability is k/n instead")

# _meta.pfunc.gating_rule of a --pfunc kn --content vote build (content_stamp restates
# estimator_metadata(mode='kn')'s 'k/n everywhere (--pfunc kn)', which a vote build contradicts)
KN_VOTE_GATING_RULE = ("no E3 (--pfunc kn): every feature keeps the consensus vote's initial "
                       "probability (consensus_vote.py step 7), at every selection size"
                       + VOTE_FALLBACK_CLAUSE)


def check_e3_n1(e3_n1):
    """The --e3-n1 setting ('off' or 'on'), or ValueError (no silent default)."""
    if e3_n1 not in E3_N1_MODES:
        raise ValueError(f"e3_n1 must be one of {E3_N1_MODES}, not {e3_n1!r}")
    return e3_n1


def e3_n1_of(pfunc_meta):
    """The e3_n1 a manifest _meta.pfunc (or per-ASV diagnostics) was built with: its 'e3_n1',
    'on' when absent (every build before 2026-12-30)."""
    return check_e3_n1((pfunc_meta or {}).get("e3_n1", E3_N1_DEFAULT))


def n1_uniform(genome_obj):
    """Give every feature (and its '{fid}.CDS') p = 1.0, in place: the --e3-n1 off rule for a
    genome built from one source genome. Returns {fid: the feature probability it replaced},
    for every feature (apply_to_genome's contract). {} for genome_obj None."""
    if genome_obj is None:
        return {}
    return apply_to_genome(genome_obj, {f.get("id"): 1.0
                                        for f in genome_obj.get("features") or ()})


def n1_uniform_diag(n_built, min_n=MIN_N, estimator=None, replaced=None):
    """The not-applied diagnostics of a genome the --e3-n1 off rule set to p = 1 (n = 1).
    n_features_changed: how many features were not already at 1.0 (0 for a union genome, whose
    k/n at n = 1 is 1.0)."""
    replaced = replaced or {}
    return {"estimator": estimator or ESTIMATOR_NAME, "mode": "e3", "n_built": int(n_built),
            "min_n": int(min_n), "e3_n1": "off", "n1_uniform": True, "applied": False,
            "reason": N1_UNIFORM_REASON,
            "n_features_changed": sum(1 for v in replaced.values()
                                      if v is None or abs(float(v) - 1.0) > 1e-12)}


def vote_e3_reason(reason):
    """reweight_asv's not-applied reason as it reads on a consensus-vote genome: the one reason
    that names k/n (E3_ALL_ZERO_REASON) names the vote's initial p instead; others unchanged."""
    return E3_ALL_ZERO_REASON_VOTE if reason == E3_ALL_ZERO_REASON else reason


def gating_rule_text(min_n=MIN_N, content=None, e3_n1=E3_N1_DEFAULT):
    """The manifest _meta.pfunc 'gating_rule' sentence: when E3 replaces the build's base
    probability and what a feature E3 does not price keeps.

    min_n >= 2 gives the exact text every build up to 2026-12-17 stamped (the shipped builds'
    manifests, and their KBase provenance, carry it); at min_n <= 1 E3 prices every built
    genome, so the 'otherwise' clause names only the unpriced features.
    content: the manifest _meta['content'] stamp. In a consensus-vote build the base
    probability is the vote's initial p (consensus_vote.py step 7), NOT k/n, so the text must
    not say k/n (critic's minor item, 2026-12-17) for the vote genomes; it names the union
    genomes of a vote build (vote not applied: base k/n) in VOTE_FALLBACK_CLAUSE, since this one
    stamp is uploaded as every object's provenance 'feature_probability' (upload_kbase_genomes.
    ws_provenance gives a fallback genome the union text, gating_rule_text(min_n, None)).
    e3_n1 'off' (the builders' default since 2026-12-30): a genome built from one source genome
    has p = 1 on every feature, so E3 prices from n = 2 (or min_n, when larger); 'on' gives the
    texts above unchanged."""
    base = "the vote's initial probability" if is_vote_content(content) else "k/n"
    if check_e3_n1(e3_n1) == "off":
        m = max(2, int(min_n))
        mid = ("" if m == 2 else
               f"; 2 <= n < {m} (--pfunc-min-n {int(min_n)}): probability = {base}")
        if is_vote_content(content):
            return (f"E3 prices the consensus vote's genome when >= {m} source genomes were "
                    f"built; a genome built from ONE source genome has p = 1 on every feature "
                    f"(no E3 at n = 1, --e3-n1 off){mid}; a feature E3 does not price "
                    f"({UNPRICED}) keeps {base} (consensus_vote.py step 7){VOTE_FALLBACK_CLAUSE}")
        return (f"E3 replaces k/n when >= {m} source genomes were built; a genome built from ONE "
                f"source genome has p = 1 on every feature (no E3 at n = 1, --e3-n1 off){mid}; "
                f"{UNPRICED} keep k/n")
    if int(min_n) >= 2:
        if is_vote_content(content):
            return (f"E3 prices the consensus vote's genome only when >= {min_n} source genomes "
                    f"were built; otherwise (and for {UNPRICED}) probability = {base} "
                    f"(consensus_vote.py step 7){VOTE_FALLBACK_CLAUSE}")
        return (f"E3 replaces k/n only when >= {min_n} source genomes were built; "
                f"otherwise (and for {UNPRICED}) probability = k/n")
    if is_vote_content(content):
        return (f"E3 prices the consensus vote's genome at every selection size (n >= 1); a "
                f"feature E3 does not price ({UNPRICED}) keeps {base} (consensus_vote.py step 7)"
                f"{VOTE_FALLBACK_CLAUSE}")
    return (f"E3 replaces k/n at every selection size (n >= 1); {UNPRICED} keep k/n")


def estimator_metadata(dedup="species", mode="e3", min_n=MIN_N, content=None,
                       e3_n1=E3_N1_DEFAULT):
    """The dict a build stamps into its manifest _meta (spec decision 5). mode 'kn' gives
    only {estimator, estimator_id, gating_rule}: a k/n build carries no E3 parameters.
    content: the build's gene-content stamp, for the gating rule (gating_rule_text).
    e3_n1 'off' adds 'e3_n1': 'off' (absent = 'on', so an 'on' stamp is the one written before
    the setting existed)."""
    if mode != "e3":
        return {"estimator": "kn", "estimator_id": "k/n",
                "gating_rule": "k/n everywhere (--pfunc kn)"}
    off = {"e3_n1": "off"} if check_e3_n1(e3_n1) == "off" else {}
    return {
        "estimator": ESTIMATOR_NAME,
        "estimator_id": ESTIMATOR_ID,
        "gating_rule": gating_rule_text(min_n, content, e3_n1),
        **off,
        "K": K, "tau": TAU, "alpha": ALPHA, "min_clade_species": MIN_CLADE,
        "clade_ranks": list(CLADE_RANKS), "max_clade_species": MAX_CLADE_SPECIES,
        "hits_used": HITS_USED,
        "neighbour_dedup": dedup,
        "prior_anchor": "first BUILT selected rep (selected[0] unless it failed to build); "
                        "reps that failed to build stay neighbours",
        "stage0": {"cov_min": COV_MIN, "swed_max": SWED_MAX, "family_floor": FAMILY_FLOOR},
        "function_namespace": "PGFam (feature PGFAM alias, else source-CDS product match)",
        "clamp": {"to_one_at": Q_ONE, "to_zero_at": Q_ZERO},
        "source_digest": SOURCE_DIGEST_METHOD,
        "source": "region_validation/shared_reference/scripts/pfunc_estimators.py "
                  "(Stage E, selected E3) ; objective_tuning.py (Stage O)",
    }


# =========================================================================== descriptions
# (added by the build integration: one source for the text the metadata writers print)
KN_DESCRIPTION = "fraction of source genomes carrying the function"

# Which BV-BRC annotation a build's feature functions come from. A build stamps its manifest
# _meta['annotation'] with ANNOTATION_STAMP (build_synthetic_genomes.ANNOTATION_STAMP is this
# string): since 2026-11-13 every source genome is BV-BRC's own PATRIC (RASTtk) annotation only.
# A manifest without it is a build made at or before git 3ce12d0, which also merged the RefSeq
# (NCBI PGAP) CDSs that BV-BRC imports.
ANNOTATION_STAMP = "BV-BRC PATRIC only (eq(annotation,PATRIC); cached dicts filtered on read)"
FUNCTIONS_BVBRC = ("BV-BRC (PATRIC) annotations: the RASTtk function strings of BV-BRC's own "
                   "annotation of each source genome (BV-BRC's imported RefSeq/PGAP features "
                   "excluded)")
FUNCTIONS_MIXED = ("BV-BRC genome_feature CDS products of both annotations BV-BRC serves, its own "
                   "PATRIC (RASTtk) annotation and the imported RefSeq (PGAP) one (a build made at "
                   "or before prFBA 3ce12d0, before the BV-BRC-only rule)")


def is_bvbrc_only_build(man_meta):
    """True when a build manifest's _meta records the BV-BRC PATRIC-only annotation stamp."""
    return (man_meta or {}).get("annotation") == ANNOTATION_STAMP


def patric_id_prefix(genome_id):
    """'fig|<genome_id>.': the prefix of every patric_id of BV-BRC's own PATRIC annotation OF THAT
    GENOME (fig|294.202.peg.12, fig|294.202.rna.3). The trailing dot keeps 294.2 from matching
    fig|294.202.*. A feature is BV-BRC's own value for a genome only if its PATRIC_id has this
    prefix (build_synthetic_genomes.is_bvbrc_feature; upload_kbase_genomes'
    feature gate): the RefSeq rows of some BV-BRC genomes carry the patric_id of ANOTHER genome
    (all 6,160 RefSeq CDSs of 294.202 carry fig|294.71.peg.N), so a non-empty PATRIC_id alone does
    not make a feature PATRIC (found 2026-11-13)."""
    return f"fig|{genome_id}."


def functions_description(man_meta=None):
    """What a build's feature functions are, for metadata text (upload_kbase_genomes,
    write_mapping_provenance): FUNCTIONS_BVBRC for a build stamped BV-BRC PATRIC-only, else
    FUNCTIONS_MIXED (every build made before the stamp merged both annotations)."""
    return FUNCTIONS_BVBRC if is_bvbrc_only_build(man_meta) else FUNCTIONS_MIXED


def is_vote_content(content):
    """True for a manifest _meta['content'] stamp of a consensus-vote build ('VOTE|...',
    consensus_vote.RULE_ID); None / absent = a union build (every build before --content)."""
    return isinstance(content, str) and content.startswith("VOTE|")


# What Feature.probability is on a genome the --e3-n1 off rule priced (n = 1)
N1_UNIFORM_DESCRIPTION = ("1.0 on every feature: the genome was built from a single source genome "
                          "(n = 1), which E3 does not price (--e3-n1 off, the builders' default "
                          "since 2026-12-30)")
# ... and on a consensus-vote genome, whose provenance keeps the values p = 1 replaced (every
# feature's, build_synthetic_genomes.build_for_asv); a union genome's k/n at n = 1 is already 1.0,
# so the union text names no such field (review 2026-12-30)
N1_UNIFORM_VOTE_DESCRIPTION = (N1_UNIFORM_DESCRIPTION + "; the consensus vote's initial values are "
                               "kept in provenance 'probability_initial'")

VOTE_INITIAL_DESCRIPTION = (
    "the consensus vote's initial probability (a voted function: the largest identity-weighted "
    "share q of the ASV's 16S neighbours whose BV-BRC PGFam set holds a family that donates it; "
    "a function carried only by PGFam-less features of the source genomes: k/n over them)")


def _vote_probability_description(pfunc_meta, entry_pfunc, entry_content):
    """The vote's pricing text (Andrew, 2026-12-17: E3 prices the vote genome at EVERY selection
    size; the earlier '1.0 at n = 1' branch is gone). A run with --pfunc-min-n m > 1 leaves
    n < m at the vote's initial p, and says so."""
    e3 = pfunc_meta and pfunc_meta.get("estimator") == ESTIMATOR_NAME
    min_n = int((pfunc_meta or {}).get("min_n", MIN_N))
    below = ("" if min_n <= 1 else
             f"; genomes built from fewer than {min_n} source genomes keep that initial "
             f"probability (--pfunc-min-n {min_n})")
    if entry_content is not None and not entry_content.get("applied"):
        return None                     # the union genome: the union text applies
    if not e3:
        return f"{VOTE_INITIAL_DESCRIPTION}, at every selection size (--pfunc kn)"
    if e3_n1_of(pfunc_meta) == "off":
        if (entry_pfunc or {}).get("n1_uniform"):
            return N1_UNIFORM_VOTE_DESCRIPTION
        min_n = max(2, min_n)
        below = (f"; a genome built from ONE source genome has p = 1 on every feature (no E3 at "
                 f"n = 1, --e3-n1 off)"
                 + ("" if min_n == 2 else
                    f"; genomes built from 2 to {min_n - 1} source genomes keep that initial "
                    f"probability (--pfunc-min-n {min_n})"))
    est = (f"E3 estimate ({pfunc_meta.get('estimator_id', ESTIMATOR_ID)}) applied to the "
           f"vote genome's features")
    if entry_pfunc is None:
        return (f"{est}, for genomes built from >= {min_n} source genome(s); features E3 does not "
                f"price keep {VOTE_INITIAL_DESCRIPTION}{below}; replaced initial values are kept "
                f"in provenance/{{asv}}.json 'probability_initial'")
    if entry_pfunc.get("applied"):
        return (f"{est} for its features with a PGFam; the other features keep "
                f"{VOTE_INITIAL_DESCRIPTION}; replaced initial values are kept in provenance "
                f"'probability_initial'")
    return (f"{VOTE_INITIAL_DESCRIPTION}; E3 not applied "
            f"({vote_e3_reason(entry_pfunc.get('reason'))})")


def probability_description(pfunc_meta=None, entry_pfunc=None, content=None, entry_content=None):
    """What Feature.probability means in a build, for metadata text (upload_kbase_genomes,
    write_mapping_provenance). `pfunc_meta` is the manifest `_meta['pfunc']` stamp; None (a
    build made before E3) or estimator 'kn' gives KN_DESCRIPTION, the text those writers
    printed before E3, unchanged. `entry_pfunc` (optional) is one ASV's manifest 'pfunc'
    summary, to describe that genome specifically (applied or not, and why).
    `content` is the manifest `_meta['content']` stamp: absent (a union build) leaves every text
    above unchanged; a consensus-vote stamp describes the vote's pricing (E3 on the vote genome
    at every selection size, else the vote's initial p), per genome when `entry_content` (the
    ASV's manifest 'content' summary) is given; a genome where the vote fell back to the union
    gets the union text. A build stamped e3_n1 'off' (the builders' default since 2026-12-30)
    says that a genome built from one source genome has p = 1 on every feature."""
    if is_vote_content(content):
        v = _vote_probability_description(pfunc_meta, entry_pfunc, entry_content)
        if v is not None:
            return v
    if not pfunc_meta or pfunc_meta.get("estimator") != ESTIMATOR_NAME:
        return KN_DESCRIPTION
    min_n = pfunc_meta.get("min_n", MIN_N)
    off = e3_n1_of(pfunc_meta) == "off"
    if off and (entry_pfunc or {}).get("n1_uniform"):
        return N1_UNIFORM_DESCRIPTION
    e3 = (f"E3 estimate ({pfunc_meta.get('estimator_id', ESTIMATOR_ID)}, neighbour dedup "
          f"{pfunc_meta.get('neighbour_dedup')}): the identity-weighted share of the ASV's 16S "
          f"neighbours (selected references, then stage-0 hits; w = exp(-(id1 - id)/"
          f"{pfunc_meta.get('tau', TAU)})) whose BV-BRC PGFam set contains the feature's PGFam, "
          f"shrunk toward the anchor's NCBI family (else order) PGFam prevalence "
          f"(alpha = {pfunc_meta.get('alpha', ALPHA)})")
    kn = f"{KN_DESCRIPTION} (k/n)"
    if entry_pfunc is None and off:
        m = max(2, int(min_n))
        return (f"{e3}, for genomes built from >= {m} source genomes; a genome built from ONE "
                f"source genome has p = 1 on every feature (no E3 at n = 1, --e3-n1 off)"
                + ("" if m == 2 else f", genomes built from 2 to {m - 1} keep the {kn}")
                + f"; features without a PGFam keep the {kn}; replaced k/n values are kept in "
                  f"provenance/{{asv}}.json 'probability_kn'")
    if entry_pfunc is None:
        if int(min_n) >= 2:
            return (f"{e3}, for genomes built from >= {min_n} source genomes; features without a "
                    f"PGFam, and genomes built from fewer source genomes, keep the {kn}; replaced "
                    f"k/n values are kept in provenance/{{asv}}.json 'probability_kn'")
        return (f"{e3}, for every genome, whatever the number of source genomes it was built from "
                f"(n >= 1); features without a PGFam keep the {kn}; replaced "
                f"k/n values are kept in provenance/{{asv}}.json 'probability_kn'")
    if entry_pfunc.get("applied"):
        return (f"{e3}, for the {entry_pfunc.get('n_features_estimated')} features with a PGFam; "
                f"the other features keep the {kn}; replaced k/n values are kept in "
                f"provenance 'probability_kn'")
    return f"{kn}; E3 not applied ({entry_pfunc.get('reason')})"


# =========================================================================== CLI
def main(argv=None):
    """`python pfunc_estimator.py build-catalogue [--cache P] [--out P]`: (re)build the E3
    clade catalogue from the shared PGFam cache (streamed, never loaded or written) and the
    NCBI taxdump of ncbi_taxdump.taxdump_paths() with merged.dmp (PRGR_TAXDUMP_DIR, else this
    tree's root, else the live checkout). ~45 s and ~2.7 GB RSS (2026-11-11); run it under
    systemd-run on the shared machine (catalogue_rebuild_command() prints the full command)."""
    import argparse
    ap = argparse.ArgumentParser(description=main.__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build-catalogue", help="rebuild the E3 clade catalogue")
    b.add_argument("--cache", default=DEFAULT_PGFAM_CACHE, help="shared PGFam cache (read only)")
    b.add_argument("--out", default=DEFAULT_CATALOGUE, help="catalogue JSON to write")
    r = sub.add_parser("rebuild-command", help="print the systemd-run rebuild command (in place by "
                       "default: for a stale catalogue. For one refused as built before the "
                       "merged.dmp fix, use the command the refusal prints, or --out with "
                       "rebuilt_catalogue_path's new file)")
    r.add_argument("--cache", default=DEFAULT_PGFAM_CACHE)
    r.add_argument("--out", default=DEFAULT_CATALOGUE)
    args = ap.parse_args(argv)
    if args.cmd == "rebuild-command":
        print(catalogue_rebuild_command(args.cache, args.out))
        return 0
    if os.path.abspath(args.out) == os.path.abspath(args.cache):
        raise SystemExit("--out must not be the PGFam cache")
    meta = build_clade_catalogue(cache_path=args.cache, out_path=args.out)
    print(json.dumps({k: v for k, v in meta.items() if k != "empty_pgfam_genomes"}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
