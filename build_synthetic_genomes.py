#!/usr/bin/env python
"""
build_synthetic_genomes.py — turn the ASV reference-selection audit into actual per-ASV
synthetic KBase genomes (the union of the selected genomes' genes), with gene-level
core/accessory provenance, by driving codiffusion_bioreactor/bvbrc_to_kbase_genome.py's
create_synthetic_genome().

For each ASV in asv_reference_selection.json with n_selected > 0:
  1. build each selected genome_id into a source-genome dict;
  2. merge them via LocalGenomeConverter.create_synthetic_genome(asv, genomes=[...])
     (which unions features by gene FUNCTION and aggregates a consensus taxonomy);
  3. tag every merged feature core/accessory from the FUNCTION prevalence across the
     ASV's selected genomes (strategy 3) — so the downstream metabolic reconstruction can
     keep accessory genes as gap-fill candidates, not hard reactions;
  4. write the synthetic genome + a per-ASV provenance sidecar + a run manifest.
Abstained ASVs (n_selected == 0) get a taxonomy-only manifest entry, no genome.

Builders:
  --builder fast (default)  2+ BV-BRC API calls/genome (the genome row, then every PATRIC
                            CDS row's product + pgfam in pages of 25,000; NO sequence
                            download); the merge unions by function, so this yields the
                            full gene union fast (~0.5 s/genome, cached).
  --builder full            the canonical BVBRCToKBaseConverter.build_kbase_genome (fetches
                            contig + protein sequences too) for downstream KBase modeling.
                            (Patched here for a BV-BRC 'go'-field that is now a list, and to
                            keep only annotation == 'PATRIC' feature rows.)

BV-BRC ANNOTATION ONLY (since 2026-11-13; no option to include RefSeq). BV-BRC's genome_feature
core returns two annotations per genome: annotation=PATRIC (BV-BRC's RASTtk annotation; every
CDS has a patric_id 'fig|<genome id>.peg.N', ~90% a pgfam_id) and annotation=RefSeq (imported
NCBI PGAP; no pgfam_id, and an empty patric_id, or for 33 genomes found so far the patric_id of
ANOTHER genome's PATRIC feature). Every source genome dict is PATRIC-only: fast_build_genome queries
eq(annotation,PATRIC), the full builder keeps annotation == 'PATRIC' rows, and every dict read
from the genome cache or freshly built passes through bvbrc_only(): it keeps the features whose
['PATRIC_id', id] alias is the genome's OWN, i.e. id starts with 'fig|<that genome's id>.'
(is_bvbrc_feature). A non-empty id is not enough: the RefSeq rows of some BV-BRC genomes carry
another genome's patric_id (294.202's RefSeq CDSs carry fig|294.71.peg.N); up to 2026-11-13 the
filter kept those. A build never rewrites a cache file; files cached before this change still
hold both annotations and are filtered on read. (The exception, outside any build: the 13 cache
files proven truncated by the old unpaged limit(25000) query and the 2 holding RefSeq rows with
another genome's patric_id (294.202, 44139.8) were replaced atomically by complete PATRIC-only
fetches, each change logged in bvbrc_cache/CORRECTIONS_2026-11-13.json, which records each old
file's sha256 and a verified gzip copy of it; see fast_build_genome.) So the merge, k/n,
core/accessory, function_prevalence, E3's product-match route and the source digests all see
PATRIC features only. The manifest _meta records 'annotation': ANNOTATION_STAMP in every mode. Builds made
before this change (every build up to and including git 3ce12d0, e.g. the shipped
synthetic_genomes_d100 deployments and their E3 re-weightings) merged both vocabularies and
are reproducible only from git at or before 3ce12d0 (with the cache files of that time).

EXACT BY DEFAULT: give --hits and the whole pipeline runs exact + cached — it prefetches
the candidate genomes' gene sets (bvbrc_cache/genome_gene_families.json), runs selection with exact
gene-set novelty (writing asv_reference_selection.json with gene_data:"bvbrc"), then builds.
Building from a prebuilt --selection that is gene_data:"estimated" is refused unless
--allow-estimated, so synthetic genomes are never silently built from estimate errors.

    # exact end-to-end (prefetch -> exact selection -> build), all cached:
    python build_synthetic_genomes.py \
        --hits    /home/freiburger/Documents/EmilyKin/bvbrc_alignment_hits/asv_top20_alignment_hits.json \
        --out-dir /home/freiburger/Documents/EmilyKin/synthetic_genomes \
        --limit 5          # smoke test; drop --limit for the full run

    # or build from an already-exact selection audit:
    python build_synthetic_genomes.py --selection asv_reference_selection.json --out-dir OUT

FEATURE PROBABILITY (--pfunc, default e3; kn for a function-string vote, whose features --pfunc
does not price: see CONTENT KEY). The merge writes p = k/n (the share of the ASV's n
built source genomes carrying the feature's function string). `--pfunc e3` (the DEFAULT since
the 10k-panel gate passed, 2026-11-12) replaces it, for ASVs with n >= --pfunc-min-n (1 since
2026-12-17: EVERY selection size, a single source genome included, Andrew "proceed with E3 even
for n=1"; it was 2, and n = 1 kept k/n = 1.0, up to then -- `--pfunc-min-n 2` reproduces that)
built source genomes, by the Stage E/O estimator E3 (pfunc_estimator.py: identity-weighted
16S neighbours + NCBI family/order prior, PGFam namespace), in BOTH written copies
({asv}.json and genome_objects/{asv}.json, features and CDS); features without a PGFam and
genomes with n < min_n keep k/n. The replaced k/n values go to provenance/{asv}.json
'probability_kn', the estimator diagnostics to its 'pfunc' key and to the manifest entry,
and the run settings (with the code's sha256 and git state) to the manifest _meta 'pfunc'.
Before the build, the PGFam sets the run needs are stream-extracted from the shared cache
(never loaded whole, never rewritten) into OUT/pfunc/pgfam_store.json; missing genomes are
fetched from BV-BRC into OUT/pfunc/pgfam_fetched.json (--pfunc-no-fetch to skip; with every
needed genome cached, no network is used). The E3 clade catalogue
(bvbrc_cache/e3_clade_catalogue.json) must exist and match the PGFam cache: the run stops
BEFORE selection otherwise, printing the rebuild command (--pfunc-allow-stale-catalogue
overrides a stale one). `--pfunc kn` keeps k/n everywhere: the genome, provenance and
taxonomy files (and the manifest entries) are byte-identical to what this code writes without
E3 (pfunc=None); the manifest _meta gains a 'pfunc' key {estimator: kn, estimator_id: k/n,
gating_rule, min_n}. It does not reproduce the shipped k/n builds: they mix RefSeq features
(see BV-BRC ANNOTATION ONLY above).
reweight_build_e3.py applies E3 to an existing k/n build (copy-on-write) with the same code.

SINGLE SOURCE GENOME (--e3-n1, default off since 2026-12-30: Andrew's decision 5, "if E3 has a
demonstrable negative impact on 16S then omit it for 16S"; the pre-declared flux test,
gem_flux_validation/E3_N1_FLUX_PREDECLARE.md, found E3 at n = 1 worse on full-length 16S, mean
Ruzicka -0.0150, BH q 0.0006, V4 inconclusive, and no arm better). A genome built from ONE source
genome is not priced by E3: every feature and CDS of it has p = 1 (arm A of that test), in every
content key that E3 prices (the pgfam key with --pfunc e3: union genomes, vote genomes and the
union genomes a vote falls back to; role/string with --content-pricing e3). A union genome's k/n
is already 1.0 there, so an n = 1 union genome is the one --pfunc kn builds (with --e3-n1 on at
--pfunc-min-n 1 it had E3 values); a vote genome's initial p (the vote's q) goes to provenance
'probability_initial'. n = built reps, as for --pfunc-min-n: a selection whose other reps fail
to build is priced as n = 1 (the flux test took n from the selection size; no deployed genome has a
failed rep, review 2026-12-30). n >= 2 is priced as before, and q / kn pricing, which runs no
E3, is unchanged. `--e3-n1 on` restores E3 at n = 1 (the builds of 2026-12-17 to 2026-12-30, byte
for byte). The stamps name it: _meta.pfunc 'e3_n1': 'off' (absent = on) and the vote tail
'p=E3(n>=2)/1(n=1)' or 'p=E3[role](n>=2)/1(n=1)'. The library default stays on
(PfuncContext, ContentContext, prepare_pfunc, prepare_content, the stamp functions), so callers
that build the contexts themselves (port_check, the harnesses, the MAG pipeline, which passes
pfunc=None and no content) are unchanged.

GENE CONTENT (--content, default vote = CONTENT_DEFAULT since 2026-12-20: Andrew, "use the
consensus as the default for probabilistic genome reconstruction, given its matched performance
compared with PICRUSt"). `--content union` is the merge above, byte-identical to this code before
--content existed (no manifest key is added). `--content vote` (Andrew, 2026-12-16/17) replaces each answered ASV's gene
content by the consensus vote (consensus_vote.py, rule id in the manifest _meta.content): the
identity-weighted PGFam vote over the ASV's 16S neighbours (first 100 audit hits, stage 0, one per
species, reps not first, K 100, tau 0.02), families with q >= 0.5 - 1e-12 entering with the function
strings of their first carrier (weight order, <= 8) whose BV-BRC PATRIC dict holds the family
(carriers missing from the genome cache are fetched with an atomic write unless
--content-no-fetch), plus the built reps' PGFam-less functions (F2). Abstention, the reps, and the
taxonomy (the merge of the reps) are unchanged; provenance 'genomes' stays the reps and
'donor_genomes' lists the donors. Pricing, at n >= 2 (at every n, n = 1 included, from 2026-12-17
to 2026-12-30; since then a vote genome built from one rep has p = 1 under --e3-n1 off, see SINGLE
SOURCE GENOME): E3 on the vote genome (--pfunc e3; features E3 does not price keep the vote's
initial p) or the initial p (--pfunc kn); an E3 failure keeps the vote genome at its initial p
(content 'pricing_error').
The PGFam store covers both neighbour orders for every answered ASV (one pass, shared with E3); an
ASV with no usable neighbour, an empty vote or an error in the vote keeps the union genome
(manifest 'content' applied false). --content vote needs --builder fast. reweight_build_e3.py
refuses vote builds.

CONTENT KEY (--content-key; default role for --content vote since 2026-12-30, pgfam before).
What one vote is about. `role` votes on the single functions of the RAST product text (split_role
+ normalize_role) and is the DEFAULT of a vote build (Andrew, 2026-12-30, "yes" to making the
function-string vote the default; 2026-12-22: function strings are to reach the PGFam standard and
replace it, and multi-function proteins are split, so `role` is THE key and `string`, the whole
string, a comparison arm). `pgfam` is the PGFam vote above, the default up to 2026-12-30:
--content-key pgfam --e3-n1 on reproduces that vote (with its --pfunc e3 default; --content-key
pgfam alone gives a genome built from one source genome p = 1, SINGLE SOURCE GENOME). A vote build with no
--content-key resolves (resolve_content_defaults, right after the arguments are read) to
--content-key role --content-pricing e3 --pfunc kn: E3 in the function namespace, as the approved
2026-12-24 deployment builds were priced; an explicit flag is never overridden, so --content-key
role --pfunc e3 is still refused. A union build resolves to the pgfam key (it has no vote) and
--pfunc e3. The library defaults (CONTENT_KEY_DEFAULT, CONTENT_PRICING_DEFAULT,
consensus_vote.KEY_DEFAULT, the keyword defaults of prepare_content, ContentContext and the stamp
functions) stay pgfam / q: they mark the PGFam path, and code that builds the contexts itself
keeps what it did. The selection key stays pgfam (--selection-key; see INPUT STAMPS): the approved
2026-12-24 role builds also passed --selection-key role, which a default build does not.
A function-string vote reads the annotation
records of function_strings.FunctionStore (--content-function-dir / --content-function-index, or
the module's defaults) instead of the PGFam cache. A record is never fetched unless
--content-function-fetch asks for it: --content-function-dry-run lists the genomes whose record is
missing (prepare_function_records.py), and one without a record is dropped from the vote and
counted. The vote keeps stage 0, the neighbours, the weights and the threshold, and has no donor
walk and no F2: a function must win the vote to enter the genome. Its features are one per voted value, sourced from the value's first occurrence among the built
reps, else from the highest-weight relative carrying it (that relative's fv1 row becomes the
feature's aliases; no genome dict is loaded for it), and spelled as the most frequent raw
spelling among the kept relatives. Its features are priced by --content-pricing: e3 (the CLI
default of a function-string key since 2026-12-30) = pfunc_strings.reweight_asv, E3 in the
function namespace over the same key (a feature it does not price keeps q), or q = the vote's q
everywhere. --pfunc prices PGFam features only, so a function-string vote needs --pfunc kn (its
resolved default). The out-dir guard
refuses a second key, source set, pricing or selection key in a directory, as it refuses mixing
union and vote: one directory never holds genomes built two ways.

INPUT STAMPS (every --pfunc mode, for reweight_build_e3.py's drift checks; no per-ASV file
changes): the manifest _meta gains 'selection_stamp' = {sha256, size, mtime_ns} of the
selection audit as read (--selection) or written (--hits), and 'source_digests' (a record of)
OUT/pfunc/source_digests.json = {genome_id: pfunc_estimator.source_digest} for every built
source genome (the dicts as loaded, before the merge; a genome whose digest differed between
two ASVs of the run is stored as null and listed in _meta.source_digests).

RETIRED NCBI TAXON IDS (2026-12-28, ncbi_taxdump.py). The alignment read the taxdump without
merged.dmp, so a stored hit whose genome is filed under a retired taxon id has an empty lineage
(it counted as its own species). A --hits run repairs those lineages in memory as the hits are
read (selection_hits -> ncbi_taxdump.LineageRepair, BEFORE the domain filter; the hit file is
never rewritten) and writes the repair's report into the audit's and the manifest's
_meta.lineage_repair; every --hits run therefore needs the dump's merged.dmp (--domain-taxdump
DIR, else PRGR_TAXDUMP_DIR, this tree, the live checkout). A prebuilt --selection audit is
refused when it was selected from unrepaired lineages (check_audit_lineage: no current
lineage_repair and an entry under a retired id with no family, genus or species). That check
reads merged.dmp unless the audit's lineage_repair is current, so a --selection build of an
audit made before the fix needs the dump too: PRGR_TAXDUMP_DIR when set, else this tree, else the
live checkout (only merged.dmp is read, but nodes.dmp and names.dmp must sit beside it;
--domain-taxdump is not read for it); without one the run stops before anything is written. The
manifest's lineage_repair is the verdict: the audit's current record, or None; an audit record
that is not current is kept beside it as lineage_repair_in_audit. An --out-dir whose manifest has
no lineage_repair key, i.e. a build made before the fix, whose lineage_repair is a value the fix
never writes (neither None nor a current record: manifest_lineage_ok), or whose manifest exists
but cannot be parsed, is refused (lineage_outdir_guard, run before the content and domain
out-dir guards): use a new --out-dir. The E3 clade catalogues (PGFam: --pfunc e3; function namespace: --content-pricing
e3) are refused when built before the fix (catalogue_taxonomy_ok), whatever
--pfunc-allow-stale-catalogue says; their _meta.taxdump is copied into the manifest's catalogue
records. ncbi_taxdump.py is part of the code provenance an e3 or vote build records
(PFUNC_PROVENANCE_FILES).

Interpreter: ~/Documents/py_venv/bin/python
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import subprocess
import sys
import threading
import time
import urllib.request
from collections import Counter

import ncbi_taxdump as NT  # noqa: E402
import pfunc_estimator as P  # noqa: E402
import prefetch_gene_families as PF  # noqa: E402
import select_references as S  # noqa: E402

_MERGE_DIR = "/home/freiburger/Documents/codiffusion_bioreactor"
if _MERGE_DIR not in sys.path:
    sys.path.insert(0, _MERGE_DIR)
import bvbrc_to_kbase_genome as KB  # noqa: E402

API = "https://www.bv-brc.org/api"

# ---- BV-BRC annotation: PATRIC (RASTtk) only, never the imported RefSeq (NCBI PGAP) ----
# BV-BRC's genome_feature core holds two annotations per genome: annotation=PATRIC (BV-BRC's
# own RASTtk annotation: every CDS has a patric_id 'fig|<genome id>.peg.N', ~90% a pgfam_id) and
# annotation=RefSeq (imported NCBI PGAP: no pgfam_id; an empty patric_id, or for some genomes
# another genome's). Every synthetic-genome
# source dict is PATRIC-only (2026-11-13): the fast builder queries eq(annotation,PATRIC), the
# full builder drops non-PATRIC rows (_patch_go_field), and every dict read from the genome
# cache or freshly built passes through bvbrc_only(), which keeps only features whose PATRIC_id
# is the genome's own ('fig|<genome id>.'). There is no option to include RefSeq.
BVBRC_ANNOTATION = "PATRIC"
assert BVBRC_ANNOTATION == PF.ANNOTATION
# the CDS fields fast_build_genome reads (fetch_patric_cds_rows adds feature_id)
FAST_CDS_FIELDS = ("patric_id", "product", "feature_type", "figfam_id", "pgfam_id", "plfam_id", "gene")
ANNOTATION_STAMP = P.ANNOTATION_STAMP   # manifest _meta['annotation'] of every build (all modes)
LAST_MIXED_COMMIT = "3ce12d0"       # builds made at or before it mix PATRIC + RefSeq features
FEATURE_COLLECTIONS = ("features", "cdss", "non_coding_features", "mrnas")


def is_bvbrc_feature(feature, genome_id):
    """True for a feature of BV-BRC's own PATRIC annotation OF GENOME genome_id: it has at least
    one ['PATRIC_id', id] alias, and every such id starts with 'fig|<genome_id>.'
    (pfunc_estimator.patric_id_prefix). Not one:
      - a RefSeq (PGAP) feature with ['PATRIC_id', ''] (both builders copy the empty patric_id
        through), or with no PATRIC_id alias at all;
      - a RefSeq feature that BV-BRC cross-references to ANOTHER genome's PATRIC feature, e.g.
        294.202's RefSeq CDSs, which all carry fig|294.71.peg.N. Up to 2026-11-13 this test only
        asked for a non-empty id, so those rows passed: 2 genome-cache files held them (294.202:
        6,160, 44139.8: 57; both re-fetched PATRIC-only, logged in
        bvbrc_cache/CORRECTIONS_2026-11-13.json, reason foreign_patric_id)."""
    prefix = P.patric_id_prefix(genome_id)
    seen = False
    for a in feature.get("aliases") or ():
        if isinstance(a, (list, tuple)) and len(a) >= 2 and a[0] == "PATRIC_id":
            if not (isinstance(a[1], str) and a[1].startswith(prefix)):
                return False
            seen = True
    return seen


def bvbrc_only(genome, genome_id=None):
    """The genome dict with only BV-BRC PATRIC-annotation features of THAT genome
    (is_bvbrc_feature: a PATRIC_id 'fig|<id>.') in each of its feature collections (features;
    and cdss / non_coding_features / mrnas, which only full-builder dicts carry). The genome id
    is the dict's 'id'; genome_id (e.g. the cache file's name) must equal it when both are given,
    and one of them is required (ValueError otherwise: without it no feature can be shown to be
    the genome's own). Returns a new dict (the input is not modified); every other key is kept as
    is. Idempotent. Applied to every source genome a build uses: the dicts read from the genome
    cache (whose older files mix both annotations; a build never rewrites them) and every
    freshly built one."""
    own = genome.get("id")
    if own in (None, "") and genome_id in (None, ""):
        raise ValueError("bvbrc_only: the genome dict has no 'id' and no genome_id was given, so "
                         "no feature can be shown to be that genome's own PATRIC feature")
    if own not in (None, "") and genome_id not in (None, "") and str(own) != str(genome_id):
        raise ValueError(f"bvbrc_only: the genome dict's id {own!r} is not the expected genome "
                         f"{genome_id!r}")
    gid = str(own if own not in (None, "") else genome_id)
    out = dict(genome)
    for c in FEATURE_COLLECTIONS:
        if isinstance(genome.get(c), list):
            out[c] = [f for f in genome[c] if is_bvbrc_feature(f, gid)]
    return out


# ---- disable the per-ASV matplotlib taxonomy PNG (side-effect, breaks headless batch;
#      consensus-taxonomy aggregation + the taxonomy JSON are kept) ----
def _patch_taxonomy_viz():
    KB.LocalGenomeConverter.visualize_taxonomies = lambda self, *a, **k: None


# ---- BV-BRC 'full' builder fixes: the API now returns the 'go' field as a list, and its
#      genome_feature rows carry two annotations (keep annotation == 'PATRIC' only) ----
def _patch_go_field():
    """Patch BVBRCToKBaseConverter.fetch_genome_features (in this process only; the
    codiffusion file is not edited): keep only the BV-BRC PATRIC annotation's rows
    (annotation == 'PATRIC'; the converter's query has no annotation filter, so it also
    returns the imported RefSeq rows) and join a list-valued 'go' field. Idempotent.
    fetch_source_genome applies it for every full build, so no full build sees a RefSeq row."""
    cls = KB.BVBRCToKBaseConverter
    if getattr(cls.fetch_genome_features, "_prfba_patched", False):
        return
    orig = cls.fetch_genome_features

    def patched(self):
        feats = [f for f in orig(self) if f.get("annotation") == BVBRC_ANNOTATION]
        for f in feats:
            v = f.get("go")
            if isinstance(v, list):
                f["go"] = ",".join(map(str, v))
        return feats

    patched._prfba_patched = True
    cls.fetch_genome_features = patched


# --------------------------------------------------------------------------- io
def _load(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as f:
        return json.load(f)


def _api_json(core, query, timeout=60, retries=3):
    """One BV-BRC GET (fast_build_genome's genome-row request) with the prefetch User-Agent
    (prefetch_gene_families.USER_AGENT; BV-BRC 403s the bare urllib one). Up to 2026-11-13 it
    sent no User-Agent; deployment_d100/build_d100.py patched it in, other callers did not."""
    url = f"{API}/{core}/?{query}&http_accept=application/json"
    last = None
    for attempt in range(retries):
        try:
            rq = urllib.request.Request(url, headers={"User-Agent": PF.USER_AGENT})
            with urllib.request.urlopen(rq, timeout=timeout) as resp:
                return json.load(resp)
        except Exception as exc:
            last = exc
            time.sleep(1.5 * (attempt + 1))
    raise last


# --------------------------------------------------------------------------- builders
def fast_build_genome(gid):
    """Lightweight source-genome dict reproducing the data of the prior
    codiffusion_bioreactor/genome_objects run: per-CDS functions + KBase aliases
    (PATRIC_id then FIGFAM/PGFAM/PLFAM, non-empty only) + feature_type, with NO sequences
    (dna/protein empty — exactly as that run acquired; it deliberately skipped sequence data).
    The merge keys on 'functions' and copies type/aliases through, so create_synthetic_genome
    yields per-ASV objects identical in shape to those genome_objects (not in content: that
    run, like every build up to 3ce12d0, also merged RefSeq CDSs). Mirrors
    bvbrc_to_kbase_genome._convert_bvbrc_feature_to_kbase's field mapping.

    BV-BRC PATRIC annotation only: the CDS query carries eq(annotation,PATRIC) and the dict is
    passed through bvbrc_only() (so a row whose patric_id is not 'fig|<gid>.', empty or another
    genome's, never gets in, whatever the API returns). Up to 3ce12d0 the query had no
    annotation filter and every dict also held the imported RefSeq CDSs (empty patric_id, or for
    some genomes another genome's patric_id; no PGFam).

    ALL of the genome's PATRIC CDS rows (since 2026-11-13): they come from
    prefetch_gene_families.fetch_patric_cds_rows, which pages limit(25000,start) sorted by
    feature_id and raises (nothing is returned or cached) unless the rows provably equal the
    server's total. Before, the CDS query was ONE request with limit(25000): a genome whose CDS
    rows (both annotations, until the filter) exceeded 25,000 was cached truncated: 13
    genome-cache files (7 by RefSeq rows, 6 over 25,000 PATRIC CDSs), each missing 98-2,048
    functions; they were re-fetched with this function, as were the 2 files holding RefSeq rows
    with another genome's patric_id (294.202, 44139.8), each change logged with the old file's
    sha256 and a verified gzip copy in bvbrc_cache/CORRECTIONS_2026-11-13.json. Features are now
    in feature_id order (the unsorted API order was not stable)."""
    core = _api_json("genome",
                     f"eq(genome_id,{gid})&select(genome_id,genome_name,gc_content,taxon_lineage_names)&limit(1)")
    core = core[0] if core else {}
    lineage = core.get("taxon_lineage_names") or []
    feats = PF.fetch_patric_cds_rows(gid, FAST_CDS_FIELDS)
    features = []
    for f in feats:
        prod = (f.get("product") or "").strip()
        if not prod:
            continue
        aliases = [["PATRIC_id", f.get("patric_id", "")]]
        for fam, key in (("figfam_id", "FIGFAM"), ("pgfam_id", "PGFAM"), ("plfam_id", "PLFAM")):
            v = f.get(fam)
            if v:
                aliases.append([key, v])
        features.append({
            "type": f.get("feature_type") or "CDS",
            "functions": [prod],
            "aliases": aliases,
            "pgfam_id": f.get("pgfam_id"), "gene": f.get("gene"),  # kept for provenance (merge ignores)
            "dna_sequence": "", "protein_translation": "",
        })
    return bvbrc_only({
        "id": str(gid), "scientific_name": core.get("genome_name", str(gid)),
        "taxonomy": "; ".join(lineage), "gc_content": float(core.get("gc_content") or 0.0) or 0.5,
        "features": features,
    }, str(gid))


def _cache_file_genome_id(path):
    """The genome id a genome-cache file is named for ('<gid>.json' or '<gid>.json.gz')."""
    b = os.path.basename(str(path))
    for ext in (".json.gz", ".json"):
        if b.endswith(ext):
            return b[:-len(ext)]
    return None


def load_source_genome(path):
    """A source genome dict read from the genome cache, BV-BRC PATRIC features of that genome
    only (bvbrc_only, with the file's name as the expected genome id: a file whose 'id' is
    another genome raises ValueError). A build never rewrites the cache file: files cached up to
    3ce12d0 also hold the RefSeq CDSs, and the filter is applied here, on every read. (Files
    proven truncated by the old unpaged query, and the 2 holding RefSeq rows with another
    genome's patric_id, were replaced outside any build, each change logged in
    bvbrc_cache/CORRECTIONS_2026-11-13.json.)"""
    return bvbrc_only(_load(path), _cache_file_genome_id(path))


def fetch_source_genome(gid, builder):
    """A freshly built source genome dict (BV-BRC PATRIC features of genome gid only), for
    writing to the genome cache: fast_build_genome, or the codiffusion converter with its
    feature fetch patched to annotation == 'PATRIC' (_patch_go_field). The dict's 'id' is set
    (when missing) BEFORE the filter, which needs it."""
    if builder == "fast":
        g = fast_build_genome(gid)
    else:
        _patch_go_field()
        g = KB.BVBRCToKBaseConverter(gid, base_url=API).build_kbase_genome()
    g.setdefault("id", str(gid))
    return bvbrc_only(g, str(gid))


def build_genome(gid, cache_dir, builder):
    """The source genome dict for one genome id: read from cache_dir/{gid}.json when present
    (load_source_genome), else built (fetch_source_genome) and cached. Either way it holds
    only BV-BRC PATRIC-annotation features. The cache write is atomic ({gid}.json.tmp.<pid>.
    <thread>, then os.replace, as deployment_d100/build_d100.py's patch does; a failed write
    removes the temp file), so a reader (another worker, a --content vote donor walk) never
    sees a partial file; the file's bytes are the ones a plain json.dump writes."""
    os.makedirs(cache_dir, exist_ok=True)
    path = os.path.join(cache_dir, f"{gid}.json")
    if os.path.exists(path):
        return load_source_genome(path)
    g = fetch_source_genome(gid, builder)
    tmp = f"{path}.tmp.{os.getpid()}.{threading.get_ident()}"
    try:
        with open(tmp, "w") as f:
            json.dump(g, f)
        os.replace(tmp, path)
    except BaseException:
        try:
            os.remove(tmp)
        except OSError:
            pass
        raise
    return g


# --------------------------------------------------------------------------- provenance
def function_prevalence(source_genomes, values=None):
    """How many of the ASV's source genomes carry each gene function (the merge's key).
    values: function string -> the key values it holds (a role-keyed vote: consensus_vote
    .value_keys), to count those instead of the strings."""
    cnt = Counter()
    for g in source_genomes:
        funcs = set()
        for ft in g.get("features", []):
            funcs.update(ft.get("functions") or [])
        cnt.update(funcs if values is None else {v for fn in funcs for v in values(fn)})
    return cnt


def annotate_and_summarize(genome, prevalence, n_genomes, values=None):
    """Tag each merged feature by pangenome class (function prevalence across the ASV's
    selected genomes): core = in ALL, accessory = unique to one, shared = intermediate.
    Accessory genes are the gap-fill candidates for the downstream FBA reconstruction.
    values: the function given to function_prevalence for this `prevalence`, or None."""
    tags = Counter()
    for f in genome.get("features", []):
        funcs = f.get("functions") or []
        if values is not None:
            funcs = [v for fn in funcs for v in values(fn)]
        c = max((prevalence.get(fn, 0) for fn in funcs), default=0)
        if c == 0:
            tag = "unknown"
        elif c >= n_genomes:        # in every selected genome
            tag = "core"
        elif c == 1:                # unique to a single genome (only when n_genomes > 1)
            tag = "accessory"
        else:
            tag = "shared"
        f["selection_provenance"] = tag
        f["source_genome_count"] = int(c)
        tags[tag] += 1
    vals = list(prevalence.values())
    return dict(n_genomes=n_genomes, n_functions_union=len(vals),
                n_core=sum(1 for c in vals if c >= n_genomes),
                n_shared=sum(1 for c in vals if 1 < c < n_genomes),
                n_accessory=sum(1 for c in vals if c == 1 and c < n_genomes),
                feature_tags=dict(tags))


# --------------------------------------------------------------------------- pfunc (E3)
PFUNC_DIR = "pfunc"                      # per-run E3 inputs, under the out dir
PFUNC_STORE = "pgfam_store.json"         # slim {genome_id: sorted PGFam list} the run used
PFUNC_FETCHED = "pgfam_fetched.json"     # genomes fetched from BV-BRC (never the shared cache)
SOURCE_DIGESTS = "source_digests.json"   # {genome_id: source_digest} of every built source
#                                          genome, written in EVERY mode (kn too)


# --------------------------------------------------------------------------- input stamps
# What reweight_build_e3.py checks to tell whether a build's inputs changed since the build.
# Both are written in every --pfunc mode; neither touches a per-ASV file, so a kn build's
# genome / provenance / taxonomy files stay byte-identical to the same code's build without E3.
def file_stamp(path):
    """{sha256, size, mtime_ns} of a file (the selection audit a build read or wrote), taken
    when the build reads or writes it. None when `path` is not an existing file (the parallel
    builder's --hits --limit run writes no audit)."""
    if not path or not os.path.isfile(path):
        return None
    st = os.stat(path)
    return {"sha256": _sha256_file(path), "size": st.st_size, "mtime_ns": st.st_mtime_ns}


def merge_source_digests(run, new, conflicts):
    """Fold one ASV's {genome_id: source_digest} into the run's map. A genome whose digest
    differs between two ASVs of one run (its cache file changed mid-run) is recorded as None
    (never equal to a real digest, so the retro tool treats it as drift) and its id is added
    to `conflicts`."""
    for g, d in new.items():
        if g not in run:
            run[g] = d
        elif run[g] != d:
            run[g] = None
            conflicts.add(g)


def write_source_digests(out_dir, digests, conflicts=()):
    """Write OUT/pfunc/source_digests.json = {genome_id: source_digest} (sorted ids; None for
    a conflicting genome) and return the manifest _meta['source_digests'] record."""
    pdir = os.path.join(out_dir, PFUNC_DIR)
    os.makedirs(pdir, exist_ok=True)
    _dump_json({g: digests[g] for g in sorted(digests)}, os.path.join(pdir, SOURCE_DIGESTS))
    return {"file": os.path.join(PFUNC_DIR, SOURCE_DIGESTS), "n_genomes": len(digests),
            "conflicting_genome_ids": sorted(conflicts),
            "method": "pfunc_estimator.source_digest: " + P.SOURCE_DIGEST_METHOD}


class PfuncContext:
    """What build_for_asv needs to replace k/n by E3 (see the module docstring). mode 'kn'
    (or pfunc=None) leaves the build exactly as before. In 'e3' mode `store` is a
    pfunc_estimator.PGFamStore (or {gid: set}) and `catalogue` a CladeCatalogue, both
    read-only during the build (shared with fork-started workers)."""

    def __init__(self, mode="kn", min_n=P.MIN_N, dedup="species", store=None, catalogue=None,
                 e3_n1=P.E3_N1_DEFAULT):
        if mode not in ("kn", "e3"):
            raise ValueError(f"pfunc mode must be 'kn' or 'e3', not {mode!r}")
        if dedup not in ("species", "genome"):
            raise ValueError(f"pfunc dedup must be 'species' or 'genome', not {dedup!r}")
        if mode == "e3" and (store is None or catalogue is None):
            raise ValueError("pfunc mode 'e3' needs a PGFam store and a clade catalogue")
        self.mode, self.min_n, self.dedup = mode, int(min_n), dedup
        self.store, self.catalogue = store, catalogue
        # --e3-n1 (SINGLE SOURCE GENOME in the module docstring); the library default is 'on'
        self.e3_n1 = P.check_e3_n1(e3_n1)

    @property
    def e3(self):
        return self.mode == "e3"

    @property
    def n1_uniform(self):
        """True when a genome built from ONE source genome gets p = 1 instead of E3."""
        return self.e3 and self.e3_n1 == "off"

    def reweight(self, genome_obj, rec, sources, n_built, built_ids=None, source_digests=None):
        """pfunc_estimator.reweight_asv with this context's settings (in place). built_ids:
        the genome ids of `sources` (the clade prior is anchored on the first built rep);
        source_digests: their digests when the caller already has them (else computed).

        e3_n1 'off' and n_built == 1: E3 is not run. Every feature gets p = 1 (a union genome
        is already at k/n = 1.0, so nothing changes); returns (P.n1_uniform_diag, {fid: the
        value replaced} for the features that were not at 1.0 -- normally {}). genome_obj None
        (reweight_build_e3's not-in-scope call) touches nothing."""
        if self.n1_uniform and int(n_built) == 1:
            old = P.n1_uniform(genome_obj)
            changed = {f: v for f, v in old.items() if v is None or abs(float(v) - 1.0) > 1e-12}
            return P.n1_uniform_diag(1, self.min_n, replaced=old), changed
        return P.reweight_asv(genome_obj, rec, sources, self.store, self.catalogue, n_built,
                              mode=self.mode, min_n=self.min_n, dedup=self.dedup,
                              built_ids=built_ids, digests=source_digests)


def add_pfunc_args(ap, default="e3"):
    """The feature-probability flags, shared by the serial and parallel builders, build_d100
    (which forwards them) and reweight_build_e3.py. Default e3 (the 10k-panel gate passed,
    2026-11-12); --pfunc kn keeps k/n everywhere (it does not reproduce builds made at or
    before 3ce12d0, which also merged RefSeq features). The builders pass default=None:
    resolve_content_defaults then gives e3, or kn for a vote on a function-string key.
    --e3-n1 (default off since 2026-12-30): no E3 on a genome built from one source genome, p = 1
    (SINGLE SOURCE GENOME in the module docstring); 'on' = E3 at n = 1 too."""
    g = ap.add_argument_group("feature probability (--pfunc)")
    shown = default or "e3; kn for a function-string vote (--content-key role/string)"
    g.add_argument("--pfunc", choices=["kn", "e3"], default=default,
                   help=f"feature probability estimator (default {shown}): kn = share of the "
                        "built source genomes carrying the function, everywhere; e3 = "
                        "pfunc_estimator E3 for ASVs with >= --pfunc-min-n built source genomes "
                        "(k/n elsewhere). Either way the source genomes are BV-BRC PATRIC "
                        "annotation only")
    g.add_argument("--pfunc-min-n", type=int, default=P.MIN_N,
                   help="E3 replaces k/n only when at least this many source genomes were built "
                        f"(default {P.MIN_N} since 2026-12-17: every selection size, a single "
                        "source genome included; 2 was the earlier released value, Stage O's "
                        "gain being established only at n >= 2, and reproduces those builds)")
    g.add_argument("--pfunc-dedup", choices=["species", "genome"], default="species",
                   help="E3 neighbour dedup (default species: one neighbour per BV-BRC species)")
    g.add_argument("--e3-n1", choices=list(P.E3_N1_MODES), default="off",
                   help="E3 on a genome built from ONE source genome (default off since "
                        "2026-12-30, Andrew's decision 5 after the n = 1 flux test: every feature "
                        "of such a genome has p = 1, arm A of gem_flux_validation/"
                        "E3_N1_FLUX_PREDECLARE.md, whichever key E3 prices: --pfunc e3, "
                        "--content-pricing e3). on = E3 at n = 1 too, the builds of 2026-12-17 to "
                        "2026-12-30. n >= 2 and q / kn pricing are the same either way")
    g.add_argument("--pfunc-pgfam-cache", default=P.DEFAULT_PGFAM_CACHE,
                   help="shared PGFam cache streamed (never loaded or written) for the E3 store "
                        "(default the shared bvbrc_cache/genome_gene_families.json; NOT --gene-cache, "
                        "which a d100 build points at the small tie-set cache)")
    g.add_argument("--pfunc-catalogue", default=P.DEFAULT_CATALOGUE,
                   help="E3 clade catalogue (pfunc_estimator.py build-catalogue output); must "
                        "exist and match --pfunc-pgfam-cache, else the run stops before "
                        "selection and prints the rebuild command")
    g.add_argument("--pfunc-allow-stale-catalogue", action="store_true",
                   help="proceed with a clade catalogue that does not match the PGFam cache "
                        "(size/mtime); genomes added to the cache since are then not clade "
                        "members. Recorded in the manifest _meta.pfunc.catalogue; it does not "
                        "admit a catalogue built before the merged.dmp fix")
    g.add_argument("--pfunc-no-fetch", action="store_true",
                   help="do not fetch genomes missing from the PGFam cache from BV-BRC "
                        "(they are then left out of the neighbour list / prior and counted)")
    g.add_argument("--pfunc-fetch-workers", type=int, default=8, help="BV-BRC fetch threads")
    return g


# code whose sha256 / git state a run's _meta.pfunc records (item: estimator provenance);
# wrappers (build_d100.py) append themselves before calling a builder's main(). ncbi_taxdump.py
# (2026-12-28) maps retired taxon ids for E3 (pfunc_estimator.resolve_taxid, the clade
# catalogue's taxonomy gate) and repairs the selection's hit lineages, so it is part of the
# code a build records.
PFUNC_PROVENANCE_FILES = [os.path.join(P.ROOT, "pfunc_estimator.py"),
                          os.path.join(P.ROOT, "ncbi_taxdump.py"), os.path.abspath(__file__)]


def _sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def code_provenance(files=None):
    """{git_head, dirty, files: {path relative to the prFBA root: {sha256, git_status}}} for
    the estimator and builder code a run used. git_status is `git status --porcelain`'s
    two-letter code ('' clean, ' M' modified, '??' untracked); dirty = any non-clean file
    (an untracked file is dirty: no commit holds it). Git failures leave None."""
    paths = []
    for p in (files or PFUNC_PROVENANCE_FILES):
        p = os.path.abspath(p)
        if p not in paths:
            paths.append(p)

    def git(*a):
        try:
            r = subprocess.run(["git", "-C", P.ROOT, *a], capture_output=True, text=True,
                               timeout=30)
            return r.stdout if r.returncode == 0 else None
        except Exception:
            return None
    head = git("rev-parse", "HEAD")
    out, dirty = {}, False
    for p in paths:
        rel = os.path.relpath(p, P.ROOT)
        st = git("status", "--porcelain", "--", rel)
        code = None if st is None else (st.splitlines()[0][:2] if st.strip() else "")
        if code:
            dirty = True
        out[rel] = {"sha256": _sha256_file(p) if os.path.exists(p) else None, "git_status": code}
    return {"git_head": head.strip() if head else None,
            "dirty": dirty if head is not None else None, "files": out}


def _catalogue_error(why, catalogue, pgfam_cache):
    return SystemExit(
        f"[pfunc] {why}\n"
        f"[pfunc] E3 (the default --pfunc) needs the clade catalogue {catalogue} to match the "
        f"PGFam cache {pgfam_cache}. Rebuild it (one streaming pass over the cache + the "
        f"taxdump; ~45 s, ~2.7 GB) with:\n    {P.catalogue_rebuild_command(pgfam_cache, catalogue)}\n"
        f"[pfunc] or pass --pfunc-allow-stale-catalogue (a stale catalogue misses the genomes "
        f"added to the cache since), or --pfunc kn for the earlier k/n build.")


def pgfam_catalogue_taxonomy_check(meta, catalogue, pgfam_cache=P.DEFAULT_PGFAM_CACHE):
    """Refuse (SystemExit) a PGFam clade catalogue whose _meta fails
    pfunc_estimator.catalogue_taxonomy_ok: one built before the NCBI merged.dmp fix, whose species
    keys keep retired taxon ids as species of their own. This is not the staleness test, and no
    flag bypasses it (--pfunc-allow-stale-catalogue allows a catalogue that misses genomes, not
    one whose taxonomy is wrong). A hand-built catalogue with no 'taxdump' key passes."""
    if not P.catalogue_taxonomy_ok(meta):
        new = P.rebuilt_catalogue_path(catalogue or P.DEFAULT_CATALOGUE)
        raise SystemExit(P.catalogue_taxonomy_message(
            f"the clade catalogue {catalogue or '(an in-memory CladeCatalogue)'}",
            P.catalogue_rebuild_command(pgfam_cache, new), new_path=new))


def pfunc_preflight(mode, catalogue, pgfam_cache, allow_stale=False, log=print):
    """Check, BEFORE selection / cache warming / any merge, that an e3 run can prepare E3:
    the PGFam cache and the clade catalogue exist, the catalogue's taxonomy was made with
    merged.dmp (pgfam_catalogue_taxonomy_check; never bypassed), and the catalogue is current for
    the cache (pfunc_estimator.catalogue_meta_is_current) unless allow_stale. Raises SystemExit
    with the rebuild command otherwise. Returns None in kn mode, else a snapshot dict that
    prepare_pfunc uses to tell a catalogue that was stale from the start (refused) from one
    that this run's own selection/prefetch made stale by writing new genomes into the PGFam
    cache (warned, recorded as 'staled_by_this_run')."""
    if mode != "e3":
        return None
    catalogue, pgfam_cache = os.path.abspath(catalogue), os.path.abspath(pgfam_cache)
    if not os.path.exists(pgfam_cache):
        raise SystemExit(f"[pfunc] PGFam cache {pgfam_cache} not found (--pfunc-pgfam-cache); "
                         f"E3 cannot run. Use --pfunc kn for the earlier k/n build.")
    if not os.path.exists(catalogue):
        raise _catalogue_error(f"clade catalogue {catalogue} not found", catalogue, pgfam_cache)
    meta = P.catalogue_meta(catalogue)
    pgfam_catalogue_taxonomy_check(meta, catalogue, pgfam_cache)
    current = P.catalogue_meta_is_current(meta, pgfam_cache)
    if not current and not allow_stale:
        raise _catalogue_error(
            f"clade catalogue {catalogue} is STALE: built from a cache of size "
            f"{meta.get('source_cache_size')} / mtime {meta.get('source_cache_mtime')}, the cache "
            f"is now {os.path.getsize(pgfam_cache)} bytes", catalogue, pgfam_cache)
    st = os.stat(pgfam_cache)
    if log:
        log(f"[pfunc] preflight: E3 clade catalogue {catalogue} "
            f"({'current' if current else 'STALE, allowed'}) for {pgfam_cache}")
    return {"catalogue": catalogue, "pgfam_cache": pgfam_cache, "current": current,
            "cache_stat": [st.st_size, st.st_mtime_ns]}


def anchor_candidates(rec, built_ids=None):
    """The reps whose clade members the PGFam store must hold for one ASV: the clade prior is
    anchored on the first BUILT rep (pfunc_estimator.prior_anchor). built_ids known
    (reweight_build_e3: the manifest's built genomes) -> exactly that anchor. Before the merge
    (the builders) it is unknown which reps will build -- a cached genome file can be
    unreadable, an uncached one can fail to fetch, and reps often sit in different families
    (cross-phylum merges) -- so EVERY rep is a candidate. Measured on the d100 deployments'
    n >= 2 ASVs (2026-11-12) this enlarges the store by ~13% (EmilyKin 21,003 -> 23,709
    genomes, codiffusion 20,774 -> 23,262), all of them already in the shared PGFam cache.
    At --pfunc-min-n 1 (the default since 2026-12-17) every answered ASV is in scope, which
    enlarges the store again: measured 2026-12-17 on the two d100 audits, E3 needs 30,807
    genomes for EmilyKin (21,026 at min_n 2) and 29,782 for codiffusion (20,823), and a vote
    build's single shared store 31,003 and 29,994."""
    reps = [str(s["genome_id"]) for s in rec.get("selected") or []]
    if not reps:
        return []
    if built_ids is not None:
        return [P.prior_anchor(rec, built_ids)]
    return reps


def prepare_pfunc(records, out_dir, *, mode="kn", min_n=P.MIN_N, dedup="species",
                  pgfam_cache=P.DEFAULT_PGFAM_CACHE, catalogue=P.DEFAULT_CATALOGUE, fetch=True,
                  fetch_workers=8, n_by_asv=None, built_by_asv=None, allow_stale=False,
                  preflight=None, code_files=None, taxdb="auto", log=print, extra_genomes=None,
                  e3_n1=P.E3_N1_DEFAULT):
    """Build the PfuncContext for a run, ONCE, before any merge (spec: one PGFam pass per run).

    records: {asv: selection-audit record} of the ASVs the run builds. An ASV is in E3 scope
    when its n >= min_n, where n = n_by_asv[asv] when given (reweight_build_e3: the built n
    from the manifest) else rec['n_selected'] (the builder, before the merge: an upper bound
    on the built n; reweight_asv re-checks the built n, so an ASV whose fetches fail to below
    min_n stays k/n). For every in-scope ASV, pfunc_estimator.required_genomes (neighbours +
    the clade members of each anchor_candidates rep: the first built rep when built_by_asv
    gives the built genome ids, else every rep) are collected; the union is filled by
    ONE PGFamStore.ensure (side file OUT/pfunc/pgfam_fetched.json, then one ijson pass over
    `pgfam_cache`, then BV-BRC fetch of the rest when `fetch`), and the store is saved to
    OUT/pfunc/pgfam_store.json. Anchors outside the catalogue are resolved with taxopy
    (taxdb='auto' loads the taxdump only if needed) and cached in the catalogue before any
    worker forks.

    Catalogue rule: missing -> SystemExit with the rebuild command; built before the merged.dmp
    fix (pfunc_estimator.catalogue_taxonomy_ok False) -> SystemExit, whatever allow_stale and
    `preflight` say; stale (not matching `pgfam_cache`) -> SystemExit unless allow_stale, or
    unless `preflight` (pfunc_preflight's snapshot) shows it was current when the run started
    and the cache has changed since (this run's selection/prefetch wrote to it: warned,
    recorded as staled_by_this_run). The stamp's catalogue record carries the catalogue's
    _meta.taxdump (None for a hand-built catalogue without one).

    extra_genomes: more genome ids for the same single ensure() pass (a --content vote build
    passes consensus_vote.required_genomes of every answered ASV, so E3 and the vote share one
    store); None (every other caller) leaves the store and the stamp exactly as before.

    e3_n1: --e3-n1 (the library default 'on'). 'off' prices no genome built from one source
    genome (PfuncContext.reweight) and stamps _meta.pfunc 'e3_n1': 'off'; the store's scope is
    unchanged (n >= min_n), so the store, and every genome at n >= 2, are what an 'on' run makes.

    Returns (PfuncContext, meta) -- meta is the manifest _meta['pfunc'] stamp. kn: only
    {estimator, estimator_id, gating_rule, min_n}. e3: estimator, parameters, gating rule,
    code provenance (sha256 + git state of `code_files`, default PFUNC_PROVENANCE_FILES),
    catalogue/store provenance; the caller adds the counts (pfunc_counts).
    """
    meta = {**P.estimator_metadata(dedup=dedup, mode=mode, min_n=min_n, e3_n1=e3_n1),
            "min_n": int(min_n)}
    if mode == "kn":
        return PfuncContext("kn", min_n=min_n, dedup=dedup, e3_n1=e3_n1), meta
    meta["mode"] = mode
    t0 = time.time()
    cat_path = (os.path.abspath(catalogue) if isinstance(catalogue, str)
                else getattr(catalogue, "path", None))
    if isinstance(catalogue, str) and not os.path.exists(catalogue):
        raise _catalogue_error(f"clade catalogue {catalogue} not found", catalogue, pgfam_cache)
    cat = catalogue if isinstance(catalogue, P.CladeCatalogue) else P.load_clade_catalogue(catalogue)
    # before the staleness rule, and whatever allow_stale says (pgfam_catalogue_taxonomy_check)
    pgfam_catalogue_taxonomy_check(cat.meta, cat_path, pgfam_cache)
    current = P.catalogue_is_current(cat, pgfam_cache)
    staled_by_run = False
    if not current:
        changed = False
        if preflight and preflight.get("current") and pgfam_cache and os.path.exists(pgfam_cache):
            st = os.stat(pgfam_cache)
            changed = [st.st_size, st.st_mtime_ns] != list(preflight.get("cache_stat") or [])
        if changed:
            staled_by_run = True
            if log:
                log(f"[pfunc] WARNING: this run's selection/prefetch wrote new genomes into "
                    f"{pgfam_cache} after the preflight, so the clade catalogue no longer "
                    f"matches it; those genomes are not clade members in this run. Rebuild the "
                    f"catalogue before the next run:\n    "
                    f"{P.catalogue_rebuild_command(pgfam_cache, cat_path or P.DEFAULT_CATALOGUE)}")
        elif allow_stale:
            if log:
                log(f"[pfunc] WARNING: the clade catalogue does not match {pgfam_cache} "
                    f"(size/mtime); --pfunc-allow-stale-catalogue given, continuing")
        else:
            raise _catalogue_error(f"clade catalogue {cat_path} is STALE for {pgfam_cache}",
                                   cat_path or P.DEFAULT_CATALOGUE, pgfam_cache)
    need, n_scope = set(), 0
    for asv, rec in records.items():
        n = (n_by_asv.get(asv, 0) if n_by_asv is not None
             else int(rec.get("n_selected") or len(rec.get("selected") or [])))
        if n < min_n or not rec.get("selected"):
            continue
        n_scope += 1
        anchors = anchor_candidates(
            rec, built_ids=(built_by_asv or {}).get(asv) if built_by_asv is not None else None)
        need |= P.required_genomes(rec, cat, dedup=dedup, taxdb=taxdb, anchors=anchors)
    n_e3_need = len(need)
    if extra_genomes:
        need |= {str(g) for g in extra_genomes}
    pdir = os.path.join(out_dir, PFUNC_DIR)
    os.makedirs(pdir, exist_ok=True)
    store = P.PGFamStore()
    st = {}
    if need:
        st = store.ensure(need, cache_path=pgfam_cache, side_path=os.path.join(pdir, PFUNC_FETCHED),
                          fetch=fetch, workers=fetch_workers, log=log)
    store.save(os.path.join(pdir, PFUNC_STORE))
    n_taxdb = cat.n_taxdb_lookups
    # The taxdump is not needed past this point: every anchor the workers price from was resolved
    # above and cached in the catalogue. Clearing P._TAXDB alone frees nothing, because
    # ncbi_taxdump.load_taxdb keeps every TaxDb it loaded (the lineage repair's included);
    # release_taxdb drops that cache before any worker forks. An object that holds its own
    # reference (a domain filter's TaxdumpDomains) keeps its TaxDb.
    P._TAXDB = None
    NT.release_taxdb()
    meta.update({
        "code_provenance": code_provenance(code_files),
        "pgfam_cache": os.path.abspath(pgfam_cache) if pgfam_cache else None,
        "empty_pgfam_list": "treated as missing (16S-only assembly or stored fetch failure)",
        "catalogue": {"path": cat_path,
                      "current_vs_pgfam_cache": current, "staled_by_this_run": staled_by_run,
                      "stale_allowed": bool(allow_stale) and not current and not staled_by_run,
                      "n_genomes": len(cat.genomes),
                      "source_cache_mtime": (cat.meta or {}).get("source_cache_mtime"),
                      "generated": (cat.meta or {}).get("generated"),
                      "taxdump": (cat.meta or {}).get("taxdump"),
                      "anchors_resolved_with_taxopy": n_taxdb},
        "scope_rule": ("ASVs with n_selected >= min_n get a PGFam store entry before the merge; "
                       "E3 is applied when the BUILT n >= min_n" if n_by_asv is None else
                       "ASVs whose built n (manifest n_genomes) >= min_n"),
        "n_asvs_in_scope": n_scope,
        "pgfam_store": {"file": os.path.join(PFUNC_DIR, PFUNC_STORE),
                        "fetched_file": os.path.join(PFUNC_DIR, PFUNC_FETCHED),
                        "genomes_needed": len(need), "genomes_available": len(store),
                        "genomes_absent": len(store.missing),
                        "absent_examples": sorted(store.missing)[:20], **st},
        "seconds_prepare": round(time.time() - t0, 1),
    })
    if extra_genomes:
        meta["pgfam_store"]["genomes_needed_by_e3"] = n_e3_need
        meta["pgfam_store"]["genomes_added_for_content_vote"] = len(need) - n_e3_need
    if log:
        log(f"[pfunc] E3 store: {len(store)}/{len(need)} genomes for {n_scope} in-scope ASVs "
            f"({len(store.missing)} absent; {st.get('fetched', 0)} fetched) in {time.time() - t0:.0f}s")
    return PfuncContext("e3", min_n=min_n, dedup=dedup, store=store, catalogue=cat,
                        e3_n1=e3_n1), meta


# --------------------------------------------------------------------------- content (--content)
# Gene content of a 16S synthetic genome: 'union' (the exact-tie union of the selected reps' genes,
# the merge as it has always been) or 'vote' (the consensus vote, consensus_vote.py; Andrew,
# 2026-12-16/17). The CLI default is 'vote' since 2026-12-20 (Andrew: "use the consensus as the
# default for probabilistic genome reconstruction, given its matched performance compared with
# PICRUSt"); pass --content union for the merge. mag_pipeline calls build_for_asv(...) with no
# content argument (content=None = the union path) and is unaffected: the MAG vote is the pipeline
# owner's own amendment.
CONTENT_DEFAULT = "vote"
CONTENT_MODES = ("union", "vote")
# The vote's content key (--content-key; consensus_vote.KEYS). Andrew, 2026-12-22: function
# strings are to reach the PGFam standard and multi-function proteins are split, so 'role' is the
# function-string key and 'string' a comparison arm; 2026-12-30: "yes", the function-string vote
# is the DEFAULT. CONTENT_KEY_DEFAULT stays 'pgfam': it is the PGFam path's sentinel (about a
# hundred branches compare with it) and the keyword default of the library functions, whose
# importers (port_check, the region-validation gates, mag_pipeline's build_for_asv) keep what
# they did. The CLI default of a vote build is CONTENT_KEY_VOTE_DEFAULT, applied by
# resolve_content_defaults; --content-key pgfam --e3-n1 on reproduces the vote of the builds made
# before the switch.
CONTENT_KEY_DEFAULT = "pgfam"
CONTENT_KEY_VOTE_DEFAULT = "role"
CONTENT_KEYS = ("pgfam", "string", "role")
assert CONTENT_KEY_VOTE_DEFAULT in CONTENT_KEYS and CONTENT_KEY_VOTE_DEFAULT != CONTENT_KEY_DEFAULT
# Which annotation sources a function-string vote accepts among its relatives
# (consensus_vote.SOURCES_DEFAULT / genome_source.SOURCES). BV-BRC only is the shipped set: a
# SEED-annotated relative is refused (counted, n_refused_source) unless --content-sources asks
# for it, and a built rep whose winning record is not of an accepted source stops the vote, which
# keeps the union genome with the reason (consensus_vote.vote_strings, FunctionStore.require(
# sources=)); a BV-BRC record store holds no other record, so the shipped builds never meet it.
# A marked RASTtk (local) directory is skipped unless the sources accept it. The PGFam key
# accepts no other source (the PGFam cache holds none).
CONTENT_SOURCES_DEFAULT = ("bvbrc",)
CONTENT_SOURCE_SETS = {"bvbrc": ("bvbrc",), "bvbrc+seed": ("bvbrc", "seed"),
                       "bvbrc+rasttk_local": ("bvbrc", "rasttk_local")}
# Which naming steps of the RASTtk (local) records vote (--content-rasttk-steps; the records'
# vote_steps, which the build checks rather than sets). Both is the default and is not named in
# the content stamp; 'kmer_v2' is (consensus_vote.rule_id). Only with bvbrc+rasttk_local.
CONTENT_RASTTK_STEP_SETS = {"kmer_v2+kmer_v1": ("kmer_v2", "kmer_v1"), "kmer_v2": ("kmer_v2",)}
CONTENT_RASTTK_STEPS_DEFAULT = "kmer_v2+kmer_v1"
# What the vote and its pricing do with a relative whose record is NEAR-EMPTY (no PGFam row and
# under function_strings.NEAR_EMPTY_MAX_FUNCTIONS distinct functions: a record that votes "absent"
# on nearly every function because BV-BRC named almost none of its genes). 'keep' is the shipped
# behavior, so no build changes unless it asks for 'drop', which the content stamp then names
# (consensus_vote.rule_id 'near_empty=drop'). Andrew, 2026-12-28: the BV-BRC genomes still
# near-empty after the local RASTtk re-annotation are left out of the vote.
CONTENT_NEAR_EMPTY = ("keep", "drop")
CONTENT_NEAR_EMPTY_DEFAULT = "keep"
# How a function-string vote's features are priced: 'q' (the vote's q everywhere) or 'e3'
# (pfunc_strings.reweight_asv, E3 in the function namespace, wired as the ContentContext pricing
# hook). The PGFam key is priced by --pfunc, as before. CONTENT_PRICING_DEFAULT ('q') is the
# library default and the value of every build without a function-string key; the CLI default of
# a function-string key is CONTENT_PRICING_FUNCTION_DEFAULT ('e3', since 2026-12-30: how the
# approved 2026-12-24 role builds were priced), applied by resolve_content_defaults.
CONTENT_PRICINGS = ("q", "e3")
CONTENT_PRICING_DEFAULT = "q"
CONTENT_PRICING_FUNCTION_DEFAULT = "e3"
# What 'the same gene' means to the SELECTION (--selection-key): 'pgfam' is the shipped rule, the
# BV-BRC PGFam cache through select_references.bvbrc_gene_provider; 'role' / 'string' read the
# same function-string records the vote reads (select_references.function_gene_provider), so a
# genome outside BV-BRC can be selected. The content key and the selection key are independent
# flags: a run may vote on roles while selecting on PGFams, and the reverse.
SELECTION_KEY_DEFAULT = "pgfam"
SELECTION_KEYS = S.FUNCTION_KEYS                 # ('pgfam', 'string', 'role')
assert SELECTION_KEY_DEFAULT in SELECTION_KEYS and set(SELECTION_KEYS) == set(CONTENT_KEYS)


def _cv():
    """consensus_vote, imported on first use: a union build (and mag_pipeline, whose code
    snapshots symlink this file but not modules added after the snapshot) never imports it."""
    import consensus_vote
    return consensus_vote


def _fs():
    """function_strings, imported on first use: only a function-string-keyed vote needs it."""
    import function_strings
    return function_strings


def resolve_content_defaults(args):
    """Fill the gene-content and --pfunc defaults that depend on each other, IN PLACE, right after
    the arguments are read (both builders' main, so build_d100 too), before any preflight or guard
    reads them. A value given on the command line is never changed:
      --content-key      None -> CONTENT_KEY_VOTE_DEFAULT ('role') for --content vote, else
                         CONTENT_KEY_DEFAULT ('pgfam': a union build has no vote to key);
      --content-pricing  None -> CONTENT_PRICING_FUNCTION_DEFAULT ('e3') for a function-string key,
                         else CONTENT_PRICING_DEFAULT ('q', which the PGFam key requires);
      --pfunc            None -> 'kn' for a vote on a function-string key (--pfunc prices PGFam
                         features, which such a genome has none of), else 'e3'.
    So a vote build with no key is --content-key role --content-pricing e3 --pfunc kn, and
    --content-key pgfam --e3-n1 on reproduces the PGFam vote default of 2026-12-20 to 2026-12-30
    (--content-key pgfam alone prices a genome built from one source genome at p = 1).
    A namespace without one of the options (another script's parser) is left alone there.
    Returns args."""
    content = getattr(args, "content", None)
    if getattr(args, "content_key", "") is None:
        args.content_key = CONTENT_KEY_VOTE_DEFAULT if content == "vote" else CONTENT_KEY_DEFAULT
    key = getattr(args, "content_key", CONTENT_KEY_DEFAULT)
    if getattr(args, "content_pricing", "") is None:
        args.content_pricing = (CONTENT_PRICING_FUNCTION_DEFAULT if key != CONTENT_KEY_DEFAULT
                                else CONTENT_PRICING_DEFAULT)
    if getattr(args, "pfunc", "") is None:
        args.pfunc = "kn" if content == "vote" and key != CONTENT_KEY_DEFAULT else "e3"
    return args


def add_content_args(ap, default=None):
    """The gene-content flags, shared by the serial and parallel builders and build_d100 (which
    forwards them). --content-key and --content-pricing default to None: resolve_content_defaults
    gives them their values once --content is known."""
    default = default or CONTENT_DEFAULT
    g = ap.add_argument_group("gene content (--content)")
    g.add_argument("--content", choices=list(CONTENT_MODES), default=default,
                   help=f"gene content of each answered ASV (default {default}): union = the "
                        "exact-tie union of the selected reps' functions (the merge); vote = the "
                        "consensus vote (consensus_vote.py: identity-weighted vote over the 16S "
                        "neighbours, q >= 0.5; the reps stay the taxonomic call and the abstention "
                        "rule) on the key --content-key names (default role: the function strings, "
                        "priced by --content-pricing; pgfam: the PGFam vote with donor features "
                        "and F2, priced by --pfunc)")
    g.add_argument("--content-no-fetch", action="store_true",
                   help="(--content vote) never fetch a carrier's genome dict from BV-BRC: a "
                        "carrier missing from the genome cache is skipped in the donor walk "
                        "(PGFam sets follow --pfunc-no-fetch)")
    g.add_argument("--content-key", choices=list(CONTENT_KEYS), default=None,
                   help=f"(--content vote) what the vote is about (default "
                        f"{CONTENT_KEY_VOTE_DEFAULT} since 2026-12-30; {CONTENT_KEY_DEFAULT} for "
                        f"--content union, which has no vote): role = the single functions of the "
                        "RAST product text (split_role + normalize_role, EC digits kept), one "
                        "feature per single function; string = the whole product string (a "
                        "comparison arm); pgfam = BV-BRC PGFam ids, the default up to 2026-12-30 "
                        "(--content-key pgfam --e3-n1 on reproduces their vote). role/string read the "
                        "function_strings store, have no donor walk and no F2, are priced by "
                        "--content-pricing and need --pfunc kn (their default)")
    g.add_argument("--content-function-dir", action="append", default=None, metavar="DIR",
                   help="(--content-key role/string, repeatable) a function_strings record "
                        "directory, in order; default function_strings.DEFAULT_DIRS "
                        "(env PRGR_FUNCTION_DIRS)")
    g.add_argument("--content-function-index", default=None, metavar="SQLITE",
                   help="(--content-key role/string) the function_strings index file; default "
                        "function_strings.DEFAULT_INDEX (env PRGR_FUNCTION_INDEX)")
    g.add_argument("--content-function-fetch", action="store_true",
                   help="(--content-key or --selection-key role/string) fetch the function records "
                        "this run needs and the store lacks from BV-BRC, the tied genomes before "
                        "the selection and the selected, voting and clade genomes before the build "
                        "(prepare_function_records.py). Off by default: nothing is fetched, and a "
                        "genome without a record is dropped from the vote and counted")
    g.add_argument("--content-function-dry-run", nargs="?", const="", default=None, metavar="FILE",
                   help="list the function records this run needs and the store lacks, by kind, and "
                        "stop: nothing is fetched or built. FILE gets their genome ids. Exit code 1 "
                        "when any is missing")
    g.add_argument("--content-function-fetch-dir", default=None, metavar="DIR",
                   help="where fetched records go (default: the record directory, when there is "
                        "only one); a directory the store does not have yet is read last")
    g.add_argument("--content-function-fetch-workers", type=int, default=2,
                   help="BV-BRC requests at once for the function records (default 2, at most 8)")
    g.add_argument("--content-sources", choices=sorted(CONTENT_SOURCE_SETS), default="bvbrc",
                   help="(--content-key role/string) which annotation sources the vote accepts "
                        "among its relatives (default bvbrc, the shipped set): bvbrc = BV-BRC "
                        "records only, a SEED record in the store is dropped and counted; "
                        "bvbrc+seed = also genomes annotated by the SEED server (seed_annotate.py "
                        "'fv1-seed' records). bvbrc+seed stamps the mixed annotation, which "
                        "upload_kbase_genomes.py accepts for such a build and the BV-BRC-only "
                        "tools (genome_source.GATES) refuse. bvbrc+rasttk_local = BV-BRC records, "
                        "except the BV-BRC genomes whose genes RASTtk (local) named again: their "
                        "'fv1-rasttk-local' records (rasttk_local_records.py), in a directory "
                        "marked for them and listed FIRST in --content-function-dir, replace "
                        "BV-BRC's, for the vote, the E3 pricing, a function-string selection "
                        "(--selection-key role/string) and a built rep's own genes. Without it a "
                        "marked directory is skipped (and said so)")
    g.add_argument("--content-rasttk-steps", choices=list(CONTENT_RASTTK_STEP_SETS),
                   default=CONTENT_RASTTK_STEPS_DEFAULT,
                   help="(--content-sources bvbrc+rasttk_local) the RASTtk (local) naming steps "
                        "whose names vote (default %(default)s; kmer_v2 leaves out the weaker "
                        "kmer_v1 names). The records decide it (their vote_steps, set by "
                        "rasttk_local_records.py --vote-steps): every record read must carry "
                        "these steps, or the run stops. A kmer_v1 name is warned about on its "
                        "feature ('function_stage:kmer_v1')")
    g.add_argument("--content-near-empty", choices=list(CONTENT_NEAR_EMPTY),
                   default=CONTENT_NEAR_EMPTY_DEFAULT,
                   help="(--content-key role/string) what the vote does with a relative whose "
                        f"record is near-empty (default {CONTENT_NEAR_EMPTY_DEFAULT}, the shipped "
                        "behavior): a record with no PGFam row and fewer than "
                        "function_strings.NEAR_EMPTY_MAX_FUNCTIONS distinct functions, which votes "
                        "'absent' on nearly every function because BV-BRC named almost none of its "
                        "genes. drop = leave it out of the vote and of the E3 pricing, dropped and "
                        "counted (content 'n_refused_near_empty'); the content stamp then carries "
                        "'near_empty=drop'. A built reference that is near-empty is EXEMPT "
                        "and only counted ('n_near_empty_reps'): the genome is made of it")
    g.add_argument("--content-pricing", choices=list(CONTENT_PRICINGS),
                   default=None,
                   help=f"(--content-key role/string) how its features are priced (default "
                        f"{CONTENT_PRICING_FUNCTION_DEFAULT} since 2026-12-30; it must stay "
                        f"{CONTENT_PRICING_DEFAULT} for the pgfam key): q = the vote's q at every "
                        "selection size; "
                        "e3 = pfunc_strings.reweight_asv, E3 in the function namespace "
                        "(identity-weighted neighbours + the clade prior over the same key), a "
                        "feature it does not price keeps q. --pfunc prices the pgfam key and must "
                        "be kn for a function-string build")
    g.add_argument("--content-catalogue", default=None, metavar="JSON",
                   help="(--content-pricing e3) the function-namespace clade catalogue "
                        "(pfunc_strings.py build-catalogue); default "
                        "pfunc_strings.DEFAULT_CATALOGUE (env PRGR_FUNCTION_CATALOGUE)")
    return g


def content_rasttk_steps(args):
    """--content-rasttk-steps as a tuple (CONTENT_RASTTK_STEP_SETS); the default for a namespace
    without the option."""
    return CONTENT_RASTTK_STEP_SETS[getattr(args, "content_rasttk_steps", None)
                                    or CONTENT_RASTTK_STEPS_DEFAULT]


def content_near_empty(args):
    """--content-near-empty (CONTENT_NEAR_EMPTY); the default for a namespace without it."""
    return getattr(args, "content_near_empty", None) or CONTENT_NEAR_EMPTY_DEFAULT


def selection_overlay(args):
    """(overlay sources, RASTtk steps or None): what a function-string selection of this run
    reads besides the BV-BRC records -- ('rasttk_local',) and the steps when the run's content
    sources accept it, else ((), None). The PGFam selection reads no record, so nothing."""
    if getattr(args, "selection_key", SELECTION_KEY_DEFAULT) == SELECTION_KEY_DEFAULT:
        return (), None
    if "rasttk_local" in CONTENT_SOURCE_SETS[getattr(args, "content_sources", None) or "bvbrc"]:
        return ("rasttk_local",), content_rasttk_steps(args)
    return (), None


def function_record_prep(args):
    """prepare_function_records.RecordPrep for a run with --content-function-fetch or
    --content-function-dry-run (which wins: with both, nothing is fetched), else None: the run
    then fetches no function record, as before the options existed. A fetch directory the store
    does not have yet is added to args.content_function_dir, so that the build reads it."""
    dry = args.content_function_dry_run is not None
    if not (args.content_function_fetch or dry):
        if args.content_function_fetch_dir is not None:
            raise SystemExit("[records] --content-function-fetch-dir does nothing without "
                             "--content-function-fetch")
        return None
    import prepare_function_records as FR
    prep = FR.RecordPrep(
        dirs=args.content_function_dir, index=args.content_function_index,
        catalogue=args.content_catalogue, key=args.content_key, selection_key=args.selection_key,
        pricing=args.content_pricing, fetch=args.content_function_fetch and not dry,
        fetch_dir=args.content_function_fetch_dir, workers=args.content_function_fetch_workers,
        strict_ties=not args.selection_no_strict,
        accept=CONTENT_SOURCE_SETS[args.content_sources])
    if len(prep.dirs) > len(args.content_function_dir or prep.dirs[:1]):
        args.content_function_dir = prep.dirs
    return prep


def function_records_dry_run(args, prep, *, gene_cache, gene_tiebreak=True, hits=None):
    """--content-function-dry-run: the exit code of prepare_function_records.dry_run on this run's
    inputs. A --hits run is selected in memory, on the records and the PGFam cache as they are (no
    prefetch, no audit written). `hits`: the run's hit records as its selection reads them
    (selection_hits: limited, lineage-repaired and, with --domain-filter species, filtered);
    default selection_hits(args) without a domain filter (limited and lineage-repaired)."""
    import prepare_function_records as FR
    out = {"listing": args.content_function_dry_run or None,
           "genome_cache_dir": os.path.abspath(args.genome_cache_dir)}
    if not args.hits:
        audit, _gene_data = get_selection(args, gene_cache=gene_cache, selection_out=None)
        if args.limit:
            audit = {a: audit[a] for a in list(audit)[:args.limit]}
        return FR.dry_run(prep, audit=audit, **out)
    if getattr(args, "estimated", False):
        raise SystemExit("[records] --content-function-dry-run needs the exact selection, not "
                         "--estimated")
    provider = (S.bvbrc_gene_provider(gene_cache) if args.selection_key == SELECTION_KEY_DEFAULT
                else selection_provider(args.selection_key, store=prep.store, strict=False,
                                        hypothetical=args.selection_hypothetical))
    return FR.dry_run(prep, hits=hits if hits is not None else selection_hits(args)[0],
                      provider=provider, tiebreak=gene_tiebreak, **out)


def limited_hits(args):
    """The --hits records AS STORED, the first --limit ASVs only when it is set. Nothing here
    repairs a lineage: a selection reads selection_hits(args), never this alone."""
    with open(os.path.abspath(args.hits)) as fh:
        hits = json.load(fh)
    return {a: hits[a] for a in list(hits)[:args.limit]} if args.limit else hits


def repair_hit_lineages(args, hits, log=print):
    """(hits, report): ncbi_taxdump.LineageRepair on the hit records, i.e. every stored hit whose
    taxon id is retired in merged.dmp and whose lineage is empty (the alignment read the taxdump
    without merged.dmp) gets its current id's lineage, in memory; the input and every other
    record are left as they are, and the hit file is never rewritten. `report` is the repair's
    report(), which goes into the written audit's and the manifest's _meta.lineage_repair.

    The dump is the one select_references.py's own --hits run reads: --domain-taxdump DIR's
    nodes.dmp and names.dmp with the merged.dmp beside them (select_references.
    domain_taxdump_paths -> ncbi_taxdump.paths_with_merged; the domain filter reads the same
    directory), else ncbi_taxdump.taxdump_paths() (PRGR_TAXDUMP_DIR, this tree, then the live
    prFBA checkout). The species-dedup fallback key of a hit that still has no Species (a
    retired id above species rank, a deleted taxon) then maps retired ids through the same
    merged.dmp (select_references._dedup_merged_from, as select_references.main does), so the
    repair and the selection's dedup key read one merged.dmp. That is all this ties to
    --domain-taxdump: E3's anchors (--pfunc e3, --content-pricing e3) resolve through the
    DEFAULT dump (pfunc_estimator / pfunc_strings _auto_taxdb: ncbi_taxdump.taxdump_paths()),
    and a prebuilt --selection audit is checked against it too (audit_lineage_check).

    Every --hits run needs the dump's merged.dmp (1.9 MB, read whole); taxopy is loaded only when
    a retired-id hit with an empty lineage is found. A dump that cannot be found, or one without
    merged.dmp, stops the run (SystemExit) before anything is written: without merged.dmp no one
    can tell which hits are affected; it is never paired with another dump's merged.dmp."""
    rep = NT.LineageRepair(paths=S.domain_taxdump_paths(args), log=log)
    try:
        out = rep.repair(hits)
    except (NT.TaxdumpNotFound, NT.MergedDmpMissing) as exc:
        raise SystemExit(f"[lineage] the hit lineages of {os.path.abspath(args.hits)} cannot be "
                         f"checked for retired NCBI taxon ids: {str(exc).rstrip('.')}. "
                         f"Nothing was written.")
    S._dedup_merged_from(rep.paths[2])
    return out, rep.report()


def selection_hits(args, domain_filter=None):
    """(hits, lineage_report): the hit records this run's selection reads, and the lineage
    repair's report. The records are limited_hits(args), then repair_hit_lineages (BEFORE the
    domain filter, which counts each hit's species and domain from its taxon id), then, with
    --domain-filter species, `domain_filter` (select_references.DomainFilter). A builder calls
    this ONCE and hands the records to the record preparation, the dry run and the selection, so
    all three see the same hit lists, and the report to get_selection (lineage_report=), which
    writes it into the audit's _meta.lineage_repair. The domain map is saved after the filter when
    the run changed it (TaxdumpDomains.save_if_changed: a taxid newly resolved, or a new stamp)."""
    hits, lineage_report = repair_hit_lineages(args, limited_hits(args))
    if domain_filter is not None:
        hits = domain_filter.filter_hits(hits)
        domain_filter.resolver.save_if_changed()
    return hits, lineage_report


def audit_lineage_check(meta, audit, source="the audit"):
    """check_audit_lineage on a PREBUILT audit, with a dump that cannot be found (or one without
    merged.dmp) turned into a refusal: the audit cannot then be checked for entries selected from
    unrepaired lineages. Returns accepted_lineage(meta): the audit's lineage_repair record when it
    is current, else None (an audit from before the fix that needed no repair); raises SystemExit
    otherwise.

    An audit whose lineage_repair is current needs no dump. Any other audit (every audit made
    before the fix) is checked against merged.dmp, so the run needs the NCBI dump:
    ncbi_taxdump.taxdump_paths(), i.e. PRGR_TAXDUMP_DIR, else this tree's root, else the live
    prFBA checkout (--domain-taxdump is not read here). Only merged.dmp is read, but it is looked
    for beside nodes.dmp and names.dmp, which must be there too."""
    try:
        return check_audit_lineage(meta, audit, source)
    except (NT.TaxdumpNotFound, NT.MergedDmpMissing) as exc:
        raise SystemExit(
            f"[lineage] {source} cannot be checked for genomes under retired NCBI taxon ids: "
            f"{str(exc).rstrip('.')}. An audit without a current lineage_repair (every audit made "
            f"before the merged.dmp fix) is checked against the NCBI dump's merged.dmp, looked "
            f"for in PRGR_TAXDUMP_DIR when it is set, else in this tree's root, else in the live "
            f"checkout {NT.LIVE_TREE}: only merged.dmp is read, but nodes.dmp and names.dmp must "
            f"sit beside it. Set PRGR_TAXDUMP_DIR to a directory holding the three files of one "
            f"dump (a --hits run reads the same dump). Nothing was written.")


def accepted_lineage(meta):
    """The verdict on a prebuilt audit's lineage that check_audit_lineage returns when it accepts
    the audit: its _meta.lineage_repair record when that comes from the merged.dmp fix
    (ncbi_taxdump.repair_is_current), else None (an audit from before the fix whose entries
    needed no repair). This only reads the record: the refusal is check_audit_lineage's."""
    rep = (meta or {}).get("lineage_repair")
    return rep if NT.repair_is_current(rep) else None


def lineage_stamp(man_meta, report, audit_meta=None):
    """Add 'lineage_repair' to a manifest _meta in place, always: the run's repair report (a
    --hits run), or the verdict on the prebuilt audit (--selection: accepted_lineage, the audit's
    current record, or None for an audit from before the merged.dmp fix that audit_lineage_check
    accepted because none of its entries needed a repair).

    `audit_meta` (a --selection run: the prebuilt audit's _meta as read) also adds
    'lineage_repair_in_audit', a copy of the audit's OWN lineage_repair record, when the audit
    carries one (not None) that is not current (e.g. a record without the fix's marker, as the
    2026-12-25 trial wrote): the verdict is then None, and the build's provenance still says what
    the audit held. Nothing is added for an audit without a record (no key, or None) or with a
    current one (the verdict is that record)."""
    man_meta["lineage_repair"] = report
    own = (audit_meta or {}).get("lineage_repair")
    if own is not None and not NT.repair_is_current(own):
        man_meta["lineage_repair_in_audit"] = own
    return man_meta


def manifest_lineage_ok(meta):
    """Whether a manifest _meta's lineage_repair is one the fixed code writes: None (its verdict
    on an accepted prebuilt audit from before the fix) or a current record
    (ncbi_taxdump.repair_is_current). False without the key, or for any other value (e.g. the
    2026-12-25 trial record, which has no marker)."""
    if not isinstance(meta, dict) or "lineage_repair" not in meta:
        return False
    rep = meta["lineage_repair"]
    return rep is None or NT.repair_is_current(rep)


def lineage_outdir_guard(out_dir):
    """Refuse, before anything is written, to build into an out_dir whose genomes the fixed code
    cannot vouch for. Mainly a build made BEFORE the NCBI merged.dmp fix (2026-12-28): its
    manifest _meta has no 'lineage_repair' key at all (also a reweight of such a build whose
    selection could not be checked: lineage_repair_unchecked says why).
    Every manifest the fixed code writes has the key: the two builders (lineage_stamp; a None
    value is the fixed code's verdict on an accepted audit from before the fix, and passes) and
    reweight_build_e3.py (the source manifest's key, else the verdict of its own audit check), so
    its absence marks genomes selected from hit lineages made without merged.dmp. No per-ASV file
    says which build wrote it, so a second run would leave one directory holding genomes selected
    both ways. The builders call this guard BEFORE the content and domain out-dir guards: such a
    directory cannot be continued under any settings, so their advice to pass the settings it was
    built with would only lead here.

    A missing manifest passes (a new or partial directory), as in the other out-dir guards. Unlike
    them, this guard refuses a manifest that exists but cannot be read or parsed (e.g. one cut off
    while a build made before the fix was writing it): it cannot tell which build wrote it. A
    manifest without any _meta is refused, and so is one whose lineage_repair is neither None nor
    a current record (manifest_lineage_ok). Returns None without a manifest, True for a manifest
    written by the fixed code."""
    man = os.path.join(out_dir, "synthetic_genome_manifest.json")
    if not os.path.isfile(man):
        return None
    meta = _outdir_manifest_meta(out_dir)
    if not isinstance(meta, dict):
        raise SystemExit(f"[lineage] refusing to build into {out_dir}: its manifest {man} cannot "
                         f"be read or parsed, so this code cannot tell which build wrote it; use "
                         f"a new --out-dir. Nothing was written.")
    if "lineage_repair" not in meta:
        why = ("; a re-weight whose selection could not be checked: see its "
               "_meta.lineage_repair_unchecked" if "lineage_repair_unchecked" in meta else "")
        raise SystemExit(f"[lineage] refusing to build into {out_dir}: the folder holds genomes "
                         f"built before the NCBI merged.dmp fix (its manifest _meta has no "
                         f"lineage_repair{why}), selected from hit lineages made without "
                         f"merged.dmp, and a new build would mix with them. Use a new --out-dir. "
                         f"Nothing was written.")
    if not manifest_lineage_ok(meta):
        raise SystemExit(f"[lineage] refusing to build into {out_dir}: its manifest's "
                         f"lineage_repair is neither the fixed code's verdict on an accepted audit "
                         f"(None) nor a record of the merged.dmp fix (taxid_rule "
                         f"{NT.TAXID_RULE!r} and a merged.dmp stamp), e.g. a trial record, so "
                         f"this code cannot tell how its genomes were selected. Use a new "
                         f"--out-dir. Nothing was written.")
    return True


def check_audit_lineage(meta, audit, source="the audit"):
    """Refuse a PREBUILT audit that was selected from hit lineages made without merged.dmp.

    An audit whose _meta.lineage_repair comes from the merged.dmp fix (ncbi_taxdump.
    repair_is_current) passes. Any other audit passes only if none of its selected[] or
    decisions[] entries is a genome under a retired NCBI taxid with no family, genus or species
    (ncbi_taxdump.audit_unrepaired_entries; reads merged.dmp only): such an entry was selected,
    deduplicated and voted as its own species. Returns accepted_lineage(meta): the audit's
    lineage_repair record when current, else None (an audit from before the fix that needed no
    repair). Raises SystemExit otherwise."""
    rep = accepted_lineage(meta)
    if rep is not None:
        return rep
    bad = NT.audit_unrepaired_entries(audit)
    if bad:
        qs = sorted({q for q, _ in bad})
        raise SystemExit(
            f"[lineage] refusing {source}: {len(bad)} entries of {len(qs)} records name genomes "
            f"filed under a retired NCBI taxon id with an empty lineage (e.g. {bad[0][1]} in "
            f"{bad[0][0]}), so it was selected from hits whose lineages were made without "
            f"merged.dmp. Select again from the hit file (--hits; the lineages are repaired when "
            f"the hits are read). Nothing was written.")
    return None


def check_audit_domain_filter(meta, audit, source="the audit"):
    """The domain-filter mode of a PREBUILT audit (select_references.domain_filter_mode of its
    _meta), after checking that its records agree with it: every record of a filtered audit
    carries its `domain_filter` entry and no record of an unfiltered one does. A mismatch (an
    audit merged from two runs) raises, because the build would be stamped with one mode while
    built from both."""
    mode = S.domain_filter_mode(meta)
    have = sum(1 for r in audit.values() if isinstance(r, dict) and "domain_filter" in r)
    want = len(audit) if mode != S.DOMAIN_FILTER_DEFAULT else 0
    if have != want:
        raise SystemExit(f"[domain] refusing {source}: its _meta records domain filter {mode!r}, "
                         f"but {have} of its {len(audit)} records carry a domain_filter entry "
                         f"(expected {want}). Nothing was written.")
    return mode


def domain_outdir_guard(out_dir, mode):
    """Refuse, before anything is written, to build into an out_dir whose existing manifest was
    made from a selection with another domain-filter mode (no `domain_filter` stamp = 'none'):
    the directory would otherwise hold genomes selected from two different hit lists. A missing
    or unreadable manifest passes (a new or partial directory)."""
    meta = _outdir_manifest_meta(out_dir)
    if meta is None:
        return None
    have = S.domain_filter_mode(meta)
    if have != mode:
        raise SystemExit(f"[domain] refusing a selection with domain filter {mode!r} into {out_dir}: "
                         f"its manifest was built with domain filter {have!r}, so the directory "
                         f"would hold genomes selected from two different hit lists. Pass the "
                         f"setting that directory was built with, or give a NEW --out-dir. "
                         f"Nothing was written.")
    return have


def domain_stamp(man_meta, report):
    """Add the selection's domain-filter report (select_references.DomainFilter.report, as the
    audit's _meta carries it) to a manifest _meta in place. Nothing is added for an unfiltered
    selection, so such a manifest is the one this code wrote before the filter existed."""
    if report:
        man_meta["domain_filter"] = report
    return man_meta


def add_selection_args(ap):
    """The SELECTION gene-key flags (which gene universe the exact selection's novelty and
    species-dedup tie-break read), shared by the serial and parallel builders. Default pgfam:
    the shipped BV-BRC PGFam provider, so a run that passes none of these selects exactly as
    every released run did."""
    g = ap.add_argument_group("selection gene key (--selection-key)")
    g.add_argument("--selection-key", choices=list(SELECTION_KEYS),
                   default=SELECTION_KEY_DEFAULT,
                   help=f"what 'the same gene' means to the SELECTION (default "
                        f"{SELECTION_KEY_DEFAULT}, the shipped rule): pgfam = the BV-BRC PGFam "
                        "cache (--gene-cache, prefetched); role / string = the function_strings "
                        "store (select_references.function_gene_provider, same records as "
                        "--content-key), which needs no PGFam cache and no prefetch. In the "
                        "shipped exact-tie union the gene key reaches the selection only through "
                        "the P3 gene-richest-conspecific tie-break; the legacy reducer also uses "
                        "the gene sets themselves")
    g.add_argument("--selection-hypothetical", choices=list(S.FUNCTION_HYPOTHETICAL),
                   default="keep",
                   help="(--selection-key role/string) hypothetical proteins: keep (default, one "
                        "shared key per spelling), drop (named functions only), split (one key "
                        "per hypothetical feature: every hypothetical gene fully novel)")
    g.add_argument("--selection-no-strict", action="store_true",
                   help="(--selection-key role/string) do not raise on a candidate genome without "
                        "a record: count it (provider.report, written into the audit's _meta) and "
                        "leave its gene count unknown, so the tie-break falls back for that "
                        "species. Strict by default: a missing record stops the run instead of "
                        "quietly changing which conspecific is kept")
    S.add_domain_filter_args(ap)                 # --domain-filter, --domain-map, --domain-taxdump
    return g


def content_pricing_id(key=CONTENT_KEY_DEFAULT, pricing=CONTENT_PRICING_DEFAULT):
    """The token a function-string build's pricing carries in the rule id and in
    content_meta['pricing']: 'q' (--content-pricing q: the vote's q at every n) or the pricing
    hook's own short id (--content-pricing e3: 'E3[role]', function_price_hook). None for the
    pgfam key, which --pfunc prices and whose stamp names the estimator instead."""
    if key == CONTENT_KEY_DEFAULT:
        return None
    if pricing not in CONTENT_PRICINGS:
        raise ValueError(f"content pricing must be one of {CONTENT_PRICINGS}, not {pricing!r}")
    return "q" if pricing == "q" else f"E3[{key}]"


def _outdir_manifest_meta(out_dir):
    """The _meta of an out_dir's existing manifest, or None (a new or partial directory, or a
    file this code cannot read -- the content and domain guards then pass, as they always have;
    lineage_outdir_guard refuses a manifest that exists but cannot be read)."""
    man = os.path.join(out_dir, "synthetic_genome_manifest.json")
    if not os.path.isfile(man):
        return None
    try:
        with open(man) as fh:
            return (json.load(fh) or {}).get("_meta") or {}
    except (OSError, ValueError, AttributeError):
        return None


def _outdir_selection_key(meta):
    """The SELECTION gene key an existing manifest was built with: its 'selection_key' stamp
    (written only for a non-default key), else read back from the audit word _meta['gene_data']
    ('bvbrc' = pgfam, 'functions:role' = role). None when the word says nothing about a key
    ('estimated', 'unknown', or a manifest without one), so the guard does not refuse a build
    whose key it cannot know."""
    sk = (meta.get("selection_key") or {}).get("key")
    if sk:
        return sk
    gd = str(meta.get("gene_data") or "")
    if gd == "bvbrc":
        return SELECTION_KEY_DEFAULT
    if gd.startswith("functions:"):
        return gd[len("functions:"):].split("+")[0]
    return None


def content_outdir_guard(out_dir, mode, key=CONTENT_KEY_DEFAULT, sources=CONTENT_SOURCES_DEFAULT,
                         pricing=CONTENT_PRICING_DEFAULT, selection_key=SELECTION_KEY_DEFAULT,
                         rasttk_steps=None, near_empty=CONTENT_NEAR_EMPTY_DEFAULT, pfunc=None,
                         e3_n1=None):
    """Refuse, before anything is written, to build into an out_dir whose existing
    synthetic_genome_manifest.json was written with other gene-content settings than this run
    asks for. The builders write into an existing out_dir file by file, so without this a second
    run would leave one directory holding genomes built two ways -- which no stamp in the
    per-ASV files distinguishes. Compared, in this order:
      --content          _meta.content: absent = union, a vote stamp = vote (the default since
                         2026-12-20);
      --content-key      the key's token in that stamp (consensus_vote.content_key_of);
      --content-sources  its 'sources=' field (content_sources_of), the annotation sources the
                         vote accepted among its relatives;
      --content-pricing  its 'p=' field (content_pricing_of), 'q' or the pricing hook's id;
      --content-rasttk-steps  its 'rasttk_steps=' field (content_rasttk_steps_of), with
                         bvbrc+rasttk_local only;
      --content-near-empty  its 'near_empty=' field (content_near_empty_of), what the vote did
                         with a near-empty relative;
      --selection-key    _meta.selection_key, else the audit word _meta.gene_data;
      --e3-n1            when given (`e3_n1`; the builders pass it, with `pfunc` = --pfunc) and
                         both the directory and this run are priced by E3: a vote stamp's tail
                         (consensus_vote.content_e3_n1_of), a union build's _meta.pfunc 'e3_n1'
                         (absent = on).
    The source and pricing fields exist only for a function-string key, so a pgfam build is
    compared on the content mode, the key, the selection key and --e3-n1 alone. A missing or
    unreadable manifest passes (a new or partial directory). Returns the content mode found."""
    meta = _outdir_manifest_meta(out_dir)
    tail = ("Pass the settings that directory was built with to continue that build, or give a "
            "NEW --out-dir. Nothing was written.")
    if meta is None:
        return None
    have = "vote" if meta.get("content") else "union"
    if have != mode:
        raise SystemExit(f"[content] refusing --content {mode} into {out_dir}: its manifest is a "
                         f"{have} build (_meta.content {meta.get('content')!r}), and the two would "
                         f"mix in one directory. The default is --content {CONTENT_DEFAULT} since "
                         f"2026-12-20; pass --content {have} to continue that build, or give a NEW "
                         f"--out-dir. Nothing was written.")
    have_sel = _outdir_selection_key(meta)
    if have_sel is not None and have_sel != selection_key:
        raise SystemExit(f"[content] refusing --selection-key {selection_key} into {out_dir}: its "
                         f"manifest was built on the {have_sel} selection key (_meta.gene_data "
                         f"{meta.get('gene_data')!r}), whose novelty and species-dedup tie-break "
                         f"chose other reps, so the directory would hold genomes selected two "
                         f"ways. {tail}")
    if have == "vote":
        CV = _cv()
        stamp = meta.get("content")
        have_key = CV.content_key_of(stamp)
        if have_key != key:
            raise SystemExit(f"[content] refusing --content-key {key} into {out_dir}: its manifest "
                             f"is a {have_key}-keyed vote build (_meta.content "
                             f"{meta.get('content')!r}), and two keys would mix in one directory. "
                             f"Pass --content-key {have_key} to continue that build, or give a NEW "
                             f"--out-dir. Nothing was written.")
        if key != CONTENT_KEY_DEFAULT:
            have_src = CV.content_sources_of(stamp)
            want_src = check_sources(sources)
            if have_src != want_src:
                raise SystemExit(
                    f"[content] refusing --content-sources {'+'.join(want_src)} into {out_dir}: "
                    f"its manifest is a vote over {'+'.join(have_src)} relatives (_meta.content "
                    f"{stamp!r}), so the two runs vote with different relatives. {tail}")
            if "rasttk_local" in want_src:
                have_steps = CV.content_rasttk_steps_of(stamp)
                want_steps = CV.check_rasttk_steps(rasttk_steps, want_src)
                if have_steps != want_steps:
                    raise SystemExit(
                        f"[content] refusing --content-rasttk-steps {'+'.join(want_steps)} into "
                        f"{out_dir}: its manifest's vote counted the RASTtk (local) names of "
                        f"{'+'.join(have_steps)} (_meta.content {stamp!r}). {tail}")
            have_nempty = CV.content_near_empty_of(stamp)
            want_nempty = CV.check_near_empty(near_empty, key=key)
            if have_nempty != want_nempty:
                raise SystemExit(
                    f"[content] refusing --content-near-empty {want_nempty} into {out_dir}: its "
                    f"manifest's vote {'left out' if have_nempty == 'drop' else 'counted'} the "
                    f"relatives with a near-empty record (_meta.content {stamp!r}), so the two runs "
                    f"vote with different relatives. {tail}")
            have_pricing = CV.content_pricing_of(stamp)
            want_pricing = content_pricing_id(key, pricing)
            if have_pricing != want_pricing:
                raise SystemExit(
                    f"[content] refusing --content-pricing {pricing} ({want_pricing}) into "
                    f"{out_dir}: its manifest prices the vote with {have_pricing} (_meta.content "
                    f"{stamp!r}), so the directory would hold genomes whose probabilities mean "
                    f"two different things. {tail}")
    if e3_n1 is not None:
        P.check_e3_n1(e3_n1)
        if have == "vote":
            stamp = meta.get("content")
            have_e3 = str(_cv().content_pricing_of(stamp) or "").startswith("E3")
            want_e3 = (pfunc == "e3") if key == CONTENT_KEY_DEFAULT else pricing == "e3"
            have_n1 = _cv().content_e3_n1_of(stamp)
            where = f"_meta.content {stamp!r}"
        else:
            pf = meta.get("pfunc") if isinstance(meta.get("pfunc"), dict) else {}
            have_e3 = pf.get("estimator") == P.ESTIMATOR_NAME
            want_e3 = pfunc == "e3"
            have_n1 = P.e3_n1_of(pf) if have_e3 else None
            where = f"_meta.pfunc e3_n1 {pf.get('e3_n1', 'absent: on')!r}"
        if have_e3 and want_e3 and have_n1 != e3_n1:
            raise SystemExit(
                f"[content] refusing --e3-n1 {e3_n1} into {out_dir}: its manifest was built with "
                f"--e3-n1 {have_n1} ({where}), so its genomes built from one source genome are "
                f"priced {'by E3' if have_n1 == 'on' else 'at p = 1'} and this run's would not "
                f"be. {tail}")
    return have


def fv_catalogue_taxonomy_check(meta, catalogue=None, dirs=None, index=None):
    """Refuse (SystemExit) a function-namespace clade catalogue whose _meta fails
    pfunc_strings.catalogue_taxonomy_ok: one built before the NCBI merged.dmp fix. Independent
    of the store-drift rule (pfunc_strings.catalogue_is_current, which never refuses a run) and
    bypassed by nothing. The rebuild command carries --no-resume: a resumed rebuild would reuse
    the .partial.json resolved without merged.dmp. A hand-built catalogue with no 'taxdump' key
    passes."""
    import pfunc_strings as PS
    if PS.catalogue_taxonomy_ok(meta):
        return
    if catalogue is None:                # an in-memory catalogue: pfunc_strings' default command
        rebuild = new = None             # (catalogue_taxonomy_message adds --no-resume)
    else:
        kw = {} if index is None else {"index": index}
        new = P.rebuilt_catalogue_path(catalogue)
        rebuild = PS.catalogue_rebuild_command(new, dirs, **kw) + " --no-resume"
    raise SystemExit(PS.catalogue_taxonomy_message(
        f"the function-namespace clade catalogue "
        f"{catalogue or '(an in-memory CladeCatalogue)'} (--content-pricing e3)", rebuild,
        new_path=new))


def content_preflight(mode, pgfam_cache, builder="fast", log=print, key=CONTENT_KEY_DEFAULT,
                      pfunc_mode=None, function_dirs=None, function_index=None,
                      sources=CONTENT_SOURCES_DEFAULT, pricing=CONTENT_PRICING_DEFAULT,
                      catalogue=None, rasttk_steps=None,
                      near_empty=CONTENT_NEAR_EMPTY_DEFAULT):
    """Check, BEFORE selection, that a vote run can prepare its store: for the pgfam key the
    PGFam cache exists, and the builder is 'fast' (donor detection reads each feature's pgfam_id,
    which the fast builder's dicts carry); for a function-string key every record directory
    exists, the run is not asking for E3 on the PGFam path (which prices PGFam features;
    `pfunc_mode` is the run's --pfunc), and, with --content-pricing e3, the function-namespace
    clade catalogue exists and its taxonomy was made with merged.dmp
    (fv_catalogue_taxonomy_check). None for union.

    RASTtk (local) records (function_strings' marked directories): with 'rasttk_local' among
    `sources` at least one record directory must be marked for them and come before every
    unmarked one, and every record in them must vote the `rasttk_steps` (default both): the
    records' vote_steps decide which names vote, so a run declaring other steps would stamp what
    it did not do. Without it a marked directory is skipped, and the log says so."""
    if mode not in CONTENT_MODES:
        raise SystemExit(f"[content] --content must be one of {CONTENT_MODES}, not {mode!r}")
    if key not in CONTENT_KEYS:
        raise SystemExit(f"[content] --content-key must be one of {CONTENT_KEYS}, not {key!r}")
    if pricing not in CONTENT_PRICINGS:
        raise SystemExit(f"[content] --content-pricing must be one of {CONTENT_PRICINGS}, not "
                         f"{pricing!r}")
    try:
        sources = check_sources(sources)
        steps = _cv().check_rasttk_steps(rasttk_steps, sources)
        nempty = _cv().check_near_empty(near_empty, key=key if mode == "vote" else None)
    except ValueError as exc:
        raise SystemExit(f"[content] --content-sources / --content-rasttk-steps / "
                         f"--content-near-empty: {exc}")
    if mode != "vote":
        if key != CONTENT_KEY_DEFAULT:
            raise SystemExit(f"[content] --content-key {key} needs --content vote: a union build "
                             f"has no vote to key")
        if sources != tuple(sorted(CONTENT_SOURCES_DEFAULT)) or pricing != CONTENT_PRICING_DEFAULT:
            raise SystemExit("[content] --content-sources / --content-pricing need --content "
                             "vote: a union build has no vote to key or to price")
        if nempty != CONTENT_NEAR_EMPTY_DEFAULT:
            raise SystemExit("[content] --content-near-empty needs --content vote: a union build "
                             "has no vote to leave a record out of")
        return None
    if builder != "fast":
        raise SystemExit("[content] --content vote needs --builder fast: the donor rule reads each "
                         "source feature's pgfam_id, which only the fast builder's dicts carry")
    if key == CONTENT_KEY_DEFAULT:
        if sources != tuple(sorted(CONTENT_SOURCES_DEFAULT)):
            raise SystemExit(f"[content] --content-sources {'+'.join(sources)} needs "
                             f"--content-key role or string: the PGFam vote reads the BV-BRC "
                             f"PGFam cache, which holds no SEED-annotated genome")
        if pricing != CONTENT_PRICING_DEFAULT:
            raise SystemExit(f"[content] --content-pricing {pricing} needs --content-key role or "
                             f"string: the pgfam key is priced by --pfunc ({pfunc_mode!r} here)")
        if nempty != CONTENT_NEAR_EMPTY_DEFAULT:
            raise SystemExit(f"[content] --content-near-empty {nempty} needs --content-key role or "
                             f"string: the PGFam vote reads the BV-BRC PGFam cache, which holds no "
                             f"annotation record to judge as near-empty")
        if not pgfam_cache or not os.path.exists(pgfam_cache):
            raise SystemExit(f"[content] PGFam cache {pgfam_cache} not found (--pfunc-pgfam-cache); "
                             f"--content vote cannot run")
        if log:
            log(f"[content] preflight: consensus vote, PGFam cache {os.path.abspath(pgfam_cache)}")
        return {"pgfam_cache": os.path.abspath(pgfam_cache)}
    if pfunc_mode == "e3":
        raise SystemExit(f"[content] --content-key {key} cannot be priced by the PGFam E3 "
                         f"(--pfunc e3): it estimates a feature's probability from its PGFam, and "
                         f"a {key}-keyed genome's features are function strings. Pass --pfunc kn, "
                         f"and --content-pricing e3 for E3 in the function namespace "
                         f"(pfunc_strings.py, keyed on the same {key}).")
    F = _fs()
    dirs = [os.path.abspath(d) for d in F.or_default(function_dirs, "records")]
    missing = [d for d in dirs if not os.path.isdir(d)]
    if missing:
        raise SystemExit(f"[content] function-record directory not found: {missing} "
                         f"(--content-function-dir, or env PRGR_FUNCTION_DIRS)")
    index = os.path.abspath(F.or_default(function_index, "index"))
    marked = {d: F.dir_schema(d) for d in dirs if F.dir_schema(d) is not None}
    # the e3 catalogue gate runs BEFORE the store: a run refused for a catalogue built before the
    # merged.dmp fix must leave nothing behind, and opening a store creates the index file
    cat = None
    if pricing == "e3":
        import pfunc_strings as PS
        cat = os.path.abspath(F.or_default(catalogue, "catalogue"))
        if not os.path.exists(cat):
            raise SystemExit(
                f"[content] --content-pricing e3 needs the function-namespace clade catalogue "
                f"{cat} (--content-catalogue, env PRGR_FUNCTION_CATALOGUE), which does not exist. "
                f"Build it (resumable) with:\n    "
                f"{PS.catalogue_rebuild_command(cat, dirs, index)}\n"
                f"[content] or pass --content-pricing q (every feature keeps the vote's q). "
                f"Nothing was written.")
        fv_catalogue_taxonomy_check(PS.catalogue_meta(cat), cat, dirs, index)
    overlay = None
    try:
        st = F.FunctionStore(dirs=dirs, index=index, log=None, accept=sources)
    except (ValueError, F.FunctionStoreError) as exc:
        raise SystemExit(f"[content] the record directories cannot be read as --content-sources "
                         f"{'+'.join(sources)}: {exc}. Nothing was written.")
    if "rasttk_local" in sources:
        if "rasttk_local" not in st.overlay_sources:
            raise SystemExit(
                f"[content] --content-sources {'+'.join(sources)} reads RASTtk (local) records, "
                f"but no record directory given is marked for them ({F.DIR_MARKER}; "
                f"--content-function-dir, env PRGR_FUNCTION_DIRS: {dirs}). List the directory "
                f"rasttk_local_records.py wrote FIRST, or pass --content-sources bvbrc. Nothing was "
                f"written.")
        got = st.overlay_vote_steps()
        if set(got) != {steps}:
            raise SystemExit(
                f"[content] --content-rasttk-steps {'+'.join(steps)}, but the RASTtk (local) "
                f"records vote {', '.join(f'{n} with ' + '+'.join(k) for k, n in got.items())}: "
                f"the records decide which names vote (rasttk_local_records.py --vote-steps). "
                f"Give the directory whose records match, or the steps they carry. Nothing was "
                f"written.")
        overlay = {"dirs": [d for d in st.dirs if d in marked], "n_records": sum(got.values()),
                   "vote_steps": list(steps)}
    elif marked and log:
        log(f"[content] skipping {sorted(marked)} (marked for {sorted(set(marked.values()))} "
            f"records): --content-sources {'+'.join(sources)} does not read them")
    if nempty != CONTENT_NEAR_EMPTY_DEFAULT and log:
        log(f"[content] near-empty relatives are left out of the vote and the pricing "
            f"(--content-near-empty {nempty}: no PGFam row and under "
            f"{F.NEAR_EMPTY_MAX_FUNCTIONS} functions); which records those are is counted per ASV "
            f"and over the run (content_meta 'near_empty')")
    if log:
        log(f"[content] preflight: consensus vote on the {key} key, records {dirs}, index {index}, "
            f"sources {'+'.join(sources)}, pricing {pricing}"
            + (f", catalogue {cat}" if cat else "")
            + (f"; RASTtk (local) records {overlay['n_records']} in {overlay['dirs']}, voting "
               f"{'+'.join(steps)}" if overlay else ""))
    out = {"content_key": key, "function_dirs": dirs, "function_index": index,
           "content_sources": list(sources), "content_pricing": pricing,
           "content_catalogue": cat, "content_near_empty": nempty}
    if overlay:
        out["rasttk_local"] = overlay
    return out


def content_required_genomes(records, key=CONTENT_KEY_DEFAULT, catalogue=None, taxdb="auto"):
    """The genome ids a vote run's store must hold: consensus_vote.required_genomes (the
    reps_first=False and reps_first=True neighbour lists; for a function-string key the vote's
    own list alone, since the PGFam E3 does not price it) of every answered ASV (n >= 1).

    catalogue (a function-namespace clade catalogue, --content-pricing e3): also the genomes the
    pricing hook reads -- E3's own neighbour list (reps_first=True) and the clade members of
    every rep that could anchor the prior (anchor_candidates, as prepare_pfunc collects them) --
    so ONE ensure() pass covers the vote and the pricing, before any worker forks."""
    CV = _cv()
    need = set()
    for rec in records.values():
        if not rec.get("selected"):
            continue
        need |= CV.required_genomes(rec, key=key)
        if catalogue is not None:
            import pfunc_strings as PS
            need |= PS.required_genomes(rec, catalogue, key=key, taxdb=taxdb,
                                        anchors=anchor_candidates(rec))
    return need


def _external_file_provenance(path):
    """{path, sha256, git_head, git_status} of a module outside the prFBA repo (the merge)."""
    path = os.path.abspath(path)
    d = os.path.dirname(path)

    def git(*a):
        try:
            r = subprocess.run(["git", "-C", d, *a], capture_output=True, text=True, timeout=30)
            return r.stdout if r.returncode == 0 else None
        except Exception:
            return None
    head = git("rev-parse", "HEAD")
    st = git("status", "--porcelain", "--", os.path.basename(path))
    return {"path": path, "sha256": _sha256_file(path) if os.path.exists(path) else None,
            "git_head": head.strip() if head else None,
            "git_status": None if st is None else (st.splitlines()[0][:2] if st.strip() else "")}


def _side_file_ids(path):
    if path and os.path.exists(path):
        with open(path) as f:
            return frozenset(json.load(f))
    return frozenset()


def check_sources(sources):
    """The accepted annotation sources of a content build (consensus_vote.check_sources), or
    ValueError. CONTENT_SOURCES_DEFAULT is the shipped set: BV-BRC genomes only."""
    return _cv().check_sources(sources)


def check_price(price, mode, key):
    """ValueError for a pricing hook (ContentContext) that would be ignored (a union build or the
    pgfam key never call it) or would leave no trace in the manifest (no pricing_id, or 'q', the
    stamp of an unpriced build)."""
    if price is None:
        return
    if mode != "vote" or key == CONTENT_KEY_DEFAULT:
        raise ValueError(f"a pricing hook needs a vote on a function-string key, not content "
                         f"{mode!r} with key {key!r} (E3 prices the pgfam key: --pfunc e3)")
    pid = getattr(price, "pricing_id", None)
    if not pid or pid == "q":
        raise ValueError("a pricing hook must name itself in `pricing_id` (a short token without "
                         "'|', not 'q'): the manifest would say the genome was not priced")


class ContentContext:
    """What build_for_asv needs for --content vote (None or mode 'union': the union build,
    unchanged). `store` is the run's PGFamStore (the E3 one in an e3 run), read-only during the
    build (shared with fork-started workers); `fetched` the ids whose PGFam set came from BV-BRC
    for this run (OUT/pfunc/pgfam_fetched.json); fetch_donors: fetch a carrier's genome dict
    missing from the genome cache (atomic write).

    key: the content key (CONTENT_KEYS; 'pgfam' is the shipped rule and changes nothing). With
    'string' or 'role', `store` is a function_strings.FunctionStore and the vote is
    consensus_vote.vote_strings: no donor walk, no F2, no E3. `price` is that path's pricing
    hook, the E3-for-function-strings task's entry point:

        price(genome_obj, rec, sources, n_built, *, key, store, sets, weights, built_ids,
              source_digests) -> (diagnostics dict, {feature id: the probability it replaced})

    called exactly where pfunc.reweight is called for the pgfam key, with the same failure rule
    (the vote stands at its initial p, counted as 'pricing_error'). The callable must carry
    `pricing_id`, the name it has in the manifest rule id: a SHORT token without '|' (the stamp's
    separator; the estimator's full id belongs in _meta.pfunc). Without one the build would be
    stamped as unpriced, so it is refused, as is a hook given with the pgfam key, which never
    calls it. price=None (today) leaves every feature at the vote's q.

    pfunc_strings.reweight_asv (the E3-for-function-strings module) is this hook with its
    arguments reordered:

        price = lambda genome, rec, sources, n, *, key, store, built_ids, source_digests, **kw: \\
            PS.reweight_asv(genome, rec, sources, store, catalogue, n, key=key,
                            built_ids=built_ids, digests=source_digests)
        price.pricing_id = "E3[role]"
    """

    def __init__(self, mode="union", store=None, fetched=frozenset(), fetch_donors=True,
                 pricing="e3", min_n=P.MIN_N, dedup="species", key=CONTENT_KEY_DEFAULT,
                 price=None, sources=CONTENT_SOURCES_DEFAULT, rasttk_steps=None,
                 near_empty=CONTENT_NEAR_EMPTY_DEFAULT, e3_n1=P.E3_N1_DEFAULT):
        if mode not in CONTENT_MODES:
            raise ValueError(f"content mode must be one of {CONTENT_MODES}, not {mode!r}")
        # --e3-n1: 'off' = no E3 (no pricing hook) on a vote genome built from one rep, p = 1 on
        # every feature (SINGLE SOURCE GENOME in the module docstring); library default 'on'
        self.e3_n1 = P.check_e3_n1(e3_n1)
        if mode == "vote" and store is None:
            raise ValueError("content mode 'vote' needs a PGFam store")
        if key not in CONTENT_KEYS:
            raise ValueError(f"content key must be one of {CONTENT_KEYS}, not {key!r}")
        if key == CONTENT_KEY_DEFAULT and pricing not in ("e3", "kn"):
            raise ValueError(f"content pricing must be 'e3' or 'kn', not {pricing!r}")
        check_price(price, mode, key)
        self.sources = check_sources(sources)
        # the RASTtk (local) steps that vote (named in the rule id when not both); with a store
        # that reads RASTtk (local) records exactly when the sources accept them, so the stamp
        # never claims records the vote did not read, or the reverse
        self.rasttk_steps = _cv().check_rasttk_steps(rasttk_steps, self.sources)
        # what the vote does with a near-empty relative (CONTENT_NEAR_EMPTY); 'drop' needs a
        # function-string key, since the PGFam vote reads no annotation record
        self.near_empty = _cv().check_near_empty(near_empty, key=key)
        overlay = getattr(store, "overlay_sources", ())
        if key != CONTENT_KEY_DEFAULT and store is not None and \
                ("rasttk_local" in self.sources) != ("rasttk_local" in overlay):
            raise ValueError(f"content sources {self.sources} and a store reading the marked "
                             f"directories of {overlay or 'no source'}: the vote would not read "
                             f"what its stamp says")
        if self.sources != tuple(sorted(CONTENT_SOURCES_DEFAULT)) and key == CONTENT_KEY_DEFAULT:
            raise ValueError(f"content sources {self.sources} need a function-string key: the "
                             f"PGFam vote reads the BV-BRC PGFam cache, which holds no "
                             f"SEED-annotated genome")
        self.mode, self.store, self.fetched = mode, store, frozenset(fetched or ())
        self.fetch_donors, self.pricing = bool(fetch_donors), pricing
        # the e3 run's --pfunc-min-n / --pfunc-dedup: named in the rule id and pricing rule
        self.min_n, self.dedup = int(min_n), dedup
        self.key, self.price = key, price
        # one key of the function store, behind PGFamStore's reading interface (the vote reads
        # nothing else); the PGFam store is its own view
        self.sets = store if (key == CONTENT_KEY_DEFAULT or store is None) else store.view(key)
        if key != CONTENT_KEY_DEFAULT:
            self.pricing = "q" if price is None else price.pricing_id

    @property
    def vote(self):
        return self.mode == "vote"

    @property
    def rule_id(self):
        return (_cv().rule_id(self.pricing, min_n=self.min_n, dedup=self.dedup, key=self.key,
                              sources=self.sources, rasttk_steps=self.rasttk_steps,
                              near_empty=self.near_empty, e3_n1=self.e3_n1)
                if self.vote else "union")

    def e3_priced(self, pfunc=None):
        """True when E3 prices this vote's genome: the pgfam key with an e3 `pfunc`, or a
        function-string key with a pricing hook (--content-pricing e3)."""
        if self.key == CONTENT_KEY_DEFAULT:
            return pfunc is not None and pfunc.e3
        return self.price is not None

    @property
    def reads_rasttk_local(self):
        """True when a built rep may be a genome whose RASTtk (local) record this vote reads
        (rasttk_reps)."""
        return self.vote and self.key != CONTENT_KEY_DEFAULT and "rasttk_local" in self.sources

    def rasttk_reps(self, ids, dicts):
        """Replace, in place, the dict of each built rep whose record is RASTtk (local) by that
        record's genome (consensus_vote.rasttk_rep_dict), so the vote, the merge and the
        prevalence read the names the vote counted. `ids` and `dicts` are aligned (build order).
        Returns the ids replaced, in order (None for a context that reads no such record)."""
        if not self.reads_rasttk_local:
            return None
        CV, out = _cv(), []
        for i, g in enumerate(ids):
            if self.store.provenance(g)["source"] == "rasttk_local":
                dicts[i] = CV.rasttk_rep_dict(dicts[i], self.store, steps=self.rasttk_steps)
                out.append(g)
        return out

    @property
    def annotation_stamp(self):
        """The manifest _meta['annotation'] of a build with this context: the shipped BV-BRC-only
        stamp unless the vote may also read SEED-annotated relatives, when it names both
        (genome_source.annotation_stamp). upload_kbase_genomes.py accepts that stamp when the
        content stamp declares the same sources; the other BV-BRC-only gates refuse it
        (genome_source.GATES lists them)."""
        import genome_source as GS
        return GS.annotation_stamp(self.sources if self.vote else CONTENT_SOURCES_DEFAULT)

    def apply(self, asv, synth, rec, sources, built_ids, *, genome_cache_dir, builder,
              pfunc=None, digests=None):
        """The vote on one merged genome, in place (consensus_vote; spec D1-D7). `synth` is the
        union merge of the built reps (`sources`, ids `built_ids`): its header (taxonomy,
        scientific_name, source_id ...) is kept and its features are replaced by the vote's.
        Pricing (D1, Andrew 2026-12-17), n = len(built_ids), at EVERY n (n = 1 included; but see
        e3_n1 'off' below, the builders' default since 2026-12-30):
          pfunc e3     PE.reweight_asv (the released E3: reps_first=True neighbours, clade
                       prior, this store) on the vote genome with sources = reps + donors; a
                       feature E3 does not price (no PGFam, E3 = 0, no estimate, or
                       n < pfunc.min_n) keeps its initial p;
          otherwise    the initial p everywhere (consensus_vote step 7).
        An E3 FAILURE keeps the vote genome at its initial p (every probability restored, the
        error logged, counted as 'pricing_error'), instead of throwing the vote away (Andrew,
        2026-12-17); only the vote itself failing falls back to the union genome.
        Raises consensus_vote.NoUsableNeighbour (D6) or any error from the vote; the caller then
        keeps the union genome. Returns (diag, extra): extra = {pfunc_diag, probability_initial,
        donor_genomes, donor_digests}.

        With a function-string key the vote is consensus_vote.vote_strings (no donor walk, no F2,
        so no donor genome and no donor digest) and the pricing is `self.price`, called with the
        same failure rule; with no hook every feature keeps the vote's q and `extra` names the
        relatives that sourced a function ('source_relatives').

        e3_n1 'off' and n == 1 on a genome E3 prices (e3_priced): neither E3 nor the hook runs;
        every feature and CDS gets p = 1 (pfunc_estimator.n1_uniform), the vote's initial values
        go to extra 'probability_initial' (all features), pfunc_diag is P.n1_uniform_diag and the
        pricing counter {'n1_uniform': N}. kn / q pricing is untouched."""
        CV = _cv()
        n = len(built_ids)
        log = lambda m: print(f"[{asv}] {m}", flush=True)       # noqa: E731
        if self.key == CONTENT_KEY_DEFAULT:
            load = CV.atomic_cache_loader(genome_cache_dir, builder, self.fetch_donors,
                                          load_source_genome, fetch_source_genome, log=log)
            res = CV.vote_content(rec, sources, self.store, load, self.fetched)
            items = CV.vote_items(sources, res["donor_dicts"], res["donors"], res["weights"])
            if not items:
                raise CV.NoUsableNeighbour("the vote produced no feature (no voted family with a "
                                           "donor, no F2 function)")
            donor_ids = res["diag"]["donor_genomes"]
            donor_dicts = [res["donor_dicts"][g] for g in donor_ids]
        else:
            res = CV.vote_strings(rec, sources, self.sets, self.store, self.key, self.fetched,
                                  sources=self.sources, near_empty=self.near_empty,
                                  rep_ids=built_ids)
            items = res["items"]
            if not items:
                exc = CV.NoUsableNeighbour(f"the vote produced no feature (no {self.key} value "
                                           f"reached q >= {CV.THR})")
                # the vote ran, so its near-empty counts exist: carry them to the entry, as
                # vote_strings does when it is the one that raises
                d = res["diag"]
                if "n_refused_near_empty" in d:
                    exc.near_empty_counts = {k: d[k] for k in (
                        "near_empty", "n_refused_near_empty", "refused_near_empty",
                        "n_near_empty_reps", "near_empty_reps") if k in d}
                raise exc
            donor_ids, donor_dicts = [], []
        CV.rewrite_features(synth, asv, items, res["weights"])
        route = res["route"]
        pf_diag, replaced, pricing_error = None, {}, False
        n1 = self.e3_n1 == "off" and n == 1 and self.e3_priced(pfunc)
        if n1:
            replaced = P.n1_uniform(synth)
            pf_diag = P.n1_uniform_diag(
                1, pfunc.min_n if self.key == CONTENT_KEY_DEFAULT else self.min_n,
                estimator=(P.ESTIMATOR_NAME if self.key == CONTENT_KEY_DEFAULT
                           else self.pricing), replaced=replaced)
        elif self.key != CONTENT_KEY_DEFAULT and self.price is not None:
            rep_dig = digests if digests is not None else P.source_digests(built_ids, sources)
            snap = _snapshot_probabilities(synth)
            try:
                pf_diag, replaced = self.price(
                    synth, rec, list(sources), n, key=self.key, store=self.store, sets=self.sets,
                    weights=res["weights"], built_ids=built_ids, source_digests=rep_dig)
            except Exception as exc:      # noqa: BLE001  the vote stands, priced at its q
                _restore_probabilities(snap)
                replaced, pricing_error = {}, True
                pf_diag = {"estimator": self.pricing, "n_built": n, "applied": False,
                           "reason": f"error: {type(exc).__name__}: {str(exc)[:300]}"}
                log(f"[vote] {self.pricing} pricing failed ({pf_diag['reason']}); the vote genome "
                    f"keeps the vote's q")
        elif self.key == CONTENT_KEY_DEFAULT and pfunc is not None and pfunc.e3:
            rep_dig = digests if digests is not None else P.source_digests(built_ids, sources)
            snap = _snapshot_probabilities(synth)
            try:
                pf_diag, replaced = pfunc.reweight(synth, rec, list(sources) + donor_dicts, n,
                                                   built_ids=built_ids, source_digests=rep_dig)
            except Exception as exc:      # noqa: BLE001  the vote stands, priced at its initial p
                _restore_probabilities(snap)
                replaced, pricing_error = {}, True
                pf_diag = {"estimator": P.ESTIMATOR_NAME, "mode": pfunc.mode, "n_built": n,
                           "min_n": pfunc.min_n, "applied": False,
                           "reason": f"error: {type(exc).__name__}: {str(exc)[:300]}"}
                log(f"[vote] E3 pricing failed ({pf_diag['reason']}); the vote genome keeps its "
                    f"initial probabilities")
            if pf_diag and not pf_diag.get("applied"):
                # reweight_asv's 'every estimate was 0 (kept k/n)' is the union genome's wording;
                # this genome keeps the vote's initial p (review 2026-12-17)
                pf_diag = {**pf_diag, "reason": P.vote_e3_reason(pf_diag.get("reason"))}
        pricing = Counter()
        priced = "e3" if self.key == CONTENT_KEY_DEFAULT else self.pricing
        fn_of = {f["id"]: f["functions"][0] for f in synth.get("features") or ()}
        for fid, fn in fn_of.items():
            if n1:
                pricing["n1_uniform"] += 1
            elif fid in replaced:
                pricing[priced] += 1
            else:
                pricing[f"initial_{route[fn].replace('+', '_')}"] += 1
        diag = {**res["diag"], "rule_id": self.rule_id, "applied": True, "reason": None,
                "n_built": n, "pricing": dict(pricing), "pricing_error": pricing_error,
                "pricing_e3_zero_kept_initial": (pf_diag or {}).get("n_zero_kept_kn"),
                "n_features": len(fn_of)}
        if n1:
            diag["e3_n1"] = "off"
        extra = {"pfunc_diag": pf_diag, "probability_initial": replaced,
                 "donor_genomes": donor_ids,
                 "donor_digests": P.source_digests(donor_ids, donor_dicts)}
        if self.key != CONTENT_KEY_DEFAULT:
            # the relatives whose fv1 row sourced a function the built reps do not carry (the
            # function-string counterpart of the donors)
            extra["source_relatives"] = res["diag"]["source_relatives"]
        return diag, extra


N1_PRICING_RULE = (" A genome built from ONE rep (n = 1) is not priced: every feature has p = 1 "
                   "(--e3-n1 off, the builders' default since 2026-12-30; arm A of "
                   "gem_flux_validation/E3_N1_FLUX_PREDECLARE.md); its initial values are kept in "
                   "provenance 'probability_initial'.")


def content_pricing_rule(min_n=P.MIN_N, dedup="species", key=CONTENT_KEY_DEFAULT,
                         pricing=None, e3_n1=P.E3_N1_DEFAULT):
    """The manifest content_meta.pricing_rule text, with the e3 run's --pfunc-min-n and
    --pfunc-dedup (the released 1 and species give CONTENT_PRICING_RULE). For a function-string
    key the text names the vote's q and the pricing hook (`pricing`: ContentContext.pricing, 'q'
    with no hook). e3_n1 'off' (an E3-priced vote) adds N1_PRICING_RULE and prices from n = 2;
    'on' gives the texts written before the setting existed."""
    off = P.check_e3_n1(e3_n1) == "off"
    if key != CONTENT_KEY_DEFAULT and off and pricing not in (None, "q"):
        return (f"n = built reps. Initial p: the vote's q for the feature's {key} value. "
                f"{pricing} then prices the genome at n >= 2; a feature it does not price keeps "
                f"q, and a pricing failure keeps q everywhere ('pricing_error')." + N1_PRICING_RULE)
    if key != CONTENT_KEY_DEFAULT:
        if pricing in (None, "q"):
            return (f"n = built reps. Every feature's probability is the vote's q for its {key} "
                    f"value (the identity-weighted share of the kept relatives carrying it), at "
                    f"every n. E3 is not applied: it estimates from a feature's PGFam, and these "
                    f"features are function strings (--pfunc e3 is refused for this key). A "
                    f"pricing callable (ContentContext(price=...)) is where E3 for function "
                    f"strings lands; a pricing failure keeps the vote's q ('pricing_error').")
        return (f"n = built reps. Initial p: the vote's q for the feature's {key} value. "
                f"{pricing} then prices the genome at every n; a feature it does not price keeps "
                f"q, and a pricing failure keeps q everywhere ('pricing_error').")
    m = max(1, int(min_n))
    if off:
        m = max(2, m)
        e3_scope = (f"n >= 2 with --pfunc e3" if m == 2 else
                    f"n >= {m} (--pfunc-min-n {int(min_n)}) with --pfunc e3")
        below = (N1_PRICING_RULE.replace(" is not priced", " with --pfunc e3 is not priced")
                 + ("" if m == 2 else f" 2 <= n < {m} with --pfunc e3: the initial p (E3 not "
                                      f"applied)."))
    else:
        e3_scope = ("every n (n >= 1, a single source genome included) with --pfunc e3" if m == 1
                    else f"n >= {m} (--pfunc-min-n {int(min_n)}) with --pfunc e3")
        below = "" if m == 1 else f" n < {m} with --pfunc e3: the initial p (E3 not applied)."
    return ("n = built reps. Initial p: a voted function = max q over the families that donate "
            "it; an F2 function = k/n over the built reps; both = the max. "
            f"{e3_scope}: the released E3 (pfunc_estimator.reweight_asv: reps_first=True "
            f"neighbours, {dedup} dedup, family->order clade prior, this run's store) on the vote "
            "genome with sources = reps + donors; features E3 does not price (no PGFam, E3 = 0, "
            f"no estimate) keep the initial p.{below} --pfunc kn: the initial p at every n. "
            "An E3 failure keeps the vote genome at its initial p (content 'pricing_error').")


CONTENT_PRICING_RULE = content_pricing_rule()


def string_vote_gating_rule(key, pricing="q", e3_n1=P.E3_N1_DEFAULT):
    """The manifest _meta.pfunc 'gating_rule' sentence of a function-string vote build (it is
    uploaded as each object's provenance 'feature_probability'): what every feature's probability
    is. P.KN_VOTE_GATING_RULE's 'the vote's initial p (step 7)' is the PGFam rule's wording.
    e3_n1 'off' (a priced build): a genome built from one source genome has p = 1."""
    if pricing in (None, "q"):
        return (f"no E3 (it prices PGFam features): every feature keeps the consensus vote's q "
                f"for its {key} value, at every selection size" + P.VOTE_FALLBACK_CLAUSE)
    if P.check_e3_n1(e3_n1) == "off":
        return (f"{pricing} prices the consensus vote's {key}-keyed genome when >= 2 source "
                f"genomes were built; a genome built from ONE source genome has p = 1 on every "
                f"feature (no E3 at n = 1, --e3-n1 off); a feature it does not price keeps the "
                f"vote's q" + P.VOTE_FALLBACK_CLAUSE)
    return (f"{pricing} prices the consensus vote's {key}-keyed genome at every selection size; a "
            f"feature it does not price keeps the vote's q" + P.VOTE_FALLBACK_CLAUSE)


def function_price_hook(key, catalogue, *, min_n=P.MIN_N, dedup="species", taxdb=None,
                        strict=False, sources=CONTENT_SOURCES_DEFAULT,
                        near_empty=CONTENT_NEAR_EMPTY_DEFAULT):
    """The ContentContext pricing hook for a function-string key: pfunc_strings.reweight_asv (E3
    in the function namespace, keyed on the same `key`) in the hook's argument order, carrying
    `pricing_id` (the short token the rule id names: 'E3[role]') and `estimator_id` /
    `metadata` for the manifest.

    The hook prices the VOTE genome, whose features are function strings, so it needs no PGFam
    and no source genome: resolve_feature_keys reads each feature's own text. Its clade members
    must be in the store before the workers fork (content_required_genomes(catalogue=...)); a
    member without a record is counted by the estimator, not silently dropped.

    `catalogue` is a CladeCatalogue, its JSON dict, or the path of the file (loaded here). A
    catalogue built before the NCBI merged.dmp fix is refused here (fv_catalogue_taxonomy_check,
    SystemExit), so every e3 hook, _prepare_content_strings' included, is built on a catalogue
    whose clades map retired taxon ids to their current ids.
    `sources` are the build's accepted annotation sources: the hook drops the neighbours and
    clade members of any other source, so it prices from the relatives the vote voted with, and
    `near_empty` does the same for the relatives whose record is near-empty."""
    import pfunc_strings as PS
    cat = (PS.load_clade_catalogue(catalogue) if isinstance(catalogue, str)
           else PS._as_catalogue(catalogue))
    # the rebuild command a refusal prints names the record dirs and index the catalogue was
    # built from (its _meta), as pfunc_strings.CladeCatalogue.require_taxonomy does
    cmeta = cat.meta or {}
    fv_catalogue_taxonomy_check(cmeta, cat.path, (cmeta.get("store") or {}).get("dirs"),
                                cmeta.get("index"))
    allow = check_sources(sources)
    nempty = _cv().check_near_empty(near_empty, key=key)

    def price(genome_obj, rec, src_dicts, n_built, *, key=key, store, sets, weights, built_ids,
              source_digests, **_kw):
        return PS.reweight_asv(genome_obj, rec, src_dicts, store, cat, n_built, key=key,
                               mode="e3", min_n=min_n, dedup=dedup, taxdb=taxdb,
                               built_ids=built_ids, digests=source_digests, strict=strict,
                               sources_allowed=allow, near_empty=nempty)

    price.pricing_id = content_pricing_id(key, "e3")
    price.estimator_id = PS.estimator_id(key)
    price.key, price.catalogue, price.min_n, price.dedup = key, cat, int(min_n), dedup
    price.sources = allow
    price.near_empty = nempty
    price.metadata = lambda content=None, store=None, e3_n1=P.E3_N1_DEFAULT: PS.estimator_metadata(
        key=key, dedup=dedup, mode="e3", min_n=min_n, catalogue=cat, store=store, content=content,
        e3_n1=e3_n1)
    return price


RASTTK_LOCAL_RULE = (
    ". A BV-BRC genome whose genes RASTtk (local) named again is read as its 'fv1-rasttk-local' "
    "record (function_strings; the marked directory comes first, so it replaces the BV-BRC "
    "record), as a voting relative, a source relative, an E3 neighbour or clade member, and as a "
    "built rep: such a rep's genome is that record's named genes on BV-BRC's own CDS "
    "(consensus_vote.rasttk_rep_dict; provenance 'rasttk_local_reps'), never BV-BRC's names of "
    "them. A kmer_v1 name carries the warning 'function_stage:kmer_v1'")


def rasttk_local_meta(store, steps):
    """The manifest content_meta['rasttk_local'] block: where the RASTtk (local) records are,
    how many, which steps vote, and the run that named them (every value the records carry, so
    two runs mixed in one directory show as two)."""
    F = _fs()
    gids = sorted({f[:-8] for d in store.dirs if F.dir_schema(d) == F.SCHEMA_RASTTK_LOCAL
                   for f in os.listdir(d) if f.endswith(".json.gz")})
    seen = {k: Counter() for k in ("image", "annotator_sha256", "run_folder")}
    vals = {}
    fetched = []
    for g in gids:
        r = store.provenance(g)["rasttk_local"]
        for k in seen:
            v = r.get(k)
            s = json.dumps(v, sort_keys=True)
            vals[s] = v
            seen[k][s] += 1
        fetched.append(str(r.get("genes_fetched_at")))
    fetched.sort()
    return {"dirs": [d for d in store.dirs if F.dir_schema(d) == F.SCHEMA_RASTTK_LOCAL],
            "n_records": len(gids), "vote_steps": list(steps),
            "annotator": "RASTtk k-mer stages in a local offline container on BV-BRC's own "
                         "PATRIC CDS proteins (no PGFams); BV-BRC's names of these genes are not "
                         "used",
            # every distinct value the records carry, with how many records carry it
            **{k: [{"value": vals[s], "n_records": n} for s, n in sorted(v.items())]
               for k, v in seen.items()},
            "genes_fetched_at": ({"earliest": fetched[0], "latest": fetched[-1],
                                  "n_records": len(fetched)} if fetched else None)}


def _prepare_content_strings(records, key, *, need=None, function_dirs=None, function_index=None,
                             price=None, code_files=None, log=print,
                             sources=CONTENT_SOURCES_DEFAULT, pricing=CONTENT_PRICING_DEFAULT,
                             catalogue=None, min_n=P.MIN_N, dedup="species", records_fetched=False,
                             rasttk_steps=None, near_empty=CONTENT_NEAR_EMPTY_DEFAULT,
                             e3_n1=P.E3_N1_DEFAULT):
    """prepare_content for a function-string key: ONE function_strings.FunctionStore for the run
    (records read-only, never fetched here: a genome without a record is counted and dropped by
    the vote's keep filter), the ContentContext holding it, and the manifest stamp. The store is
    built before any worker forks and is read-only during the build (forked copies open their own
    connections). records_fetched: the run fetched the missing records before this
    (--content-function-fetch, _meta.function_records), which the stamp's keep_filter text says.

    `pricing` 'e3' builds the pricing hook itself (function_price_hook on the function-namespace
    clade catalogue, which refuses one built before the merged.dmp fix; the stamp's catalogue
    record carries its _meta.taxdump) and widens the single ensure() pass to the genomes E3
    reads, so the workers fork with every record already in the store. `sources` is the vote's
    accepted annotation sources (CONTENT_SOURCES_DEFAULT = BV-BRC only, the shipped set).
    The store reads a marked
    RASTtk (local) directory only when `sources` accept 'rasttk_local' (FunctionStore(accept=)),
    and then its records must vote `rasttk_steps` (default both). `near_empty` 'drop' leaves the
    relatives with a near-empty record out of the vote AND out of the pricing (the hook is built
    with it), and the stamp names which records those were."""
    CV, F = _cv(), _fs()
    t0 = time.time()
    if pricing not in CONTENT_PRICINGS:
        raise ValueError(f"content pricing must be one of {CONTENT_PRICINGS}, not {pricing!r}")
    sources = check_sources(sources)
    nempty = CV.check_near_empty(near_empty, key=key)
    dirs = [os.path.abspath(d) for d in F.or_default(function_dirs, "records")]
    index = os.path.abspath(F.or_default(function_index, "index"))
    cat = None
    if pricing == "e3":
        import pfunc_strings as PS
        if price is not None:
            raise ValueError("pricing 'e3' builds its own hook (function_price_hook): pass either "
                             "pricing='e3' or price=..., not both")
        cat_path = catalogue if catalogue is not None else F.or_default(None, "catalogue")
        cat = (cat_path if isinstance(cat_path, PS.CladeCatalogue)
               else PS.load_clade_catalogue(cat_path))
        # a catalogue built before the merged.dmp fix is refused before the store is built, with
        # this run's rebuild command (function_price_hook checks it again, for its own callers)
        fv_catalogue_taxonomy_check(cat.meta, cat.path, dirs, index)
        price = function_price_hook(key, cat, min_n=min_n, dedup=dedup, taxdb="auto",
                                    sources=sources, near_empty=nempty)
    if need is None:
        need = content_required_genomes(records, key=key, catalogue=cat)
    store = F.FunctionStore(dirs=dirs, index=index, log=log,      # log=None: quiet (FunctionStore)
                            accept=sources)
    rtl = None
    if "rasttk_local" in sources:
        steps = CV.check_rasttk_steps(rasttk_steps, sources)
        got = store.overlay_vote_steps()
        if set(got) != {steps}:
            raise ValueError(f"the RASTtk (local) records vote {got}, not {steps} "
                             f"(content_preflight)")
        rtl = rasttk_local_meta(store, steps)
    rep = store.ensure(sorted(need)) if need else {}
    # the records the rule matches in this run's scope, and which of them an ASV selects (those
    # are exempt in their own vote): both are named in the stamp
    _ne_matched = (store.near_empty(sorted(need))
                   if (need and nempty != CONTENT_NEAR_EMPTY_DEFAULT) else [])
    _selected_ids = {str(x["genome_id"]) for r in (records or {}).values()
                     if isinstance(r, dict) for x in (r.get("selected") or ())}
    ctx = ContentContext("vote", store=store, fetched=frozenset(), fetch_donors=False,
                         key=key, price=price, sources=sources, rasttk_steps=rasttk_steps,
                         near_empty=nempty, e3_n1=e3_n1)
    # the n = 1 rule matters only where E3 prices (a hook): a q build stamps what it stamped
    n1_off = ctx.e3_n1 == "off" and ctx.price is not None
    files = list(code_files or PFUNC_PROVENANCE_FILES)
    mods = [CV, F, NT]           # NT: the selection's lineage repair, the catalogue's taxonomy
    if cat is not None:
        mods.append(sys.modules["pfunc_strings"])
    if sources != tuple(sorted(CONTENT_SOURCES_DEFAULT)):
        import genome_source as GS
        mods.append(GS)
    for mod in mods:
        f = os.path.abspath(mod.__file__)
        if f not in [os.path.abspath(x) for x in files]:
            files.append(f)
    absent = list(rep.get("absent") or ())
    meta = {
        "rule_id": ctx.rule_id, "mode": "vote", "content_key": key, "reference": CV.REFERENCE,
        "parameters": {"K": CV.K, "tau": CV.TAU, "hits_used": CV.HITS_USED, "dedup": CV.DEDUP,
                       "reps_first": CV.REPS_FIRST, "THR": CV.THR,
                       "unit": ("the whole RAST product string" if key == "string" else
                                "one single function (function_strings.roles: split_role, then "
                                "normalize_role as the key, EC digits kept)"),
                       "donors": "none (a function must win the vote)",
                       "f2": "none (no unvoted additions; Andrew, 2026-12-22)"},
        "neighbours": "pfunc_estimator.neighbours_from_decisions(rec, dedup='species', "
                      "reps_first=False) over the first 100 audit decisions",
        "keep_filter": f"a relative without a record in the function store, or with no {key} "
                       f"value, is dropped and counted; q renormalized over the kept ones. "
                       + ("The records BV-BRC has were fetched before the build "
                          "(_meta.function_records)" if records_fetched else
                          "No record is fetched for this run")
                       + " (function_store.genomes_absent)",
        "source_rule": "a voted value's feature comes from its first occurrence among the built "
                       "reps (the merge's rule), else from the highest-weight kept relative "
                       "carrying it (FunctionStore.source: a string with a PGFam first, then the "
                       "function alone, then the lowest feature number), whose fv1 row becomes "
                       "the feature's aliases; no genome dict is loaded for a relative",
        "spelling_rule": ("the string itself" if key == "string" else
                          "the raw spelling carried by the most kept relatives (one vote per "
                          "genome; ties by sorted order), FunctionStore.spell"),
        "pricing_rule": content_pricing_rule(key=key, pricing=ctx.pricing,
                                             e3_n1="off" if n1_off else "on"),
        "pricing": ctx.pricing,
        **({"e3_n1": "off"} if n1_off else {}),
        "abstention": "the selector's (n_selected == 0), unchanged",
        "fallback": "an answered ASV with no usable neighbour (no kept relative), a vote with no "
                    "value above the threshold, or any error in the vote path keeps the union "
                    "genome (manifest 'content' applied false, with the reason). A PRICING "
                    "failure is not a fallback: the genome stands at the vote's q "
                    "('pricing_error')",
        "taxonomy": "the union merge of the built reps (scientific_name, taxonomy, source_id)",
        "prevalence_tags": f"selection_provenance / source_genome_count / gene_union count the "
                           f"built reps carrying each {key} value; values no rep carries are "
                           f"tagged 'unknown' (source_genome_count 0)",
        "provenance_keys": "provenance/{asv}.json: genomes = built reps, source_relatives, "
                           "content (diagnostics); function_prevalence / core_functions / "
                           "accessory_functions are over the reps' whole function strings",
        "code_provenance": code_provenance(files),
        "merge_module": _external_file_provenance(KB.__file__),
        "function_store": {
            "dirs": dirs, "index": index, "genomes_needed": len(need),
            "genomes_available": len(need) - len(absent), "genomes_absent": len(absent),
            "absent_examples": absent[:20],
            "ensure": {k: (v if not isinstance(v, (list, dict)) else len(v))
                       for k, v in rep.items()},
            "n_empty_records": len(rep.get("empty") or ()),
            "n_shadowed_records": len(rep.get("shadowed") or ()),
            # only when a marked directory is listed, so other builds' stamps are unchanged
            **({"accept": list(sources), "overlay_sources": list(store.overlay_sources),
                "skipped_dirs": list(store.skipped_dirs)}
               if store.overlay_sources or store.skipped_dirs else {})},
        # only when the rule is asked for, so every other build's stamp is unchanged
        **({"near_empty": {
            "rule": nempty,
            "definition": f"a record with no PGFam row and fewer than "
                          f"{F.NEAR_EMPTY_MAX_FUNCTIONS} distinct function strings "
                          f"(function_strings.NEAR_EMPTY_MAX_FUNCTIONS), judged on the indexed "
                          f"counts of the record this build reads",
            "applies_to": "a voting relative and, with --content-pricing e3, an E3 neighbour or "
                          "clade member: it is dropped and counted (content "
                          "'n_refused_near_empty'), and q is renormalized over the relatives left. "
                          "A BUILT REFERENCE is exempt and only counted ('n_near_empty_reps'): "
                          "the genome is made of it and the selector chose it",
            # the reason sentence has to match what this build reads: without the RASTtk (local)
            # records the rule judges BV-BRC's own annotation, so the records it leaves out are
            # NOT "the ones still near-empty after the re-annotation"
            "decision": ("Andrew, 2026-12-28: the BV-BRC genomes still near-empty after the "
                         "local RASTtk re-annotation are left out of the vote"
                         if "rasttk_local" in sources else
                         "Andrew, 2026-12-28: a genome whose annotation record is near-empty is "
                         "left out of the vote. This build does not read the local RASTtk "
                         "re-annotation, so the rule judges BV-BRC's own records: the genomes it "
                         "leaves out are not only the ones the re-annotation could not rescue"),
            "sources_judged": list(sources),
            # which records of the ones this run needs the rule leaves out, named in full
            "n_records_in_scope": len(need),
            "records_refused": _ne_matched,
            # the exemption, named: a matched record that some ASV of this run SELECTS is kept
            # for that ASV's vote. Both lists are here so the stamp is exact, not approximate.
            "records_refused_as_a_relative_only": [g for g in _ne_matched
                                                   if g not in _selected_ids],
            "records_matched_but_a_selected_reference": [g for g in _ne_matched
                                                         if g in _selected_ids],
            "records_refused_note": "'records_refused' are the records of this run's scope that "
                                    "the predicate matches. One that an ASV SELECTS is exempt "
                                    "there (the genome is made of it) and counted as "
                                    "'n_near_empty_reps'; the two lists below split them",
        }} if nempty != CONTENT_NEAR_EMPTY_DEFAULT else {}),
        "annotation_sources": {
            "accepted": list(sources),
            "rule": ("relatives annotated by BV-BRC only (the shipped set): a SEED record in the "
                     "store is dropped from the vote and counted (content "
                     "'n_refused_source')" if sources == tuple(sorted(CONTENT_SOURCES_DEFAULT))
                     else "relatives annotated by " + " or ".join(sources) +
                          " (genome_source.source_of on each record's provenance); a relative "
                          "from any other source is dropped and counted ('n_refused_source')"
                          + (RASTTK_LOCAL_RULE if "rasttk_local" in sources else "")),
            "annotation_stamp": ctx.annotation_stamp},
        "n_asvs_in_scope": sum(1 for r in records.values() if r.get("selected")),
        "seconds_prepare": round(time.time() - t0, 1),
    }
    if rtl is not None:
        meta["rasttk_local"] = rtl
    if cat is not None:
        import pfunc_strings as PS
        meta["pricing_estimator"] = price.metadata(content=ctx.rule_id, store=store,
                                                   e3_n1=ctx.e3_n1)
        meta["catalogue"] = {
            "path": cat.path, "n_genomes": len(cat.genomes),
            "generated": (cat.meta or {}).get("generated"),
            "store": (cat.meta or {}).get("store"),
            "taxdump": (cat.meta or {}).get("taxdump"),
            "current_vs_record_store": PS.catalogue_is_current(cat, dirs),
            "anchors_resolved_with_taxopy": cat.n_taxdb_lookups,
            "stale_rule": "False while the fetch adds records: the catalogue then misses them as "
                          "clade members and anchors among them resolve through taxopy instead "
                          "(pfunc_strings.catalogue_is_current). The run is not refused for it: "
                          "a missing member lowers a prior's n, it does not change a key"}
        # The taxdump is not needed past this point: with need=None (the builders' e3 call),
        # content_required_genomes resolved every rep that can anchor the prior
        # (anchor_candidates) into the catalogue above, so the hook's taxdb='auto' does not load
        # it in a worker (one that met an unresolved anchor would load its own). As in
        # prepare_pfunc, clearing PS._TAXDB alone frees nothing (ncbi_taxdump.load_taxdb's
        # cache): release_taxdb drops it before any worker forks.
        PS._TAXDB = None
        NT.release_taxdb()
    if log:
        log(f"[content] vote store ({key}): {meta['function_store']['genomes_available']}/"
            f"{len(need)} genomes for {meta['n_asvs_in_scope']} answered ASVs "
            f"({len(absent)} without a record) in {time.time() - t0:.0f}s"
            + (f"; pricing {ctx.pricing} on {meta['catalogue']['path']}" if cat else "")
            + ("" if sources == tuple(sorted(CONTENT_SOURCES_DEFAULT))
               else f"; sources {'+'.join(sources)}"))
    return ctx, meta


def prepare_content(records, out_dir, *, mode="union", pfunc=None, pgfam_cache=P.DEFAULT_PGFAM_CACHE,
                    fetch=True, fetch_donors=True, fetch_workers=8, need=None, code_files=None,
                    log=print, key=CONTENT_KEY_DEFAULT, function_dirs=None, function_index=None,
                    price=None, sources=CONTENT_SOURCES_DEFAULT,
                    pricing=CONTENT_PRICING_DEFAULT, content_catalogue=None, records_fetched=False,
                    rasttk_steps=None, near_empty=CONTENT_NEAR_EMPTY_DEFAULT,
                    e3_n1=P.E3_N1_DEFAULT):
    """Build the ContentContext for a run, ONCE, before any merge. union -> (ContentContext
    ('union'), None): nothing is read or written. vote -> the PGFam store: the e3 run's store
    (prepare_pfunc already filled it with content_required_genomes through extra_genomes), else
    a new store filled by ONE ensure() pass (side file OUT/pfunc/pgfam_fetched.json, then the
    shared cache, streamed and never written, then BV-BRC when `fetch`) and saved to
    OUT/pfunc/pgfam_store.json. Returns (ContentContext, meta): meta is the manifest
    _meta['content_meta'] stamp (the caller adds the counts, consensus_vote.counts).

    key 'string' or 'role' (--content-key) builds a function_strings store instead
    (_prepare_content_strings): no PGFam cache, no PGFam E3, nothing written under OUT/pfunc.
    `sources` are the annotation sources its vote accepts among the relatives (--content-sources;
    the default is BV-BRC only, the shipped set) and `pricing` how its features are priced
    (--content-pricing: 'q' = the vote's q, 'e3' = pfunc_strings on `content_catalogue`). Both
    need a function-string key, and `pricing` 'e3' builds the hook, so `price` stays None.
    content_catalogue: a path, or the loaded catalogue. records_fetched: see
    _prepare_content_strings. e3_n1: --e3-n1 (library default 'on'); for the pgfam key it must
    be the e3 `pfunc`'s own setting (ValueError otherwise), since that PfuncContext prices the
    union genomes the vote falls back to."""
    if mode not in CONTENT_MODES:
        raise ValueError(f"content mode must be one of {CONTENT_MODES}, not {mode!r}")
    P.check_e3_n1(e3_n1)
    if pfunc is not None and pfunc.e3 and pfunc.e3_n1 != e3_n1:
        raise ValueError(f"e3_n1 {e3_n1!r} differs from the E3 context's {pfunc.e3_n1!r}: the vote "
                         f"genomes and the union genomes of one build would be priced two ways at "
                         f"n = 1")
    if key not in CONTENT_KEYS:
        raise ValueError(f"content key must be one of {CONTENT_KEYS}, not {key!r}")
    check_price(price, mode, key)
    sources = check_sources(sources)
    _cv().check_rasttk_steps(rasttk_steps, sources)
    near_empty = _cv().check_near_empty(near_empty, key=key if mode == "vote" else None)
    if mode == "vote" and key == CONTENT_KEY_DEFAULT and near_empty != CONTENT_NEAR_EMPTY_DEFAULT:
        raise ValueError(f"near_empty {near_empty!r} needs a function-string key: the pgfam vote "
                         f"reads the BV-BRC PGFam cache, which holds no annotation record")
    if mode != "vote" and near_empty != CONTENT_NEAR_EMPTY_DEFAULT:
        raise ValueError(f"near_empty {near_empty!r} needs mode 'vote'")
    if key == CONTENT_KEY_DEFAULT and (sources != tuple(sorted(CONTENT_SOURCES_DEFAULT))
                                       or pricing != CONTENT_PRICING_DEFAULT):
        raise ValueError(f"content sources {sources} / pricing {pricing!r} need a function-string "
                         f"key: the pgfam key reads the BV-BRC PGFam cache and is priced by "
                         f"--pfunc")
    if mode == "union":
        if key != CONTENT_KEY_DEFAULT:
            raise ValueError(f"content key {key!r} needs mode 'vote'")
        return ContentContext("union"), None
    if key != CONTENT_KEY_DEFAULT:
        if pfunc is not None and pfunc.e3:
            raise ValueError(f"content key {key!r} cannot be priced by the PGFam E3 (--pfunc kn); "
                             f"E3 in the function namespace is --content-pricing e3")
        return _prepare_content_strings(records, key, need=need, function_dirs=function_dirs,
                                        function_index=function_index, price=price,
                                        code_files=code_files, log=log, sources=sources,
                                        rasttk_steps=rasttk_steps, near_empty=near_empty,
                                        pricing=pricing, catalogue=content_catalogue,
                                        records_fetched=records_fetched, e3_n1=e3_n1)
    CV = _cv()
    t0 = time.time()
    if need is None:
        need = content_required_genomes(records)
    pdir = os.path.join(out_dir, PFUNC_DIR)
    os.makedirs(pdir, exist_ok=True)
    side = os.path.join(pdir, PFUNC_FETCHED)
    st = {}
    if pfunc is not None and pfunc.e3:
        store = pfunc.store
        want = set(need) - store.genome_ids() - store.missing
        if want:     # prepare_pfunc was not given extra_genomes: one more pass for the rest
            st = store.ensure(want, cache_path=pgfam_cache, side_path=side, fetch=fetch,
                              workers=fetch_workers, log=log)
            store.save(os.path.join(pdir, PFUNC_STORE))
        shared = True
    else:
        store = P.PGFamStore()
        if need:
            st = store.ensure(need, cache_path=pgfam_cache, side_path=side, fetch=fetch,
                              workers=fetch_workers, log=log)
        store.save(os.path.join(pdir, PFUNC_STORE))
        shared = False
    fetched = _side_file_ids(side) & store.genome_ids()
    pricing = "e3" if (pfunc is not None and pfunc.e3) else "kn"
    e3_min_n = pfunc.min_n if pricing == "e3" else P.MIN_N
    e3_dedup = pfunc.dedup if pricing == "e3" else "species"
    ctx = ContentContext("vote", store=store, fetched=fetched, fetch_donors=fetch_donors,
                         pricing=pricing, min_n=e3_min_n, dedup=e3_dedup, e3_n1=e3_n1)
    # the n = 1 rule matters only where E3 prices: a kn build stamps what it stamped
    n1_off = e3_n1 == "off" and pricing == "e3"
    files = list(code_files or PFUNC_PROVENANCE_FILES)
    cvf = os.path.abspath(CV.__file__)
    if cvf not in [os.path.abspath(f) for f in files]:
        files.append(cvf)
    meta = {
        "rule_id": ctx.rule_id, "mode": "vote", "reference": CV.REFERENCE,
        "parameters": {"K": CV.K, "tau": CV.TAU, "hits_used": CV.HITS_USED, "dedup": CV.DEDUP,
                       "reps_first": CV.REPS_FIRST, "THR": CV.THR, "TOPC": CV.TOPC,
                       "unit": "PGFam (BV-BRC PATRIC)", "f2": "PGFam-less functions of the built reps"},
        "neighbours": "pfunc_estimator.neighbours_from_decisions(rec, dedup='species', "
                      "reps_first=False) over the first 100 audit decisions",
        "keep_filter": "neighbours absent from the PGFam store or with an empty set are dropped; "
                       "q renormalized over the kept ones",
        "donor_rule": "first carrier (weight order, <= TOPC) whose BV-BRC PATRIC dict has a feature "
                      "with the family's pgfam_id; all its function strings in that family; "
                      "carriers missing from the genome cache are "
                      + ("fetched (atomic write)" if fetch_donors else "skipped (--content-no-fetch)")
                      + "; no donor -> the family is dropped and counted",
        "pricing_rule": content_pricing_rule(e3_min_n, e3_dedup,
                                             e3_n1="off" if n1_off else "on"),
        "pricing": pricing, **({"e3_n1": "off"} if n1_off else {}),
        "abstention": "the selector's (n_selected == 0), unchanged",
        "fallback": "an answered ASV with no usable neighbour, a vote with no feature (no voted "
                    "family with a donor AND no F2 function: D6 extended to the empty vote, "
                    "Andrew 2026-12-17), or any error in the vote path keeps the union genome "
                    "(manifest 'content' applied false, with the reason). An E3 PRICING failure "
                    "is not a fallback: the vote genome stands at its initial p "
                    "('pricing_error'); a vote with voted families but no donor still ships its "
                    "F2 functions",
        "taxonomy": "the union merge of the built reps (scientific_name, taxonomy, source_id)",
        "prevalence_tags": "selection_provenance / source_genome_count / gene_union are computed "
                           "over the built reps as in a union build; donor-only functions are "
                           "tagged 'unknown' (source_genome_count 0)",
        "provenance_keys": "provenance/{asv}.json: genomes = built reps, donor_genomes, content "
                           "(diagnostics), probability_initial ({fid: initial p} E3 replaced"
                           + (", or every feature's at n = 1, set to 1" if n1_off else "")
                           + "), pfunc (E3 pricing diagnostics)",
        "code_provenance": code_provenance(files),
        "merge_module": _external_file_provenance(KB.__file__),
        "pgfam_cache": os.path.abspath(pgfam_cache) if pgfam_cache else None,
        "pgfam_store": {"file": os.path.join(PFUNC_DIR, PFUNC_STORE),
                        "fetched_file": os.path.join(PFUNC_DIR, PFUNC_FETCHED),
                        "shared_with_e3": shared, "genomes_needed": len(need),
                        "genomes_available": len(set(need) & store.genome_ids()),
                        "genomes_absent": len(set(need) - store.genome_ids()),
                        "genomes_from_fetch_side_file": len(fetched & set(need)), **st},
        "n_asvs_in_scope": sum(1 for r in records.values() if r.get("selected")),
        "seconds_prepare": round(time.time() - t0, 1),
    }
    if log:
        log(f"[content] vote store: {meta['pgfam_store']['genomes_available']}/{len(need)} genomes "
            f"for {meta['n_asvs_in_scope']} answered ASVs ({'shared with E3' if shared else 'own'}; "
            f"{meta['pgfam_store']['genomes_absent']} absent) in {time.time() - t0:.0f}s")
    return ctx, meta


def content_stamp(man_meta, content, content_meta, entries):
    """Add the vote stamps to a manifest _meta in place: 'content' = the rule id (consensus_vote.
    RULE_ID form; what the uploader's donor gate and the description texts key on) and
    'content_meta' (prepare_content's meta + consensus_vote.counts). A union build adds nothing,
    so its manifest is the one this code wrote before --content existed.

    In a vote build the _meta['pfunc'] gating rule is restated for the vote: what a feature E3
    does not price keeps is the vote's INITIAL probability, not k/n, and a genome where the vote
    was not applied (the union genome) keeps k/n (that stamp is uploaded as each object's
    provenance 'feature_probability'; the uploader gives a fallback genome the union text). A
    --pfunc kn vote build's 'k/n everywhere (--pfunc kn)' becomes P.KN_VOTE_GATING_RULE: its vote
    genomes carry the vote's initial p, not k/n (review 2026-12-17)."""
    if content is None or not content.vote:
        return man_meta
    man_meta["content"] = content.rule_id
    man_meta["content_meta"] = {**(content_meta or {}), **_cv().counts(entries)}
    pf = man_meta.get("pfunc")
    if content.key != CONTENT_KEY_DEFAULT:
        # a function-string build is never an E3 build (prepare_content refuses it): what every
        # feature keeps is the vote's q for its key value, not k/n and not 'step 7'
        if isinstance(pf, dict):
            pf["gating_rule"] = string_vote_gating_rule(content.key, content.pricing,
                                                        content.e3_n1)
    elif isinstance(pf, dict) and pf.get("estimator") == P.ESTIMATOR_NAME:
        pf["gating_rule"] = P.gating_rule_text(pf.get("min_n", P.MIN_N), man_meta["content"],
                                               P.e3_n1_of(pf))
    elif isinstance(pf, dict) and pf.get("estimator") == "kn":
        pf["gating_rule"] = P.KN_VOTE_GATING_RULE
    return man_meta


def selection_stamp(man_meta, key=SELECTION_KEY_DEFAULT, provider=None):
    """Add the SELECTION gene key to a manifest _meta in place, when it is not the shipped one
    ('pgfam': the audit's own gene_data says 'bvbrc' and nothing is added, so the manifest stays
    the one this code wrote before --selection-key existed). The entry records the key, the
    hypothetical rule and the store the novelty was computed from, so a build can be told from
    a PGFam-selected one without reading the audit."""
    if key == SELECTION_KEY_DEFAULT:
        return man_meta
    rep = provider.report() if provider is not None else {}
    marks = {k: rep.pop(k) for k in ("overlay", "skipped_dirs") if k in rep}
    man_meta["selection_key"] = {
        "key": key, **{k: v for k, v in rep.items() if not isinstance(v, list)}, **marks,
        "unanswered_genomes": {k: len(v) for k, v in rep.items() if isinstance(v, list)},
        "store": ({"dirs": provider.store.dirs, "index": provider.store.index}
                  if provider is not None else None),
        "rule": "select_references.function_gene_provider: the novelty (gene-set Jaccard) and the "
                "P3 gene-richest-conspecific tie-break read these function-string keys instead of "
                "the BV-BRC PGFam cache; the tiers, the identity knobs and the abstention rule "
                "are unchanged",
    }
    return man_meta


_PFUNC_SUMMARY_KEYS = ("applied", "reason", "estimator", "n_built", "clade_rank", "n_neighbours",
                       "n_neighbours_used", "n_neighbours_missing", "n_neighbours_empty",
                       "weight_missing", "weight_total", "n_members", "n_members_used",
                       "feature_resolution", "n_features_estimated", "n_features_changed",
                       "mean_kn", "mean_e3", "e3_n1", "n1_uniform")


def pfunc_summary(diag):
    """The compact per-ASV record for the manifest entry (full diagnostics: provenance)."""
    return {k: diag[k] for k in _PFUNC_SUMMARY_KEYS if k in diag}


REASON_RECORD_MISSING = "record not in selection audit"
REASON_DRIFT = "inputs drifted since build"


def reason_bucket(reason):
    """Group a not-applied reason for counting: variable texts ('n_built 1 < min_n 2',
    'error: <message>', 'source genome(s) missing ...: [...]') collapse to one key."""
    r = str(reason)
    if r.startswith("n_built"):
        return "n_built < min_n"
    if r.startswith("error:"):
        return "error"
    if r.startswith("source genome(s) missing"):
        return "source genome(s) missing from the genome cache"
    if r.startswith("n mismatch"):
        return "n mismatch"
    return r


def pfunc_counts(entries):
    """Run-level counts over manifest entries' 'pfunc' summaries (for _meta['pfunc']):
    applied, not-applied reasons (bucketed by reason_bucket), and the separately counted
    exceptional cases n_errors ('error: ...', k/n kept), n_inputs_drifted (retro tool),
    n_record_not_in_audit (retro tool)."""
    applied, reasons, ranks, res = 0, Counter(), Counter(), Counter()
    n_err = n_drift = n_norec = 0
    for e in entries:
        pf = (e or {}).get("pfunc")
        if not pf:
            continue
        if pf.get("applied"):
            applied += 1
            ranks[str(pf.get("clade_rank"))] += 1
            res.update(pf.get("feature_resolution") or {})
        else:
            r = str(pf.get("reason"))
            reasons[reason_bucket(r)] += 1
            n_err += r.startswith("error:")
            n_drift += r.startswith(REASON_DRIFT)
            n_norec += r == REASON_RECORD_MISSING
    return {"n_applied": applied, "not_applied_by_reason": dict(reasons),
            "clade_rank_when_applied": dict(ranks), "feature_resolution_when_applied": dict(res),
            "n_errors": n_err, "n_inputs_drifted": n_drift, "n_record_not_in_audit": n_norec}


def _dump_json(obj, path):
    """json.dump with the converter's default formatting, written atomically (a failed
    write leaves neither a partial target nor the temp file)."""
    tmp = f"{path}.tmp.{os.getpid()}"
    try:
        with open(tmp, "w") as f:
            json.dump(obj, f)
        os.replace(tmp, path)
    except BaseException:
        try:
            os.remove(tmp)
        except OSError:
            pass
        raise


def _discard_partial(asv):
    """Remove what the converter wrote for an ASV whose build is being abandoned (cwd is the
    output dir): the genome object and the taxonomy. Called before raising, so a refused build
    leaves no genome behind for a consumer to find."""
    for rel in (os.path.join("genome_objects", f"{asv}.json"), f"{asv}.json",
                os.path.join("taxonomies", f"{asv}.json")):
        try:
            os.remove(rel)
        except OSError:
            pass


def _snapshot_probabilities(genome_obj):
    """[(dict, had 'probability', value)] for every feature and CDS, to undo a partial E3."""
    return [(x, "probability" in x, x.get("probability"))
            for c in ("features", "cdss") for x in genome_obj.get(c) or ()]


def _restore_probabilities(snap):
    for x, had, v in snap:
        if had:
            x["probability"] = v
        else:
            x.pop("probability", None)


def reweighted_q(genome_obj, kn_by_fid):
    """{fid: new feature probability} for the features reweight_asv replaced."""
    feats = {f.get("id"): f for f in genome_obj.get("features") or ()}
    return {fid: feats[fid]["probability"] for fid in kn_by_fid}


# --------------------------------------------------------------------------- per-ASV
def build_for_asv(asv, rec, *, genome_cache_dir, builder, pfunc=None, digests=None, content=None):
    """Runs with cwd == the output dir, so the merger's hardcoded relative side-effect
    dirs (genome_objects/, taxonomies/) land under the output dir.

    digests: a dict to receive {genome_id: pfunc_estimator.source_digest} of the built source
    genomes (computed on the dicts as loaded, before the merge; filled only when the ASV is
    built). The builders collect it into OUT/pfunc/source_digests.json in every mode; it is
    kept out of the entry and the per-ASV files.

    The source genomes are BV-BRC PATRIC annotation only (build_genome -> bvbrc_only, on the
    cache-read and the fresh-build path), so the merge, k/n and the digests never see a RefSeq
    feature.

    pfunc: None or a kn PfuncContext -> the k/n build: the genome, provenance and taxonomy
    files and the manifest entry are byte-identical to the build without E3 (pfunc=None).
    An e3 PfuncContext ->
    after the merge (and BEFORE the core/accessory annotation, so the genome_objects copy keeps
    exactly its keys) E3 replaces k/n when >= pfunc.min_n source genomes were built (prior
    anchored on the first built rep; under pfunc.e3_n1 'off' a genome built from one source
    genome is left at k/n = 1.0, every feature, and records the n1_uniform diagnostics); then the
    converter's genome_objects/{asv}.json is
    re-dumped, {asv}.json carries the same values, the provenance sidecar gains
    'probability_kn' and 'pfunc' (full diagnostics, incl. the per-source digests), the
    manifest entry a 'pfunc' summary. If E3 raises, the genome keeps k/n (every probability is
    restored; genome_objects/ is left as the converter wrote it) and the entry records
    pfunc {'applied': False, 'reason': 'error: ...'}: an E3 failure never loses a genome.

    content: None or a union ContentContext -> the union build above, byte-identical. A vote
    ContentContext -> after the merge (and BEFORE the core/accessory annotation) the merged
    genome's features are replaced by the consensus vote's and priced (ContentContext.apply; at
    n = 1 under e3_n1 'off', p = 1 everywhere, provenance 'probability_initial' then holds every
    feature's initial p);
    genome_objects/{asv}.json is re-dumped; the provenance gains 'donor_genomes', 'content',
    and (E3 pricing) 'probability_initial' / 'pfunc'; the entry a 'content' summary (and the
    'pfunc' one); the donors' digests join `digests`. If the ASV has no usable neighbour, the
    vote has no feature, or the vote raises, the genome is the union build exactly (E3 included)
    and the entry/provenance record content {'applied': False, 'reason': ...} (D6).

    A FUNCTION-STRING key (role / string) adds two refusals, because such a build is made of the
    reps' own function strings: a built rep the function store cannot answer for (no record, or a
    record with no value of the key) stops the ASV before anything is written
    (FunctionStore.require), and a build that ends with no feature at all -- the vote found
    nothing and the union genome it fell back to has none either -- is abandoned too, with what
    the converter wrote removed (_discard_partial). Both raise, so the caller records the ASV as
    'failed'; neither can happen quietly as an empty genome.

    A vote that reads RASTtk (local) records (--content-sources bvbrc+rasttk_local) builds a rep
    whose record is one of them from that record (ContentContext.rasttk_reps), after the digests
    of the dicts as loaded are taken: the merge, the vote and the prevalence then read the names
    the vote counted; provenance and the entry's content name those reps ('rasttk_local_reps')."""
    if (content is not None and content.vote and content.key == CONTENT_KEY_DEFAULT
            and pfunc is not None and pfunc.e3 and pfunc.e3_n1 != content.e3_n1):
        raise ValueError(f"{asv}: --e3-n1 differs between the E3 context ({pfunc.e3_n1}) and the "
                         f"vote ({content.e3_n1}); nothing was written")
    gids = [str(s["genome_id"]) for s in rec["selected"]]
    sources, ok, failed = [], [], []
    for g in gids:
        try:
            sources.append(build_genome(g, genome_cache_dir, builder))
            ok.append(g)
        except Exception as exc:
            failed.append({"genome_id": g, "error": str(exc)[:200]})
    if not sources:
        return {"status": "failed", "tier": rec["tier"], "selected": gids,
                "failed": failed, "reason": "no source genome could be built"}
    if content is not None and content.vote and content.key != CONTENT_KEY_DEFAULT:
        # BEFORE anything is written: a function-keyed build is made of its reps' own function
        # strings, so a rep the store cannot answer for (no record, or a record with no value of
        # this key) stops the ASV -- it does not fall back to a genome made of relatives alone,
        # and nothing of it is left on disk (function_strings.FunctionStore.require)
        content.store.require(ok, content.key, what=f"{asv} built rep")
    # what the retro tool compares against the genome cache later (the dicts as loaded)
    dig = P.source_digests(ok, sources) if digests is not None else None
    loaded_dig = None
    rtl_reps = None
    if content is not None and content.reads_rasttk_local:
        loaded_dig = dig if dig is not None else P.source_digests(ok, sources)
        rtl_reps = content.rasttk_reps(ok, sources)      # in place, after the digests

    conv = KB.LocalGenomeConverter()
    synth = conv.create_synthetic_genome(
        asv, genomes=sources, template_file=None, save_taxonomy=True, taxonomy=None,
        taxonomy_output_dir="taxonomies", genome_output_dir="genome_objects", verbose=False)

    ct_diag, ct_extra = None, None
    n_weak_union = 0
    if rtl_reps:
        # the merge drops a feature's naming step: put the kmer_v1 warning back on the union
        # genome (the vote genome's features carry their own), and keep genome_objects/ in step
        n_weak_union = _cv().mark_weak_rasttk(synth, [sources[ok.index(g)] for g in rtl_reps])
        if n_weak_union:
            _dump_json(synth, os.path.join("genome_objects", f"{asv}.json"))
    if content is not None and content.vote:
        CV = _cv()
        whole = json.loads(json.dumps(synth))       # the union genome, to restore (D6)
        try:
            ct_diag, ct_extra = content.apply(
                asv, synth, rec, sources, ok, genome_cache_dir=genome_cache_dir, builder=builder,
                pfunc=pfunc, digests=(loaded_dig if loaded_dig is not None
                                      else P.source_digests(ok, sources)))
            _dump_json(synth, os.path.join("genome_objects", f"{asv}.json"))
        except Exception as exc:
            synth.clear()
            synth.update(whole)
            _dump_json(synth, os.path.join("genome_objects", f"{asv}.json"))
            why = (str(exc) if isinstance(exc, CV.NoUsableNeighbour)
                   else f"error: {type(exc).__name__}: {str(exc)[:300]}")
            ct_diag, ct_extra = {"rule_id": content.rule_id, "applied": False, "reason": why}, None
            if content.key != CONTENT_KEY_DEFAULT:
                ct_diag["content_key"] = content.key
            # what the near-empty rule did on an ASV whose vote died, so the run totals see it
            # too (consensus_vote.counts); absent for every build that did not ask for the rule
            ct_diag.update(getattr(exc, "near_empty_counts", None) or {})
        if rtl_reps is not None:        # applied or not: the union genome was merged from them too
            ct_diag["rasttk_local_reps"] = list(rtl_reps)
            if not ct_diag.get("applied"):
                # the union genome kept: the features mark_weak_rasttk warned, which the
                # uploader's feature gate checks as it checks a vote genome's count
                ct_diag["n_values_kmer_v1"] = n_weak_union
        if content.key != CONTENT_KEY_DEFAULT and not (synth.get("features") or ()):
            # an empty genome is never a build: the vote found nothing AND the union genome it
            # fell back to has no feature either. Leave nothing of it behind, and fail the ASV
            # (the pgfam path keeps its own behavior, which released runs depend on).
            _discard_partial(asv)
            raise RuntimeError(
                f"{asv}: the {content.key}-keyed build has no feature (vote: "
                f"{ct_diag.get('reason') or 'applied'}; the union genome of "
                f"{', '.join(ok)} carries none either), and an empty genome is not built")
    vote_applied = bool(ct_diag and ct_diag.get("applied"))

    pf_diag, pf_kn = None, {}
    if vote_applied:
        pf_diag = ct_extra["pfunc_diag"]
    elif pfunc is not None and pfunc.e3:
        snap = _snapshot_probabilities(synth)
        try:
            pf_diag, pf_kn = pfunc.reweight(synth, rec, sources, len(ok), built_ids=ok,
                                            source_digests=dig)
            if pf_diag.get("applied") or pf_kn:
                # (pf_kn non-empty without 'applied': the --e3-n1 off rule set a feature that was
                # not at 1.0 to 1, which a union genome built from one source genome never has)
                # the converter already wrote genome_objects/{asv}.json with k/n: rewrite it.
                # synth is still exactly that object (annotate_and_summarize has not run), so
                # the copy differs from a k/n build only in feature/CDS probability values.
                _dump_json(synth, os.path.join("genome_objects", f"{asv}.json"))
        except Exception as exc:
            # keep k/n: undo any probability E3 wrote (apply_to_genome validates every fid
            # before writing, but the genome_objects rewrite comes after it); the on-disk
            # genome_objects copy is the converter's k/n one (_dump_json is atomic)
            _restore_probabilities(snap)
            pf_diag = {"estimator": P.ESTIMATOR_NAME, "mode": pfunc.mode, "n_built": len(ok),
                       "min_n": pfunc.min_n, "applied": False,
                       "reason": f"error: {type(exc).__name__}: {str(exc)[:300]}"}
            pf_kn = {}

    prevalence = function_prevalence(sources)
    if vote_applied and content.key == "role":
        # the features are single functions: count the reps carrying each one (by its key, inside
        # whatever string), or a function split from a longer string, or spelled otherwise in the
        # reps, would be tagged by the wrong count ('unknown' although a rep carries it)
        values = lambda fn: _cv().value_keys(fn, "role")       # noqa: E731
        summary = annotate_and_summarize(synth, function_prevalence(sources, values), len(ok),
                                         values)
    else:
        summary = annotate_and_summarize(synth, prevalence, len(ok))

    # P2: the 16S-indistinguishable same-species organisms each selected rep stands in for
    # (recorded by select_references; the source organism, in a self-recovery run, appears
    # here). These do NOT enter the gene union — they are honest provenance that the marker
    # cannot resolve these genomes apart.
    equivalents = [e for s in rec["selected"] for e in (s.get("equivalent_genomes") or [])]

    prov = {"asv": asv, "genomes": ok, "equivalent_genomes": equivalents,
            "core_functions": sorted(fn for fn, c in prevalence.items()
                                     if c >= max(1, (len(ok) + 1) // 2)),
            "accessory_functions": sorted(fn for fn, c in prevalence.items() if c == 1),
            "function_prevalence": dict(prevalence)}
    if rtl_reps is not None:
        prov["rasttk_local_reps"] = list(rtl_reps)
    if vote_applied:
        prov["donor_genomes"] = ct_extra["donor_genomes"]
        if "source_relatives" in ct_extra:    # a function-string key: no donors, see ContentContext
            prov["source_relatives"] = ct_extra["source_relatives"]
        prov["content"] = ct_diag
        if pf_diag is not None and (pf_diag.get("applied") or pf_diag.get("n1_uniform")):
            # {fid: initial p}; at n = 1 under --e3-n1 off every feature's, all now 1
            prov["probability_initial"] = ct_extra["probability_initial"]
            prov["pfunc"] = pf_diag
    elif ct_diag is not None:
        prov["content"] = ct_diag
    if not vote_applied and pf_diag is not None and (pf_diag.get("applied") or pf_kn):
        prov["probability_kn"] = pf_kn       # {fid: the k/n E3 replaced}
        prov["pfunc"] = pf_diag
    with open(f"{asv}.json", "w") as f:
        json.dump(synth, f)
    with open(os.path.join("provenance", f"{asv}.json"), "w") as f:
        json.dump(prov, f)

    entry = {"status": "built", "tier": rec["tier"], "flags": rec["flags"],
             "consensus_family": rec.get("consensus_family"),
             "n_genomes": len(ok), "genomes": ok, "failed": failed,
             "n_equivalent_genomes": len(equivalents),
             "scientific_name": synth.get("scientific_name"), "taxonomy": synth.get("taxonomy"),
             "n_features": len(synth.get("features", [])), "gene_union": summary,
             "genome_file": f"{asv}.json", "provenance_file": f"provenance/{asv}.json"}
    if pf_diag is not None:
        entry["pfunc"] = pfunc_summary(pf_diag)
    if ct_diag is not None:
        entry["content"] = _cv().summary(ct_diag)
    if digests is not None:
        digests.update(dig)
        if vote_applied:
            digests.update(ct_extra["donor_digests"])
    return entry


def exact_selection(hits, gene_cache, *, workers=12, prefetch=True, knobs=None, provider=None):
    """Whole-pipeline exact path: prefetch the candidate genomes' gene sets (cached),
    then run selection with the exact gene-set novelty provider (no estimator).

    `provider` (selection_provider: a function-string provider, --selection-key role/string)
    replaces both: it reads the function-record store, so there is nothing to prefetch and the
    PGFam cache is not opened. None keeps the shipped PGFam path exactly as it was."""
    if provider is None:
        if prefetch:
            PF.populate_cache(hits, gene_cache, workers=workers)
        provider = S.bvbrc_gene_provider(gene_cache)  # exact gene-set Jaccard novelty
    # P3: gene-richest-conspecific species-dedup tie-break (fetch-free, from the loaded cache)
    audit, summary = S.build_audit(hits, gene_provider=provider,
                                   gene_count_fn=S.gene_count_from_provider(provider), knobs=knobs)
    return audit, summary


def selection_provider(key=SELECTION_KEY_DEFAULT, *, function_dirs=None, function_index=None,
                       hypothetical="keep", strict=True, store=None, log=print,
                       accept=CONTENT_SOURCES_DEFAULT):
    """The SELECTION's gene provider for `key`, or None for the shipped 'pgfam' key (whose
    provider is built by exact_selection from the PGFam cache, as before).

    'role' / 'string' give select_references.function_gene_provider over the function-record
    store: a candidate genome without a record raises (strict) instead of being read as
    gene-less. It carries `.key` (which select_references turns into the audit's gene_data word,
    'functions:role') and `.report()`, which the builder writes into the audit's _meta.
    accept: the run's content sources (FunctionStore(accept=)): with 'rasttk_local' the
    re-annotated genomes are selected on their RASTtk (local) gene sets (`.overlay`), otherwise a
    marked directory is skipped."""
    if key == SELECTION_KEY_DEFAULT:
        return None
    if key not in SELECTION_KEYS:
        raise ValueError(f"selection key must be one of {SELECTION_KEYS}, not {key!r}")
    return S.function_gene_provider(key, store=store, dirs=function_dirs, index=function_index,
                                    hypothetical=hypothetical, strict=strict, log=log,
                                    accept=tuple(accept))


def selection_gene_data(key=SELECTION_KEY_DEFAULT, hypothetical="keep", overlay=(), steps=None):
    """The audit _meta['gene_data'] word of an exact selection on `key`: 'bvbrc' for the shipped
    PGFam provider (what every released audit carries), else select_references' own word for the
    function provider ('functions:role', plus the hypothetical mode when it is not the default,
    '+overlay=rasttk_local' when the store read RASTtk (local) records (`overlay`: the provider's
    .overlay), and '+rasttk_steps=kmer_v2' when those voted other steps than both). The
    per-record gene_data select_references writes is the same word without these suffixes."""
    if key == SELECTION_KEY_DEFAULT:
        return "bvbrc"
    word = f"functions:{key}" + ("" if hypothetical == "keep" else f"+hypothetical={hypothetical}")
    if overlay:
        word += "+overlay=" + ",".join(sorted(overlay))
        st = _cv().check_rasttk_steps(steps, ("bvbrc", *overlay))
        if st != _cv().RASTTK_STEPS_DEFAULT:
            word += "+rasttk_steps=" + ",".join(st)
    return word


def gene_data_overlay(gd):
    """(overlay sources, RASTtk steps or None) a gene_data word names (selection_gene_data):
    ((), None) for every word without an overlay, which is every word written before it."""
    toks = str(gd).split("+")[1:]
    ov = [t[len("overlay="):] for t in toks if t.startswith("overlay=")]
    st = [t[len("rasttk_steps="):] for t in toks if t.startswith("rasttk_steps=")]
    if len(ov) > 1 or len(st) > 1 or (st and not ov):
        raise ValueError(f"gene_data {gd!r}: malformed overlay tokens")
    if not ov:
        return (), None
    overlay = tuple(sorted(ov[0].split(",")))
    return overlay, _cv().check_rasttk_steps(st[0].split(",") if st else None, ("bvbrc", *overlay))


def check_selection_gene_data(gd, key=SELECTION_KEY_DEFAULT, overlay=(), steps=None):
    """SystemExit when a PREBUILT audit's gene_data does not match --selection-key: a role-keyed
    run would otherwise build from PGFam-keyed decisions (or the reverse) and stamp the key it
    was asked for. 'estimated' is handled by its own refusal; 'unknown' (an audit written before
    the word existed) passes for the pgfam key only."""
    want = "functions:" if key != SELECTION_KEY_DEFAULT else "bvbrc"
    ok = (str(gd).startswith("functions:") if key != SELECTION_KEY_DEFAULT
          else str(gd) in ("bvbrc", "unknown", "estimated"))
    if not ok:
        raise SystemExit(
            f"[build] refusing --selection-key {key} on an audit whose _meta.gene_data is "
            f"{gd!r} (expected {want!r}): its novelty and species-dedup tie-break were decided "
            f"on the other gene key, so the build would not be the selection it is stamped with. "
            f"Pass --hits to redo the selection on this key, or --selection-key "
            f"{'pgfam' if key != SELECTION_KEY_DEFAULT else 'role'} to build what the audit is. "
            f"Nothing was written.")
    if key != SELECTION_KEY_DEFAULT:
        try:
            have = gene_data_overlay(gd)
        except ValueError as exc:
            raise SystemExit(f"[build] refusing the audit: {exc}. Nothing was written.")
        want = ((tuple(sorted(overlay)), _cv().check_rasttk_steps(steps, ("bvbrc", *overlay)))
                if overlay else ((), None))
        if have != want:
            raise SystemExit(
                f"[build] refusing the audit whose _meta.gene_data is {gd!r}: its selection read "
                f"{'RASTtk (local) records ' + str(have) if have[0] else 'BV-BRC records only'}, "
                f"and this run reads "
                f"{'RASTtk (local) records ' + str(want) if want[0] else 'BV-BRC records only'} "
                f"(--content-sources, --content-rasttk-steps): its novelty and tie-break were "
                f"decided on other gene sets. Pass --hits to redo the selection, or the content "
                f"sources it was made with. Nothing was written.")
    return gd


def check_provider_overlay(provider, args):
    """SystemExit unless a function-string selection's store reads exactly the overlay the run
    declares (selection_overlay): the gene_data word is written from the declaration, so the
    store must agree with it."""
    if provider is None:
        return
    want = selection_overlay(args)[0]
    if tuple(sorted(getattr(provider, "overlay", ()))) != tuple(sorted(want)):
        raise SystemExit(f"[select] the selection's record store reads the marked directories of "
                         f"{provider.overlay or 'no source'}, this run declares "
                         f"{want or 'none'} (--content-sources): list the RASTtk (local) "
                         f"directory first in --content-function-dir, or drop it. Nothing was "
                         f"written.")


def get_selection(args, *, gene_cache, selection_out, provider=None, hits=None,
                  domain_report=None, meta_out=None, lineage_report=None):
    """Return the {asv: record} audit to build from. Exact by default:
    - with --hits: prefetch + exact selection, written to selection_out (authoritative).
    - with --selection: build from a prebuilt audit, but REFUSE an 'estimated' one unless
      --allow-estimated (so we never silently build from estimate-error decisions), one whose
      gene_data was decided on another --selection-key, or one selected from hit lineages made
      without merged.dmp (audit_lineage_check).

    `provider` is selection_provider(args.selection_key, ...): None (the default key) keeps the
    PGFam path, and with it the audit this function has always written.
    `hits` (with --hits): the records to select on, as selection_hits gives them (limited,
    lineage-repaired, and filtered with --domain-filter species), with `lineage_report`, the
    repair's report (both from the same selection_hits call; hits without it raise ValueError,
    because the audit would then not say whether its lineages were repaired); None reads them
    here through selection_hits(args) (limited and repaired, no domain filter). The repair's
    report and `domain_report` (the DomainFilter's report) go into the written audit's _meta
    ('lineage_repair', 'domain_filter'). `meta_out` (a dict) receives the audit's _meta as
    written or read, unchanged: with --selection its 'lineage_repair' is the audit's own record
    (or absent), and the verdict audit_lineage_check accepted is accepted_lineage(meta_out).
    With --selection an audit without a current lineage_repair needs the NCBI dump's merged.dmp
    (audit_lineage_check)."""
    key = getattr(args, "selection_key", SELECTION_KEY_DEFAULT)
    hyp = getattr(args, "selection_hypothetical", "keep")
    if args.hits:
        if hits is None:
            # limited to the same ASVs we will build, and lineage-repaired, as the builders' own
            # selection_hits call
            hits, lineage_report = selection_hits(args)
        elif lineage_report is None:
            raise ValueError("get_selection: hits given without their lineage_report (pass both "
                             "from one selection_hits call)")
        if args.estimated:
            print("[select] ESTIMATOR mode (not exact) — testing only")
            audit, summary = S.build_audit(hits)
            gene_data = "estimated"
        else:
            print("[select] exact gene-set novelty "
                  + ("(prefetch + cache)" if provider is None else
                     f"({key} keys, function-record store {provider.store.index})"))
            audit, summary = exact_selection(hits, gene_cache, workers=args.workers,
                                             prefetch=not args.no_prefetch, provider=provider)
            gene_data = selection_gene_data(key, hyp, *selection_overlay(args))
            check_provider_overlay(provider, args)
        meta = {"gene_data": gene_data, "generated_from": os.path.abspath(args.hits),
                "summary": summary}
        if provider is not None:
            meta["gene_provider"] = {**provider.report(), "dirs": provider.store.dirs,
                                     "index": provider.store.index}
        meta["lineage_repair"] = lineage_report
        if domain_report:
            meta["domain_filter"] = domain_report
        with open(selection_out, "w") as f:
            json.dump({"_meta": meta, **audit}, f, indent=1)
        print(f"[select] wrote {selection_out} (gene_data={gene_data}, {len(audit)} ASVs)")
        if meta_out is not None:
            meta_out.update(meta)
        return audit, gene_data
    data = _load(os.path.abspath(args.selection))
    meta = data.pop("_meta", {}) or {}
    gd = meta.get("gene_data", "unknown")
    if gd == "estimated" and not args.allow_estimated:
        raise SystemExit(
            "[build] refusing to build from an ESTIMATED selection (estimate errors). "
            "Pass --hits HITS to (re)generate the exact selection, or --allow-estimated to override.")
    check_selection_gene_data(gd, key, *selection_overlay(args))
    check_audit_domain_filter(meta, data, source=os.path.abspath(args.selection))
    # refused when selected from unrepaired lineages; the verdict (accepted_lineage) is the
    # caller's to stamp, and meta_out keeps the audit's own record
    audit_lineage_check(meta, data, source=os.path.abspath(args.selection))
    if meta_out is not None:
        meta_out.update(meta)
    return data, gd


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    src = ap.add_argument_group("selection source (give --hits for the exact end-to-end pipeline)")
    src.add_argument("--hits", help="asv_top20_alignment_hits.json -> prefetch + EXACT selection + build")
    src.add_argument("--selection", help="a prebuilt asv_reference_selection.json to build from")
    ap.add_argument("--out-dir", required=True,
                    help="output directory. One that holds a build made before the NCBI "
                         "merged.dmp fix (its manifest _meta has no lineage_repair), whose "
                         "lineage_repair is a value the fix never writes (neither None nor a "
                         "current record), or whose manifest exists but cannot be parsed, is "
                         "refused: use a new --out-dir; "
                         "so is one built with other content, selection or domain-filter "
                         "settings")
    ap.add_argument("--gene-cache", default="bvbrc_cache/genome_gene_families.json", help="PGFam cache (exact novelty)")
    ap.add_argument("--selection-out", default=None, help="where to write the exact audit (with --hits)")
    ap.add_argument("--genome-cache-dir", default="bvbrc_cache/kbase_genome_cache")
    ap.add_argument("--builder", choices=["fast", "full"], default="fast")
    ap.add_argument("--workers", type=int, default=12, help="prefetch threads")
    ap.add_argument("--estimated", action="store_true", help="(with --hits) use the estimator — testing only")
    ap.add_argument("--no-prefetch", action="store_true", help="(with --hits) don't fetch missing gene sets")
    ap.add_argument("--allow-estimated", action="store_true", help="(with --selection) permit an estimated audit")
    ap.add_argument("--limit", type=int, default=0, help="first N ASVs (smoke test)")
    add_pfunc_args(ap, default=None)
    add_content_args(ap)
    add_selection_args(ap)
    args = resolve_content_defaults(ap.parse_args())
    if not args.hits and not args.selection:
        ap.error("provide --hits (exact end-to-end) or --selection (prebuilt audit)")
    _patch_taxonomy_viz()
    if args.builder == "full":
        _patch_go_field()

    out_dir = os.path.abspath(args.out_dir)
    genome_cache_dir = os.path.abspath(args.genome_cache_dir)
    gene_cache = os.path.abspath(args.gene_cache)
    selection_out = os.path.abspath(args.selection_out) if args.selection_out else (
        os.path.join(os.path.dirname(os.path.abspath(args.hits)), "asv_reference_selection.json")
        if args.hits else None)

    # E3 (the default) needs a current clade catalogue: fail now, not after selection
    preflight = pfunc_preflight(args.pfunc, args.pfunc_catalogue, args.pfunc_pgfam_cache,
                                allow_stale=args.pfunc_allow_stale_catalogue)
    if args.pfunc == "e3" and args.builder == "full":
        print("[pfunc] WARNING: --builder full source genomes are expected to carry no PGFAM "
              "aliases (BVBRCToKBaseConverter keeps PGFams out of the features; inferred from "
              "the converter's code, not run), so E3 would resolve no feature and keep k/n "
              "everywhere (manifest reason 'no feature resolved to a PGFam'); use --builder "
              "fast for E3", flush=True)

    # no build from before the merged.dmp fix in out_dir: checked FIRST, because such a folder
    # cannot be continued under any settings (the content and domain guards below would
    # otherwise advise passing the settings it was built with)
    lineage_outdir_guard(out_dir)
    content_outdir_guard(out_dir, args.content, key=args.content_key,
                         sources=CONTENT_SOURCE_SETS[args.content_sources],
                         pricing=args.content_pricing, selection_key=args.selection_key,
                         rasttk_steps=content_rasttk_steps(args),
                         near_empty=content_near_empty(args), pfunc=args.pfunc,
                         e3_n1=args.e3_n1)
    dom = S.domain_filter_from_args(args)        # None without --domain-filter species
    if args.hits:                                # (a --selection audit's mode is checked once read)
        domain_outdir_guard(out_dir, args.domain_filter)
    prep = function_record_prep(args)            # None without --content-function-fetch / -dry-run
    content_pre = content_preflight(args.content, args.pfunc_pgfam_cache, builder=args.builder,
                                   key=args.content_key, pfunc_mode=args.pfunc,
                                   function_dirs=args.content_function_dir,
                                   function_index=args.content_function_index,
                                   sources=CONTENT_SOURCE_SETS[args.content_sources],
                                   pricing=args.content_pricing,
                                   catalogue=args.content_catalogue,
                                   rasttk_steps=content_rasttk_steps(args),
                                   near_empty=content_near_empty(args))
    # the hit records, read (lineage-repaired, then domain-filtered) ONCE: the dry run, the
    # tied-genome records and the selection all read these; the repair's report goes into the
    # audit's and the manifest's _meta.lineage_repair
    hits, lineage_report = selection_hits(args, dom) if args.hits else (None, None)
    if args.content_function_dry_run is not None:
        raise SystemExit(function_records_dry_run(args, prep, gene_cache=gene_cache, hits=hits))
    if prep is not None and args.hits and not args.estimated:
        prep.before_selection(hits)

    # the selection's gene key (None for the shipped PGFam provider): one store, shared with the
    # vote's when both read function strings (the vote opens its own connections after the fork)
    sel_provider = selection_provider(
        args.selection_key, function_dirs=args.content_function_dir,
        function_index=args.content_function_index, hypothetical=args.selection_hypothetical,
        strict=not args.selection_no_strict, accept=CONTENT_SOURCE_SETS[args.content_sources])
    sel_meta = {}
    audit, gene_data = get_selection(args, gene_cache=gene_cache, selection_out=selection_out,
                                     provider=sel_provider, hits=hits,
                                     domain_report=dom.report() if dom is not None else None,
                                     meta_out=sel_meta, lineage_report=lineage_report)
    if not args.hits:
        domain_outdir_guard(out_dir, S.domain_filter_mode(sel_meta))
    sel_src = selection_out if args.hits else os.path.abspath(args.selection)
    sel_stamp = file_stamp(sel_src)        # the audit as read / written now (every mode)

    os.makedirs(out_dir, exist_ok=True)
    asvs = list(audit)[:args.limit] if args.limit else list(audit)
    run_recs = {a: audit[a] for a in asvs}
    if prep is not None:
        prep.after_selection(run_recs)
    # --content-pricing e3 widens the need to the genomes E3 reads, which takes the catalogue:
    # prepare_content loads it once and collects them itself (ONE ensure() pass, before the fork)
    content_need = (content_required_genomes(run_recs, key=args.content_key)
                    if content_pre is not None and args.content_pricing == "q" else None)
    pfunc, pfunc_meta = prepare_pfunc(
        run_recs, out_dir, mode=args.pfunc, min_n=args.pfunc_min_n,
        dedup=args.pfunc_dedup, pgfam_cache=os.path.abspath(args.pfunc_pgfam_cache),
        catalogue=os.path.abspath(args.pfunc_catalogue), fetch=not args.pfunc_no_fetch,
        fetch_workers=args.pfunc_fetch_workers,
        allow_stale=args.pfunc_allow_stale_catalogue, preflight=preflight,
        # a function-string vote looks up no PGFam set, so E3's store stays E3's
        extra_genomes=content_need if args.content_key == CONTENT_KEY_DEFAULT else None,
        e3_n1=args.e3_n1)
    content, content_meta = prepare_content(
        run_recs, out_dir, mode=args.content, pfunc=pfunc,
        pgfam_cache=os.path.abspath(args.pfunc_pgfam_cache), fetch=not args.pfunc_no_fetch,
        fetch_donors=not args.content_no_fetch, fetch_workers=args.pfunc_fetch_workers,
        need=content_need, key=args.content_key, function_dirs=args.content_function_dir,
        function_index=args.content_function_index,
        sources=CONTENT_SOURCE_SETS[args.content_sources], pricing=args.content_pricing,
        content_catalogue=(prep and prep.catalogue) or args.content_catalogue,
        records_fetched=prep is not None, rasttk_steps=content_rasttk_steps(args),
        near_empty=content_near_empty(args), e3_n1=args.e3_n1)
    # Nothing reads the NCBI taxdump past this point. E3 and the function-namespace pricing
    # released it when they were prepared; this also covers a --pfunc kn run whose lineage repair
    # loaded it (a hit under a retired taxon id), which ncbi_taxdump.load_taxdb's cache would
    # otherwise keep for the whole build (a --domain-filter species run's TaxdumpDomains keeps
    # its own reference).
    NT.release_taxdb()
    os.chdir(out_dir)  # contain the merger's hardcoded relative side-effect dirs here
    for d in ("genome_objects", "taxonomies", "provenance", "ASVset_taxonomies"):
        os.makedirs(d, exist_ok=True)
    print(f"[build] {len(asvs)} ASVs | builder={args.builder} | pfunc={args.pfunc} | "
          f"e3-n1={args.e3_n1} | content={args.content}"
          + (f" | content-key={args.content_key} | content-pricing={args.content_pricing}"
             if args.content == "vote" else "")
          + (f" | content-sources={args.content_sources}"
             if args.content_sources != "bvbrc" else "")
          + (f" | content-rasttk-steps={args.content_rasttk_steps}"
             if args.content_rasttk_steps != CONTENT_RASTTK_STEPS_DEFAULT else "")
          + (f" | content-near-empty={content_near_empty(args)}"
             if content_near_empty(args) != CONTENT_NEAR_EMPTY_DEFAULT else "")
          + f" | selection-key={args.selection_key}"
          + f" | out={out_dir}")

    manifest, t0 = {}, time.perf_counter()
    built = abst = failed = 0
    run_digests, dig_conflicts = {}, set()
    for i, asv in enumerate(asvs, 1):
        rec = audit[asv]
        if rec["n_selected"] == 0:
            manifest[asv] = {"status": "abstain", "tier": rec["tier"], "flags": rec["flags"],
                             "midas_taxonomy": rec.get("midas_taxonomy")}
            abst += 1
            continue
        dg = {}
        try:
            entry = build_for_asv(asv, rec, genome_cache_dir=genome_cache_dir, builder=args.builder,
                                  pfunc=pfunc, digests=dg,
                                  content=content if content.vote else None)
        except Exception as exc:
            entry = {"status": "failed", "tier": rec["tier"], "error": str(exc)[:300]}
        if entry["status"] == "built":
            merge_source_digests(run_digests, dg, dig_conflicts)
        manifest[asv] = entry
        built += entry["status"] == "built"
        failed += entry["status"] == "failed"
        if i % 25 == 0 or i == len(asvs):
            print(f"[build] {i}/{len(asvs)} built={built} abstain={abst} failed={failed} "
                  f"({time.perf_counter()-t0:.0f}s)", flush=True)

    if pfunc.e3:
        pfunc_meta.update(pfunc_counts(manifest.values()))
    dig_meta = write_source_digests(out_dir, run_digests, dig_conflicts)
    man_meta = {"selection": sel_src, "selection_stamp": sel_stamp,
                "gene_data": gene_data, "annotation": content.annotation_stamp,
                "builder": args.builder, "n_asvs": len(asvs), "built": built,
                "abstain": abst, "failed": failed, "source_digests": dig_meta,
                "pfunc": pfunc_meta}
    selection_stamp(man_meta, args.selection_key, sel_provider)
    domain_stamp(man_meta, sel_meta.get("domain_filter"))
    # this run's repair (--hits), or the verdict on the prebuilt audit with its own record kept
    # when that is not current (--selection)
    lineage_stamp(man_meta, lineage_report if args.hits else accepted_lineage(sel_meta),
                  audit_meta=None if args.hits else sel_meta)
    content_stamp(man_meta, content, content_meta, manifest.values())
    if prep is not None:
        man_meta["function_records"] = prep.report()
    with open("synthetic_genome_manifest.json", "w") as f:
        json.dump({"_meta": man_meta, **manifest}, f, indent=1)
    print(f"[build] done: built={built} abstain={abst} failed={failed} "
          f"-> {os.path.join(out_dir, 'synthetic_genome_manifest.json')}")


if __name__ == "__main__":
    main()
