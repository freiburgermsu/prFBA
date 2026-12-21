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

FEATURE PROBABILITY (--pfunc, default e3). The merge writes p = k/n (the share of the ASV's n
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
'donor_genomes' lists the donors. Pricing, at EVERY n (n = 1 included, Andrew 2026-12-17): E3 on
the vote genome (--pfunc e3; features E3 does not price keep the vote's initial p) or the initial p
(--pfunc kn); an E3 failure keeps the vote genome at its initial p (content 'pricing_error').
The PGFam store covers both neighbour orders for every answered ASV (one pass, shared with E3); an
ASV with no usable neighbour, an empty vote or an error in the vote keeps the union genome
(manifest 'content' applied false). --content vote needs --builder fast. reweight_build_e3.py
refuses vote builds.

INPUT STAMPS (every --pfunc mode, for reweight_build_e3.py's drift checks; no per-ASV file
changes): the manifest _meta gains 'selection_stamp' = {sha256, size, mtime_ns} of the
selection audit as read (--selection) or written (--hits), and 'source_digests' (a record of)
OUT/pfunc/source_digests.json = {genome_id: pfunc_estimator.source_digest} for every built
source genome (the dicts as loaded, before the merge; a genome whose digest differed between
two ASVs of the run is stored as null and listed in _meta.source_digests).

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
def function_prevalence(source_genomes):
    """How many of the ASV's source genomes carry each gene function (the merge's key)."""
    cnt = Counter()
    for g in source_genomes:
        funcs = set()
        for ft in g.get("features", []):
            funcs.update(ft.get("functions") or [])
        cnt.update(funcs)
    return cnt


def annotate_and_summarize(genome, prevalence, n_genomes):
    """Tag each merged feature by pangenome class (function prevalence across the ASV's
    selected genomes): core = in ALL, accessory = unique to one, shared = intermediate.
    Accessory genes are the gap-fill candidates for the downstream FBA reconstruction."""
    tags = Counter()
    for f in genome.get("features", []):
        funcs = f.get("functions") or []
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

    def __init__(self, mode="kn", min_n=P.MIN_N, dedup="species", store=None, catalogue=None):
        if mode not in ("kn", "e3"):
            raise ValueError(f"pfunc mode must be 'kn' or 'e3', not {mode!r}")
        if dedup not in ("species", "genome"):
            raise ValueError(f"pfunc dedup must be 'species' or 'genome', not {dedup!r}")
        if mode == "e3" and (store is None or catalogue is None):
            raise ValueError("pfunc mode 'e3' needs a PGFam store and a clade catalogue")
        self.mode, self.min_n, self.dedup = mode, int(min_n), dedup
        self.store, self.catalogue = store, catalogue

    @property
    def e3(self):
        return self.mode == "e3"

    def reweight(self, genome_obj, rec, sources, n_built, built_ids=None, source_digests=None):
        """pfunc_estimator.reweight_asv with this context's settings (in place). built_ids:
        the genome ids of `sources` (the clade prior is anchored on the first built rep);
        source_digests: their digests when the caller already has them (else computed)."""
        return P.reweight_asv(genome_obj, rec, sources, self.store, self.catalogue, n_built,
                              mode=self.mode, min_n=self.min_n, dedup=self.dedup,
                              built_ids=built_ids, digests=source_digests)


def add_pfunc_args(ap, default="e3"):
    """The feature-probability flags, shared by the serial and parallel builders, build_d100
    (which forwards them) and reweight_build_e3.py. Default e3 (the 10k-panel gate passed,
    2026-11-12); --pfunc kn keeps k/n everywhere (it does not reproduce builds made at or
    before 3ce12d0, which also merged RefSeq features)."""
    g = ap.add_argument_group("feature probability (--pfunc)")
    g.add_argument("--pfunc", choices=["kn", "e3"], default=default,
                   help=f"feature probability estimator (default {default}): kn = share of the "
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
                        "members. Recorded in the manifest _meta.pfunc.catalogue")
    g.add_argument("--pfunc-no-fetch", action="store_true",
                   help="do not fetch genomes missing from the PGFam cache from BV-BRC "
                        "(they are then left out of the neighbour list / prior and counted)")
    g.add_argument("--pfunc-fetch-workers", type=int, default=8, help="BV-BRC fetch threads")
    return g


# code whose sha256 / git state a run's _meta.pfunc records (item: estimator provenance);
# wrappers (build_d100.py) append themselves before calling a builder's main()
PFUNC_PROVENANCE_FILES = [os.path.join(P.ROOT, "pfunc_estimator.py"), os.path.abspath(__file__)]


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


def pfunc_preflight(mode, catalogue, pgfam_cache, allow_stale=False, log=print):
    """Check, BEFORE selection / cache warming / any merge, that an e3 run can prepare E3:
    the PGFam cache and the clade catalogue exist, and the catalogue is current for the cache
    (pfunc_estimator.catalogue_meta_is_current) unless allow_stale. Raises SystemExit with the
    rebuild command otherwise. Returns None in kn mode, else a snapshot dict that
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
                  preflight=None, code_files=None, taxdb="auto", log=print, extra_genomes=None):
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

    Catalogue rule: missing -> SystemExit with the rebuild command; stale (not matching
    `pgfam_cache`) -> SystemExit unless allow_stale, or unless `preflight` (pfunc_preflight's
    snapshot) shows it was current when the run started and the cache has changed since
    (this run's selection/prefetch wrote to it: warned, recorded as staled_by_this_run).

    extra_genomes: more genome ids for the same single ensure() pass (a --content vote build
    passes consensus_vote.required_genomes of every answered ASV, so E3 and the vote share one
    store); None (every other caller) leaves the store and the stamp exactly as before.

    Returns (PfuncContext, meta) -- meta is the manifest _meta['pfunc'] stamp. kn: only
    {estimator, estimator_id, gating_rule, min_n}. e3: estimator, parameters, gating rule,
    code provenance (sha256 + git state of `code_files`, default PFUNC_PROVENANCE_FILES),
    catalogue/store provenance; the caller adds the counts (pfunc_counts).
    """
    meta = {**P.estimator_metadata(dedup=dedup, mode=mode, min_n=min_n), "min_n": int(min_n)}
    if mode == "kn":
        return PfuncContext("kn", min_n=min_n, dedup=dedup), meta
    meta["mode"] = mode
    t0 = time.time()
    cat_path = (os.path.abspath(catalogue) if isinstance(catalogue, str)
                else getattr(catalogue, "path", None))
    if isinstance(catalogue, str) and not os.path.exists(catalogue):
        raise _catalogue_error(f"clade catalogue {catalogue} not found", catalogue, pgfam_cache)
    cat = catalogue if isinstance(catalogue, P.CladeCatalogue) else P.load_clade_catalogue(catalogue)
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
    P._TAXDB = None                     # the taxdump is not needed past this point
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
    return PfuncContext("e3", min_n=min_n, dedup=dedup, store=store, catalogue=cat), meta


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


def _cv():
    """consensus_vote, imported on first use: a union build (and mag_pipeline, whose code
    snapshots symlink this file but not modules added after the snapshot) never imports it."""
    import consensus_vote
    return consensus_vote


def add_content_args(ap, default=None):
    """The gene-content flags, shared by the serial and parallel builders and build_d100 (which
    forwards them)."""
    default = default or CONTENT_DEFAULT
    g = ap.add_argument_group("gene content (--content)")
    g.add_argument("--content", choices=list(CONTENT_MODES), default=default,
                   help=f"gene content of each answered ASV (default {default}): union = the "
                        "exact-tie union of the selected reps' functions (the merge); vote = the "
                        "consensus vote (consensus_vote.py: identity-weighted PGFam vote over the "
                        "16S neighbours, q >= 0.5, donor features, F2; the reps stay the taxonomic "
                        "call and the abstention rule). Priced by --pfunc at every selection "
                        "size (n = 1 included): e3 = E3 on the vote genome; kn = the vote's "
                        "initial p")
    g.add_argument("--content-no-fetch", action="store_true",
                   help="(--content vote) never fetch a carrier's genome dict from BV-BRC: a "
                        "carrier missing from the genome cache is skipped in the donor walk "
                        "(PGFam sets follow --pfunc-no-fetch)")
    return g


def content_outdir_guard(out_dir, mode):
    """Refuse, before anything is written, to build gene content `mode` into an out_dir whose
    existing synthetic_genome_manifest.json was written with the other content (the manifest's
    _meta.content: absent = union, a consensus_vote.RULE_ID string = vote). The builders write into
    an existing out_dir file by file; without this a run that relies on the default (vote since
    2026-12-20) would mix vote genomes into an old union build, or the reverse. A missing or
    unreadable manifest passes (a new or partial directory)."""
    man = os.path.join(out_dir, "synthetic_genome_manifest.json")
    if not os.path.isfile(man):
        return None
    try:
        with open(man) as fh:
            meta = (json.load(fh) or {}).get("_meta") or {}
    except (OSError, ValueError, AttributeError):
        return None
    have = "vote" if meta.get("content") else "union"
    if have != mode:
        raise SystemExit(f"[content] refusing --content {mode} into {out_dir}: its manifest is a "
                         f"{have} build (_meta.content {meta.get('content')!r}), and the two would "
                         f"mix in one directory. The default is --content {CONTENT_DEFAULT} since "
                         f"2026-12-20; pass --content {have} to continue that build, or give a NEW "
                         f"--out-dir. Nothing was written.")
    return have


def content_preflight(mode, pgfam_cache, builder="fast", log=print):
    """Check, BEFORE selection, that a vote run can prepare its PGFam store: the PGFam cache
    exists, and the builder is 'fast' (donor detection reads each feature's pgfam_id, which the
    fast builder's dicts carry). None for union."""
    if mode not in CONTENT_MODES:
        raise SystemExit(f"[content] --content must be one of {CONTENT_MODES}, not {mode!r}")
    if mode != "vote":
        return None
    if builder != "fast":
        raise SystemExit("[content] --content vote needs --builder fast: the donor rule reads each "
                         "source feature's pgfam_id, which only the fast builder's dicts carry")
    if not pgfam_cache or not os.path.exists(pgfam_cache):
        raise SystemExit(f"[content] PGFam cache {pgfam_cache} not found (--pfunc-pgfam-cache); "
                         f"--content vote cannot run")
    if log:
        log(f"[content] preflight: consensus vote, PGFam cache {os.path.abspath(pgfam_cache)}")
    return {"pgfam_cache": os.path.abspath(pgfam_cache)}


def content_required_genomes(records):
    """The genome ids a vote run's PGFam store must hold: consensus_vote.required_genomes (the
    reps_first=False and reps_first=True neighbour lists) of every answered ASV (n >= 1)."""
    CV = _cv()
    need = set()
    for rec in records.values():
        if rec.get("selected"):
            need |= CV.required_genomes(rec)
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


class ContentContext:
    """What build_for_asv needs for --content vote (None or mode 'union': the union build,
    unchanged). `store` is the run's PGFamStore (the E3 one in an e3 run), read-only during the
    build (shared with fork-started workers); `fetched` the ids whose PGFam set came from BV-BRC
    for this run (OUT/pfunc/pgfam_fetched.json); fetch_donors: fetch a carrier's genome dict
    missing from the genome cache (atomic write)."""

    def __init__(self, mode="union", store=None, fetched=frozenset(), fetch_donors=True,
                 pricing="e3", min_n=P.MIN_N, dedup="species"):
        if mode not in CONTENT_MODES:
            raise ValueError(f"content mode must be one of {CONTENT_MODES}, not {mode!r}")
        if mode == "vote" and store is None:
            raise ValueError("content mode 'vote' needs a PGFam store")
        if pricing not in ("e3", "kn"):
            raise ValueError(f"content pricing must be 'e3' or 'kn', not {pricing!r}")
        self.mode, self.store, self.fetched = mode, store, frozenset(fetched or ())
        self.fetch_donors, self.pricing = bool(fetch_donors), pricing
        # the e3 run's --pfunc-min-n / --pfunc-dedup: named in the rule id and pricing rule
        self.min_n, self.dedup = int(min_n), dedup

    @property
    def vote(self):
        return self.mode == "vote"

    @property
    def rule_id(self):
        return (_cv().rule_id(self.pricing, min_n=self.min_n, dedup=self.dedup)
                if self.vote else "union")

    def apply(self, asv, synth, rec, sources, built_ids, *, genome_cache_dir, builder,
              pfunc=None, digests=None):
        """The vote on one merged genome, in place (consensus_vote; spec D1-D7). `synth` is the
        union merge of the built reps (`sources`, ids `built_ids`): its header (taxonomy,
        scientific_name, source_id ...) is kept and its features are replaced by the vote's.
        Pricing (D1, Andrew 2026-12-17), n = len(built_ids), at EVERY n (n = 1 included):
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
        donor_genomes, donor_digests}."""
        CV = _cv()
        n = len(built_ids)
        log = lambda m: print(f"[{asv}] {m}", flush=True)       # noqa: E731
        load = CV.atomic_cache_loader(genome_cache_dir, builder, self.fetch_donors,
                                      load_source_genome, fetch_source_genome, log=log)
        res = CV.vote_content(rec, sources, self.store, load, self.fetched)
        items = CV.vote_items(sources, res["donor_dicts"], res["donors"], res["weights"])
        if not items:
            raise CV.NoUsableNeighbour("the vote produced no feature (no voted family with a "
                                       "donor, no F2 function)")
        donor_ids = res["diag"]["donor_genomes"]
        donor_dicts = [res["donor_dicts"][g] for g in donor_ids]
        CV.rewrite_features(synth, asv, items, res["weights"])
        route = res["route"]
        pf_diag, replaced, pricing_error = None, {}, False
        if pfunc is not None and pfunc.e3:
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
        fn_of = {f["id"]: f["functions"][0] for f in synth.get("features") or ()}
        for fid, fn in fn_of.items():
            if fid in replaced:
                pricing["e3"] += 1
            else:
                pricing[f"initial_{route[fn].replace('+', '_')}"] += 1
        diag = {**res["diag"], "rule_id": self.rule_id, "applied": True, "reason": None,
                "n_built": n, "pricing": dict(pricing), "pricing_error": pricing_error,
                "pricing_e3_zero_kept_initial": (pf_diag or {}).get("n_zero_kept_kn"),
                "n_features": len(fn_of)}
        extra = {"pfunc_diag": pf_diag, "probability_initial": replaced,
                 "donor_genomes": donor_ids,
                 "donor_digests": P.source_digests(donor_ids, donor_dicts)}
        return diag, extra


def content_pricing_rule(min_n=P.MIN_N, dedup="species"):
    """The manifest content_meta.pricing_rule text, with the e3 run's --pfunc-min-n and
    --pfunc-dedup (the released 1 and species give CONTENT_PRICING_RULE)."""
    m = max(1, int(min_n))
    e3_scope = ("every n (n >= 1, a single source genome included) with --pfunc e3" if m == 1 else
                f"n >= {m} (--pfunc-min-n {int(min_n)}) with --pfunc e3")
    below = "" if m == 1 else f" n < {m} with --pfunc e3: the initial p (E3 not applied)."
    return ("n = built reps. Initial p: a voted function = max q over the families that donate "
            "it; an F2 function = k/n over the built reps; both = the max. "
            f"{e3_scope}: the released E3 (pfunc_estimator.reweight_asv: reps_first=True "
            f"neighbours, {dedup} dedup, family->order clade prior, this run's store) on the vote "
            "genome with sources = reps + donors; features E3 does not price (no PGFam, E3 = 0, "
            f"no estimate) keep the initial p.{below} --pfunc kn: the initial p at every n. "
            "An E3 failure keeps the vote genome at its initial p (content 'pricing_error').")


CONTENT_PRICING_RULE = content_pricing_rule()


def prepare_content(records, out_dir, *, mode="union", pfunc=None, pgfam_cache=P.DEFAULT_PGFAM_CACHE,
                    fetch=True, fetch_donors=True, fetch_workers=8, need=None, code_files=None,
                    log=print):
    """Build the ContentContext for a run, ONCE, before any merge. union -> (ContentContext
    ('union'), None): nothing is read or written. vote -> the PGFam store: the e3 run's store
    (prepare_pfunc already filled it with content_required_genomes through extra_genomes), else
    a new store filled by ONE ensure() pass (side file OUT/pfunc/pgfam_fetched.json, then the
    shared cache, streamed and never written, then BV-BRC when `fetch`) and saved to
    OUT/pfunc/pgfam_store.json. Returns (ContentContext, meta): meta is the manifest
    _meta['content_meta'] stamp (the caller adds the counts, consensus_vote.counts)."""
    if mode not in CONTENT_MODES:
        raise ValueError(f"content mode must be one of {CONTENT_MODES}, not {mode!r}")
    if mode == "union":
        return ContentContext("union"), None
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
                         pricing=pricing, min_n=e3_min_n, dedup=e3_dedup)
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
                       "q renormalised over the kept ones",
        "donor_rule": "first carrier (weight order, <= TOPC) whose BV-BRC PATRIC dict has a feature "
                      "with the family's pgfam_id; all its function strings in that family; "
                      "carriers missing from the genome cache are "
                      + ("fetched (atomic write)" if fetch_donors else "skipped (--content-no-fetch)")
                      + "; no donor -> the family is dropped and counted",
        "pricing_rule": content_pricing_rule(e3_min_n, e3_dedup), "pricing": pricing,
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
                           "(diagnostics), probability_initial ({fid: initial p} E3 replaced), "
                           "pfunc (E3 pricing diagnostics)",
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
    if isinstance(pf, dict) and pf.get("estimator") == P.ESTIMATOR_NAME:
        pf["gating_rule"] = P.gating_rule_text(pf.get("min_n", P.MIN_N), man_meta["content"])
    elif isinstance(pf, dict) and pf.get("estimator") == "kn":
        pf["gating_rule"] = P.KN_VOTE_GATING_RULE
    return man_meta


_PFUNC_SUMMARY_KEYS = ("applied", "reason", "estimator", "n_built", "clade_rank", "n_neighbours",
                       "n_neighbours_used", "n_neighbours_missing", "n_neighbours_empty",
                       "weight_missing", "weight_total", "n_members", "n_members_used",
                       "feature_resolution", "n_features_estimated", "n_features_changed",
                       "mean_kn", "mean_e3")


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
    anchored on the first built rep); then the converter's genome_objects/{asv}.json is
    re-dumped, {asv}.json carries the same values, the provenance sidecar gains
    'probability_kn' and 'pfunc' (full diagnostics, incl. the per-source digests), the
    manifest entry a 'pfunc' summary. If E3 raises, the genome keeps k/n (every probability is
    restored; genome_objects/ is left as the converter wrote it) and the entry records
    pfunc {'applied': False, 'reason': 'error: ...'}: an E3 failure never loses a genome.

    content: None or a union ContentContext -> the union build above, byte-identical. A vote
    ContentContext -> after the merge (and BEFORE the core/accessory annotation) the merged
    genome's features are replaced by the consensus vote's and priced (ContentContext.apply);
    genome_objects/{asv}.json is re-dumped; the provenance gains 'donor_genomes', 'content',
    and (E3 pricing) 'probability_initial' / 'pfunc'; the entry a 'content' summary (and the
    'pfunc' one); the donors' digests join `digests`. If the ASV has no usable neighbour, the
    vote has no feature, or the vote raises, the genome is the union build exactly (E3 included)
    and the entry/provenance record content {'applied': False, 'reason': ...} (D6)."""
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
    # what the retro tool compares against the genome cache later (the dicts as loaded)
    dig = P.source_digests(ok, sources) if digests is not None else None

    conv = KB.LocalGenomeConverter()
    synth = conv.create_synthetic_genome(
        asv, genomes=sources, template_file=None, save_taxonomy=True, taxonomy=None,
        taxonomy_output_dir="taxonomies", genome_output_dir="genome_objects", verbose=False)

    ct_diag, ct_extra = None, None
    if content is not None and content.vote:
        CV = _cv()
        whole = json.loads(json.dumps(synth))       # the union genome, to restore (D6)
        try:
            ct_diag, ct_extra = content.apply(
                asv, synth, rec, sources, ok, genome_cache_dir=genome_cache_dir, builder=builder,
                pfunc=pfunc, digests=P.source_digests(ok, sources))
            _dump_json(synth, os.path.join("genome_objects", f"{asv}.json"))
        except Exception as exc:
            synth.clear()
            synth.update(whole)
            _dump_json(synth, os.path.join("genome_objects", f"{asv}.json"))
            why = (str(exc) if isinstance(exc, CV.NoUsableNeighbour)
                   else f"error: {type(exc).__name__}: {str(exc)[:300]}")
            ct_diag, ct_extra = {"rule_id": content.rule_id, "applied": False, "reason": why}, None
    vote_applied = bool(ct_diag and ct_diag.get("applied"))

    pf_diag, pf_kn = None, {}
    if vote_applied:
        pf_diag = ct_extra["pfunc_diag"]
    elif pfunc is not None and pfunc.e3:
        snap = _snapshot_probabilities(synth)
        try:
            pf_diag, pf_kn = pfunc.reweight(synth, rec, sources, len(ok), built_ids=ok,
                                            source_digests=dig)
            if pf_diag.get("applied"):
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
    if vote_applied:
        prov["donor_genomes"] = ct_extra["donor_genomes"]
        prov["content"] = ct_diag
        if pf_diag is not None and pf_diag.get("applied"):
            prov["probability_initial"] = ct_extra["probability_initial"]   # {fid: initial p}
            prov["pfunc"] = pf_diag
    elif ct_diag is not None:
        prov["content"] = ct_diag
    if not vote_applied and pf_diag is not None and pf_diag.get("applied"):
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


def exact_selection(hits, gene_cache, *, workers=12, prefetch=True, knobs=None):
    """Whole-pipeline exact path: prefetch the candidate genomes' gene sets (cached),
    then run selection with the exact gene-set novelty provider (no estimator)."""
    if prefetch:
        PF.populate_cache(hits, gene_cache, workers=workers)
    provider = S.bvbrc_gene_provider(gene_cache)  # exact gene-set Jaccard novelty
    # P3: gene-richest-conspecific species-dedup tie-break (fetch-free, from the loaded cache)
    audit, summary = S.build_audit(hits, gene_provider=provider,
                                   gene_count_fn=S.gene_count_from_provider(provider), knobs=knobs)
    return audit, summary


def get_selection(args, *, gene_cache, selection_out):
    """Return the {asv: record} audit to build from. Exact by default:
    - with --hits: prefetch + exact selection, written to selection_out (authoritative).
    - with --selection: build from a prebuilt audit, but REFUSE an 'estimated' one unless
      --allow-estimated (so we never silently build from estimate-error decisions)."""
    if args.hits:
        hits = json.load(open(os.path.abspath(args.hits)))
        if args.limit:  # restrict selection+prefetch to the same ASVs we will build
            hits = {a: hits[a] for a in list(hits)[:args.limit]}
        if args.estimated:
            print("[select] ESTIMATOR mode (not exact) — testing only")
            audit, summary = S.build_audit(hits)
            gene_data = "estimated"
        else:
            print("[select] exact gene-set novelty (prefetch + cache)")
            audit, summary = exact_selection(hits, gene_cache, workers=args.workers,
                                             prefetch=not args.no_prefetch)
            gene_data = "bvbrc"
        with open(selection_out, "w") as f:
            json.dump({"_meta": {"gene_data": gene_data, "generated_from": os.path.abspath(args.hits),
                                 "summary": summary}, **audit}, f, indent=1)
        print(f"[select] wrote {selection_out} (gene_data={gene_data}, {len(audit)} ASVs)")
        return audit, gene_data
    data = _load(os.path.abspath(args.selection))
    meta = data.pop("_meta", {}) or {}
    gd = meta.get("gene_data", "unknown")
    if gd == "estimated" and not args.allow_estimated:
        raise SystemExit(
            "[build] refusing to build from an ESTIMATED selection (estimate errors). "
            "Pass --hits HITS to (re)generate the exact selection, or --allow-estimated to override.")
    return data, gd


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    src = ap.add_argument_group("selection source (give --hits for the exact end-to-end pipeline)")
    src.add_argument("--hits", help="asv_top20_alignment_hits.json -> prefetch + EXACT selection + build")
    src.add_argument("--selection", help="a prebuilt asv_reference_selection.json to build from")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--gene-cache", default="bvbrc_cache/genome_gene_families.json", help="PGFam cache (exact novelty)")
    ap.add_argument("--selection-out", default=None, help="where to write the exact audit (with --hits)")
    ap.add_argument("--genome-cache-dir", default="bvbrc_cache/kbase_genome_cache")
    ap.add_argument("--builder", choices=["fast", "full"], default="fast")
    ap.add_argument("--workers", type=int, default=12, help="prefetch threads")
    ap.add_argument("--estimated", action="store_true", help="(with --hits) use the estimator — testing only")
    ap.add_argument("--no-prefetch", action="store_true", help="(with --hits) don't fetch missing gene sets")
    ap.add_argument("--allow-estimated", action="store_true", help="(with --selection) permit an estimated audit")
    ap.add_argument("--limit", type=int, default=0, help="first N ASVs (smoke test)")
    add_pfunc_args(ap)
    add_content_args(ap)
    args = ap.parse_args()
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

    content_outdir_guard(out_dir, args.content)
    content_pre = content_preflight(args.content, args.pfunc_pgfam_cache, builder=args.builder)

    audit, gene_data = get_selection(args, gene_cache=gene_cache, selection_out=selection_out)
    sel_src = selection_out if args.hits else os.path.abspath(args.selection)
    sel_stamp = file_stamp(sel_src)        # the audit as read / written now (every mode)

    os.makedirs(out_dir, exist_ok=True)
    asvs = list(audit)[:args.limit] if args.limit else list(audit)
    run_recs = {a: audit[a] for a in asvs}
    content_need = content_required_genomes(run_recs) if content_pre is not None else None
    pfunc, pfunc_meta = prepare_pfunc(
        run_recs, out_dir, mode=args.pfunc, min_n=args.pfunc_min_n,
        dedup=args.pfunc_dedup, pgfam_cache=os.path.abspath(args.pfunc_pgfam_cache),
        catalogue=os.path.abspath(args.pfunc_catalogue), fetch=not args.pfunc_no_fetch,
        fetch_workers=args.pfunc_fetch_workers,
        allow_stale=args.pfunc_allow_stale_catalogue, preflight=preflight,
        extra_genomes=content_need)
    content, content_meta = prepare_content(
        run_recs, out_dir, mode=args.content, pfunc=pfunc,
        pgfam_cache=os.path.abspath(args.pfunc_pgfam_cache), fetch=not args.pfunc_no_fetch,
        fetch_donors=not args.content_no_fetch, fetch_workers=args.pfunc_fetch_workers,
        need=content_need)
    os.chdir(out_dir)  # contain the merger's hardcoded relative side-effect dirs here
    for d in ("genome_objects", "taxonomies", "provenance", "ASVset_taxonomies"):
        os.makedirs(d, exist_ok=True)
    print(f"[build] {len(asvs)} ASVs | builder={args.builder} | pfunc={args.pfunc} | "
          f"content={args.content} | out={out_dir}")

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
                "gene_data": gene_data, "annotation": ANNOTATION_STAMP,
                "builder": args.builder, "n_asvs": len(asvs), "built": built,
                "abstain": abst, "failed": failed, "source_digests": dig_meta,
                "pfunc": pfunc_meta}
    content_stamp(man_meta, content, content_meta, manifest.values())
    with open("synthetic_genome_manifest.json", "w") as f:
        json.dump({"_meta": man_meta, **manifest}, f, indent=1)
    print(f"[build] done: built={built} abstain={abst} failed={failed} "
          f"-> {os.path.join(out_dir, 'synthetic_genome_manifest.json')}")


if __name__ == "__main__":
    main()
