#!/usr/bin/env python
"""Shared contract module for the 16S hypervariable-region validation pipeline.

Every validation script (S1-S12, render_region_*) imports this module for the
single source of truth on:

  * directory layout + an absolute path for *every* intermediate (``PATHS``),
  * the canonical rank ordering (``RANKS`` / ``SCORED``),
  * the corrected 8-region primer panel with runtime-compiled regexes
    (``load_panel`` / ``revcomp`` / ``iupac_to_regex``),
  * taxon-name normalization (``_norm``, mirroring ``select_references._norm``),
  * lineage resolution through the prFBA taxdump (``lineage_for``, mirroring
    ``edlib_biopython_hits.lineage_resolver()``; nodes + names + merged.dmp; the
    ``PRGR_TAXDUMP_DIR`` environment variable, read at import, names another dump;
    the frozen panel path ``merged=False`` always reads the shipped dump),
  * retired NCBI taxon ids (``current_taxid`` / ``taxid_set``: merged.dmp read
    directly, no taxopy), the id rule of every held-out (self-exclusion) comparison,
  * the in-memory lineage repair of stored hits under retired taxon ids
    (``repair_hit_lineages``, the rule of ``ncbi_taxdump.LineageRepair``), and the
    refusal of an include selection not made by that rule from this dump
    (``selection_repair_refusal``),
  * Wilson confidence intervals (``wilson_ci``),
  * resumability helpers (``done`` / ``ensure_dirs``).

Sole interpreter: ``/home/freiburger/Documents/py_venv/bin/python``.

Nothing here triggers a slow import (taxopy ``TaxDb`` and the region-panel JSON
are loaded lazily on first use), so ``import _common`` is cheap and side-effect
free apart from idempotent ``mkdir`` of the output directories.
"""
from __future__ import annotations

import json
import numbers
import os
import re

# --------------------------------------------------------------------------- #
# Directory constants
# --------------------------------------------------------------------------- #
BASE = "/home/freiburger/Documents/prFBA/region_validation_d100"   # depth-100 exact-tie union tree, the rule the paper uses (read only)
DATA = os.path.join(BASE, "data")
SCRIPTS = os.path.join(BASE, "scripts")
FIGS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "out")   # renders land in manuscript_figures/out

# The corrected, collapsed 8-region panel lives here (V6-V8/V7-V9 mislabel
# fixed, 1100F/1492R collapsed to a single V7-V9 row).
REGION_PANEL_JSON = os.path.join(BASE, "region_panel_final.json")

# prFBA taxdump (taxopy).  Same files used by edlib_biopython_hits.lineage_resolver().
# PRGR_TAXDUMP_DIR (ncbi_taxdump's variable), when set at import, replaces the live
# tree's directory: nodes.dmp, names.dmp and merged.dmp are then THAT directory's three
# files, used as they are (a missing one is an error at first use, never a fallback to
# the live dump).  The paths are module attributes read at call time, so a caller may
# also repoint them; every cache below is keyed by the paths it was read from.
_TAXDUMP_DIR = os.environ.get("PRGR_TAXDUMP_DIR") or "/home/freiburger/Documents/prFBA"
TAXDUMP_NODES = os.path.join(_TAXDUMP_DIR, "nodes.dmp")
TAXDUMP_NAMES = os.path.join(_TAXDUMP_DIR, "names.dmp")
# merged.dmp of the SAME dump (retired taxon id -> current id; 2026-12-28 fix).  Read
# directly by current_taxid() and handed to taxopy by _get_taxdb().
TAXDUMP_MERGED = os.path.join(_TAXDUMP_DIR, "merged.dmp")
# FROZEN PANEL dump: the shipped panels (selection_10k.json, selection_kmeans.json,
# selection_random.json) were drawn from the live tree's nodes.dmp + names.dmp, so the
# frozen panel path (_get_taxdb(merged=False), and select_10k's own TaxDb) always reads
# these two files and NEVER follows PRGR_TAXDUMP_DIR: that variable points the
# merged-aware path above at another dump, and a panel rebuilt (or a clustering mask
# re-derived) from another dump is another panel, with nothing recording which dump drew
# it.  Module attributes read at call time, so a test may repoint them at a fixture dump.
FROZEN_TAXDUMP_NODES = "/home/freiburger/Documents/prFBA/nodes.dmp"
FROZEN_TAXDUMP_NAMES = "/home/freiburger/Documents/prFBA/names.dmp"


class PATHS:
    """Absolute path for every pipeline intermediate.

    All intermediates live under ``DATA`` except the shared PGFam cache, which
    is deliberately the prFBA-wide cache (one namespace for truth and predicted
    gene sets => apples-to-apples recall/precision).  Attributes are plain class
    attributes (no instantiation needed): ``PATHS.selection_json`` etc.
    """

    # --- S1: deterministic 10k selection ---------------------------------- #
    selection_json = os.path.join(DATA, "selection_10k.json")
    selection_manifest = os.path.join(DATA, "selection_10k.manifest.json")
    src16s_fasta = os.path.join(DATA, "src16s_10k.fasta")

    # --- S3/S4: in-silico PCR -> combined amplicons + dedup --------------- #
    combined_fasta = os.path.join(DATA, "combined_amplicons.fasta")
    combined_stats = os.path.join(DATA, "combined_amplicons.stats.json")
    unique_fasta = os.path.join(DATA, "combined_amplicons.unique.fasta")
    amplicon_fanout = os.path.join(DATA, "amplicon_md5_fanout.json")

    # --- S5: GPU alignment pass ------------------------------------------- #
    hits_dir = os.path.join(DATA, "hits")
    hits_json = os.path.join(hits_dir, "asv_top20_alignment_hits.json")

    # --- S6: selection (include-self headline + exclude-self cascade) ----- #
    selection_out = os.path.join(DATA, "selection.json")

    # --- S7: benchmark truth ---------------------------------------------- #
    truth_json = os.path.join(DATA, "benchmark_truth.json")

    # --- S8: PGFam gene-family cache (prFBA-wide; NOT under DATA) ---------- #
    pgfam_cache = "/home/freiburger/Documents/prFBA/bvbrc_cache/genome_gene_families.json"

    # --- S9: taxonomic-accuracy tables ------------------------------------ #
    taxacc_jsonl = os.path.join(DATA, "taxacc_per_record.jsonl")
    concordance_long_csv = os.path.join(DATA, "concordance_long.csv")
    asv_region_concordance_csv = os.path.join(DATA, "asv_region_concordance.csv")
    self_recovery_csv = os.path.join(DATA, "self_recovery.csv")
    confusion_genus_csv = os.path.join(DATA, "confusion_genus.csv")
    ambiguity_csv = os.path.join(DATA, "ambiguity.csv")
    taxacc_summary_json = os.path.join(DATA, "taxacc_region_summary.json")

    # --- S10: gene-capture tables ----------------------------------------- #
    genecap_cells_csv = os.path.join(DATA, "gene_capture_cells.csv")
    gene_capture_long_csv = os.path.join(DATA, "gene_capture_long.csv")
    genecap_summary_json = os.path.join(DATA, "gene_capture_by_region.json")

    # --- S11: region metadata + amplification ----------------------------- #
    region_meta_csv = os.path.join(DATA, "region_meta.csv")
    amplification_by_phylum_csv = os.path.join(DATA, "amplification_by_phylum.csv")


# --------------------------------------------------------------------------- #
# Rank ordering
# --------------------------------------------------------------------------- #
# Selection / lineage-key convention is lower-case 7-rank (matches DESIGN §2).
RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]

# Scored ranks for accuracy: Phylum..Species.  Kingdom/domain is a sanity gate,
# not scored (DESIGN §6).  Capitalized to match lineage_for() dict keys.
SCORED = ["Phylum", "Class", "Order", "Family", "Genus", "Species"]


# --------------------------------------------------------------------------- #
# Figure constants — consistent region ordering + palette + depth ramp
# --------------------------------------------------------------------------- #
# DESIGN §8: every figure shares one REGION_ORDER (short -> long amplicon), one
# REGION_PALETTE (a fixed color per region used *everywhere*), and a DEPTH_RAMP
# (a sequential ramp over the deepest-correct-rank stacked bar).  These are
# derived deterministically from region_panel_final.json (amp_bp) so the order
# is "by amplicon length" without hard-coding a region list.  Loaded lazily.
_FIG_CONST_CACHE: dict = {}


def _build_fig_consts() -> dict:
    """Build (and cache) REGION_ORDER / REGION_PALETTE / DEPTH_RAMP.

    * ``REGION_ORDER`` — region names sorted by published amplicon length
      (``amp_bp``) ascending, tie-broken on name, so the y-axis of every
      heatmap runs short -> long exactly once across the whole figure suite.
    * ``REGION_PALETTE`` — one stable color per region, sampled evenly along
      ``viridis`` in REGION_ORDER, so a region keeps its color in every figure.
    * ``DEPTH_RAMP`` — ordered ``{label: color}`` for the deepest-correct-rank
      stacked bar: a light->dark sequential ramp over Phylum..Species plus a
      neutral grey for the "none / below-phylum" floor.
    """
    if _FIG_CONST_CACHE:
        return _FIG_CONST_CACHE

    import matplotlib.cm as _cm
    import numpy as _np

    with open(REGION_PANEL_JSON) as fh:
        _panel = json.load(fh)
    _regions = _panel["regions"]
    # by amplicon length (short -> long), name as deterministic tiebreak.
    order = [r["name"] for r in sorted(_regions, key=lambda r: (r.get("amp_bp", 0), r["name"]))]
    amp_bp = {r["name"]: r.get("amp_bp") for r in _regions}

    _vir = _cm.get_cmap("viridis")
    n = max(len(order), 1)
    palette = {
        name: _vir(0.0 if n == 1 else i / (n - 1))
        for i, name in enumerate(order)
    }

    # Deepest-correct-rank ramp: "none" (no resolution) -> Species (deepest).
    depth_labels = ["none"] + list(SCORED)
    _ylgnbu = _cm.get_cmap("YlGnBu")
    ramp = {"none": (0.85, 0.85, 0.85, 1.0)}  # neutral grey floor
    for i, lab in enumerate(SCORED):
        ramp[lab] = _ylgnbu(0.25 + 0.7 * (i / max(len(SCORED) - 1, 1)))

    _FIG_CONST_CACHE.update(
        REGION_ORDER=order,
        REGION_AMP_BP=amp_bp,
        REGION_PALETTE=palette,
        DEPTH_LABELS=depth_labels,
        DEPTH_RAMP=ramp,
    )
    return _FIG_CONST_CACHE


def __getattr__(name):
    """Lazily expose REGION_ORDER / REGION_PALETTE / DEPTH_RAMP / DEPTH_LABELS /
    REGION_AMP_BP as module attributes (built from the panel on first access)."""
    if name in ("REGION_ORDER", "REGION_PALETTE", "DEPTH_RAMP", "DEPTH_LABELS", "REGION_AMP_BP"):
        return _build_fig_consts()[name]
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


# --------------------------------------------------------------------------- #
# Directory creation (idempotent)
# --------------------------------------------------------------------------- #
def ensure_dirs() -> None:
    """Create DATA, FIGS and the hits/ subdir; idempotent."""
    for d in (DATA, FIGS, PATHS.hits_dir):
        os.makedirs(d, exist_ok=True)


# Make DATA / FIGS / hits_dir creation idempotent at import time so any importer
# can immediately write its output without a manual mkdir.
ensure_dirs()


# --------------------------------------------------------------------------- #
# Resumability
# --------------------------------------------------------------------------- #
def done(path: str) -> bool:
    """True iff ``path`` exists and is non-empty (a usable checkpoint)."""
    try:
        return os.path.getsize(path) > 0
    except OSError:
        return False


# --------------------------------------------------------------------------- #
# Taxon-name normalization (mirrors select_references._norm)
# --------------------------------------------------------------------------- #
# Strip leading "Candidatus ", "Ca." / "Ca_" and "midas_<letter>_" prefixes,
# then casefold.  Kept byte-identical to select_references._PREFIX so that the
# truth and predicted sides compare under the exact same normalization.
_PREFIX = re.compile(r"^(Candidatus\s+|Ca[._]\s*|midas_[a-z]_)\s*", re.I)


def _norm(s) -> str:
    """Normalize a taxon name for ``==`` comparison (mirror of select_references._norm)."""
    if not s:
        return ""
    return _PREFIX.sub("", str(s).strip()).casefold()


# --------------------------------------------------------------------------- #
# IUPAC primer handling + region panel
# --------------------------------------------------------------------------- #
# Canonical IUPAC degeneracy map.  Mirrors the "iupac" block in
# region_panel_final.json but is defined inline so primer helpers work even if
# the JSON is loaded lazily / out of order.
IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "AG", "Y": "CT", "S": "GC", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}

# Watson-Crick complement including IUPAC degeneracy codes (for revcomp()).
_COMPLEMENT = {
    "A": "T", "C": "G", "G": "C", "T": "A",
    "R": "Y", "Y": "R", "S": "S", "W": "W", "K": "M", "M": "K",
    "B": "V", "V": "B", "D": "H", "H": "D", "N": "N",
}


def revcomp(seq: str) -> str:
    """Reverse complement of an IUPAC nucleotide string (uppercased)."""
    return "".join(_COMPLEMENT.get(b, "N") for b in reversed(seq.upper()))


def iupac_to_regex(primer: str) -> str:
    """Convert an IUPAC primer string to a regex character-class pattern.

    Each base becomes a bracketed character class of its allowed bases, so the
    pattern matches any concrete sequence the degenerate primer can prime.
    """
    out = []
    for b in primer.upper():
        bases = IUPAC.get(b, b)
        out.append(f"[{bases}]" if len(bases) > 1 else bases)
    return "".join(out)


# Lazy singleton for the parsed/compiled panel.
_PANEL_CACHE = None


def load_panel():
    """Return the 8 regions from ``region_panel_final.json``, regex-compiled.

    Each returned dict carries the original panel fields plus:

      * ``fwd_re``  -- compiled regex for the forward primer on the sense strand.
      * ``rev_revcomp`` -- the reverse-complement of the reverse primer (the
        pattern that appears on the sense strand downstream of the insert).
      * ``rev_re``  -- compiled regex for ``rev_revcomp`` on the sense strand.

    The ``revc`` / runtime patterns are computed here via ``revcomp`` +
    ``iupac_to_regex`` (the JSON's published ``rev`` is 5'->3'; the extractor
    matches its reverse-complement on the sense strand).  Result is cached.
    """
    global _PANEL_CACHE
    if _PANEL_CACHE is not None:
        return _PANEL_CACHE

    with open(REGION_PANEL_JSON) as fh:
        panel = json.load(fh)

    regions = []
    for r in panel["regions"]:
        reg = dict(r)
        rev_rc = revcomp(r["rev"])
        reg["rev_revcomp"] = rev_rc
        reg["fwd_re"] = re.compile(iupac_to_regex(r["fwd"]))
        reg["rev_re"] = re.compile(iupac_to_regex(rev_rc))
        regions.append(reg)

    _PANEL_CACHE = regions
    return _PANEL_CACHE


# --------------------------------------------------------------------------- #
# Retired NCBI taxon ids (merged.dmp)
# --------------------------------------------------------------------------- #
# NCBI retires a taxon id by merging it into another and lists the pair in
# merged.dmp (old id -> current id).  A held-out rule that compares raw ids keeps
# references of the source's own taxon filed under the old id, so every comparison
# of two taxon ids maps BOTH sides through current_taxid() / taxid_set().  They read
# merged.dmp directly (1.9 MB, no taxopy: the E3 gate and the vote gates never load
# the taxdump).  These scripts import the live prFBA tree, so the helper is local
# (not ncbi_taxdump) and IDENTICAL in every region_validation*/scripts/_common.py and
# manuscript_figures/rv/_common.py (tests/test_merged_taxid_heldout.py compares them).

#: the positive marker of the merged.dmp fix (ncbi_taxdump.TAXID_RULE, written out here
#: because these scripts import the live tree; a test asserts the two are equal)
TAXID_RULE = "ncbi-merged-v1"


class MergedDmpMissing(RuntimeError):
    """TAXDUMP_MERGED does not exist.  Deliberately not a FileNotFoundError, and never
    answered with the raw id: that would quietly bring back the raw-id rule."""


# {path: {retired id: current id}}, filled on first use per TAXDUMP_MERGED path.
_MERGED_CACHE: dict = {}


def _require_merged() -> str:
    """TAXDUMP_MERGED, or MergedDmpMissing when it does not exist."""
    path = TAXDUMP_MERGED
    if not os.path.exists(path):
        raise MergedDmpMissing(
            f"no merged.dmp at {path}: retired NCBI taxon ids are mapped to their current "
            f"id through it. Put merged.dmp of the same NCBI dump beside {TAXDUMP_NODES}.")
    return path


def _merged_map() -> dict:
    """``{retired id: current id}`` of TAXDUMP_MERGED, read once per path (lazy).

    A chain (a current id that is itself retired; none in the 2026-06-05 dump) is
    resolved here, so ``current_taxid`` is one lookup; a loop raises ValueError."""
    path = TAXDUMP_MERGED
    got = _MERGED_CACHE.get(path)
    if got is None:
        raw = {}
        with open(_require_merged()) as fh:
            for line in fh:
                f = line.split("\t")
                if len(f) >= 3 and f[0].strip():
                    raw[int(f[0])] = int(f[2])
        got = {}
        for old, new in raw.items():
            seen = {old}
            while new in raw:
                if new in seen:
                    raise ValueError(f"{path}: merged.dmp loops through taxon id {new}")
                seen.add(new)
                new = raw[new]
            got[old] = new
        _MERGED_CACHE[path] = got
    return got


def _as_taxid(taxon_id):
    """An int taxon id, or None: the rule of ncbi_taxdump.as_taxid, kept in lockstep with
    it.  None and bools are None; an integral float (562.0 or np.float64(562.0), as a
    pandas int column with NaN holds ids) is that integer, while NaN, inf and 562.5 are
    None; anything else is ``int(str(x).strip())``, or None when that fails."""
    if taxon_id is None or isinstance(taxon_id, bool):
        return None
    if isinstance(taxon_id, numbers.Real) and not isinstance(taxon_id, numbers.Integral):
        f = float(taxon_id)
        return int(f) if f.is_integer() else None
    try:
        return int(str(taxon_id).strip())
    except (TypeError, ValueError):
        return None


def current_taxid(taxon_id):
    """The current NCBI id (int) of ``taxon_id``: its merged.dmp target when it is a
    retired id, else itself.  The id is read by ``_as_taxid`` (an int, a numeric str or
    an integral float); None, a bool or anything that is not an integer gives None
    (never a match)."""
    t = taxon_id if type(taxon_id) is int else _as_taxid(taxon_id)
    if t is None:
        return None
    return _merged_map().get(t, t)


def taxid_set(taxon_ids) -> frozenset:
    """The current ids of one taxon id (int, str or integral float), of None (empty) or
    of an iterable of ids, as a frozenset; ids that are not integers are dropped.  The
    source side of a held-out comparison, which callers pass as one id or as a set of
    ids."""
    if taxon_ids is None:
        return frozenset()
    if isinstance(taxon_ids, (str, bytes)) or not hasattr(taxon_ids, "__iter__"):
        taxon_ids = (taxon_ids,)
    return frozenset(t for t in map(current_taxid, taxon_ids) if t is not None)


# --------------------------------------------------------------------------- #
# Lineage resolution (mirrors edlib_biopython_hits.lineage_resolver())
# --------------------------------------------------------------------------- #
# Lazy TaxDb singletons + per-taxon lineage caches (taxopy is slow to construct).
# The default (merged=True) loads merged.dmp; merged=False is the frozen panel path.
# Each singleton is held with the taxdump paths it was loaded from, and each lineage
# cache is keyed by those paths, so a caller (or test) that repoints TAXDUMP_* (or, for
# the frozen path, FROZEN_TAXDUMP_*) gets a TaxDb and lineages of the new files, never
# the old ones (one TaxDb is held per setting: a new path replaces the old load).
_TAXDB = None                    # (paths, TaxDb): nodes + names + merged.dmp
_LIN_CACHE: dict = {}            # {paths: {taxon_id: lineage}}
_TAXDB_NO_MERGED = None          # (paths, TaxDb): FROZEN_TAXDUMP_* nodes + names (frozen panels)
_LIN_CACHE_NO_MERGED: dict = {}  # {paths: {taxon_id: lineage}}
# Keys returned by lineage_for() — capitalized, Kingdom-first (7 ranks).
_LINEAGE_KEYS = ["Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"]


def _taxdump_key(merged: bool = True) -> tuple:
    """The taxdump paths a TaxDb / lineage of this ``merged`` setting is read from:
    TAXDUMP_NODES / NAMES / MERGED (PRGR_TAXDUMP_DIR) for ``merged=True``, the shipped
    FROZEN_TAXDUMP_NODES / NAMES for the frozen panel path ``merged=False``."""
    if merged:
        return (TAXDUMP_NODES, TAXDUMP_NAMES, TAXDUMP_MERGED)
    return (FROZEN_TAXDUMP_NODES, FROZEN_TAXDUMP_NAMES)


def _get_taxdb(merged: bool = True):
    """Build the taxopy TaxDb once per taxdump paths (lazy singleton) from the prFBA taxdump.

    ``merged=True`` (the default): nodes + names + merged.dmp, so a retired taxon id
    resolves to its current id's names, rank and parent (taxopy keeps the OLD id as
    its own lineage[0], so anything keyed by a taxid still maps it with
    ``current_taxid``).  A missing merged.dmp raises MergedDmpMissing.

    ``merged=False``: nodes + names only, of the shipped dump the panels were drawn
    with (FROZEN_TAXDUMP_NODES / NAMES, the live tree's files whatever PRGR_TAXDUMP_DIR
    says).  ONLY the frozen panel builders use it (kmeans_panel/select_kmeans.py,
    random_panel/select_random.py, and two_panel/figdata_space.py and knn_density.py,
    which re-derive the k-means clustering mask and assert its recorded size): with
    merged.dmp, taxa filed under retired ids become admissible, and with another dump
    other taxa, so a rerun would draw a different panel.  A separate singleton, never
    mixed with the default.

    Both are rebuilt when their paths (``_taxdump_key``) name other files than the held
    TaxDb was loaded from.
    """
    global _TAXDB, _TAXDB_NO_MERGED
    key = _taxdump_key(merged)
    if not merged:
        if _TAXDB_NO_MERGED is None or _TAXDB_NO_MERGED[0] != key:
            import taxopy

            _TAXDB_NO_MERGED = None
            _TAXDB_NO_MERGED = (key, taxopy.TaxDb(nodes_dmp=key[0], names_dmp=key[1]))
        return _TAXDB_NO_MERGED[1]
    if _TAXDB is None or _TAXDB[0] != key:
        import taxopy

        merged_dmp = _require_merged()
        _TAXDB = None
        _TAXDB = (key, taxopy.TaxDb(nodes_dmp=key[0], names_dmp=key[1], merged_dmp=merged_dmp))
    return _TAXDB[1]


def lineage_for(taxon_id, merged: bool = True) -> dict:
    """Resolve a taxon id to ``{Kingdom,Phylum,Class,Order,Family,Genus,Species}``.

    Mirrors ``edlib_biopython_hits.lineage_resolver()``:
      * ``Kingdom = superkingdom or kingdom or domain`` (modern NCBI yields
        e.g. 'Pseudomonadati' for bacteria — fine, both truth and predicted
        sides go through this same function).
      * ``None`` taxon id -> all-None lineage.
      * a taxon taxopy does not know (e.g. a deleted id) -> all-None lineage
        (logged-as-None, not raised).  A missing taxdump file raises (it is loaded
        outside that guard), so it can never pass as all-None lineages.
      * a retired id gets its current id's lineage (merged.dmp); ``merged=False``
        is the frozen panel path (``_get_taxdb``), where a retired id is all-None.

    Module-level cache keyed by ``taxon_id`` (one per ``merged`` setting and per
    taxdump paths).
    """
    if taxon_id is None:
        return {k: None for k in _LINEAGE_KEYS}
    cache = (_LIN_CACHE if merged else _LIN_CACHE_NO_MERGED).setdefault(_taxdump_key(merged), {})
    if taxon_id in cache:
        return cache[taxon_id]

    import taxopy

    taxdb = _get_taxdb(merged)
    try:
        rd = taxopy.Taxon(int(taxon_id), taxdb).rank_name_dictionary
        lin = {
            "Kingdom": rd.get("superkingdom") or rd.get("kingdom") or rd.get("domain"),
            "Phylum": rd.get("phylum"),
            "Class": rd.get("class"),
            "Order": rd.get("order"),
            "Family": rd.get("family"),
            "Genus": rd.get("genus"),
            "Species": rd.get("species"),
        }
    except Exception:
        lin = {k: None for k in _LINEAGE_KEYS}

    cache[taxon_id] = lin
    return lin


# --------------------------------------------------------------------------- #
# Hit lineages under retired taxon ids (the rule of ncbi_taxdump.LineageRepair)
# --------------------------------------------------------------------------- #
# Until the merged.dmp fix the aligner read nodes.dmp + names.dmp only, so a stored hit
# whose taxon id NCBI had retired carries an EMPTY lineage (one species counts twice in
# a re-selection's species dedup, and its anchor has no ranks).  The include selection
# (select_references CLI) repairs those lineages in memory with ncbi_taxdump.LineageRepair
# and stamps the repair in its _meta.lineage_repair; every scorer here repairs the hits it
# re-selects from with the same rule, right after loading them, and every scorer that
# reads the include selection refuses one without that stamp or stamped with another dump
# (selection_repair_refusal), so include and exclude follow one lineage rule from one
# dump.  Self-contained (these scripts import the live tree), and
# IDENTICAL in every copy; tests/test_merged_taxid_heldout.py checks it against
# ncbi_taxdump.LineageRepair on the mini dump.
REPAIR_RULE = (
    "_common.repair_hit_lineages (the rule of ncbi_taxdump.LineageRepair): a stored hit whose "
    "taxon id (taxon_id, else the genome-id prefix) is a retired id in merged.dmp and whose "
    "lineage is empty gets the lineage of its current id (_common.lineage_for, the alignment's "
    "format); taxon_id is kept; every other hit and record is left as stored")
_HIT_LIST = re.compile(r"^top\d+$")


def _lineage_is_empty(lin) -> bool:
    """ncbi_taxdump.is_empty_lineage: missing, None, {} or every rank falsy."""
    return not lin or not any(lin.values())


def _hit_taxid(h):
    """A hit's NCBI taxid as ncbi_taxdump.hit_taxid: ``taxon_id``, else the genome-id prefix."""
    t = _as_taxid(h.get("taxon_id"))
    if t is None and h.get("genome_id") is not None:
        t = _as_taxid(str(h.get("genome_id")).split(".")[0])
    return t


def repair_record_lineages(rec):
    """``(record, n_hits_repaired)`` of one stored hit record (copy-on-write).

    In every hit list of the record (keys ``top<N>``), a hit whose lineage is empty and
    whose taxid (``_hit_taxid``) is a retired id in merged.dmp gets ``lineage_for`` of its
    current id, as a copy of the hit (``taxon_id`` is kept).  A hit whose current id does
    not resolve either (a deleted target) keeps its empty lineage.  With nothing to repair
    the SAME record object is returned; otherwise a copy whose repaired lists are copies,
    so the input is never modified.  merged.dmp is read at the first empty-lineage hit
    with a taxid, the TaxDb only at the first retired one."""
    if not isinstance(rec, dict):
        return rec, 0
    merged, out, n = None, None, 0
    for lk, hits in rec.items():
        if not (_HIT_LIST.match(lk) and isinstance(hits, list)):
            continue
        new = None
        for i, h in enumerate(hits):
            if not isinstance(h, dict) or not _lineage_is_empty(h.get("lineage")):
                continue
            t = _hit_taxid(h)
            if t is None:
                continue
            if merged is None:
                merged = _merged_map()
            if t not in merged:
                continue
            lin = lineage_for(merged[t])
            if _lineage_is_empty(lin):
                continue
            if new is None:
                new = list(hits)
            new[i] = {**h, "lineage": dict(lin)}
            n += 1
        if new is not None:
            if out is None:
                out = dict(rec)
            out[lk] = new
    return (rec if out is None else out), n


def repair_hit_lineages(records) -> int:
    """Repair a ``{key: hit record}`` map in place (``repair_record_lineages`` per record:
    a repaired record is REPLACED by its copy, no record object is modified) and return
    the number of hits repaired.  Values that are not dicts (a ``_meta`` header) are left
    as they are.  Call it right after the hits are loaded, before any selection reads them."""
    fixed, n = {}, 0
    for key, rec in records.items():
        new, k = repair_record_lineages(rec)
        if k:
            fixed[key] = new
            n += k
    records.update(fixed)
    return n


def _file_stamp(path) -> dict:
    """ncbi_taxdump.file_stamp: {path, size, mtime_ns} (os.stat follows a symlink)."""
    st = os.stat(path)
    return {"path": path, "size": st.st_size, "mtime_ns": st.st_mtime_ns}


def _taxdump_stamp() -> dict:
    """ncbi_taxdump.taxdump_stamp of TAXDUMP_NODES / NAMES / MERGED: the three files'
    ``_file_stamp`` and the marker.  A missing merged.dmp is MergedDmpMissing, a missing
    nodes.dmp or names.dmp FileNotFoundError."""
    return {"nodes": _file_stamp(TAXDUMP_NODES), "names": _file_stamp(TAXDUMP_NAMES),
            "merged": _file_stamp(_require_merged()), "taxid_rule": TAXID_RULE}


def lineage_repair_report(n_hits_repaired: int) -> dict:
    """The ``_meta.lineage_repair`` record of a selection made here from hits repaired by
    ``repair_hit_lineages`` (build_variant_selection): the rule, the merged.dmp fix's
    marker and the taxdump stamp of ncbi_taxdump.taxdump_stamp's form."""
    return {"rule": REPAIR_RULE, "taxid_rule": TAXID_RULE, "taxdump": _taxdump_stamp(),
            "n_hits_repaired": int(n_hits_repaired)}


def lineage_repair_is_current(report) -> bool:
    """True when a selection's ``_meta.lineage_repair`` comes from the merged.dmp fix: the
    rule of ncbi_taxdump.repair_is_current (its taxid_rule is TAXID_RULE and its taxdump
    stamp carries the marker and a merged.dmp)."""
    tx = report.get("taxdump") if isinstance(report, dict) else None
    return (isinstance(report, dict) and report.get("taxid_rule") == TAXID_RULE
            and isinstance(tx, dict) and tx.get("taxid_rule") == TAXID_RULE
            and bool(tx.get("merged")))


_DUMP_FILES = ("nodes", "names", "merged")


def _same_dump(a, b) -> bool:
    """ncbi_taxdump.same_dump, kept in lockstep with it: whether two taxdump stamps name
    the same three files' content.  A file recorded as a dict on both sides matches by
    (size, mtime_ns) of the file a symlink points to (the path is where it was read, not
    what it is); a file recorded as a bare path (no size) only matches an equal value."""
    for k in _DUMP_FILES:
        x, y = (a or {}).get(k), (b or {}).get(k)
        if isinstance(x, dict) and isinstance(y, dict):
            if (x.get("size"), x.get("mtime_ns")) != (y.get("size"), y.get("mtime_ns")):
                return False
        elif x != y:
            return False
    return True


def _dump_text(stamp) -> str:
    """One line naming a taxdump stamp's three files (path, size, mtime_ns), for a message."""
    parts = []
    for k in _DUMP_FILES:
        x = (stamp or {}).get(k) if isinstance(stamp, dict) else None
        parts.append(f"{k} {x.get('path')} (size {x.get('size')}, mtime_ns {x.get('mtime_ns')})"
                     if isinstance(x, dict) else f"{k} {x!r}")
    return "; ".join(parts)


def selection_repair_refusal(meta, path, who):
    """None when an include selection may be scored here, else the refusal text (it ends
    "Nothing was written.").  ``meta`` is the selection's ``_meta`` header, ``path`` its
    file and ``who`` the calling script's log tag (both only for the message).

    Two conditions, checked in this order:

    * ``meta["lineage_repair"]`` comes from the merged.dmp fix (``lineage_repair_is_current``:
      select_references since the fix, or build_variant_selection).  A selection from
      before it was made from hits under retired taxon ids with EMPTY lineages (one species
      counted twice, an anchor without ranks), while the scorers here read hits and taxon
      ids by the merged.dmp rule (``repair_hit_lineages``, ``current_taxid``): include and
      exclude would be scored under two lineage rules.
    * its taxdump stamp names the dump this module reads: the (size, mtime_ns) of its
      nodes.dmp, names.dmp and merged.dmp equal os.stat of TAXDUMP_NODES / NAMES / MERGED
      (``_same_dump``, the rule of ncbi_taxdump.same_dump; os.stat follows a symlink, so a
      linked copy of the same files matches).  Otherwise include was repaired from one dump
      and the hits here from another.

    The second check stats this module's three dump files (a missing merged.dmp is
    MergedDmpMissing, a missing nodes.dmp or names.dmp FileNotFoundError: explicit errors,
    raised before the caller writes anything); nothing else is read."""
    rep = meta.get("lineage_repair") if isinstance(meta, dict) else None
    if not lineage_repair_is_current(rep):
        how = ("has no _meta.lineage_repair" if rep is None else
               f"has a _meta.lineage_repair without taxid_rule {TAXID_RULE!r} and a merged.dmp stamp")
        return (f"[{who}] refusing {path}: it {how}, so it was selected from hits whose retired "
                f"NCBI taxon ids kept empty lineages (before the merged.dmp fix), while this script "
                f"reads hits and taxon ids by the merged.dmp rule (_common.repair_hit_lineages, "
                f"current_taxid): two lineage rules in one score. Re-make it first "
                f"(select_references, or build_variant_selection for a variant selection). "
                f"Nothing was written.")
    here = _taxdump_stamp()
    if not _same_dump(rep["taxdump"], here):
        return (f"[{who}] refusing {path}: its hit lineages were repaired from the NCBI dump "
                f"[{_dump_text(rep['taxdump'])}], but this script repairs hits and maps taxon ids "
                f"from [{_dump_text(here)}]: include and exclude would follow two dumps. Re-make "
                f"the selection from this dump, or run this script with PRGR_TAXDUMP_DIR naming "
                f"the selection's dump. Nothing was written.")
    return None


# --------------------------------------------------------------------------- #
# Uncertainty: Wilson confidence interval
# --------------------------------------------------------------------------- #
def wilson_ci(k: int, n: int, conf: float = 0.95):
    """Wilson 95% CI for a binomial proportion ``k/n`` via statsmodels.

    Returns ``(lo, hi)``.  For ``n == 0`` returns ``(0.0, 1.0)`` (no information)
    so callers never divide by zero.
    """
    if n <= 0:
        return (0.0, 1.0)
    from statsmodels.stats.proportion import proportion_confint

    lo, hi = proportion_confint(k, n, alpha=1.0 - conf, method="wilson")
    return (float(lo), float(hi))


__all__ = [
    "BASE", "DATA", "SCRIPTS", "FIGS", "REGION_PANEL_JSON",
    "TAXDUMP_NODES", "TAXDUMP_NAMES", "TAXDUMP_MERGED", "FROZEN_TAXDUMP_NODES",
    "FROZEN_TAXDUMP_NAMES", "PATHS",
    "RANKS", "SCORED",
    "ensure_dirs", "done",
    "_norm", "IUPAC", "revcomp", "iupac_to_regex", "load_panel",
    "lineage_for", "current_taxid", "taxid_set", "MergedDmpMissing", "TAXID_RULE",
    "repair_record_lineages", "repair_hit_lineages", "lineage_repair_report",
    "lineage_repair_is_current", "selection_repair_refusal", "wilson_ci",
    "REGION_ORDER", "REGION_AMP_BP", "REGION_PALETTE", "DEPTH_LABELS", "DEPTH_RAMP",
]
