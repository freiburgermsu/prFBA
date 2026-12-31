#!/usr/bin/env python
"""
select_references.py — choose a representative HANDFUL of BV-BRC reference genomes per
16S ASV from its top-20 Smith-Waterman hits, and emit a JSON audit that justifies every
inclusion/exclusion decision.

This is the stage between the alignment hits (`asv_top20_alignment_hits.json`, produced by
align_hits.py / edlib_biopython_hits.py / gpusw) and the synthetic-genome merge
(`bvbrc_to_kbase_genome.py create_synthetic_genome --genomes ...`): the selected
genome_ids are exactly what feed `--genomes`.

DEFAULT SELECTION STANDARD (since the 1e4 self-recovery analysis, see
`region_validation/SELF_RECOVERY_ANALYSIS.md`): the **exact-tie de-duplicated union** —
keep every reference whose identity EQUALS the best (after the reliability + family floor),
and de-duplicate by BV-BRC species taxonomy so a densely-sequenced species contributes one
representative. This removes the selection-order stochasticity (the source organism is
recovered whenever it is a best-identity hit) without the precision cost of a wider window,
because exact ties are indistinguishable over the amplicon. Configured by `select_all`
(default True) + the `select_all_*` knobs. Two opt-in pathways extend it:
  * GUARDED  (--guarded):  add the family-coherence firewall + contamination budget + cap.
  * GRADUATED (--select-mode graduated): keep the exact ties and admit a within-window
                          (default 0.005) extension only through those guards.

The LEGACY ordered reducer pipeline (--select-mode legacy / select_all=False) — whose ORDER
is the load-bearing design choice — remains available:

  0  reliability gate     coverage + |SW-edlib| agreement   (drop partial/chimeric)
  1  family floor + tier  best identity vs 16S rank thresholds (abstain below family)
  2  identity band        relative tie-cloud, on IDENTITY not score
  3  family-consensus     drop taxonomically-inconsistent hits (incl. blank-family rule)  <-- before dedup
  4  genome_id dedup      collapse multi-copy 16S operons (best copy)
  5  species dedup        <=1 representative per species
  6  identity-decay rank  order remaining candidates by a decayed representativeness score
  7  marginal-gain stop   greedily add a genome only while it adds enough NOVEL genes and
                          stays within a contamination budget (the data-driven cap)
  8  provenance tagging   anchor vs congener, core vs accessory, confidence per genome

Legacy strategies (1-4 from the design discussion):
  (1) marginal pangenome-gain stopping rule           -> stage 7
  (2) identity-decay weighting                         -> stage 6/7 representativeness
  (3) core/accessory provenance tagging                -> stage 8 + per-gene map helper
  (4) tighter blank-family ("uncultured" lineage) rule -> stage 3

Gene-level strategies (1 & 3) need each genome's gene set. Provide a `gene_provider`
(genome_id -> set of orthologous gene ids, e.g. BV-BRC PGFam/PLFam) for exact novelty;
without one, a taxonomy+identity NOVELTY ESTIMATOR is used and every record is tagged
`gene_data: "estimated"` so the provenance stays honest. See `bvbrc_gene_provider` (the
shipped PGFam provider, the default) and `function_gene_provider` (the same selection keyed on
RAST FUNCTION STRINGS -- key 'role' or 'string' -- so genomes outside BV-BRC can take part;
opt-in, `--gene-provider functions`).

    python select_references.py \
        --hits  /home/freiburger/Documents/EmilyKin/bvbrc_alignment_hits/asv_top20_alignment_hits.json \
        --out   /home/freiburger/Documents/EmilyKin/bvbrc_alignment_hits/asv_reference_selection.json

Interpreter: ~/Documents/py_venv/bin/python
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
import time
from collections import Counter

# --------------------------------------------------------------------------- knobs
DEFAULT_KNOBS = dict(
    # stage 0 reliability
    cov_min=0.90,            # min aligned_len/asv_len
    swed_max=0.02,           # max |SW identity - edlib identity|
    # stage 1 tiers (16S rank thresholds, Yarza 2014 / Stackebrandt)
    t_species=0.987, t_genus=0.945, t_family=0.865,
    family_floor=0.865,      # below this -> abstain (no genome-level model)
    # stage 2 band
    band=0.005,              # keep hits within this identity of the best
    # stage 3 consensus
    consensus_rank="Family", # genus is blank for ~59% of hits; family is stable
    override_margin=0.03,    # an off-consensus hit may override only if this much better AND in MiDAS
    blank_family_tol=0.001,  # keep a blank-family hit only if within this id of a named consensus hit
    # stage 6 representativeness (rep score weights + identity-decay)
    w_id=0.55, w_score=0.30, w_cov=0.15,
    uncult_factor=0.98,      # gentle sub-tie nudge away from uncultured (NOT a gate)
    decay_tau=0.01,          # identity-decay length scale (1% identity) for weighting
    # stage 7 marginal-gain stopping rule + contamination budget (the data-driven cap)
    novel_min=0.15,          # add a genome only if it contributes >= this fraction of NEW genes
    max_low_conf=1,          # at most this many uncultured/MAG genomes in the handful
    hard_cap=6,              # absolute safety ceiling across all tiers
    # confidence-aware ceilings: the marginal-gain rule is primary, but the LESS certain the
    # ASV's identity, the tighter the speculative-breadth bound (a 90% family-level ASV must
    # not accrue 6 genomes' worth of guessed metabolism).
    cap_species=2, cap_genus=5, cap_family=2,
    contam_species=0.25, contam_genus=0.40, contam_family=0.20,  # off-target gene budget / anchor, by tier
    # novelty ESTIMATOR (used only when no gene_provider): fraction of genes SHARED by rank
    ov_species=0.90, ov_genus=0.75, ov_family=0.55, ov_other=0.45,
    accum_decay=0.12,        # each prior inclusion lowers a new genome's estimated novelty
    default_gene_count=3000, # assumed CDS count when unknown (BV-BRC num_cdss can fill this)
    # ---- union ("include-all") mode = THE DEFAULT SELECTION STANDARD ------------
    # Investigation of the 1e4 self-recovery benchmark showed the source organism
    # is lost not by a single tie-break but by the ORDER-DEPENDENT reducers
    # (marginal_gain 59%, family_consensus 18%, tier_cap 11%, species_dedup 3%).
    # The DEFAULT is therefore a UNION of the exact-identity-tied references,
    # de-duplicated by BV-BRC species taxonomy: keep every reference whose identity
    # EQUALS the best (select_all_window=0.0), one representative per BV-BRC species
    # (select_all_species_dedup=True), still gated by the reliability + family floor.
    # This removes selection-order stochasticity (self-recovery 82.9->95-99%) while
    # keeping gene-capture precision/F1 at baseline (exact ties are indistinguishable
    # over the amplicon). The legacy ordered 8-stage reducer is reachable via
    # select_all=False. The guarded filters below are an OPTIONAL pathway (off by
    # default); a graduated pathway (window>0 + select_all_unconditional_window=0.0)
    # keeps the exact ties and admits the near-tie extension only through the guards.
    select_all=True,         # union mode is the default; set False for the legacy reducer pipeline
    select_all_window=0.0,   # identity window below the best to union (0.0 = exact-identity ties only;
                             #   0.005 = also near-ties; >=1.0 = every reliable hit to the family floor)
    select_all_species_dedup=True,  # <=1 representative per BV-BRC species (taxonomy, NOT identity)
    select_all_unconditional_window=-1.0,  # graduated pathway: members within this identity of the best
                             #   bypass the guards (<0 = no protection; 0.0 = protect exact ties, guard the
                             #   near-tie extension only)
    select_all_cap=0,        # 0 = no cap (keep all exact ties); else max genomes (optional ceiling)
    select_all_coherence=False,  # OPTIONAL guard: drop members whose family != anchor family & not in MiDAS
    select_all_contam=False,     # OPTIONAL guard: retain the (1-identity) off-target gene budget per tier
)

# what counts as an unculturable / unusable "organism" name (lineage often blank)
_UNCULT = re.compile(r"uncultured|metagenome|environmental sample|unidentified|unclassified|^\s*$", re.I)
# taxon-name prefixes to strip before any lineage/MiDAS comparison
_PREFIX = re.compile(r"^(Candidatus\s+|Ca[._]\s*|midas_[a-z]_)\s*", re.I)
# a real binomial "Genus species" (not 'sp.' / 'bacterium')
_BINOMIAL = re.compile(r"^[A-Z][a-z]+ [a-z]{3,}$")
# MAG / metagenome-bin organism signals
_MAG = re.compile(r"\b(MAG|metagenome|bin[_.\s-]?\d|UBA\d|SRR\d|sludge|enrichment)\b", re.I)


# --------------------------------------------------------------------------- helpers
def _norm(s) -> str:
    if not s:
        return ""
    return _PREFIX.sub("", str(s).strip()).casefold()


def _is_uncult(org) -> bool:
    return bool(_UNCULT.search(org or ""))


def _is_mag(genome_id, org) -> bool:
    # numeric "taxid.assembly" => an isolate/RefSeq assembly; non-numeric prefix => bin/MAG
    gid = str(genome_id)
    if not re.match(r"^\d+\.\d+$", gid):
        return True
    return bool(_MAG.search(org or ""))


def _midas_set(m) -> set:
    return {_norm(t) for t in (m or "").split()}


def _tier(bi, k) -> str:
    if bi >= k["t_species"]:
        return "species"
    if bi >= k["t_genus"]:
        return "genus"
    if bi >= k["t_family"]:
        return "family"
    return "below"


def _rep_score(h, asv_len, k) -> float:
    cov = min(1.0, h["aligned_len"] / asv_len)
    nscore = h["align_score"] / (2 * asv_len)
    s = k["w_id"] * h["identity"] + k["w_score"] * nscore + k["w_cov"] * cov
    if _is_uncult(h.get("organism")):
        s *= k["uncult_factor"]
    return s


def _weighted_rep(h, best_id, asv_len, k) -> float:
    """rep score with identity-decay relative to the ASV's best hit (strategy 2)."""
    import math

    decay = math.exp(-(best_id - h["identity"]) / max(k["decay_tau"], 1e-9))
    return _rep_score(h, asv_len, k) * decay


def _confidence(rec, cons, midas) -> str:
    if rec["uncultured"] or not _norm(rec["family"]):
        return "low"
    fam_ok = (cons is None) or (_norm(rec["family"]) == cons) or (_norm(rec["family"]) in midas)
    sp = (rec["species"] or "").strip()
    named = bool(_BINOMIAL.match(sp)) and "bacterium" not in sp.lower()
    if named and fam_ok:
        return "high"
    if fam_ok:
        return "medium"
    return "low"


def _unnamed(sp) -> bool:
    """A strain with no real species epithet ('Genus sp. XYZ' / '... bacterium' / blank)."""
    s = (sp or "").lower()
    return (not s) or ("sp." in s) or ("bacterium" in s)


def _estimate_novelty(rec, selected, k) -> float:
    """Estimated fraction of NEW genes a candidate adds vs the already-selected set,
    from the closest taxonomic relationship + an accumulation decay. Placeholder for an
    exact gene-set Jaccard; only used when no gene_provider is supplied."""
    cf, cg, cs = _norm(rec["family"]), _norm(rec["genus"]), _norm(rec["species"])
    cun = _unnamed(rec["species"])
    best_overlap = 0.0
    for r in selected:
        if cs and cs == _norm(r["species"]):
            ov = k["ov_species"]
        elif cg and cg == _norm(r["genus"]):
            # two UNNAMED strains of the same genus are likely conspecific (near-identical
            # gene content) -> treat as species-level overlap so they don't both get in
            ov = k["ov_species"] if (cun and _unnamed(r["species"])) else k["ov_genus"]
        elif cf and cf == _norm(r["family"]):
            ov = k["ov_family"]
        else:
            ov = k["ov_other"]
        best_overlap = max(best_overlap, ov)
    return (1.0 - best_overlap) * max(0.0, 1.0 - k["accum_decay"] * len(selected))


#: {retired NCBI taxid: current taxid} for the union species-dedup fallback key, loaded at the
#: first use (None = not loaded yet; {} = no dump on this machine and PRGR_TAXDUMP_DIR unset)
_DEDUP_MERGED = None


def _dedup_taxon(taxon_id):
    """The taxon id of the union species-dedup fallback key ('taxon:<id>', used when a hit's
    stored Species is blank): the CURRENT NCBI id when `taxon_id` is a retired one (merged.dmp,
    ncbi_taxdump.current_taxid), so a genome filed under a retired id and one under its current
    id share the key; any other value exactly as given (so every key of a non-retired id, and of
    a value that is not an integer, is what it always was).

    merged.dmp (1.9 MB) is read once per process, at the first blank-Species hit with a taxon
    id, from ncbi_taxdump.taxdump_paths(). Where that finds no dump:
      * PRGR_TAXDUMP_DIR set: the directory it names is explicit (taxdump_paths: its files are
        used or the call fails), so a wrong setting is a misconfiguration, not an absent dump:
        ncbi_taxdump.TaxdumpNotFound propagates and nothing is cached (a later call with a
        corrected setting reads that dump).
      * PRGR_TAXDUMP_DIR unset (neither this tree nor the live checkout holds a dump): the raw
        id is kept, so the selection still runs where the dump is absent, and that is said ONCE
        per process on stderr. Hits read through the hit loaders were repaired with the dump
        already (a retired id at or below species rank then has a Species and never reaches this
        key), so only a direct caller with unrepaired hits keeps the old key there.
    A dump without merged.dmp (MergedDmpMissing) is an error and propagates."""
    global _DEDUP_MERGED
    import ncbi_taxdump as NT
    if _DEDUP_MERGED is None:
        try:
            _DEDUP_MERGED = NT.load_merged()
        except NT.TaxdumpNotFound as exc:
            if os.environ.get("PRGR_TAXDUMP_DIR"):
                raise
            _DEDUP_MERGED = {}
            print(f"[selection] no NCBI taxdump on this machine ({exc}): the union's species-dedup "
                  f"key of a hit with a blank Species keeps its raw taxon id, so a genome filed "
                  f"under a retired NCBI id is not grouped with its current id's genomes",
                  file=sys.stderr)
    t = NT.as_taxid(taxon_id)
    if t is None or t not in _DEDUP_MERGED:
        return taxon_id
    return NT.current_taxid(t, _DEDUP_MERGED)


def _dedup_merged_from(path):
    """Make _dedup_taxon map retired ids through `path`: the merged.dmp the run's hits were
    repaired from (select_references.main), so one run never maps ids through two dumps (the
    default dump and --domain-taxdump's). merged.dmp is then already read (cached)."""
    global _DEDUP_MERGED
    import ncbi_taxdump as NT
    _DEDUP_MERGED = NT.load_merged(path)


# ----------------------------------------------------------------- domain filter (2026-12-24)
# Some BV-BRC genomes carry a contaminating 16S gene of another organism, so ONE wrong
# genome with a near-perfect match can outweigh dozens of true relatives: it becomes the
# best-identity tie and, in the union, the anchor -- and the whole metabolic draft is then
# built from the wrong domain (the codiffusion donor audit found archaeal references and
# donors under bacterial members, and the reverse). The rule Andrew adopted on 2026-12-24:
#
#   For each query take its hit list, count the DISTINCT SPECIES of its bacterial hits and
#   of its archaeal hits (one count per species, unweighted -- however many genomes or 16S
#   copies that species contributes), take the domain with MORE species as the query's
#   domain, and drop the hits of the OTHER domain BEFORE selection, vote, pricing and
#   abstention.
#
# The domain and the species of a hit come from the NCBI taxdump by the genome's taxid (the
# hit's `taxon_id`, which is its genome_id's prefix) -- nodes.dmp + names.dmp + merged.dmp of
# ONE dump (ncbi_taxdump.taxdump_paths / load_taxdb), the source every PrGR lineage comes from
# since the merged.dmp fix (2026-12-28). A taxid NCBI retired (merged into another; merged.dmp)
# is first mapped to its current id (ncbi_taxdump.current_taxid_in), so it counts in its current
# id's domain and as its current id's species: a genome filed under the retired id and one under
# the current id of the same species are ONE species. Until that fix merged.dmp was not read and
# a retired taxid counted in neither domain (as hits_unknown_taxid).
#
# The four cases the majority rule does not decide, each explicit, counted in `report()` and
# stamped in the audit and the manifest (never a silent fallback):
#   tie            equal species counts (1 vs 1 included): no domain is better supported, so
#                  NOTHING is dropped and the query is counted as `decision_tie`. A single
#                  cross-domain hit can only be dropped by a strict majority of species.
#   unresolved     no bacterial and no archaeal hit at all (every hit of a third domain, or
#                  no taxid the dump knows): nothing is dropped (`decision_unresolved`).
#   no_hits        the query came in with an empty hit list: nothing to filter, no domain
#                  (`decision_no_hits`); the selection abstains as it always did.
#   other domain   a hit whose domain is neither Bacteria nor Archaea (Eukaryota, Viruses), whose
#                  taxid the dump holds outside every domain ('metagenome', 256318) or whose taxid
#                  the dump does not hold at all (in neither nodes.dmp nor merged.dmp: a deleted
#                  taxon, delnodes.dmp, which is not read; a RETIRED taxid is held, through its
#                  current id) is counted in NEITHER species count and
#                  is NEVER dropped (it is not "the other domain" of the rule, and dropping it
#                  would be a second, undecided rule); counted as hits_other_domain /
#                  hits_unknown_taxid.
# DOMAIN_FILTER_RULE (stamped into domain maps, audits, manifests and, as the current constant,
# into the KBase upload provenance) is deliberately unchanged by the merged.dmp fix: its words
# ("a taxid the dump does not hold") stay true, and a changed text would be stamped into
# re-uploads of builds selected before the fix. Whether retired ids were mapped is recorded per
# run in the taxonomy stamp (TaxdumpDomains.stamp: taxid_rule, the merged.dmp file stamp).
# "Very few species" is not a special case: a 2-vs-1 list is a majority and filters, a 1-vs-1
# list is a tie and does not. There is no minimum species count and no margin, because the
# contamination the rule targets is exactly the one-genome minority.
DOMAIN_FILTERS = ("none", "species")
DOMAIN_FILTER_DEFAULT = "none"
TARGET_DOMAINS = ("Bacteria", "Archaea")
# fallback when a taxon carries no 'domain' / 'superkingdom' rank: its lineage's domain root
_DOMAIN_ROOTS = ((2, "Bacteria"), (2157, "Archaea"), (2759, "Eukaryota"), (10239, "Viruses"))
DOMAIN_FILTER_RULE = (
    "select_references.DomainFilter (mode 'species'): per query, the distinct NCBI species of "
    "its bacterial hits vs of its archaeal hits (unweighted, from the genome taxid in the NCBI "
    "taxdump); the domain with more species wins and the other domain's hits are dropped before "
    "selection, vote, pricing and abstention. Equal counts (tie), no bacterial/archaeal hit "
    "(unresolved) and an empty hit list (no_hits) drop nothing; a hit of a third domain, of no "
    "domain (a taxid the dump holds outside every domain, e.g. 'metagenome') or with a taxid the "
    "dump does not hold (both counted as hits_unknown_taxid) is counted in neither side and never "
    "dropped")


def taxid_of_hit(h):
    """The NCBI taxid of a hit's genome: its `taxon_id`, else the genome_id's prefix (the
    convention of edlib_biopython_hits.py and pfunc_estimator._taxid_of). None when neither
    is an integer."""
    t = h.get("taxon_id")
    if t is None:
        t = str(h.get("genome_id", "")).split(".")[0]
    try:
        return int(t)
    except (TypeError, ValueError):
        return None


class TaxdumpDomains:
    """``taxid -> (domain name or None, species key or None)`` from the NCBI taxdump.

    The taxdump is nodes.dmp + names.dmp + merged.dmp of ONE dump (ncbi_taxdump). A taxid NCBI
    retired (merged.dmp: old -> current) is mapped to its current id before it is looked up, so
    it resolves exactly as its current id does: the same domain and the same species key (map
    keys stay the taxids asked for). The species key is the (current) taxid's SPECIES-rank
    taxid; a taxon with no species rank (a genus-level or unranked assembly taxid) counts as its
    own species, key ``'taxid:<current id>'``. A taxid the dump does not hold at all (in neither
    nodes.dmp nor merged.dmp: a deleted taxon) resolves to ``(None, None)``, one it holds outside
    every domain to ``(None, species key)``; both are counted in neither domain (as
    hits_unknown_taxid).

    The dumps cost about 30 s and 2.7 GB to load, so they are loaded LAZILY (never when
    `cache` already answers every taxid) and each taxid is resolved once. `cache` is a JSON
    map written by `save()`: a cache of the dump, carrying the stamp of its three files and the
    marker of the merged.dmp fix (ncbi_taxdump.taxdump_stamp). On load a map whose stamp lacks
    that marker is refused (built before the fix: without merged.dmp its retired taxids are
    [None, None]; with merged.dmp read but the ids not mapped a retired species-rank taxid is a
    species of its own), and the stamp is compared with the dumps -- a mismatch raises instead
    of quietly resolving against a different taxonomy. A map with no stamp at all (hand-built)
    is used, but where the dump is on this machine its entries for retired taxids are dropped
    on load and resolved again, so the stamp `save()` then writes covers every entry (the
    audit stamp, `stamp()`, counts the dropped entries as `n_dropped_retired` when there are
    any). When the dumps are not on this machine a marked cache is still used and the stamp
    records `taxdump_present: false`, so the audit says so.

    `nodes` and `names` are given together or not at all (ncbi_taxdump.load_taxdb's rule), and
    `merged` only with both: a ValueError otherwise. The lone merged.dmp refusal is this
    class's own rule (load_taxdb pairs a lone merged= with the default dump's nodes and names);
    here a given file is never completed from another dump. Paths given are explicit: a missing
    file raises (ncbi_taxdump.TaxdumpNotFound, or MergedDmpMissing for merged.dmp) and is never
    read as 'no dump on this machine'. So is PRGR_TAXDUMP_DIR (ncbi_taxdump.taxdump_paths: its
    files are used or the call fails): set to a directory without the dump it is a
    misconfiguration, and TaxdumpNotFound propagates, as in the species-dedup fallback
    (_dedup_taxon). Only the default lookup with PRGR_TAXDUMP_DIR unset (this tree, then the
    live prFBA checkout) can find the dump absent.
    """

    def __init__(self, nodes=None, names=None, cache=None, log=print, *, merged=None):
        self._check_given(nodes, names, merged)
        self.nodes, self.names, self.merged = nodes, names, merged
        self._explicit = bool(nodes and names)      # paths given: never 'absent' (_taxdump_stamp;
                                                    # nor is a PRGR_TAXDUMP_DIR, read at the lookup)
        self.cache_path = cache
        self.log = log or (lambda *a, **k: None)
        self._db = None
        self._map = {}
        self.n_from_cache = 0
        self.n_dropped_retired = 0
        self.n_resolved = 0
        self.n_unknown_taxid = 0
        self.taxdump_present = None
        self._cache_meta = None
        self._unchecked = False
        if cache and os.path.exists(cache):
            self._load_cache(cache)

    # -- the dumps ---------------------------------------------------------
    @staticmethod
    def _check_given(nodes, names, merged):
        """nodes and names together (ncbi_taxdump.load_taxdb's rule), merged only with both (this
        class's own rule: load_taxdb pairs a lone merged= with the default dump's nodes and
        names): a lone half of a dump or a lone merged.dmp is never completed from another
        dump."""
        if bool(nodes) != bool(names) or (merged and not (nodes and names)):
            raise ValueError("TaxdumpDomains: give nodes and names together (merged only with "
                             "both), or none of them for the default dump")

    def _paths(self):
        """(nodes.dmp, names.dmp, merged.dmp) of ONE dump: the nodes and names given, with the
        merged.dmp given or the one beside nodes.dmp or beside its real path
        (ncbi_taxdump.paths_with_merged); else ncbi_taxdump.taxdump_paths() (PRGR_TAXDUMP_DIR,
        this tree, then the live prFBA checkout). Only one of nodes/names, or merged without
        both, raises ValueError. A given nodes.dmp or names.dmp that does not exist raises
        ncbi_taxdump.TaxdumpNotFound naming it, a given merged.dmp that does not exist
        MergedDmpMissing; a dump without merged.dmp raises ncbi_taxdump.MergedDmpMissing; no
        dump at all raises ncbi_taxdump.TaxdumpNotFound."""
        import ncbi_taxdump as NT
        self._check_given(self.nodes, self.names, self.merged)
        if self.nodes and self.names:
            missing = [p for p in (self.nodes, self.names) if not os.path.exists(p)]
            if missing:
                raise NT.TaxdumpNotFound(f"the NCBI taxdump file(s) given do not exist: "
                                         f"{', '.join(missing)}")
            if self.merged and not os.path.exists(self.merged):
                raise NT.MergedDmpMissing(f"the merged.dmp given ({self.merged}) does not exist; "
                                          f"PrGR needs merged.dmp of the same NCBI dump as "
                                          f"{self.nodes}")
            self.nodes, self.names, self.merged = NT.paths_with_merged(
                self.nodes, self.names, self.merged)
        else:
            self.nodes, self.names, self.merged = NT.taxdump_paths()
        return self.nodes, self.names, self.merged

    def _taxdump_stamp(self):
        """The stamp of the dump on this machine (ncbi_taxdump.taxdump_stamp: the three files and
        the marker), or None when the default lookup with PRGR_TAXDUMP_DIR unset finds no dump
        on this machine (TaxdumpNotFound of ncbi_taxdump.taxdump_paths over this tree and the
        live prFBA checkout only). Paths given that do not exist, a PRGR_TAXDUMP_DIR without the
        dump (explicit, as in _dedup_taxon: a misconfiguration, not an absent dump), and a dump
        without merged.dmp (MergedDmpMissing) are errors, never 'absent': they propagate."""
        import ncbi_taxdump as NT
        try:
            paths = self._paths()
        except NT.TaxdumpNotFound:
            if self._explicit or os.environ.get("PRGR_TAXDUMP_DIR"):
                raise
            self.taxdump_present = False
            return None
        self.taxdump_present = True
        return NT.taxdump_stamp(paths)

    def _taxdb(self):
        if self._db is None:
            import ncbi_taxdump as NT
            n, m, g = self._paths()
            self.log(f"[domain] loading the NCBI taxdump {n} with {g} (~30 s, ~2.7 GB) ...")
            self._db = NT.load_taxdb(n, m, g)
        return self._db

    # -- the cache ---------------------------------------------------------
    def _load_cache(self, path):
        import ncbi_taxdump as NT
        with open(path) as fh:
            data = json.load(fh)
        self._cache_meta = data.get("_meta") or {}
        was = self._cache_meta.get("taxdump")
        # a stamp without the merged.dmp fix's marker is refused whether or not the dumps are on
        # this machine (checked before the dumps are looked for); a map with NO stamp
        # (_meta.taxdump None or missing: hand-built, the test fixtures) is used, minus its
        # entries for retired taxids where the dump is here (below)
        if was is not None and not NT.stamp_is_current_rule(was):
            if not (isinstance(was, dict) and was.get("merged")):
                how = ("merged.dmp was not read, so every taxid NCBI retired is [None, None] in it "
                       "(counted in neither domain)")
            else:
                how = (f"it names merged.dmp but has no taxid_rule '{NT.TAXID_RULE}' marker: "
                       f"retired taxids were not mapped to their current ids, so a retired "
                       f"species-rank taxid (or one of no species rank, keyed by its old id) "
                       f"counts as a species of its own")
            raise SystemExit(
                f"[domain] refusing the domain map {path}: it was built before the NCBI merged.dmp "
                f"fix; {how}. Pass a new --domain-map path (the run writes the map there from "
                f"the dump with merged.dmp) and leave this file as it is: code from before the fix "
                f"that still uses it would otherwise rewrite a rebuilt map with its own, older "
                f"stamp. Nothing was written.")
        have = self._taxdump_stamp()
        if have is not None and was is not None and not NT.same_dump(have, was):
            raise SystemExit(
                f"[domain] refusing the domain map {path}: it was built from another NCBI "
                f"taxdump ({was.get('nodes')} / {was.get('names')} / {was.get('merged')}) than "
                f"the one on this machine ({have['nodes']} / {have['names']} / "
                f"{have['merged']}), so its domains and species are not this taxonomy's. Delete "
                f"the map to rebuild it, or point --domain-taxdump at the dump it was built "
                f"from. Nothing was written.")
        self._map = {str(k): list(v) for k, v in (data.get("taxids") or {}).items()}
        if was is None and have is not None:
            # A map with no stamp says nothing about how its entries were made: an entry for a
            # retired taxid may be [None, None] (merged.dmp not read) or a species of its own (ids
            # not mapped). Those entries are dropped, so every retired taxid asked for is resolved
            # again from this dump, and the stamp save() writes covers every entry it keeps.
            merged = NT.load_merged(have["merged"]["path"])
            stale = [k for k in self._map if NT.is_retired(k, merged)]
            for k in stale:
                del self._map[k]
            self.n_dropped_retired = len(stale)
            self.log(f"[domain] the domain map {path} has no taxdump stamp: {len(stale)} entries "
                     f"for taxids retired in {have['merged']['path']} dropped, to be resolved "
                     f"again from the dump")
        # a map with no stamp read where no dump is: its entries were not checked, so it keeps no
        # stamp (_map_stamp), even should a dump be found later in this process
        self._unchecked = was is None and have is None
        self.n_from_cache = len(self._map)
        self.log(f"[domain] {self.n_from_cache} taxids from the domain map {path}")

    def _map_stamp(self):
        """The taxdump stamp of the map's entries, which save() writes and stamp() reports: the
        dump on this machine (ncbi_taxdump.taxdump_stamp, the merged.dmp fix's marker included),
        else the loaded map's own stamp; None for a map with no stamp read where no dump was
        (its entries were never checked for retired taxids)."""
        have = self._taxdump_stamp()            # also records taxdump_present
        if self._unchecked:
            return None
        return have or (self._cache_meta or {}).get("taxdump")

    def _meta_out(self):
        """The _meta save() writes, which save_if_changed compares with the loaded map's: the
        rule, the stamp _map_stamp reports (the merged.dmp marker included) and the map's size."""
        return {"rule": DOMAIN_FILTER_RULE,
                "taxdump": self._map_stamp(),
                "n_taxids": len(self._map)}

    def save_if_changed(self, path=None):
        """save(), unless the map file would come out as it is: the run read the map it loaded
        (no taxid newly resolved) and its _meta (rule, taxdump stamp, size) is unchanged. A build
        that only reads a shared map then leaves the file, and its mtime, as they were. Returns
        the path written, or None."""
        path = path or self.cache_path
        if (path and self.n_resolved == 0 and self._cache_meta is not None
                and os.path.abspath(path) == os.path.abspath(self.cache_path or "")
                and os.path.exists(path) and self._meta_out() == self._cache_meta):
            return None
        return self.save(path)

    def save(self, path=None):
        """Write the taxid -> (domain, species) map (atomically). Returns the path."""
        path = path or self.cache_path
        if not path:
            return None
        # Stamped with the dump on this machine (the merged.dmp fix's marker included), else the
        # loaded map's own stamp (_map_stamp). No entry made before the fix can be laundered by
        # this stamp: _load_cache refuses every map whose stamp lacks the marker, and drops the
        # entries for retired taxids of a map with no stamp at all (hand-built) where the dump is
        # here, so each entry written under the marker was resolved with merged.dmp in this run,
        # comes from a map that carries the marker, or is of a taxid that is not retired. A map
        # with no stamp read where no dump was keeps no stamp.
        out = {"_meta": self._meta_out(),
               "taxids": {k: self._map[k] for k in sorted(self._map, key=int)}}
        tmp = f"{path}.tmp.{os.getpid()}"
        os.makedirs(os.path.dirname(os.path.abspath(path)) or ".", exist_ok=True)
        with open(tmp, "w") as fh:
            json.dump(out, fh)
        os.replace(tmp, path)
        return path

    # -- resolution --------------------------------------------------------
    def __call__(self, taxid):
        if taxid is None:
            self.n_unknown_taxid += 1
            return (None, None)
        key = str(int(taxid))
        got = self._map.get(key)
        if got is None:
            got = self._resolve(int(taxid))
            self._map[key] = got
            self.n_resolved += 1
        if got[0] is None:
            self.n_unknown_taxid += 1
        return (got[0], got[1])

    def _resolve(self, taxid):
        """A taxid the map lacks, from the dump. A retired taxid is mapped to its current id first
        (ncbi_taxdump.current_taxid_in: taxopy, even with merged.dmp, keeps a retired id as its
        own lineage[0], so a retired species-rank id would be its own species key), and its
        domain and species key are those of the current id. Only a taxid the dump does not hold
        is 'unknown'; a dump that cannot be loaded (absent, without merged.dmp, truncated, out of
        memory) stops the run, because reading it as 'unknown' would count every such hit on
        neither side, drop nothing under a 'species' stamp, and save those entries into the map
        for every later run."""
        import taxopy
        from taxopy.exceptions import TaxidError
        import ncbi_taxdump as NT
        try:
            db = self._taxdb()
        except Exception as exc:
            raise SystemExit(
                f"[domain] taxid {taxid} is not in the domain map and the NCBI taxdump cannot be "
                f"loaded ({type(exc).__name__}: {exc}), so the filter cannot tell its domain. "
                f"Give --domain-taxdump DIR (or PRGR_TAXDUMP_DIR), or a --domain-map that holds "
                f"it. Nothing was written.") from exc
        current = NT.current_taxid_in(db, taxid)
        try:
            t = taxopy.Taxon(current, db)
        except TaxidError:
            return [None, None]
        rn = t.rank_name_dictionary
        dom = rn.get("domain") or rn.get("superkingdom")
        if not dom:   # a dump that ranks neither: take the lineage's domain root
            lin = set(t.taxid_lineage)
            dom = next((name for tid, name in _DOMAIN_ROOTS if tid in lin), None)
        sp = t.rank_taxid_dictionary.get("species")
        return [dom or None, int(sp) if sp is not None else f"taxid:{current}"]

    def stamp(self):
        """The audit's _meta.domain_filter.taxonomy. `taxid_rule` is there only when the
        taxonomy stamp is current (ncbi_taxdump.stamp_is_current_rule): always where the dump is
        on this machine or the map carries the marker; not where no dump is and the map, if any,
        has no stamp (its entries nobody checked for retired taxids). `n_dropped_retired` (the
        entries for retired taxids dropped from a map with no stamp, read where the dump is) is
        there only when it is nonzero, so every other stamp keeps its keys."""
        import ncbi_taxdump as NT
        tx = self._map_stamp()
        return {"source": f"{NT.TAXID_RULE_TEXT}; a retired taxid counts in its current id's "
                          f"domain and as its current id's species -- the same source and "
                          f"settings as the hit lineage (ncbi_taxdump)",
                **({"taxid_rule": NT.TAXID_RULE} if NT.stamp_is_current_rule(tx) else {}),
                "taxdump": tx,
                "taxdump_present": self.taxdump_present,
                "taxdump_loaded": self._db is not None,
                "map_file": self.cache_path,
                "n_taxids": len(self._map), "n_from_map": self.n_from_cache,
                **({"n_dropped_retired": self.n_dropped_retired} if self.n_dropped_retired
                   else {}),
                "n_resolved_now": self.n_resolved}


class DomainFilter:
    """The majority-species domain filter (see the block comment above).

    It runs ONCE, on the hit records, before anything else reads them: `filter_hits(hits)`
    returns the same {asv: record} with, in every record, the other domain's hits taken out of
    `top20`, `best_identity` / `best_align_score` recomputed over what is left, and a
    `domain_filter` entry (decision, domain, species counts, the dropped hits). The selection
    copies that entry into its audit record and does NOT list the dropped hits in `decisions`:
    the vote and the pricing read their neighbours from `decisions`, so a hit that is not there
    cannot vote, price, or keep an ASV from abstaining. The input is not modified.
    """

    def __init__(self, resolver=None, log=print):
        self.log = log or (lambda *a, **k: None)
        self.resolver = resolver if resolver is not None else TaxdumpDomains(log=log)
        self.counts = Counter()

    def filter_hits(self, hits):
        """{asv: record} -> {asv: filtered record}; the counts of `report()` are this call's."""
        self.counts = Counter()
        out = {a: self.apply(r) for a, r in hits.items()}
        c = self.counts
        self.log(f"[domain] {c['queries']} queries: {c['queries_filtered']} lose "
                 f"{c['hits_dropped']} hits of the other domain; ties {c['decision_tie']}, "
                 f"unresolved {c['decision_unresolved']}, without hits {c['decision_no_hits']}; "
                 f"hits of a third domain {c['hits_other_domain']}, of no domain or an unknown taxid "
                 f"{c['hits_unknown_taxid']}")
        return out

    def apply(self, asv_record):
        """One filtered hit record (a new dict; hits are shared, not copied)."""
        if "domain_filter" in asv_record:
            raise ValueError("this hit record has been through the domain filter already")
        hits = asv_record.get("top20") or []
        doms, species = [], {d: set() for d in TARGET_DOMAINS}
        n_other = n_unknown = 0
        for h in hits:
            dom, sp = self.resolver(taxid_of_hit(h))
            doms.append(dom)
            if dom in species:
                species[dom].add(sp)
            elif dom is None:
                n_unknown += 1
            else:
                n_other += 1
        nb, na = len(species["Bacteria"]), len(species["Archaea"])
        domain = loser = None
        if not hits:
            decision = "no_hits"
        elif nb == 0 and na == 0:
            decision = "unresolved"
        elif nb == na:
            decision = "tie"
        else:
            domain, loser = TARGET_DOMAINS if nb > na else TARGET_DOMAINS[::-1]
            decision = "filtered" if loser in doms else "sole_domain"
        out, dropped = dict(asv_record), []
        if decision == "filtered":
            kept = [h for h, d in zip(hits, doms) if d != loser]
            dropped = [h for h, d in zip(hits, doms) if d == loser]
            out["top20"] = kept
            # best_* as the aligner writes them for this hit list: the FIRST hit in rank order
            # (its top alignment score; edlib_biopython_hits and gpu_align take top[0]), not the
            # highest identity -- the two differ in about 5% of the depth-100 records, and the
            # tier floor reads best_identity
            best = min(enumerate(kept), key=lambda ih: (
                ih[1].get("rank") if ih[1].get("rank") is not None else ih[0], ih[0]))[1]
            for field, key in (("best_identity", "identity"), ("best_align_score", "align_score")):
                if field in out:
                    out[field] = best.get(key)
        out["domain_filter"] = dict(
            decision=decision, domain=domain, dropped_domain=loser if dropped else None,
            species_bacteria=nb, species_archaea=na, hits_in=len(hits), hits_dropped=len(dropped),
            hits_other_domain=n_other, hits_unknown_taxid=n_unknown,
            best_identity_before=asv_record.get("best_identity"),
            dropped_hits=[{"rank": h.get("rank"), "genome_id": h.get("genome_id"),
                           "taxon_id": h.get("taxon_id"), "organism": h.get("organism"),
                           "identity": round(float(h["identity"]), 4)} for h in dropped])
        c = self.counts
        c["queries"] += 1
        c[f"decision_{decision}"] += 1
        c[f"domain_{domain or 'undecided'}"] += 1
        c["queries_filtered"] += bool(dropped)
        c["hits_in"] += len(hits)
        c["hits_dropped"] += len(dropped)
        c["hits_other_domain"] += n_other
        c["hits_unknown_taxid"] += n_unknown
        return out

    def report(self):
        """What the filter did over a run: the audit's and the manifest's _meta.domain_filter."""
        return {"mode": "species", "rule": DOMAIN_FILTER_RULE, "counts": dict(sorted(self.counts.items())),
                "taxonomy": self.resolver.stamp() if hasattr(self.resolver, "stamp") else None}


def domain_filter_mode(meta):
    """The domain-filter mode an audit's or a manifest's _meta records: its
    `domain_filter.mode`, else 'none' (every audit and manifest written without the filter)."""
    return ((meta or {}).get("domain_filter") or {}).get("mode") or DOMAIN_FILTER_DEFAULT


def domain_filter_text(mode):
    """The clause the provenance and upload texts add to their selection method for a
    domain-filter mode: '' for 'none' (or None), so every text written before the filter stays
    as it was."""
    if mode in (None, DOMAIN_FILTER_DEFAULT):
        return ""
    return (" after the species-count domain filter (each ASV's hits of the domain, Bacteria or "
            "Archaea, with fewer distinct NCBI species among its hits are dropped before "
            "selection, vote and pricing; equal counts drop nothing)")


def domain_filter_flags(info, handful):
    """The audit flags of one query's `domain_filter` entry."""
    out = []
    if info["decision"] in ("tie", "unresolved"):
        out.append(f"domain_filter_{info['decision']}")
    if info["hits_dropped"]:
        out.append(f"domain_filter_dropped:{info['hits_dropped']}")
        if not handful:
            out.append("abstain_after_domain_filter")
    return out


def add_domain_filter_args(ap):
    """The domain-filter flags, shared by select_references.py, both builders (through
    build_synthetic_genomes.add_selection_args) and build_d100.py, which forwards them."""
    g = ap.add_argument_group("domain filter (--domain-filter)")
    g.add_argument("--domain-filter", choices=list(DOMAIN_FILTERS), default=DOMAIN_FILTER_DEFAULT,
                   help=f"drop a query's hits of the minority domain before selection (default "
                        f"{DOMAIN_FILTER_DEFAULT}, i.e. the hit list as it always was): species = "
                        "the majority-species rule (2026-12-24) — count the distinct NCBI species "
                        "of the bacterial and of the archaeal hits, keep the domain with more "
                        "species and drop the other domain's hits; a tie, no bacterial/archaeal "
                        "hit and an empty hit list drop nothing")
    g.add_argument("--domain-map", default=None, metavar="JSON",
                   help="(--domain-filter species) cache of the taxid -> (domain, species) map: "
                        "read when it exists (then the taxdump is not loaded), written/extended "
                        "after the run. It carries the taxdump's stamp and is refused against "
                        "another dump, and when it was built before the merged.dmp fix (pass a "
                        "new path; the run writes the map there)")
    g.add_argument("--domain-taxdump", default=None, metavar="DIR",
                   help="(--domain-filter species) directory holding nodes.dmp, names.dmp and "
                        "merged.dmp of one NCBI dump (merged.dmp in DIR or beside the real path "
                        "of DIR/nodes.dmp; without it the run is refused). The selection CLI "
                        "(select_references.py --hits) and both builders (--hits) read this "
                        "directory for the hit lineage repair (retired NCBI taxon ids, "
                        "ncbi_taxdump.LineageRepair) as well as for the domain filter. Other "
                        "steps of a build (E3 and function-namespace catalogue lookups, the "
                        "--selection audit check, the deployment scripts) read "
                        "ncbi_taxdump.taxdump_paths() instead, i.e. PRGR_TAXDUMP_DIR, this tree, "
                        "then the live prFBA checkout (also the default here): to have a whole "
                        "run read one other dump, set PRGR_TAXDUMP_DIR=DIR instead")
    return g


def domain_taxdump_paths(args):
    """(nodes.dmp, names.dmp, merged.dmp) of --domain-taxdump DIR, or None without the option.
    merged.dmp is DIR's or the one beside the real path of DIR/nodes.dmp
    (ncbi_taxdump.paths_with_merged). A DIR without nodes.dmp and names.dmp, or without
    merged.dmp, is refused here, before anything is read or written."""
    d = getattr(args, "domain_taxdump", None)
    if not d:
        return None
    import ncbi_taxdump as NT
    n, m = os.path.join(d, "nodes.dmp"), os.path.join(d, "names.dmp")
    missing = [os.path.basename(p) for p in (n, m) if not os.path.exists(p)]
    if missing:
        raise SystemExit(f"[domain] --domain-taxdump {d} holds no {' / '.join(missing)}. "
                         f"Nothing was written.")
    try:
        return NT.paths_with_merged(n, m)
    except NT.MergedDmpMissing as exc:
        raise SystemExit(f"[domain] --domain-taxdump {d}: {exc} Nothing was written.") from exc


def domain_filter_from_args(args, log=print):
    """The DomainFilter for a parsed argv, or None with --domain-filter none (then no hit list
    is touched and no audit or manifest field is added)."""
    if args.domain_filter == "none":
        if getattr(args, "domain_map", None):
            raise SystemExit("[domain] --domain-map does nothing without --domain-filter species")
        if getattr(args, "domain_taxdump", None):
            # the help: DIR is read by the domain filter and, in the same run, by the hit lineage
            # repair; without the filter the repair's dump is PRGR_TAXDUMP_DIR or the default
            raise SystemExit("[domain] --domain-taxdump is accepted only with --domain-filter "
                             "species (the hit lineage repair then reads the same dump); without "
                             "the filter, point the lineage repair at a dump with "
                             "PRGR_TAXDUMP_DIR. Nothing was written.")
        return None
    if getattr(args, "selection", None):
        raise SystemExit("[domain] --domain-filter species filters hit lists, and --selection is a "
                         "selection already made: pass --hits. An audit made with the filter keeps "
                         "its stamp without the option.")
    n, m, g = domain_taxdump_paths(args) or (None, None, None)
    import ncbi_taxdump as NT
    try:
        resolver = TaxdumpDomains(nodes=n, names=m, merged=g, cache=args.domain_map, log=log)
    except (NT.MergedDmpMissing, NT.TaxdumpNotFound) as exc:
        # only reached when --domain-map exists (it is checked against the dump on load):
        #   MergedDmpMissing  a default dump (PRGR_TAXDUMP_DIR's included) without merged.dmp
        #                     (domain_taxdump_paths has refused a --domain-taxdump DIR without
        #                     it), or DIR's merged.dmp removed since then (a race);
        #   TaxdumpNotFound   PRGR_TAXDUMP_DIR set to a directory without the dump (explicit:
        #                     TaxdumpDomains._taxdump_stamp raises, as _dedup_taxon does), or a
        #                     --domain-taxdump nodes.dmp / names.dmp removed between
        #                     domain_taxdump_paths and this construction (a race).
        # With PRGR_TAXDUMP_DIR unset an absent default dump is not an error here: TaxdumpDomains
        # records it as taxdump_present false.
        raise SystemExit(
            f"[domain] the domain map {args.domain_map} cannot be checked against the NCBI "
            f"taxdump ({type(exc).__name__}: {exc}). Give --domain-taxdump DIR (or "
            f"PRGR_TAXDUMP_DIR) at a dump with nodes.dmp, names.dmp and merged.dmp. Nothing was "
            f"written.") from exc
    return DomainFilter(resolver, log=log)


# --------------------------------------------------------------------------- core
def select_representatives(asv_record, *, knobs=None, gene_provider=None, gene_count_fn=None):
    """Reduce one ASV's top-20 hits to a representative handful, tracking every decision.

    Parameters
    ----------
    asv_record : dict with keys asv_len, best_identity, midas_taxonomy, rel_ab, top20[...]
    knobs      : overrides for DEFAULT_KNOBS (every threshold is tunable)
    gene_provider : optional genome_id -> set(orthologous gene ids). If given, novelty and
                    the gene union are computed exactly (strategies 1 & 3). Else estimated.
    gene_count_fn : optional genome_id -> int CDS count (e.g. BV-BRC num_cdss); else default.

    A record that went through DomainFilter carries a `domain_filter` entry, which is copied into
    the result, with its flags; the hits it lists as dropped are in neither the hit list nor
    `decisions`.

    Returns a dict: handful + per-hit decisions + provenance + flags (see module docstring).
    """
    k = {**DEFAULT_KNOBS, **(knobs or {})}
    dom_info = asv_record.get("domain_filter")       # set by DomainFilter, before any selection
    L = asv_record["asv_len"]
    bi = asv_record["best_identity"] or 0.0   # guard: zero-hit queries emit best_identity=None -> "below" tier (abstain)
    midas = _midas_set(asv_record.get("midas_taxonomy"))
    # provenance word for the gene key: a function_gene_provider names its key ('functions:role'),
    # anything else is the BV-BRC PGFam provider, as before (the audits of every shipped run)
    gene_data = ("estimated" if not gene_provider else
                 f"functions:{gene_provider.key}" if getattr(gene_provider, "key", None) else "bvbrc")

    # base per-hit records (one per top-20 hit; disposition filled as it flows)
    recs = []
    score1_gid = None
    score1 = -1
    for h in asv_record["top20"]:
        lin = h.get("lineage") or {}
        ei = h.get("edlib_identity")
        agree = None if ei is None else round(abs(h["identity"] - ei), 4)
        rec = dict(
            rank=h["rank"], genome_id=h["genome_id"], taxon_id=h.get("taxon_id"),
            organism=h.get("organism"), identity=round(h["identity"], 4),
            align_score=h["align_score"], coverage=round(min(h["aligned_len"] / L, 1.0), 4),
            edlib_agreement=agree, family=lin.get("Family"), genus=lin.get("Genus"),
            species=lin.get("Species"), uncultured=_is_uncult(h.get("organism")),
            disposition=None, stage=None, reason=None, _h=h,
        )
        recs.append(rec)
        if h["align_score"] > score1:
            score1, score1_gid = h["align_score"], h["genome_id"]

    def excl(rec, stage, reason):
        rec["disposition"], rec["stage"], rec["reason"] = "excluded", stage, reason

    flags = []

    def finish(handful, tier, cons):
        # mark any rec never given a disposition as excluded (shouldn't happen)
        for r in recs:
            if r["disposition"] is None:
                excl(r, "not_reached", "not evaluated (handful already complete)")
        # review flag: was the score-#1 hit excluded by a taxonomic/reliability gate?
        s1 = next((r for r in recs if r["genome_id"] == score1_gid), None)
        if s1 and s1["disposition"] == "excluded" and s1["stage"] in ("family_consensus", "reliability_gate"):
            flags.append(f"score_top_dropped:{s1['stage']}")
        if handful and all(r["uncultured"] for r in handful):
            flags.append("uncultured_only")
        if tier == "family" and handful:
            flags.append("family_level_draft")
        if dom_info is not None:
            flags.extend(domain_filter_flags(dom_info, handful))
        prov = _provenance(handful, cons, gene_data)
        return dict(
            asv_len=L, best_identity=round(bi, 4),
            midas_taxonomy=asv_record.get("midas_taxonomy"),
            rel_ab=asv_record.get("rel_ab"),
            tier=tier, consensus_family=cons, n_selected=len(handful), flags=flags,
            **({"domain_filter": dom_info} if dom_info is not None else {}),
            selected=[_clean_selected(r) for r in handful],
            provenance=prov,
            decisions=[_clean_decision(r) for r in recs],
        )

    tier = _tier(bi, k)

    # ---- stage 1: tier floor (abstain below family) ----
    if tier == "below":
        for r in recs:
            excl(r, "tier_floor",
                 f"ASV best identity {bi:.4f} < family threshold {k['t_family']}: too divergent "
                 f"for a genome-level model (would inject false metabolism)")
        flags.append("abstain_below_family")
        return finish([], "below", None)

    # ---- stage 0: reliability gate + per-hit family floor ----
    survivors = []
    for r in recs:
        if r["coverage"] < k["cov_min"]:
            excl(r, "reliability_gate",
                 f"coverage {r['coverage']:.3f} < {k['cov_min']} (partial/local alignment)")
        elif r["edlib_agreement"] is not None and r["edlib_agreement"] > k["swed_max"]:
            excl(r, "reliability_gate",
                 f"|SW-edlib| {r['edlib_agreement']:.3f} > {k['swed_max']} (method-discordant / possible chimera)")
        elif r["_h"]["identity"] < k["family_floor"]:
            excl(r, "identity_floor",
                 f"identity {r['_h']['identity']:.4f} < family floor {k['family_floor']}")
        else:
            survivors.append(r)
    if not survivors:
        flags.append("abstain_reliability")
        return finish([], tier, None)

    # ---- include-all / union mode (bypasses the order-dependent reducers) ----
    # Keep every reliable hit within `select_all_window` of the best identity,
    # collapse multi-copy 16S by genome_id (deterministic best copy), and union
    # them all — no family-consensus drop, no species dedup, no marginal-gain
    # stop, no tier cap. The anchor is still the highest identity-decayed
    # representative (deterministic), so anchor-based taxonomy is unchanged while
    # the source organism is recovered whenever it is a qualifying hit.
    if k.get("select_all"):
        bmax_a = max(r["_h"]["identity"] for r in survivors)
        window = k["select_all_window"]
        in_win = []
        for r in survivors:
            if bmax_a - r["_h"]["identity"] <= window:
                in_win.append(r)
            else:
                excl(r, "identity_band",
                     f"identity {r['_h']['identity']:.4f} is >{window} below the best {bmax_a:.4f} "
                     f"(outside the union window)")
        # genome_id dedup (multi-copy 16S): deterministic best copy, not order-stochastic
        by_gid = {}
        for r in sorted(in_win, key=lambda x: (-x["_h"]["identity"], -x["_h"]["align_score"])):
            g = r["genome_id"]
            if g in by_gid:
                excl(r, "genome_dedup",
                     f"multi-copy 16S: same genome {g} as rank {by_gid[g]['rank']} (best copy kept)")
            else:
                by_gid[g] = r
        pool = list(by_gid.values())
        # species dedup (optional): <=1 representative per species so a dense reference
        # region (many sequenced strains of one species) doesn't flood the union with
        # taxonomically-identical genomes.
        #
        # The "same species" determination is a BV-BRC TAXONOMY judgement, NOT an identity
        # one: the grouping key is the BV-BRC lineage Species name (falling back to the
        # BV-BRC taxon_id -- a retired NCBI id as its current id, merged.dmp -- then
        # genome_id, when the species rank is blank) — never the identity score. So two
        # genomes with identical identity but different BV-BRC species are BOTH kept (e.g. a
        # Pediococcus and a Clostridium whose conserved V4 amplicons both match at 1.0), while
        # two assemblies of the same BV-BRC species collapse even if their identities
        # differ. Identity only chooses WHICH assembly represents the species (the copy
        # closest to the ASV: highest identity -> highest align_score -> P3 biology-aware
        # tie-break: MOST CDS genes when a gene_count_fn is supplied, so the gene-richest /
        # most-complete conspecific becomes the metabolic representative -> lowest
        # genome_id), so the source is kept whenever it is its species' best self-hit.
        # P2 (tie-cluster provenance): `equiv` maps each kept representative -> the
        # same-species, equal/near-identity genomes de-duplicated INTO it. The audit then
        # records the 16S-INDISTINGUISHABLE equivalent organisms the rep stands in for, so
        # the source organism (when present) is explicitly listed even though only one rep
        # is unioned into the synthetic genome (the gene set is unchanged). Two genomes
        # with identical 16S cannot be told apart by this marker; the provenance says so.
        equiv = {}
        # P3: among co-optimal conspecifics, keep the gene-richest (most-complete) genome as
        # the species representative rather than the lexicographically-smallest genome_id.
        def _gc_tiebreak(x):
            return (gene_count_fn(x["genome_id"]) or 0) if gene_count_fn else 0
        if k.get("select_all_species_dedup"):
            by_sp = {}
            for r in sorted(pool, key=lambda x: (-x["_h"]["identity"], -x["_h"]["align_score"],
                                                 -_gc_tiebreak(x), str(x["genome_id"]))):
                # blank Species: the taxon id, a retired one as its current id (_dedup_taxon)
                sp = _norm(r["species"]) or (f"taxon:{_dedup_taxon(r['taxon_id'])}"
                                             if r.get("taxon_id") else r["genome_id"])
                if sp in by_sp:
                    rep = by_sp[sp]
                    excl(r, "species_dedup",
                         f"redundant species '{r['species']}' (representative kept: {rep['genome_id']})")
                    equiv.setdefault(rep["genome_id"], []).append(r)
                else:
                    by_sp[sp] = r
            pool = list(by_sp.values())
        # order by identity-decayed representativeness so selected[0] is the anchor.
        # The genome_id secondary key makes the anchor (and thus the taxonomic call)
        # DETERMINISTIC and independent of the species-dedup sort order: P3's gene-count
        # tie-break decides only WHICH genome represents a species, and _weighted_rep
        # (identity/score/coverage, NOT gene count) orders species against each other.
        # So a gene-richer off-genus sister essentially never becomes the taxonomic call
        # -- the one residual coupling is an EXACT _weighted_rep inter-species tie, where
        # P3 having moved a species' representative genome_id can flip which side of the
        # str(genome_id) fallback wins (measured: 6/3950 EmilyKin + 12/3276 codiffusion
        # anchor-species flips vs P3-off; commit 9da3307 cut this from 795 by adding the
        # genome_id key). Break exact inter-species _weighted_rep ties on taxonomy if a
        # hard guarantee is ever required.
        ordered = sorted(pool, key=lambda x: (-_weighted_rep(x["_h"], bi, L, k), str(x["genome_id"])))
        cap = k.get("select_all_cap") or 0
        # GUARDED union (default off): keep the source's recovery while protecting the
        # synthetic genome's gene-set PRECISION for downstream FBA. Two order-independent
        # guards (never drop a high-identity source, only high-divergence off-targets):
        #   - coherence: drop a union member whose family != the ANCHOR's family and is
        #     not in the MiDAS prior (the cross-family firewall the dense short-region
        #     tie clouds need — anchor-relative, not a plurality vote, so it cannot
        #     out-vote the source the way stage-3 family_consensus did).
        #   - contam: retain the (1-identity)-weighted off-target gene budget per tier
        #     (the FBA contamination cap). The ~1.0-identity source contributes ~0 and
        #     is never the one dropped; only divergent members are.
        coherence = k.get("select_all_coherence")
        contam_on = k.get("select_all_contam")
        # Exact-tie protection for the GRADUATED pathway: a member within
        # `select_all_unconditional_window` of the best identity bypasses every guard
        # (cross-family firewall, contamination budget, cap). With the default -1.0
        # nothing is protected, so the optional guards (when enabled) filter the whole
        # union; set it to 0.0 to keep ALL exact-identity ties unconditionally and apply
        # the guards only to the lower-identity (e.g. within-0.005) extension.
        unc_win = k.get("select_all_unconditional_window", -1.0)
        anchor_fam = _norm(ordered[0]["family"]) if ordered else None
        named_fams = [_norm(r["family"]) for r in ordered if _norm(r["family"])]
        cons = anchor_fam or (Counter(named_fams).most_common(1)[0][0] if named_fams else None)
        tier_budget = {"species": k["contam_species"], "genus": k["contam_genus"],
                       "family": k["contam_family"]}[tier]
        handful, anchor_genes, contam_genes = [], 0, 0.0
        for r in ordered:
            protected = unc_win >= 0 and (bmax_a - r["_h"]["identity"]) <= unc_win
            f = _norm(r["family"])
            if coherence and handful and not protected and f and anchor_fam and f != anchor_fam and f not in midas:
                excl(r, "family_consensus",
                     f"family '{r['family']}' != anchor family '{ordered[0]['family']}' and not in MiDAS "
                     f"(union cross-family firewall)")
                continue
            # DISTINGUISH a fetched-but-empty gene set (0 -> a 16S-only genome) from an
            # absent count (None -> no provider / not cached).  `0 or default` used to
            # advertise ~3000 phantom genes for a gene-less genome; union mode (unlike
            # the legacy reducer) KEEPS such genomes as taxonomic reps, so report
            # est_genes=0 and flag them honestly instead of masking the gap.
            _gc_raw = gene_count_fn(r["genome_id"]) if gene_count_fn else None
            gene_set_empty = (_gc_raw == 0)
            gc = k["default_gene_count"] if _gc_raw is None else _gc_raw
            if not handful:
                role, novel_frac, novel_genes = "anchor", 1.0, gc
            else:
                role = "congener"
                novel_frac = _estimate_novelty(r, handful, k)
                novel_genes = int(round(novel_frac * gc))
                cand_contam = (1.0 - r["_h"]["identity"]) * novel_genes
                if contam_on and not protected and anchor_genes and (contam_genes + cand_contam) > tier_budget * anchor_genes:
                    excl(r, "contamination_budget",
                         f"union off-target genes (~{int(contam_genes + cand_contam)}) would exceed the "
                         f"{tier} budget {tier_budget*100:.0f}% of the anchor (~{int(tier_budget*anchor_genes)})")
                    continue
            if cap and not protected and len(handful) >= cap:
                excl(r, "tier_cap", f"union cap {cap} reached")
                continue
            r["disposition"], r["stage"] = "selected", "included"
            r["role"] = role
            r["confidence"] = _confidence(r, cons, midas)
            r["est_genes"] = gc
            r["gene_set_empty"] = gene_set_empty  # 16S-only genome: contributes nothing to the gene union
            r["est_novel_genes"] = novel_genes
            r["est_novel_fraction"] = round(novel_frac, 3)
            r["equivalents"] = equiv.get(r["genome_id"], [])  # P2: indistinguishable same-species genomes
            r["reason"] = ("anchor: best representative of the ASV" if role == "anchor"
                           else "union member: kept regardless of marginal gain (within firewall/budget)")
            if role == "anchor":
                anchor_genes = gc
            else:
                contam_genes += (1.0 - r["_h"]["identity"]) * novel_genes
            handful.append(r)
        flags.append(f"select_all:window={window}")
        if not handful:
            flags.append("abstain_reliability")
        elif handful[0].get("gene_set_empty"):
            # union mode keeps a 16S-only genome as the anchor (taxonomic call is
            # still valid) but it adds no metabolism; surface it so a downstream
            # synthetic-genome build can decide whether to demote/annotate it.
            flags.append("anchor_no_gene_set")
        if any(r.get("gene_set_empty") for r in handful):
            flags.append("union_has_gene_set_empty")
        return finish(handful, tier, cons)

    # ---- stage 2: relative IDENTITY band ----
    bmax = max(r["_h"]["identity"] for r in survivors)
    in_band = []
    for r in survivors:
        if bmax - r["_h"]["identity"] <= k["band"]:
            in_band.append(r)
        else:
            excl(r, "identity_band",
                 f"identity {r['_h']['identity']:.4f} is >{k['band']} below the best {bmax:.4f} "
                 f"(outside the tie cloud)")

    # ---- stage 3: family-consensus + blank-family rule (strategy 4) ----
    named_fams = [_norm(r["family"]) for r in in_band if _norm(r["family"])]
    cons = Counter(named_fams).most_common(1)[0][0] if named_fams else None
    named_consistent_ids = [
        r["_h"]["identity"] for r in in_band
        if _norm(r["family"]) and (_norm(r["family"]) == cons or _norm(r["family"]) in midas)
    ]
    best_consistent = max(named_consistent_ids) if named_consistent_ids else None
    consistent = []
    for r in in_band:
        f = _norm(r["family"])
        if f == "":
            # blank/unclassified family: keep only if sole in-band, or essentially tied
            # with a named consensus-consistent hit (likely the same organism, unannotated)
            if len(in_band) == 1:
                consistent.append(r)
            elif best_consistent is not None and abs(r["_h"]["identity"] - best_consistent) <= k["blank_family_tol"]:
                consistent.append(r)
            else:
                excl(r, "family_consensus",
                     f"unclassified family and not within {k['blank_family_tol']} identity of a named "
                     f"'{cons}' hit (probable silent off-target)")
        elif cons is None or f == cons or f in midas:
            consistent.append(r)
        elif (r["_h"]["identity"] - bmax) >= k["override_margin"] and f in midas:
            consistent.append(r)
        else:
            excl(r, "family_consensus",
                 f"family '{r['family']}' != band consensus '{cons}' and not in MiDAS prior "
                 f"(taxonomically inconsistent off-target)")
    if not consistent:
        consistent = in_band

    # ---- stage 4: genome_id dedup (multi-copy 16S) ----
    by_gid = {}
    for r in sorted(consistent, key=lambda x: (-x["_h"]["identity"], -x["_h"]["align_score"])):
        g = r["genome_id"]
        if g in by_gid:
            excl(r, "genome_dedup",
                 f"multi-copy 16S: same genome {g} as rank {by_gid[g]['rank']} (best copy kept)")
        else:
            by_gid[g] = r

    # ---- stage 5: species dedup ----
    by_sp = {}
    for r in sorted(by_gid.values(), key=lambda x: -_rep_score(x["_h"], L, k)):
        sp = _norm(r["species"]) or r["genome_id"]
        if sp in by_sp:
            excl(r, "species_dedup",
                 f"redundant species '{r['species']}' (representative kept: {by_sp[sp]['genome_id']})")
        else:
            by_sp[sp] = r

    # ---- stage 6: order candidates by identity-decayed representativeness ----
    candidates = sorted(by_sp.values(), key=lambda x: -_weighted_rep(x["_h"], bi, L, k))

    # ---- stage 7: marginal-gain greedy inclusion + contamination budget (strategies 1 & 2) ----
    tier_cap = min(k["hard_cap"], {"species": k["cap_species"], "genus": k["cap_genus"],
                                   "family": k["cap_family"]}[tier])
    tier_budget = {"species": k["contam_species"], "genus": k["contam_genus"],
                   "family": k["contam_family"]}[tier]
    handful, union, anchor_genes, contam_genes, low_conf = [], set(), 0, 0.0, 0
    for r in candidates:
        h = r["_h"]
        if gene_provider:
            gset = gene_provider(r["genome_id"])
            if not gset:  # 16S-only entry / no assembly in BV-BRC -> unusable for a gene union
                excl(r, "no_gene_set",
                     "no usable CDS set in BV-BRC for this genome_id (16S-only entry / no assembly)")
                continue
            gc = len(gset)
        else:
            gset = None
            gc = (gene_count_fn(r["genome_id"]) if gene_count_fn else None) or k["default_gene_count"]
        is_low = r["uncultured"] or _is_mag(r["genome_id"], r["organism"])
        if not handful:
            novel_frac, novel_genes = 1.0, gc
            r["reason"] = "anchor: best representative of the ASV"
            role = "anchor"
        else:
            if gene_provider:
                novel = gset - union
                novel_frac = len(novel) / max(len(gset), 1)
                novel_genes = len(novel)
            else:
                novel_frac = _estimate_novelty(r, handful, k)
                novel_genes = int(round(novel_frac * gc))
            cand_contam = (1.0 - h["identity"]) * novel_genes
            if novel_frac < k["novel_min"]:
                excl(r, "marginal_gain",
                     f"adds only ~{novel_frac*100:.0f}% new genes (< {k['novel_min']*100:.0f}%): "
                     f"redundant with the existing union")
                continue
            if low_conf + (1 if is_low else 0) > k["max_low_conf"]:
                excl(r, "contamination_budget",
                     f"would exceed max {k['max_low_conf']} low-confidence (uncultured/MAG) genome(s) in the union")
                continue
            if anchor_genes and (contam_genes + cand_contam) > tier_budget * anchor_genes:
                excl(r, "contamination_budget",
                     f"estimated off-target genes (~{int(contam_genes + cand_contam)}) would exceed the "
                     f"{tier} budget {tier_budget*100:.0f}% of the anchor genome (~{int(tier_budget*anchor_genes)})")
                continue
            if len(handful) >= tier_cap:
                excl(r, "tier_cap", f"{tier}-tier ceiling {tier_cap} reached (confidence-scaled)")
                continue
            role = "congener"
            r["reason"] = f"adds ~{novel_frac*100:.0f}% new genes within the contamination budget (pangenome breadth)"
        # include
        r["disposition"], r["stage"] = "selected", "included"
        r["role"] = role
        r["confidence"] = _confidence(r, cons, midas)
        r["est_genes"] = gc
        r["est_novel_genes"] = novel_genes
        r["est_novel_fraction"] = round(novel_frac, 3)
        if gene_provider:
            union |= gset
        if role == "anchor":
            anchor_genes = gc
        else:
            contam_genes += (1.0 - h["identity"]) * novel_genes
        low_conf += 1 if is_low else 0
        handful.append(r)

    # candidates that survived to stage 7 but were never visited (handful filled) -> mark
    for r in candidates:
        if r["disposition"] is None:
            excl(r, "complete", "handful already satisfied by higher-ranked representatives")

    if not handful:
        flags.append("abstain_reliability")
    return finish(handful, tier, cons)


# --------------------------------------------------------------------------- provenance
def _provenance(handful, cons, gene_data):
    if not handful:
        return dict(gene_data=gene_data, anchor_genome=None, est_union_genes=0,
                    est_core_genes=0, est_accessory_genes=0, n_low_confidence=0,
                    consensus_family=cons)
    anchor = handful[0]
    core = anchor.get("est_genes", 0)
    union = core + sum(r.get("est_novel_genes", 0) for r in handful[1:])
    nlc = sum(1 for r in handful if r["confidence"] == "low")
    # P2: total indistinguishable same-species equivalents the selected reps stand in for.
    n_equiv = sum(len(r.get("equivalents") or []) for r in handful)
    return dict(
        gene_data=gene_data, anchor_genome=anchor["genome_id"],
        est_union_genes=union, est_core_genes=core, est_accessory_genes=union - core,
        n_low_confidence=nlc, n_equivalent_genomes=n_equiv, consensus_family=cons,
    )


def _equiv_entry(e, rep_identity):
    """One indistinguishable-equivalent organism the representative stands in for (P2).

    `exact_tie` flags a genome whose alignment identity equals the rep's (truly
    indistinguishable by this marker, vs a near-tie kept only under a wider window).
    """
    eid = e["_h"]["identity"]
    return dict(
        genome_id=e["genome_id"], taxon_id=e.get("taxon_id"), organism=e.get("organism"),
        identity=round(eid, 4), species=e.get("species"),
        exact_tie=bool(abs(eid - rep_identity) < 1e-9),
    )


def _clean_selected(r):
    eqs = r.get("equivalents") or []
    return dict(
        rank=r["rank"], genome_id=r["genome_id"], taxon_id=r["taxon_id"],
        organism=r["organism"], identity=r["identity"], align_score=r["align_score"],
        family=r["family"], genus=r["genus"], species=r["species"],
        role=r.get("role"), confidence=r.get("confidence"),
        est_novel_fraction=r.get("est_novel_fraction"), est_genes=r.get("est_genes"),
        gene_set_empty=bool(r.get("gene_set_empty")),  # 16S-only: 0 genes, kept as taxonomic rep
        # P2: the same-species genomes (incl. the source organism in a self-recovery run)
        # this rep is 16S-indistinguishable from and was de-duplicated to represent.
        equivalent_genomes=[_equiv_entry(e, r["_h"]["identity"]) for e in eqs],
    )


def _clean_decision(r):
    out = dict(
        rank=r["rank"], genome_id=r["genome_id"], organism=r["organism"],
        identity=r["identity"], align_score=r["align_score"], coverage=r["coverage"],
        edlib_agreement=r["edlib_agreement"], family=r["family"], genus=r["genus"],
        species=r["species"], disposition=r["disposition"], stage=r["stage"],
        reason=r["reason"],
    )
    if r["disposition"] == "selected":
        out["role"] = r.get("role")
        out["confidence"] = r.get("confidence")
    return out


# --------------------------------------------------------------------------- BV-BRC genes
def bvbrc_gene_provider(cache_path="bvbrc_cache/genome_gene_families.json", family="pgfam_id", timeout=60):
    """Return a cached genome_id -> set(orthologous-family ids) function backed by the
    BV-BRC API. Use as gene_provider= for EXACT novelty / core-accessory tagging.

    PGFam (global protein families) make 'same gene' comparable across genomes. Results
    are cached to disk so the ~21.7k-genome corpus is fetched at most once.
    """
    import os
    import urllib.parse
    import urllib.request

    cache = {}
    if os.path.exists(cache_path):
        cache = {gid: set(v) for gid, v in json.load(open(cache_path)).items()}

    def _fetch(gid):
        """Delegate to the one working implementation rather than keep a second one.

        The previous POST-form request returned HTTP 400 from BV-BRC for every genome
        (verified 2026-10-09: the real provider returned 0 families for a genome with
        3,958), so every call raised and the caller below cached the failure as an
        empty set. prefetch_gene_families.fetch_pgfams is a plain GET with a
        User-Agent, retries and backoff, and is verified working.
        """
        import prefetch_gene_families as _PGF
        return set(_PGF.fetch_pgfams(gid, family=family, timeout=timeout))

    def provider(gid):
        gid = str(gid)
        if gid not in cache:
            try:
                fetched = _fetch(gid)
            except Exception:
                # NEVER persist a failure: an empty set is indistinguishable downstream
                # from a genuinely gene-less genome, and this cache is shared across
                # panels. Serve empty for THIS call, leave the key absent to be retried.
                return set()
            cache[gid] = fetched
            _tmp = cache_path + ".tmp"
            json.dump({g: sorted(v) for g, v in cache.items()}, open(_tmp, "w"))
            os.replace(_tmp, cache_path)   # atomic: never leave a half-written shared cache
        return cache[gid]

    provider.cache = cache  # expose the loaded cache for fetch-free gene counts (P3 tie-break)
    return provider


# ------------------------------------------------------------------- function-string genes
# The function-string counterpart of bvbrc_gene_provider: the SAME selection, keyed on the RAST
# product text instead of BV-BRC PGFam ids, so a genome outside BV-BRC can take part (Andrew,
# 2026-12-22). It is OFF unless a caller asks for it: the shipped default is still the PGFam
# provider, and nothing in this module chooses a key on its own.
#
# WHERE THE KEY ACTUALLY ENTERS SELECTION
#   * union mode (DEFAULT_KNOBS, the shipped standard): the gene sets are never consulted;
#     only gene_count_fn is -- for the P3 species-dedup tie-break (gene-richest conspecific)
#     and for the reported est_genes / gene_set_empty. So the key can change a selection only
#     through a species' representative, never through which species are kept.
#   * legacy reducer (select_all=False): gene_provider gives stage 7 its EXACT novelty and the
#     'no_gene_set' exclusion, so the key is load-bearing there.
# HYPOTHETICAL PROTEINS are one key per spelling, so a genome's hypothetical genes collapse to
# a handful of keys: `hypothetical=` chooses what happens to them (see below).
FUNCTION_HYPOTHETICAL = ("keep", "drop", "split")
#: the keys function_gene_provider accepts, a copy of function_strings.KEYS (asserted there, so
#: this module's CLI can offer them without importing numpy / orjson to do it)
FUNCTION_KEYS = ("pgfam", "string", "role")


def _hyp_key(value, key, wide):
    """Is this key a hypothetical protein? function_strings.is_hypothetical reads a whole
    string, and its wide rule ('ends with hypothetical protein') cannot match a ROLE key, whose
    spaces are gone ('FIG00438003: hypothetical protein' -> 'fig00438003hypotheticalprotein').
    For role keys the wide rule is therefore applied to the key's own spelling, which also
    catches 'conserved hypothetical protein.' (a trailing period defeats the string rule)."""
    import function_strings as _F
    if _F.is_hypothetical(value, wide=wide):
        return True
    return bool(wide and key == "role" and value.endswith("hypotheticalprotein"))


def function_gene_provider(key="role", store=None, *, dirs=None, index=None, strict=True,
                           hypothetical="keep", wide=True, fetch_dir=None, log=None,
                           accept=("bvbrc",)):
    """Return a ``genome_id -> frozenset(function-string keys)`` gene_provider over the fv1
    function-string store (``function_strings.FunctionStore``), for selection runs keyed on
    function strings instead of PGFams.

    key           'role' (THE key: each single function of the string, ModelSEED's split +
                  normalize_role), 'string' (the whole raw string, a comparison arm) or 'pgfam'
                  (the store's own PGFam ids -- for a controlled comparison in which all three
                  arms read ONE source; the shipped PGFam path stays bvbrc_gene_provider).
    store         an open FunctionStore (shared between providers); else one is opened over
                  `dirs` / `index` (function_strings' defaults when they are None).
    strict        True (default): a genome the store cannot answer for stops the run instead of
                  being read as a gene-less genome -- no record raises MissingGenome, a record
                  carrying no value of this key raises KeyNotCarried, and a 'pgfam' key the
                  record cannot answer raises KeyUnavailable. False: all three are counted in
                  ``provider.report()`` and served as an empty set, while ``provider.count``
                  returns None for the first and the third, so union mode reports est_genes as
                  unknown rather than as a gene-less genome (an empty record is a real 0).
    hypothetical  'keep' (default, the string-vote pilot's rule: hypothetical proteins are
                  ordinary keys, so a genome's hypothetical genes collapse onto a few shared
                  keys and add no novelty), 'drop' (named functions only) or 'split' (every
                  hypothetical FEATURE becomes a key of its own, '<gid>#hyp<i>', the opposite
                  bound: each hypothetical gene is fully novel). 'split' reads the record's
                  per-string feature counts, so it is the only mode that opens records; its
                  '<gid>#hyp<i>' keys are counters for the novelty rule and are not functions,
                  so they must not be handed to a vote, a spelling or a genome build.
    wide          with 'drop' / 'split', use the pilot's wider rule (anything ending in
                  'hypothetical protein', incl. 'FIG00438003: hypothetical protein'); False =
                  function_maps' exact rule.
    accept        the annotation sources of the marked record directories the store reads
                  (function_strings.FunctionStore(accept=...)): the default ('bvbrc',) skips a
                  RASTtk (local) directory, so a selection is the BV-BRC one unless the build
                  accepts 'rasttk_local' among its content sources, when the re-annotated genomes
                  are selected on their RASTtk (local) gene sets. An open `store` is used as it is.

    The returned provider carries ``.key``, ``.overlay`` (store.overlay_sources: the sources of
    the marked directories it reads, () for none), ``.store``, ``.count`` (genome_id -> len, or None for
    a genome it could not answer, which gene_count_from_provider picks up), ``.cache``
    ({gid: frozenset, or None for such a genome}) and ``.report()`` (the keys, the hypothetical
    mode, how many genomes were answered, and the missing / empty / unavailable genome ids).
    ``store.ensure(gids)`` before a run indexes a whole batch at once.

    strict=False AND THE LEGACY REDUCER DO NOT MIX. Only ``count`` can say "unknown" (None);
    the gene SET of an unanswered genome is served as an empty frozenset, which the legacy
    reducer (select_all=False) cannot tell from a gene-less genome: it excludes the genome at
    stage 7 with the reason 'no_gene_set' ("no usable CDS set in BV-BRC"), which is wrong --
    the record was merely absent. The genome is in ``provider.report()['missing']``, so the
    run is not silent overall, but its own audit blames the wrong thing. Use strict=True (the
    default) with select_all=False, or ``store.ensure(gids, strict=True)`` before the run.
    """
    import function_strings as _F

    assert FUNCTION_KEYS == _F.KEYS, (FUNCTION_KEYS, _F.KEYS)
    _F._check_key(key)
    if hypothetical not in FUNCTION_HYPOTHETICAL:
        raise ValueError(f"hypothetical must be one of {FUNCTION_HYPOTHETICAL}, not {hypothetical!r}")
    if hypothetical != "keep" and key == "pgfam":
        raise ValueError("a PGFam id is not a function string: hypothetical= applies to "
                         "'string' and 'role' only")
    st = store if store is not None else _F.FunctionStore(
        dirs if dirs is not None else _F.DEFAULT_DIRS,
        index if index is not None else _F.DEFAULT_INDEX,
        fetch_dir=fetch_dir, log=(log if log is not None else (lambda *_a: None)), accept=accept)
    cache, unknown = {}, {"missing": set(), "empty": set(), "unavailable": set()}

    def _keys(gid):
        try:
            ks = st.keys(gid, key)
        except _F.MissingGenome:
            unknown["missing"].add(gid)
            if strict:
                raise
            return None
        except _F.KeyUnavailable:
            unknown["unavailable"].add(gid)
            if strict:
                raise
            return None
        if not ks:
            # a record with no value of this key: 'this genome has no genes' is not what the
            # data says, so the strict run stops here too (the content paths do the same --
            # function_strings.FunctionStore.require)
            unknown["empty"].add(gid)
            if strict:
                raise _F.KeyNotCarried(
                    f"the record of {gid} carries no {key} value, so its gene set cannot be read "
                    f"as an empty one (strict=False counts it instead)")
            return frozenset()
        if hypothetical == "keep":
            return ks
        named = frozenset(v for v in ks if not _hyp_key(v, key, wide))
        if hypothetical == "drop":
            return named
        n_hyp = sum(e["n"] for s, e in st.record(gid)["fn"].items()
                    if _hyp_key(s, "string", wide))
        return named | frozenset(f"{gid}#hyp{i}" for i in range(n_hyp))

    def provider(gid):
        gid = str(gid)
        if gid not in cache:
            cache[gid] = _keys(gid)
        return cache[gid] or frozenset()

    def count(gid):
        gid = str(gid)
        if gid not in cache:
            cache[gid] = _keys(gid)
        v = cache[gid]
        return None if v is None else len(v)

    def report():
        out = {"key": key, "hypothetical": hypothetical, "wide": bool(wide), "strict": bool(strict),
               "genomes_answered": sum(1 for v in cache.values() if v is not None),
               **{k: sorted(v) for k, v in unknown.items()}}
        if st.overlay_sources or st.skipped_dirs:       # only when a marked directory is listed
            out.update(overlay=list(st.overlay_sources), skipped_dirs=list(st.skipped_dirs))
        return out

    provider.key = key
    provider.overlay = st.overlay_sources
    provider.store = st
    provider.cache = cache
    provider.count = count
    provider.report = report
    return provider


def gene_count_from_provider(provider):
    """Fetch-free ``genome_id -> CDS-family count`` from an already-loaded
    ``bvbrc_gene_provider``'s cache (``None`` when the genome isn't cached, so callers
    fall back). Pass as ``gene_count_fn=`` to make the species-dedup tie-break prefer the
    gene-richest conspecific (P3) without any network I/O during selection.

    A provider that carries its own ``count`` (function_gene_provider, whose store answers a
    genome without holding every genome in a dict) is asked through it instead."""
    own = getattr(provider, "count", None)
    if callable(own):
        return own
    cache = getattr(provider, "cache", {}) or {}

    def count(gid):
        v = cache.get(str(gid))
        return len(v) if v is not None else None

    return count


# --------------------------------------------------------------------------- driver
def build_audit(hits, *, knobs=None, gene_provider=None, gene_count_fn=None, limit=0):
    """Run selection over every ASV; return (audit dict, summary dict)."""
    asvs = list(hits)
    if limit:
        asvs = asvs[:limit]
    audit = {}
    tiers, sizes, flagc = Counter(), Counter(), Counter()
    n_excl_stage = Counter()
    for asv in asvs:
        res = select_representatives(hits[asv], knobs=knobs,
                                     gene_provider=gene_provider, gene_count_fn=gene_count_fn)
        audit[asv] = res
        tiers[res["tier"]] += 1
        sizes[res["n_selected"]] += 1
        for fl in res["flags"]:
            flagc[fl.split(":")[0]] += 1
        for d in res["decisions"]:
            if d["disposition"] == "excluded":
                n_excl_stage[d["stage"]] += 1
    n = len(asvs)
    summary = dict(
        n_asvs=n,
        tiers={t: tiers[t] for t in ("species", "genus", "family", "below")},
        handful_sizes=dict(sorted(sizes.items())),
        mean_handful=round(sum(s * c for s, c in sizes.items()) / max(n, 1), 3),
        abstained=sizes.get(0, 0),
        flags=dict(flagc),
        exclusions_by_stage=dict(n_excl_stage.most_common()),
    )
    return audit, summary


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hits", required=True, help="asv_top20_alignment_hits.json (SW hits)")
    ap.add_argument("--out", required=True, help="output audit JSON path")
    ap.add_argument("--gene-provider", choices=["auto", "estimate", "bvbrc", "functions"], default="auto",
                    help="auto = exact (bvbrc) if the gene cache exists else estimator; "
                         "bvbrc = exact (lazily fetches misses); estimate = offline taxonomy estimator; "
                         "functions = the function-string store (--gene-key, --hypothetical)")
    ap.add_argument("--gene-cache", default="bvbrc_cache/genome_gene_families.json")
    # function-string provider (opt-in; the shipped default stays the PGFam one)
    ap.add_argument("--gene-key", choices=list(FUNCTION_KEYS), default="role",
                    help="key of --gene-provider functions: role (single functions, THE key), "
                         "string (whole raw strings) or pgfam (the store's PGFams, for a "
                         "controlled comparison). Ignored by the other providers.")
    ap.add_argument("--hypothetical", choices=list(FUNCTION_HYPOTHETICAL), default="keep",
                    help="hypothetical proteins under --gene-provider functions: keep (one shared "
                         "key, the pilot's rule), drop (named functions only), split (one key per "
                         "hypothetical feature)")
    ap.add_argument("--function-dirs", default=None,
                    help="os.pathsep-separated record directories (default: function_strings' own)")
    ap.add_argument("--function-index", default=None, help="record index (default: function_strings' own)")
    ap.add_argument("--gene-tiebreak", action="store_true",
                    help="consult the gene counts in the union's species-dedup tie-break (P3, "
                         "gene-richest conspecific). OFF by default, as in every shipped CLI run. "
                         "In union mode this is the ONLY way the gene key reaches the selection; "
                         "the legacy reducer uses the gene sets themselves.")
    ap.add_argument("--limit", type=int, default=0, help="first N ASVs (smoke test)")
    # selection-mode pathways (default = exact-tie de-duplicated union; see DEFAULT_KNOBS)
    ap.add_argument("--select-mode", choices=["exact-tie", "graduated", "legacy"], default="exact-tie",
                    help="exact-tie (default standard: union of exact-identity ties, BV-BRC species-deduped); "
                         "graduated (exact ties + a within-window guarded extension); "
                         "legacy (the ordered 8-stage reducer pipeline)")
    ap.add_argument("--window", type=float, default=None,
                    help="identity window below best to union (graduated only; default 0.005)")
    ap.add_argument("--guarded", action="store_true",
                    help="enable the OPTIONAL precision guards (family-coherence firewall + contamination "
                         "budget + cap) on the union")
    ap.add_argument("--cap", type=int, default=6, help="genome cap when --guarded (default 6; 0 = none)")
    ap.add_argument("--knobs-json", default=None,
                    help="JSON file of knob overrides applied LAST (e.g. the ANI-recalibrated "
                         "tiers for whole-genome skani hits — see mag_skani_hits.ANI_KNOBS)")
    add_domain_filter_args(ap)
    args = ap.parse_args()

    # assemble knobs for the chosen pathway (DEFAULT_KNOBS already = exact-tie dedup union)
    knobs = {}
    if args.select_mode == "legacy":
        knobs["select_all"] = False
    elif args.select_mode == "graduated":
        knobs["select_all_window"] = args.window if args.window is not None else 0.005
        knobs["select_all_unconditional_window"] = 0.0  # keep all exact ties; guard the extension
        knobs["select_all_coherence"] = True
        knobs["select_all_contam"] = True
        knobs["select_all_cap"] = args.cap
    elif args.guarded:  # exact-tie + optional guards
        knobs["select_all_coherence"] = True
        knobs["select_all_contam"] = True
        knobs["select_all_cap"] = args.cap
    if args.knobs_json:
        knobs.update(json.load(open(args.knobs_json)))

    t0 = time.perf_counter()
    dom = domain_filter_from_args(args)
    hits = json.load(open(args.hits))
    if args.limit:
        hits = {a: hits[a] for a in list(hits)[:args.limit]}
    # The merged.dmp fix (2026-12-28): a stored hit whose taxid NCBI retired got an EMPTY lineage
    # at alignment time (merged.dmp was not read). Fill those lineages in memory, from the dump
    # of --domain-taxdump when given, else ncbi_taxdump.taxdump_paths(), BEFORE the domain filter
    # and the selection read them; the hit file is not touched. Only those hits change, so the
    # records of a hit file without them are selected exactly as before.
    import ncbi_taxdump as NT
    repair = NT.LineageRepair(paths=domain_taxdump_paths(args))
    try:
        hits = repair.repair(hits)
    except (NT.TaxdumpNotFound, NT.MergedDmpMissing) as exc:
        raise SystemExit(
            f"[lineage] cannot check the hit lineages of {args.hits} for retired NCBI taxon ids "
            f"({type(exc).__name__}: {exc}). Give PRGR_TAXDUMP_DIR (or --domain-taxdump DIR with "
            f"--domain-filter species) at a dump with nodes.dmp, names.dmp and merged.dmp. "
            f"Nothing was written.") from exc
    _dedup_merged_from(repair.paths[2])
    if dom is not None:
        hits = dom.filter_hits(hits)
        dom.resolver.save_if_changed()
    gene_data, fn_meta = "estimated", None
    if args.gene_provider == "functions":
        gp = function_gene_provider(
            args.gene_key, hypothetical=args.hypothetical,
            dirs=(args.function_dirs.split(os.pathsep) if args.function_dirs else None),
            index=args.function_index, log=print)
        gene_data = f"functions:{args.gene_key}" + (
            "" if args.hypothetical == "keep" else f"+hypothetical={args.hypothetical}")
        print(f"[selection] gene_data={gene_data} (store {gp.store.dirs}, index {gp.store.index})")
    else:
        use_exact = args.gene_provider == "bvbrc" or (
            args.gene_provider == "auto" and os.path.exists(args.gene_cache))
        gp = bvbrc_gene_provider(args.gene_cache) if use_exact else None
        if gp:
            gene_data = "bvbrc"
        if args.gene_provider == "auto":
            print(f"[selection] gene_data={'bvbrc (exact)' if gp else 'estimated'} "
                  f"(cache {'found' if gp else 'absent'}: {args.gene_cache})")
    gcf = gene_count_from_provider(gp) if (gp and args.gene_tiebreak) else None
    guarded = " +guarded" if args.guarded and args.select_mode == "exact-tie" else ""
    print(f"[selection] mode={args.select_mode}{guarded}{' +gene-tiebreak' if gcf else ''}")
    audit, summary = build_audit(hits, gene_provider=gp, gene_count_fn=gcf,
                                 knobs=knobs or None, limit=args.limit)
    if args.gene_provider == "functions":
        fn_meta = gp.report()
        brief = {k: (len(v) if isinstance(v, list) else v) for k, v in fn_meta.items()}
        print(f"[selection] function store: {json.dumps(brief)}")

    out = {"_meta": {
        "generated_from": args.hits,
        "scheme": "local SW match+2/mismatch-3/gap_open-5/gap_extend-2",
        "gene_data": gene_data,
        "select_mode": args.select_mode,
        # the hits' lineage repair (above): in every audit written since the merged.dmp fix, so
        # a builder can tell an audit selected from repaired hits (ncbi_taxdump.repair_is_current).
        # Beyond it only the new options add fields, so an existing run's audit differs from
        # before only by this field (and by the records whose hits had a retired taxid)
        "lineage_repair": repair.report(),
        **({"gene_tiebreak": True} if gcf else {}),
        **({"function_store": fn_meta} if fn_meta else {}),
        **({"domain_filter": dom.report()} if dom is not None else {}),
        "knobs": {**DEFAULT_KNOBS, **knobs},
        "summary": summary,
    }, **audit}
    json.dump(out, open(args.out, "w"), indent=1)
    print(f"[selection] {summary['n_asvs']} ASVs -> {args.out} ({time.perf_counter()-t0:.1f}s)")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
