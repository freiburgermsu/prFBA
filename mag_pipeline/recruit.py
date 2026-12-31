"""mag_pipeline.recruit: step 6, recruit unbinned contigs and reads to the refined MAGs
(DESIGN.md section 7).

Inputs: a finished refine run, <run>/final/{bins/, selection.json, refine_summary.tsv,
removed_contigs.tsv} plus <run>/run.json (assembly, depth_dir, own_library, reads1/2,
campaign_dir) and <run>/iter<k>/{hits_mapped.json, audit/panel.tsv}.

1. Leaf plan (plan_leaves). Targets are the final MAGs whose status is not IDENTITY_CONFLICT.
   A reference R credits MAG m (R joins m's leaf through mag_read_lca --genome-groups) only if
   R is m's own reference (final/selection.json 'selected') with skani ANI >= 95 and
   AF_query >= 50 (read from m's hit record in iter<accepted_iteration>/hits_mapped.json; the
   selection record carries no AF), m is a target and not MINORITY_ANCHOR (its own reference is
   not its plurality organism), and no other MAG of the sample selected R (DESIGN wording, every
   final MAG counts, IDENTITY_CONFLICT ones included). A reference that two or more MAGs selected
   at species level (ANI >= 95) is a CLUSTER leaf: mag_read_lca gives an ungrouped reference one
   leaf per GTDB species (build_tree), so leaving it ungrouped makes that leaf the cluster leaf;
   hits to it are credited to the cluster only and never enter a FASTA. Every other reference
   (genus/family-tier or low-AF own references, MINORITY_ANCHOR and IDENTITY_CONFLICT owners,
   references shared below species level, and every audit-panel competitor of every
   iteration) is a DECOY leaf. Every final MAG is a MAG leaf (its own contigs); IDENTITY_CONFLICT
   MAGs stay in the DB as leaves that cannot be credited, so their contigs do not drift to a
   neighbour. exclusive_rule='same_species' (off by default, recorded) also refuses R when any
   other MAG's hit list holds R at ANI >= 95 and AF >= 50 (the nucleotide-LCA calibration's
   "same species as exactly one MAG"); such an R becomes a cluster leaf.
2. DB (build_db): mag_read_lca.py build (subprocess, never edited) over a staging directory of
   symlinks: MAG FASTAs (genome id = file stem = MAG id, --mags) and the planned references from
   cache/ref_contigs/<gid>.fna (fetched by refs.ensure_ref_contigs when missing), lineages as a
   JSON keyed by genome id (GTDB r226 lineages from the hit records / audit panels; MAGs get their
   anchor's lineage down to genus (species/genus tier) or family (family tier), only the domain
   otherwise), --genome-groups {ref: MAG} and --preset asm20 (writes db.asm20.mmi). The DB is
   checked against the plan after the build (cmd_build drops group keys silently) and completed
   by a key file, so an interrupted build is redone and a finished one reused.
3. Unbinned contigs: assembly contigs >= 1 kb whose original id is in no final MAG (including
   contigs the loop removed), named '<sample>__unbinned|<original id>', classified with
   mag_read_lca classify --backend cpu --preset asm20 (default read knobs). The call is
   mag_read_lca's; the evidence per (contig, genome) is recomputed from the slim PAF, which keeps
   every block (aggregate_blocks): mag_read_lca's reliability gate (block >= min_block,
   1 - de >= id_floor), then the gated blocks best first in the call's own order (alignment score,
   then matches: the block that won the call always counts in full). Each block contributes the
   part of its query span no better block covers (the union over ALL gated blocks, DESIGN 4.2),
   minus its inserted query bases pro rata: a block's insertions are query bases aligned to no
   target base, ins = block columns - target span + ambiguous bases (ambiguous = NM - (columns -
   matches), minimap2's own bookkeeping; the slim PAF has no CIGAR, so their position inside the
   block is unknown). aln_frac = contributed aligned query bases / contig length, so a
   non-homologous segment that minimap2 bridges inside one block (asm20 long join: an
   insertion/deletion pair) counts as unaligned, exactly as if the alignment had been split there.
   identity = gap-compressed identity (1 - de, mag_read_lca's definition) weighted by each block's
   contributed aligned bases (used alike for the winner and the runner-up). Recorded beside it in
   call_evidence.tsv: span_frac (union of the query spans, insertions included), ins_bp, and
   matches / identity_columns by DESIGN 4.2's rule as contig_audit.parse_paf applies it since
   2026-12-03 (blocks best first by matches, a block overlapping the kept union by more than 10%
   of its span dropped, kept blocks' matches counted on their uncovered part; identity_columns =
   sum matches / sum columns of the kept blocks), for comparison with step 3 only. Departures from
   parse_paf (step 3), all deliberate: only blocks passing mag_read_lca's gate count; aln_frac
   excludes inserted query bases (parse_paf's union includes them: that is span_frac here);
   identity is 1 - de (mag_read_lca's definition, which the call itself uses); and identity is
   averaged over the same bases aln_frac counts (every gated block's uncovered part, best AS
   first), not over DESIGN 4.2's matches-first kept set, so a weaker block that adds aligned
   bases also weighs in the identity (pilot 2026-12-03: 1 recruit lost, 3 COMP_COV_OUTLIER
   contigs moved to LOW_IDENTITY).
4. Decision per contig (decide_contig), nine statuses:
     UNCLASSIFIED           no alignment passes the reliability gate (or below the family floor)
     LOW_IDENTITY           the call is capped above species (best block identity < t_species),
                            or the winning genome's aggregated identity < 0.95
     AMBIGUOUS              a tie across leaves of different MAGs/species (LCA above species),
                            or the runner-up leaf is within 0.01 identity of the winner
     CLUSTER_CREDIT         species-level call on a cluster leaf (or a tie inside one cluster):
                            credited to the conspecific MAGs jointly, never added to a FASTA
     DECOY                  species-level call on a decoy reference or a non-target MAG
     REMOVED_RETURN_BLOCKED the call is the MAG that removed this contig in the refine loop
     LOW_COVERAGE           aligned fraction (insertions excluded) to the winning genome < 0.50
     COMP_COV_OUTLIER       tnf_z >= 3 or |cov_z| >= 3 against the MAG's contigs (TNF only for
                            contigs >= 2.5 kb; a z that cannot be computed does not fail).
                            tnf_z is the z of the distance to the MAG's TNF centroid, so it is
                            one-sided as in contig_audit (2026-12-03): a contig closer to the
                            centroid than the MAG's own contigs is consistent
     RECRUITED              added to recruit/bins/<mag>.fa as '<mag>|<original id>'
   A tenth status, GATE_REVERTED, is never decided here: recruit_qc gives it to the RECRUITED rows
   of the MAGs its gate reverts (item 6).
   Order of the checks: no call -> UNCLASSIFIED; a call above species -> LOW_IDENTITY when its
   tier is capped, CLUSTER_CREDIT when the tie lies inside one cluster, AMBIGUOUS otherwise; a
   species-level call on a decoy or non-target leaf -> DECOY, on a cluster leaf -> CLUSTER_CREDIT;
   on a target-MAG leaf the checks run in the order REMOVED_RETURN_BLOCKED, LOW_IDENTITY,
   LOW_COVERAGE, AMBIGUOUS (runner-up), COMP_COV_OUTLIER, RECRUITED. The runner-up is the best
   other LEAF (leaf_taxid, so a grouped reference never competes with its own MAG) among leaves
   aligned over >= runner_min_frac (0.25) of the contig.
5. Unbinned reads (optional, --reads): the campaign's unassembled pairs (<S>.unassembled.mask.npy,
   packbits over the raw pairs) plus assembled pairs whose <S>.assembly.mappings.parquet rows all
   fall on contigs outside the final MAGs; extracted from reads1/reads2 with the pair ordinal as
   read id, classified with --backend cpu --preset sr --min-block 50 --cov-min 0.8 --t-species
   0.995; species-leaf calls of target MAGs are RECRUITED. Reads are a membership table
   (recruit/read_assignments.parquet); they never change a FASTA. They use the contig stage's DB
   (same bins_dir and DB parameters, else refused). A head subsample (--reads-max-pairs N, pilots)
   goes to read_assignments.head<N>.parquet and the summary section 'reads_head<N>', never to the
   canonical names that step 8 (cluster.py) reads. The extracted FASTQs carry a key file (mask
   hash, read stamps, max_pairs) and are re-extracted when it does not match.
6. Outputs (recruit/): contig_assignments.tsv (CONTIG_COLUMNS), call_evidence.tsv
   (CALL_EVIDENCE_COLUMNS: the winning genome's evidence of every called contig), bins/<mag>.fa
   (targets: final MAG + recruited contigs), membership.tsv (+ recruited flag),
   read_assignments.parquet (READ_COLUMNS; credit_tier P / L of the RECRUITED pairs, DEFAULT_PARAMS
   read_credit), plan.json, summary.json; recruit_qc() stages
   recruit/bins and runs CheckM2/GUNC into recruit/qc/ (qc.tsv with qc.QC_COLUMNS,
   before_after.tsv). A contig run whose DB differs from the one the read outputs were made with
   deletes those read outputs (their statuses belong to the old DB).
   The gate (recruit_qc -> apply_gate) applies qc.gate's verdict per changed MAG to every step-6
   output: bins_gated/ (the recruited FASTA where accepted, else the final one),
   membership_gated.tsv, and contig_assignments.tsv itself, rewritten IN PLACE (cluster.py reads
   only that path): the RECRUITED rows of a reverted MAG become GATE_REVERTED (not credited, so
   steps 7-8 pool them; mag kept, reason names the verdict), every other row is unchanged byte for
   byte. The gated table is always derived from the pre-gate copy contig_assignments.pregate.tsv
   (PREGATE_TABLE, beside the table: no rebuilt subdirectory holds it; made from the ungated table
   by the first gate run, right before it rewrites the table), so a second gate run writes the
   same bytes. recruit_qc checks its inputs before any QC work (check_pregate: the table is the
   copy or a gating of it, its RECRUITED rows are membership.tsv's, and every MAG with a
   RECRUITED row is among the changed MAGs it checks) and writes no gate output until
   CheckM2/GUNC have given their verdict, so a recruit-qc that is refused or fails leaves the
   gate state as it found it. qc/gate.json records the verdict, the sha256 of the pre-gate and of
   the gated table, the rows changed per MAG and the sha256 of bins_gated/ and
   membership_gated.tsv; gate_state() judges these files for fragments.py and pipeline.py, which
   refuse a stale, legacy (no contig_table record) or incomplete gate, and names the remedy:
   recruit-qc, or the recruit contig stage when recruit-qc would refuse the files too.
   A contig-stage run clears the gate state (clear_gate_state: GATE_STATE, gate.json
   first) right before it writes its fresh, ungated table; the digest-keyed CheckM2/GUNC outputs
   stay. Read pairs are not gated: the DB they are classified against is the contig stage's
   (same key), built from bins_dir (default final/bins, never under recruit/bins:
   check_out_dir), so their MAG leaves are the final MAGs, and a pair never changes a FASTA; a
   pair credited to a reverted MAG stays credited to its final version, which bins_gated/ holds.
7. Safety: out_dir must be <run>/recruit (or below it) or lie outside the run directory, and no
   input FASTA may lie under a directory a stage rebuilds from scratch (out_dir/bins, db,
   bins_gated, qc) (check_out_dir; build_db checks its own inputs). Parameter dicts are validated
   (check_params): an unknown key is an error, never a silent default.
"""
from __future__ import annotations

import collections
import gzip
import hashlib
import json
import math
import os
import resource
import shutil
import time

import numpy as np

from . import common as C
from . import contig_audit as A
from . import refs as R
from . import runs as RU

import mag_skani_hits as MSH            # noqa: E402  (prFBA root is on sys.path via common)

LCA_SCRIPT = os.path.join(C.PRFBA, "mag_read_lca.py")
CONTIG_COLUMNS = ("contig", "length", "mag", "identity", "aln_frac", "runner_up_identity",
                  "tnf_z", "cov_z", "status", "reason")
READ_COLUMNS = ("read_ordinal", "mag", "identity", "tier", "status", "credit_tier")
#: Two-tier read credit (Andrew 2026-12-08: "separate accounting for reads that match precisely but also reads that
#: match at a lower threshold"; thresholds adopted ~7:35 PM CST, analysis/read_credit_tiers/README.md §10-11).
CREDIT_TIERS = ("P", "L")
CALL_EVIDENCE_COLUMNS = ("contig", "length", "best_genome", "n_blocks", "aln_frac", "span_frac",
                         "ins_bp", "identity", "identity_columns", "matches",
                         "runner_up_genome", "runner_up_identity", "runner_up_aln_frac")
RECRUIT_MEMBERSHIP_COLUMNS = RU.MEMBERSHIP_COLUMNS + ("recruited", "recruited_via",
                                                     "mag_aln_frac")
EXCLUSIVE_RULES = ("design", "same_species")
REBUILT_SUBDIRS = ("bins", "db", "bins_gated", "qc")   # out_dir subdirectories rebuilt from scratch
GATE_REVERTED = "GATE_REVERTED"       # a RECRUITED row of a MAG that recruit-qc's gate reverted
PREGATE_TABLE = "contig_assignments.pregate.tsv"   # the ungated step-6 table, kept by recruit-qc
PARQUET_META_KEY = b"mag_pipeline.recruit"
INS_NOTE_BP = 100        # recruits whose winning blocks hold >= this many inserted bp (summary)
EVIDENCE_DEFINITION = (
    "per (contig, genome), mag_read_lca-gated PAF blocks best first by AS then matches; each adds "
    "the part of its query span no better block covers, minus its inserted query bases pro rata "
    "(ins = columns - target span + ambiguous); aln_frac = aligned query bases / contig length "
    "(union over all gated blocks, insertions excluded); identity = 1 - de weighted by those "
    "aligned bases; call_evidence.tsv adds span_frac (insertions included), ins_bp, and "
    "matches / identity_columns by DESIGN 4.2's rule (contig_audit.parse_paf: best first by "
    "matches, >10% overlap with the kept union dropped, uncovered-part matches; sum matches / "
    "sum columns of the kept blocks), diagnostic only")
OVERLAP_FRAC = 0.5      # a recruit aligned over >= this fraction to the MAG's own contigs
                        # duplicates MAG sequence (diagnostic in summary.json; not a status)
WINNERS = ("own_contigs", "grouped_reference")      # what a RECRUITED contig aligned best to
STATUSES = {
    "RECRUITED": "added to the MAG's FASTA (contigs) / credited to the MAG (reads: best and tied genomes on "
                 "one target-MAG leaf at best_identity >= read_credit t_L; credit_tier P at >= t_P, else L)",
    "CLUSTER_CREDIT": "species-level call on a reference shared by >= 2 conspecific MAGs; credited "
                      "to the cluster only, never added to a FASTA",
    "AMBIGUOUS": "tie across leaves (LCA above species) or runner-up leaf within the margin",
    "LOW_IDENTITY": "identity below the species threshold (tier-capped call or aggregated identity)",
    "LOW_COVERAGE": "union aligned fraction to the winning genome below min_aln_frac",
    "DECOY": "species-level call on a decoy reference or a non-target (IDENTITY_CONFLICT) MAG",
    "REMOVED_RETURN_BLOCKED": "the call is the MAG that removed this contig in the refine loop",
    "COMP_COV_OUTLIER": "composition or coverage outlier against the MAG (|z| >= 3)",
    "UNCLASSIFIED": "no alignment passing the reliability gate (or below the family floor)",
    GATE_REVERTED: "RECRUITED by step 6, but recruit-qc's gate reverted the MAG to its final FASTA: "
                   "not credited (steps 7-8 pool it); set by recruit_qc, never by decide_contig",
}
DEFAULT_PARAMS = {
    "min_len": 1000,                 # unbinned contigs >= this length
    "group_ani": 0.95, "group_af": 50.0,          # grouping rule (skani identity fraction, AF %)
    "exclusive_rule": "design",      # 'design' | 'same_species' (see module docstring)
    "min_identity": 0.95, "min_aln_frac": 0.50, "runner_margin": 0.01, "runner_min_frac": 0.25,
    "comp_cov": True, "tnf_z": 3.0, "cov_z": 3.0, "min_len_tnf": 2500,
    "contig_preset": "asm20", "contig_knobs": {},  # mag_read_lca DEFAULT_READ_KNOBS otherwise
    "read_preset": "sr", "read_knobs": {"min_block": 50, "cov_min": 0.8, "t_species": 0.995},
    "mm_args": "-N 50 -p 0.5",
    # read credit tiers: a pair whose best and tied genomes sit on one target-MAG leaf is RECRUITED at
    # best_identity >= t_L (credit_tier P at >= t_P, else L); None = the species-leaf rule alone
    "read_credit": {"t_P": 0.98, "t_L": 0.96},
}
LENGTH_BANDS = ((1000, 2500), (2500, 5000), (5000, 10000), (10000, 50000), (50000, None))
EPS = 1e-9


class StaleGate(RuntimeError):
    """The step-6 gate state (qc/gate.json, the pre-gate copy, bins_gated/,
    membership_gated.tsv) does not describe the current contig table, or is incomplete."""


def _lca():
    """mag_read_lca imported read-only (never edited): DEFAULT_READ_KNOBS and build_tree."""
    import mag_read_lca as M
    return M


def length_band(L):
    """'1k-2.5k', '2.5k-5k', '5k-10k', '10k-50k', '>=50k' (or '<1k')."""
    for lo, hi in LENGTH_BANDS:
        if L >= lo and (hi is None or L < hi):
            return f"{lo / 1000:g}k-{hi / 1000:g}k" if hi else f">={lo / 1000:g}k"
    return f"<{LENGTH_BANDS[0][0] / 1000:g}k"


def _rss_mb():
    """Peak RSS (MB) of this process and of its largest finished child so far."""
    s = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    c = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024
    return round(s, 1), round(c, 1)


# ============================================================================ checks
def check_params(params):
    """Validate a recruit parameter dict (overrides of DEFAULT_PARAMS): ValueError on an unknown
    key, an exclusive_rule outside EXCLUSIVE_RULES, or knobs that are not a dict of mag_read_lca
    DEFAULT_READ_KNOBS keys. Returns the dict."""
    p = dict(params or {})
    bad = sorted(set(p) - set(DEFAULT_PARAMS))
    if bad:
        raise ValueError(f"unknown recruit parameter(s) {bad}; known: {sorted(DEFAULT_PARAMS)}")
    if "exclusive_rule" in p and p["exclusive_rule"] not in EXCLUSIVE_RULES:
        raise ValueError(f"exclusive_rule must be one of {EXCLUSIVE_RULES}, "
                         f"not {p['exclusive_rule']!r}")
    if p.get("read_credit") is not None:
        rc = p["read_credit"]
        if not (isinstance(rc, dict) and set(rc) == {"t_P", "t_L"}):
            raise ValueError(f"read_credit must be None or {{'t_P': x, 't_L': y}}, not {rc!r}")
        ts = {**DEFAULT_PARAMS["read_knobs"], **(p.get("read_knobs") or {})}.get("t_species", 0.995)
        if not 0.80 <= float(rc["t_L"]) <= float(rc["t_P"]) <= float(ts):
            raise ValueError(f"read_credit needs 0.80 <= t_L <= t_P <= t_species ({ts}), not {rc}")
    for k in ("contig_knobs", "read_knobs"):
        if k in p:
            if not isinstance(p[k], dict):
                raise ValueError(f"{k} must be a dict of mag_read_lca knobs, not {p[k]!r}")
            unknown = sorted(set(p[k]) - set(_lca().DEFAULT_READ_KNOBS))
            if unknown:
                raise ValueError(f"{k}: unknown mag_read_lca knob(s) {unknown}")
    return p


def parse_params(tokens):
    """['KEY=VALUE', ...] (CLI --param) -> a validated parameter dict (check_params)."""
    from .synth import parse_knob
    return check_params(dict(parse_knob(t) for t in tokens or []))


def parse_gate(tokens):
    """['KEY=VALUE', ...] (recruit-qc --gate) -> a dict of qc.GATE overrides; ValueError on an
    unknown key."""
    from . import qc as Q
    from .synth import parse_knob
    g = dict(parse_knob(t) for t in tokens or [])
    bad = sorted(set(g) - set(Q.GATE))
    if bad:
        raise ValueError(f"unknown gate parameter(s) {bad}; known: {sorted(Q.GATE)}")
    return g


def _under(path, root):
    return path == root or path.startswith(root.rstrip(os.sep) + os.sep)


def check_out_dir(out_dir, run_dir, bins_dir=None):
    """Refuse an output directory whose rewrites could delete inputs: out_dir must be
    <run>/recruit (or below it) or lie outside the run directory (never the run dir, final/ or an
    iteration), must not contain the run directory, and bins_dir (the MAG FASTAs put in the DB)
    must not lie under out_dir/{bins, db, bins_gated, qc}, which are rebuilt from scratch.
    Paths are compared after resolving symlinks. Returns out_dir."""
    od, rd = os.path.realpath(out_dir), os.path.realpath(run_dir)
    if _under(od, rd) and not _under(od, os.path.join(rd, "recruit")):
        raise ValueError(f"out_dir {out_dir} lies inside the run directory {run_dir} outside "
                         f"its recruit/ subdirectory (final/, iter<k>/ and the run's own files "
                         f"are never written by step 6)")
    if _under(rd, od):
        raise ValueError(f"out_dir {out_dir} contains the run directory {run_dir}")
    if bins_dir is not None:
        bd = {os.path.realpath(bins_dir), os.path.abspath(bins_dir)}
        for sub in REBUILT_SUBDIRS:
            roots = {os.path.realpath(os.path.join(out_dir, sub)),
                     os.path.abspath(os.path.join(out_dir, sub))}
            if any(_under(b, r) for b in bd for r in roots):
                raise ValueError(f"bins_dir {bins_dir} lies under {os.path.join(out_dir, sub)}, "
                                 f"which step 6 deletes and rebuilds: use another --out-dir")
    return out_dir


# ============================================================================ final run
def load_final(run_dir):
    """Everything step 6 reads from a finished refine run (read-only):
    {run_dir, run, sample, final_dir, bins, mags, status, selection, accepted, hits, removed_by,
    panel, iterations, qc_final}. hits[m] is m's hit record at its accepted iteration;
    removed_by maps an ORIGINAL contig id to the MAGs that removed it (final/removed_contigs.tsv);
    panel is the union of iter<k>/audit/panel.tsv rows over every iteration (gid -> row)."""
    run_dir = os.path.abspath(run_dir)
    fin = os.path.join(run_dir, "final")
    for f in ("selection.json", "refine_summary.tsv"):
        if not os.path.exists(os.path.join(fin, f)):
            raise FileNotFoundError(f"{fin}/{f} missing: the refine loop has not finalized")
    run = RU.load_run(run_dir)
    sel = C.read_json(os.path.join(fin, "selection.json"))
    summ = {r["mag"]: r for r in C.read_tsv(os.path.join(fin, "refine_summary.tsv"))}
    bins = os.path.join(fin, "bins")
    mags = RU.list_mags(bins)
    missing = sorted(set(mags) - set(sel))
    if missing:
        raise KeyError(f"MAGs in {bins} without a final selection record: {missing[:5]}")
    status = {m: (summ.get(m) or {}).get("status") or "" for m in mags}
    accepted = {m: int(sel[m].get("accepted_iteration", 0) or 0) for m in mags}
    hits, cache = {}, {}
    for m in mags:
        j = accepted[m]
        if j not in cache:
            p = os.path.join(RU.iter_dir(run_dir, j), "hits_mapped.json")
            cache[j] = C.read_json(p) if os.path.exists(p) else {}
        hits[m] = cache[j].get(m) or {}
    removed_by = collections.defaultdict(set)
    rp = os.path.join(fin, "removed_contigs.tsv")
    if os.path.exists(rp):
        for r in C.read_tsv(rp):
            removed_by[C.split_contig_name(r["contig"])[1]].add(r["mag"])
    iters = sorted(int(d[4:]) for d in os.listdir(run_dir)
                   if d.startswith("iter") and d[4:].isdigit())
    panel = {}
    for k in iters:
        p = os.path.join(RU.iter_dir(run_dir, k), "audit", "panel.tsv")
        if os.path.exists(p):
            for row in C.read_tsv(p):
                panel.setdefault(str(row["gid"]), row)
    qc_by_iter = {}
    for j in sorted(set(accepted.values())):
        p = os.path.join(RU.iter_dir(run_dir, j), "qc", "qc.tsv")
        qc_by_iter[j] = {r["mag"]: r for r in C.read_tsv(p)} if os.path.exists(p) else {}
    qc_rows = {m: qc_by_iter[accepted[m]].get(m) for m in mags}
    return {"run_dir": run_dir, "run": run, "sample": run.get("sample"), "final_dir": fin,
            "bins": bins, "mags": mags, "status": status, "summary": summ, "selection": sel,
            "accepted": accepted, "hits": hits, "removed_by": dict(removed_by), "panel": panel,
            "iterations": iters, "qc_final": qc_rows}


def ref_hit(hit_rec, gid):
    """The MAG's best skani hit (highest identity) to BV-BRC genome gid, or None."""
    best = None
    for h in (hit_rec or {}).get("top20") or []:
        if str(h.get("genome_id")) == str(gid) and (best is None
                                                    or h["identity"] > best["identity"]):
            best = h
    return best


# ============================================================================ leaf plan
def plan_leaves(selection, hits, status, panel_gids=(), params=None):
    """The grouping rule (module docstring, item 1) -> plan dict:
      groups   {gid: mag}          references that credit exactly one MAG (its leaf)
      clusters {gid: [mags]}       shared species-level references (one cluster leaf each)
      decoys   {gid: reason}       every other reference (own leaf per GTDB species)
      selectors {gid: {mag: {identity, af_query, species}}}
      per_mag  {mag: {target, status, tier, grouped, clusters, decoy_refs}}
      same_species_changes [gids]  references the 'same_species' rule treats differently
    selection: {mag: final selection record}; hits: {mag: hit record at its accepted iteration};
    status: {mag: final refine status}; panel_gids: audit-panel genome ids (any iteration)."""
    p = {**DEFAULT_PARAMS, **(params or {})}
    mags = sorted(selection)
    targets = {m for m in mags if status.get(m) != "IDENTITY_CONFLICT"}
    selectors = collections.defaultdict(dict)
    for m in mags:
        for s in (selection[m] or {}).get("selected") or []:
            g = str(s["genome_id"])
            h = ref_hit(hits.get(m), g) or {}
            ident = h.get("identity", s.get("identity"))
            af = h.get("af_query")
            selectors[g][m] = {"identity": ident, "af_query": af,
                               "species": ident is not None and ident >= p["group_ani"] - EPS}

    def same_species_others(g, m):
        out = []
        for o in mags:
            if o == m:
                continue
            h = ref_hit(hits.get(o), g)
            if h and h["identity"] >= p["group_ani"] - EPS and \
                    (h.get("af_query") or 0) >= p["group_af"] - EPS:
                out.append(o)
        return out

    groups, clusters, decoys, changes = {}, {}, {}, []
    for g in sorted(selectors):
        sm = selectors[g]
        species = sorted(m for m, v in sm.items() if v["species"])
        if len(sm) == 1:
            (m, v), = sm.items()
            why = None
            if m not in targets:
                why = f"own reference of {m} (IDENTITY_CONFLICT: not a target)"
            elif status.get(m) == "MINORITY_ANCHOR":
                why = f"own reference of {m} (MINORITY_ANCHOR: not its plurality organism)"
            elif not v["species"]:
                why = f"own reference of {m} at ANI {v['identity']} < {p['group_ani']}"
            elif v["af_query"] is None:
                why = f"own reference of {m}: AF_query unknown (not in its hit list)"
            elif v["af_query"] < p["group_af"] - EPS:
                why = f"own reference of {m} at AF_query {v['af_query']} < {p['group_af']:g}"
            if why:
                decoys[g] = why
                continue
            others = same_species_others(g, m)
            if others:
                changes.append(g)
                if p["exclusive_rule"] == "same_species":
                    clusters[g] = sorted([m] + others)
                    continue
            groups[g] = m
        elif len(species) >= 2:
            clusters[g] = species
        else:
            decoys[g] = (f"shared by {len(sm)} MAGs ({';'.join(sorted(sm))}), "
                         f"{len(species)} at species level: not exclusive, not a cluster")
    for g in sorted(map(str, panel_gids)):
        if g not in selectors:
            decoys[g] = "audit-panel competitor"
    per_mag = {}
    for m in mags:
        rec = selection[m] or {}
        per_mag[m] = {
            "target": m in targets, "status": status.get(m, ""), "tier": rec.get("tier"),
            "own_refs": [str(s["genome_id"]) for s in rec.get("selected") or []],
            "grouped": sorted(g for g, o in groups.items() if o == m),
            "clusters": sorted(g for g, ms in clusters.items() if m in ms),
        }
        per_mag[m]["ref_class"] = ("grouped" if per_mag[m]["grouped"] else
                                   "cluster" if per_mag[m]["clusters"] else
                                   "own_decoy" if per_mag[m]["own_refs"] else "no_reference")
    return {"groups": groups, "clusters": clusters, "decoys": decoys,
            "selectors": {g: dict(v) for g, v in selectors.items()}, "per_mag": per_mag,
            "targets": sorted(targets), "same_species_changes": changes,
            "exclusive_rule": p["exclusive_rule"],
            "rule": ("credit iff own reference at ANI >= %g and AF_query >= %g, owner a target and "
                     "not MINORITY_ANCHOR, selected by no other MAG; cluster iff >= 2 MAGs selected "
                     "it at ANI >= %g; else decoy" % (p["group_ani"], p["group_af"],
                                                       p["group_ani"]))}


def plan_refs(plan):
    return sorted(set(plan["groups"]) | set(plan["clusters"]) | set(plan["decoys"]))


# ============================================================================ lineages
def lineage_index(hits, panel):
    """{gid: (GTDB lineage string, accession)} from every MAG's hit list, then the audit panels."""
    idx = {}
    for rec in hits.values():
        for h in (rec or {}).get("top20") or []:
            g = str(h["genome_id"])
            if g not in idx and h.get("lineage_gtdb"):
                idx[g] = (h["lineage_gtdb"], h.get("gtdb_accession"))
    for g, row in (panel or {}).items():
        if g not in idx and row.get("gtdb_lineage"):
            idx[g] = (row["gtdb_lineage"], row.get("gtdb_accession"))
    return idx


def _ranks(lineage):
    return dict(MSH.split_lineage(lineage)) if lineage else {r: "" for r in MSH.RANKS}


def lineages(mags, refs, selection, hits, status, panel=None):
    """{genome id: {domain..species}} for every genome of the DB (refs: GTDB r226 lineage, blank
    when unknown; MAGs: the anchor's lineage down to genus (species/genus tier) or family (family
    tier); MINORITY_ANCHOR, IDENTITY_CONFLICT and abstained MAGs only get a domain). Returns
    (lineages, sources) where sources counts how each reference lineage was found."""
    idx = lineage_index(hits, panel)
    out, src = {}, collections.Counter()
    for g in refs:
        lin, acc = idx.get(str(g), (None, None))
        if lin:
            src["hit_or_panel"] += 1
            out[str(g)] = _ranks(lin)
            continue
        got = R.gtdb_lineage(acc) if acc else {}
        src["gtdb_taxonomy" if got else "missing"] += 1
        out[str(g)] = {r: got.get(r, "") for r in MSH.RANKS}
    for m in mags:
        rec = selection.get(m) or {}
        sel = rec.get("selected") or []
        anchor = str(sel[0]["genome_id"]) if sel else None
        tier = rec.get("tier")
        depth = "genus" if tier in ("species", "genus") else "family" if tier == "family" \
            else "domain"
        if status.get(m) in ("MINORITY_ANCHOR", "IDENTITY_CONFLICT") or not anchor:
            depth = "domain"
        lin = idx.get(anchor, (None, None))[0] if anchor else None
        if not lin:                              # domain of the best hit, if any
            top = (hits.get(m) or {}).get("top20") or []
            lin = top[0].get("lineage_gtdb") if top else None
        full = _ranks(lin)
        cut = MSH.RANKS.index(depth)
        out[m] = {r: (full.get(r, "") if i <= cut else "") for i, r in enumerate(MSH.RANKS)}
    return out, dict(src)


# ============================================================================ DB
def _key_hash(obj):
    import hashlib
    return hashlib.sha256(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()


def _stamp_fast(path):
    """{path, size, mtime_ns}: a cheap stamp for large inputs that are never rewritten."""
    st = os.stat(path)
    return {"path": os.path.abspath(path), "size": st.st_size, "mtime_ns": st.st_mtime_ns}


def _fasta_key(path):
    st = os.stat(path)
    return {"size": st.st_size, "sha256": C.sha256_file(path)}


def db_build_key(mag_fastas, ref_fastas, lin, groups, *, preset="asm20", index=True):
    """The key of a recruitment DB (build_key.json holds its hash, summary.json's db_key):
    content of every input FASTA, lineages, groups, preset, index flag, mag_read_lca.py and
    minimap2."""
    return {"mags": {m: _fasta_key(p) for m, p in sorted(mag_fastas.items())},
            "refs": {g: _fasta_key(p) for g, p in sorted(ref_fastas.items())},
            "lineages": lin, "groups": groups, "preset": preset, "index": bool(index),
            "mag_read_lca": C.sha256_file(LCA_SCRIPT), "minimap2": C.MINIMAP2}


def build_db(db_dir, mag_fastas, ref_fastas, lin, groups, *, threads=4, preset="asm20",
             index=True, key=None):
    """mag_read_lca build of a recruitment DB in db_dir (resumable: reused when its key matches).
    mag_fastas {mag: path}; ref_fastas {gid: path}; lin {genome: ranks}; groups {gid: mag};
    key: db_build_key() of these inputs when the caller computed it already. Inputs are staged as
    symlinks under db_dir/inputs/ (the cache holds every reference); an input FASTA under db_dir
    itself is refused (a stale DB is deleted before the build). Returns the build_info dict."""
    db_dir = os.path.abspath(db_dir)
    C.check_writable(os.path.join(db_dir, "x"))
    roots = {db_dir, os.path.realpath(db_dir)}
    for path in list(mag_fastas.values()) + list(ref_fastas.values()):
        if any(_under(q, r) for q in (os.path.abspath(path), os.path.realpath(path))
               for r in roots):
            raise ValueError(f"input FASTA {path} lies under the DB directory {db_dir}, which a "
                             f"rebuild deletes")
    key = key or db_build_key(mag_fastas, ref_fastas, lin, groups, preset=preset, index=index)
    kpath = os.path.join(db_dir, "build_key.json")
    if os.path.exists(kpath) and os.path.exists(os.path.join(db_dir, "build_info.json")):
        if C.read_json(kpath).get("hash") == _key_hash(key):
            C.log(f"reusing DB {db_dir}", "recruit")
            return C.read_json(os.path.join(db_dir, "build_info.json"))
    if os.path.isdir(db_dir):
        shutil.rmtree(db_dir)                 # partial or stale: the key file is written last
    ind = os.path.join(db_dir, "inputs")
    for sub, items, ext in (("mags", mag_fastas, ".fa"), ("refs", ref_fastas, ".fna")):
        d = os.path.join(ind, sub)
        os.makedirs(d)
        for gid, path in items.items():
            os.symlink(os.path.abspath(path), os.path.join(d, f"{gid}{ext}"))
    C.write_json(os.path.join(ind, "lineages.json"), lin)
    C.write_json(os.path.join(ind, "groups.json"), groups)
    cmd = [C.PYTHON, LCA_SCRIPT, "--minimap2", C.MINIMAP2, "build",
           "--genomes", os.path.join(ind, "mags"), "--mags", os.path.join(ind, "mags"),
           "--taxonomy", os.path.join(ind, "lineages.json"),
           "--genome-groups", os.path.join(ind, "groups.json"),
           "--preset", preset, "--threads", str(threads), "--out", db_dir]
    if ref_fastas:
        cmd[cmd.index("--mags"):cmd.index("--mags")] = ["--genomes", os.path.join(ind, "refs")]
    if not index:
        cmd.append("--no-index")
    C.run(cmd, log_path=os.path.join(db_dir, "build.log"))
    info = C.read_json(os.path.join(db_dir, "build_info.json"))
    C.write_json(kpath, {"hash": _key_hash(key), "created": C.now_ct(),
                         "n_mags": len(mag_fastas), "n_refs": len(ref_fastas)})
    return info


def load_leaves(db_dir, plan, targets):
    """(genome -> leaf taxid, leaf taxid -> info) from the DB's genomes.tsv. info: kind ('mag' a
    target MAG, 'nontarget' a non-target MAG, 'cluster', 'decoy'), mag, members, genomes, name."""
    rows = C.read_tsv(os.path.join(db_dir, "genomes.tsv"))
    genome_leaf, leaves = {}, {}
    for r in rows:
        t = int(r["leaf_taxid"])
        genome_leaf[r["genome"]] = t
        info = leaves.setdefault(t, {"kind": None, "mag": None, "members": [], "genomes": [],
                                     "name": r["leaf_name"]})
        info["genomes"].append(r["genome"])
        if r["kind"] == "mag":
            info["mag"] = r["genome"]
            info["kind"] = "mag" if r["genome"] in targets else "nontarget"
    for t, info in leaves.items():
        if info["kind"] is None:
            cl = [g for g in info["genomes"] if g in plan["clusters"]]
            if cl:
                info["kind"] = "cluster"
                info["members"] = sorted({m for g in cl for m in plan["clusters"][g]})
            else:
                info["kind"] = "decoy"
    return genome_leaf, leaves


def verify_db(db_dir, plan, mags, refs):
    """Fail loudly when the DB does not hold the leaf plan (missing genomes, a dropped group, a
    cluster or decoy reference sharing a MAG leaf)."""
    rows = {r["genome"]: r for r in C.read_tsv(os.path.join(db_dir, "genomes.tsv"))}
    errs = []
    for m in mags:
        if m not in rows or rows[m]["kind"] != "mag":
            errs.append(f"MAG {m} missing or not kind=mag")
    mag_leaf = {rows[m]["leaf_taxid"] for m in mags if m in rows}
    for g in refs:
        r = rows.get(g)
        if r is None or r["kind"] != "ref" or r["included"] != "1":
            errs.append(f"reference {g} missing from the DB")
            continue
        if g in plan["groups"]:
            m = plan["groups"][g]
            if r["group"] != m or m not in rows or r["leaf_taxid"] != rows[m]["leaf_taxid"]:
                errs.append(f"reference {g} should share {m}'s leaf (group {r['group']!r})")
        elif r["group"] or r["leaf_taxid"] in mag_leaf:
            errs.append(f"reference {g} ({'cluster' if g in plan['clusters'] else 'decoy'}) "
                        f"sits on a MAG leaf")
    if errs:
        raise RuntimeError(f"DB {db_dir} does not match the leaf plan: " + "; ".join(errs[:10]))
    return True


# ============================================================================ classify
def classify_cmd(db, query, out_prefix, *, preset, threads, knobs=None, reads2=None,
                 mm_args=None):
    """The mag_read_lca classify command; always --backend cpu (no GPU work on FM)."""
    cmd = [C.PYTHON, LCA_SCRIPT, "--minimap2", C.MINIMAP2, "classify", "--db", db,
           "--reads", query, "--out", out_prefix, "--backend", "cpu", "--preset", preset,
           "--threads", str(threads), "--gz"]
    if reads2:
        cmd += ["--reads2", reads2]
    if mm_args and mm_args != DEFAULT_PARAMS["mm_args"]:
        cmd.append(f"--mm-args={mm_args}")
    for k, v in sorted((knobs or {}).items()):
        cmd += ["--" + k.replace("_", "-"), str(v)]
    assert "--backend" in cmd and cmd[cmd.index("--backend") + 1] == "cpu"
    return cmd


def run_classify(db, query, out_prefix, *, preset, threads, knobs=None, reads2=None,
                 mm_args=None, key_extra=None):
    """Run classify unless <prefix>.key.json matches (resumable). Returns the summary dict."""
    C.check_writable(out_prefix + ".reads.tsv.gz")
    os.makedirs(os.path.dirname(os.path.abspath(out_prefix)), exist_ok=True)
    key = {"db": C.read_json(os.path.join(db, "build_key.json")).get("hash")
           if os.path.exists(os.path.join(db, "build_key.json")) else os.path.abspath(db),
           "query": _fasta_key(query) if os.path.getsize(query) < 2 << 30 else
           {"size": os.path.getsize(query), "mtime_ns": os.stat(query).st_mtime_ns},
           "reads2": os.path.getsize(reads2) if reads2 else None, "preset": preset,
           "knobs": knobs or {}, "mm_args": mm_args or DEFAULT_PARAMS["mm_args"],
           **(key_extra or {})}
    kpath = out_prefix + ".key.json"
    outs = [out_prefix + s for s in (".reads.tsv.gz", ".paf.gz", ".summary.json")]
    if os.path.exists(kpath) and all(map(os.path.exists, outs)) and \
            C.read_json(kpath).get("hash") == _key_hash(key):
        C.log(f"reusing classify output {out_prefix}", "recruit")
        return C.read_json(out_prefix + ".summary.json")
    for f in outs + [kpath]:
        if os.path.exists(f):
            os.remove(f)
    cmd = classify_cmd(db, query, out_prefix, preset=preset, threads=threads, knobs=knobs,
                       reads2=reads2, mm_args=mm_args)
    C.run(cmd, log_path=out_prefix + ".classify.log")
    C.write_json(kpath, {"hash": _key_hash(key), "created": C.now_ct(), "cmd": cmd})
    return C.read_json(out_prefix + ".summary.json")


def parse_call(f):
    """A mag_read_lca reads.tsv row (split fields) -> call dict."""
    tied = [t for t in f[10].split(",") if t and t != "..."] if len(f) > 10 else []
    return {"status": f[0], "id": f[1], "taxid": int(f[2] or 0),
            "best_identity": float(f[4]) if f[4] else None, "n_tied": int(f[9] or 0),
            "tied": tied, "tied_truncated": f[10].endswith(",..."), "tier": f[12],
            "reason": f[13], "best_genome": f[14], "second_genome": f[15],
            "second_identity": float(f[17]) if f[17] else None, "node_name": f[18],
            "node_rank": f[19]}


def iter_calls(reads_tsv):
    with C.open_text(reads_tsv) as fh:
        for line in fh:
            if not line.startswith("#"):
                yield parse_call(line.rstrip("\n").split("\t"))


# ============================================================================ PAF evidence
def _tag(fields, key):
    for t in fields[12:]:
        if t.startswith(key):
            return t[len(key):]
    return None


def lca_genome(target):
    """'<genome>::<contig>' (mag_read_lca DB names) -> genome id."""
    return target.split("::", 1)[0]


def paf_block(f):
    """One PAF line (split fields) -> block dict: AS (matches when the tag is absent, as in
    mag_read_lca), matches (column 10), cols (column 11: alignment columns, ambiguous bases
    excluded by minimap2), ident (1 - de; matches / cols without de), qs, qe, ins (query bases
    in insertions = cols - target span + ambiguous bases, ambiguous = NM - (cols - matches);
    without NM the ambiguous count is taken as 0; clamped to [0, query span]) and aligned (query
    span - ins: query bases aligned to a target base)."""
    m, bl = int(f[9]), int(f[10])
    qs, qe = int(f[2]), int(f[3])
    de = _tag(f, "de:f:")
    nm = _tag(f, "NM:i:")
    AS = _tag(f, "AS:i:")
    ambi = max(0, int(nm) - (bl - m)) if nm is not None else 0
    qspan = qe - qs
    ins = min(max(0, bl - (int(f[8]) - int(f[7])) + ambi), max(0, qspan))
    return {"AS": int(AS) if AS is not None else m, "matches": m, "cols": bl,
            "ident": 1.0 - float(de) if de is not None else (m / bl if bl > 0 else 0.0),
            "qs": qs, "qe": qe, "ins": ins, "aligned": qspan - ins}


def _covered(qs, qe, merged):
    """Bases of [qs, qe) inside the disjoint intervals merged."""
    return sum(max(0, min(qe, e) - max(qs, s)) for s, e in merged)


def _merge_in(merged, qs, qe):
    """merged (sorted, disjoint) with [qs, qe) added."""
    out = []
    for s, e in sorted(merged + [(qs, qe)]):
        if out and s <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def aggregate_blocks(fields_list, *, min_block=200, id_floor=0.80, cov_min=0.0,
                     max_overlap=0.10, genome_of=lca_genome):
    """PAF lines (split fields) of ONE query -> (query length, {genome: evidence}).
    mag_read_lca's reliability gate first (block columns >= min_block, 1 - de >= id_floor,
    query span / query length >= cov_min); then per genome the gated blocks best first in the
    call's order (AS, then matches: the block that won the call for this genome comes first and
    always counts in full). Each block contributes the part of its query span that no better block
    covers, minus its inserted query bases pro rata (paf_block 'ins'; their position inside a block
    is unknown without a CIGAR). evidence:
      aln_bp / aln_frac   contributed aligned query bases (union over all gated blocks,
                          insertions excluded) / query length
      span_bp / span_frac union of the gated blocks' query spans (insertions included)
      ins_bp              inserted query bases inside that union (contributed parts)
      identity            1 - de weighted by contributed aligned bases (gap-compressed: a long
                          insertion is one difference here and unaligned in aln_frac)
      matches, identity_columns   DESIGN 4.2's rule (contig_audit.parse_paf) over the gated
                          blocks, recorded for comparison with step 3 and never used in a call:
                          blocks best first by matches, a block overlapping the union of the
                          kept blocks by more than max_overlap of its span dropped; matches =
                          each kept block's matches on its uncovered part (matches x uncovered
                          // span); identity_columns = sum matches / sum columns of the kept
                          blocks
      n_blocks            blocks contributing query bases
    A non-homologous segment bridged inside one block (insertion/deletion pair) gives the same
    aln_frac as the split alignment of its flanks."""
    per, qlen = collections.defaultdict(list), 0
    for f in fields_list:
        qlen = int(f[1])
        b = paf_block(f)
        if b["cols"] <= 0:
            continue
        qspan = b["qe"] - b["qs"]
        if b["cols"] < min_block or b["ident"] < id_floor or (qlen and qspan / qlen < cov_min):
            continue
        per[genome_of(f[5])].append(b)
    out = {}
    for g, blocks in per.items():
        # DESIGN 4.2 (contig_audit.parse_paf, 2026-12-03 rule; diagnostic columns only): best first
        # by matches (stable), a block overlapping the union of the kept blocks by more than
        # max_overlap of its span dropped, a kept block's matches counted on its uncovered part
        kept_iv, kept_m, kept_mt, kept_c = [], 0, 0, 0
        for b in sorted(blocks, key=lambda b: -b["matches"]):
            span = max(1, b["qe"] - b["qs"])
            ov = _covered(b["qs"], b["qe"], kept_iv)
            if ov > max_overlap * span:
                continue
            kept_mt, kept_c = kept_mt + b["matches"], kept_c + b["cols"]
            kept_m += b["matches"] * (span - ov) // span
            kept_iv = _merge_in(kept_iv, b["qs"], b["qe"])
        # the evidence the call uses: every gated block, in the call's order
        blocks.sort(key=lambda b: (-b["AS"], -b["matches"], -b["cols"], b["qs"]))
        merged = []
        aln = ins = idw = 0.0
        n = 0
        for b in blocks:
            qs, qe = b["qs"], b["qe"]
            span = max(1, qe - qs)
            new = (qe - qs) - _covered(qs, qe, merged)
            if new > 0:
                fr = new / span
                a = b["aligned"] * fr
                aln += a
                ins += b["ins"] * fr
                idw += b["ident"] * a
                n += 1
                merged = _merge_in(merged, qs, qe)
        span_bp = sum(e - s for s, e in merged)
        if aln > 0:
            ident = idw / aln
        else:                                    # no aligned base at all (degenerate PAF)
            ident = max(b["ident"] for b in blocks)
        out[g] = {"aln_bp": int(round(aln)), "aln_frac": aln / qlen if qlen else 0.0,
                  "span_bp": span_bp, "span_frac": span_bp / qlen if qlen else 0.0,
                  "ins_bp": int(round(ins)), "identity": ident,
                  "matches": kept_m, "identity_columns": kept_mt / kept_c if kept_c else 0.0,
                  "n_blocks": n}
    return qlen, out


def iter_paf_queries(paf_path):
    """(query name, [split fields]) per query, in file order (minimap2 keeps query order)."""
    cur, lines = None, []
    with C.open_text(paf_path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            if f[0] != cur:
                if cur is not None:
                    yield cur, lines
                cur, lines = f[0], []
            lines.append(f)
    if cur is not None:
        yield cur, lines


def runner_up(agg, genome_leaf, win_leaf, min_frac):
    """(identity, genome) of the best other LEAF: the highest aggregated identity among genomes
    on leaves other than win_leaf that align over >= min_frac of the query; (None, None) if none."""
    best = (None, None)
    for g, ev in agg.items():
        lf = genome_leaf.get(g)
        if lf is None or lf == win_leaf or ev["aln_frac"] < min_frac - EPS:
            continue
        if best[0] is None or ev["identity"] > best[0] + EPS:
            best = (ev["identity"], g)
    return best


# ============================================================================ composition
class MagProfile:
    """Composition and coverage reference of one MAG (mirrors contig_audit.gather_evidence: TNF CLR
    distance to the coordinate-wise median profile for contigs >= min_len_tnf, log2(depth + 0.01)
    in the own library, both as robust z against the MAG's own contigs)."""

    def __init__(self, contigs, depth, own_lib, min_len_tnf=2500):
        self.depth, self.own_lib, self.min_len_tnf = depth or {}, own_lib, min_len_tnf
        tnf = [A.tnf_clr(s) for _, s in contigs if len(s) >= min_len_tnf]
        self.centroid = np.median(np.array(tnf), axis=0) if len(tnf) >= 3 else None
        self.dists = [float(np.linalg.norm(v - self.centroid)) for v in tnf] \
            if self.centroid is not None else []
        self.logcov = []
        for name, _ in contigs:
            d = self.depth.get(C.split_contig_name(name)[1])
            if d and own_lib in d:
                self.logcov.append(math.log2(d[own_lib] + 0.01))

    def z(self, seq, orig):
        tz = cz = None
        if self.centroid is not None and len(seq) >= self.min_len_tnf:
            tz = A.robust_z(self.dists, float(np.linalg.norm(A.tnf_clr(seq) - self.centroid)))
        d = self.depth.get(orig)
        if d and self.own_lib in d and self.logcov:
            cz = A.robust_z(self.logcov, math.log2(d[self.own_lib] + 0.01))
        return tz, cz


# ============================================================================ decision
def _cluster_of(leaf_set, leaves):
    """The cluster whose leaf plus member-MAG leaves cover every leaf of leaf_set, or None."""
    for t, info in leaves.items():
        if info["kind"] != "cluster":
            continue
        allowed = {t} | {lt for lt, li in leaves.items()
                         if li["kind"] in ("mag", "nontarget") and li["mag"] in info["members"]}
        if leaf_set and leaf_set <= allowed:
            return info
    return None


def decide_contig(call, agg, genome_leaf, leaves, *, orig, removed_by=None, profile=None,
                  seq=None, params=None):
    """One contig's status (module docstring, item 4). call: parse_call dict (None = no row);
    agg: aggregate_blocks evidence {genome: ev}; removed_by: {original id: {mags}}; profile:
    {mag: MagProfile} (or None to skip composition/coverage). Returns a dict with mag, identity,
    aln_frac, runner_up_identity, tnf_z, cov_z, status, reason (CONTIG_COLUMNS minus contig/length)."""
    p = {**DEFAULT_PARAMS, **(params or {})}
    out = {"mag": None, "identity": None, "aln_frac": None, "runner_up_identity": None,
           "tnf_z": None, "cov_z": None}
    if call is None or call["status"] != "C":
        why = call["reason"] if call else "no_call"
        return dict(out, status="UNCLASSIFIED", reason=f"mag_read_lca: {why}")
    bg = call["best_genome"]
    win = agg.get(bg) or {}
    win_leaf = genome_leaf.get(bg)
    out["identity"] = win.get("identity")
    out["aln_frac"] = win.get("aln_frac")
    ru_id, ru_g = runner_up(agg, genome_leaf, win_leaf, p["runner_min_frac"])
    out["runner_up_identity"] = ru_id
    winfo = leaves.get(win_leaf) or {}
    cand = winfo.get("mag") if winfo.get("kind") == "mag" else None
    bi = call["best_identity"]
    if call["node_rank"] != "species":
        if call["tier"] != "species":
            return dict(out, mag=cand, status="LOW_IDENTITY",
                        reason=f"best block identity {bi:.4f} below t_species: {call['reason']} "
                               f"at {call['node_rank']} {call['node_name']} (best {bg})")
        tied_leaves = {genome_leaf[g] for g in call["tied"] if g in genome_leaf}
        cl = None if call["tied_truncated"] else _cluster_of(tied_leaves, leaves)
        if cl is not None:
            return dict(out, mag=cl["members"], status="CLUSTER_CREDIT",
                        reason=f"tie inside cluster {cl['name']} ({len(tied_leaves)} leaves)")
        tm = sorted({leaves[t]["mag"] for t in tied_leaves if leaves[t]["kind"] == "mag"})
        return dict(out, mag=tm or None, status="AMBIGUOUS",
                    reason=f"tie across {call['n_tied']} genomes on {len(tied_leaves)} leaves -> "
                           f"{call['node_rank']} {call['node_name']}")
    leaf = call["taxid"]
    info = leaves.get(leaf) or {}
    kind = info.get("kind")
    if kind in ("decoy", "nontarget"):
        what = f"non-target MAG {info['mag']}" if kind == "nontarget" else \
            f"decoy {info.get('name')} ({bg})"
        return dict(out, status="DECOY", reason=f"species-level call on {what} at {bi:.4f}")
    if kind == "cluster":
        return dict(out, mag=info["members"], status="CLUSTER_CREDIT",
                    reason=f"species-level call on shared reference {bg} ({info.get('name')})")
    if kind != "mag":
        raise KeyError(f"call on unknown leaf {leaf} ({call['node_name']})")
    m = info["mag"]
    out["mag"] = m
    if profile is not None and m in profile and seq is not None:
        out["tnf_z"], out["cov_z"] = profile[m].z(seq, orig)
    if m in (removed_by or {}).get(orig, ()):
        return dict(out, status="REMOVED_RETURN_BLOCKED",
                    reason=f"removed from {m} by the refine loop; may not return to it")
    via = "own contigs" if bg == m else f"grouped reference {bg}"
    ident, frac = out["identity"], out["aln_frac"]
    ins = (f" (span {win['span_frac']:.3f}, {win['ins_bp']} bp inserted)"
           if win.get("ins_bp") else "")
    if ident is None or ident < p["min_identity"] - EPS:
        return dict(out, status="LOW_IDENTITY",
                    reason=f"aggregated identity {ident if ident is None else round(ident, 4)} < "
                           f"{p['min_identity']} via {via} (best block {bi:.4f})")
    if frac is None or frac < p["min_aln_frac"] - EPS:
        frac_s = "none" if frac is None else f"{frac:.3f}"
        return dict(out, status="LOW_COVERAGE",
                    reason=f"aligned fraction {frac_s}{ins} < {p['min_aln_frac']} via {via}")
    if ru_id is not None and ru_id > ident - p["runner_margin"] + EPS:
        rl = leaves.get(genome_leaf.get(ru_g)) or {}
        return dict(out, status="AMBIGUOUS",
                    reason=f"runner-up leaf {rl.get('name')} ({ru_g}) at {ru_id:.4f} within "
                           f"{p['runner_margin']} of {ident:.4f}")
    tz, cz = out["tnf_z"], out["cov_z"]
    if p["comp_cov"] and ((tz is not None and tz >= p["tnf_z"])
                          or (cz is not None and abs(cz) >= p["cov_z"])):
        return dict(out, status="COMP_COV_OUTLIER",
                    reason=f"tnf_z {tz if tz is None else round(tz, 2)}, cov_z "
                           f"{cz if cz is None else round(cz, 2)} against {m}")
    return dict(out, status="RECRUITED",
                reason=f"via {via}: identity {ident:.4f} over {frac:.2f}{ins}; runner-up "
                       f"{'none' if ru_id is None else f'{ru_id:.4f}'}")


# ============================================================================ pool
def mag_contigs(bins_dir, mags=None):
    """{mag: [(pipeline name, seq)]} for the MAG FASTAs in bins_dir."""
    out = {}
    for f in C.list_fastas(bins_dir):
        m = C.fasta_stem(f)
        if mags is None or m in mags:
            out[m] = [(n, s) for n, _, s in C.read_fasta(f)]
    return out


def unbinned_pool(assembly, binned_orig, sample, min_len=1000):
    """[(pipeline name '<sample>__unbinned|<orig>', seq)] of assembly contigs >= min_len whose
    original id is not in binned_orig."""
    ub = C.mag_id(sample, C.UNBINNED)
    return [(C.contig_name(ub, n), s) for n, _, s in C.read_fasta(assembly)
            if len(s) >= min_len and n not in binned_orig]


# ============================================================================ contigs
def _prepare(F, *, bins_dir, out_dir, threads, params, exclude_mags=(), expect_db_key=None):
    """Plan, reference DNA, lineages and DB for a recruitment into out_dir. Returns a context.
    expect_db_key: the DB key the caller requires (the read stage passes the contig stage's);
    a plan whose DB key differs raises RuntimeError before plan.json or the DB is touched."""
    p = {**DEFAULT_PARAMS, **check_params(params)}
    excl = set(exclude_mags or ())
    mags = [m for m in RU.list_mags(bins_dir) if m not in excl]
    unknown = sorted(set(mags) - set(F["selection"]))
    if unknown:
        raise KeyError(f"{bins_dir}: MAGs without a final selection record: {unknown[:5]}")
    plan = plan_leaves(F["selection"], F["hits"], F["status"], F["panel"], p)
    if excl:                                   # absent-MAG arm: no leaf, no grouped reference
        plan["excluded_mags"] = sorted(excl)
        plan["excluded_refs"] = sorted(g for g, m in plan["groups"].items() if m in excl)
        plan["groups"] = {g: m for g, m in plan["groups"].items() if m not in excl}
        plan["targets"] = [m for m in plan["targets"] if m not in excl]
    refs = [g for g in plan_refs(plan) if g not in set(plan.get("excluded_refs", []))]
    dna = R.ensure_ref_contigs(refs)
    no_dna = sorted(g for g, path in dna.items() if not path)
    for g in no_dna:
        C.log(f"reference {g} has no DNA: left out of the DB", "recruit")
    plan["refs_without_dna"] = no_dna
    plan["groups"] = {g: m for g, m in plan["groups"].items() if g not in no_dna}
    plan["clusters"] = {g: v for g, v in plan["clusters"].items() if g not in no_dna}
    plan["decoys"] = {g: v for g, v in plan["decoys"].items() if g not in no_dna}
    refs = [g for g in refs if g not in no_dna]
    lin, lin_src = lineages(mags, refs, F["selection"], F["hits"], F["status"], F["panel"])
    plan["lineage_sources"] = lin_src
    mag_fastas = {m: os.path.join(bins_dir, f"{m}.fa") for m in mags}
    ref_fastas = {g: dna[g] for g in refs}
    key = db_build_key(mag_fastas, ref_fastas, lin, plan["groups"], preset=p["contig_preset"])
    if expect_db_key is not None and _key_hash(key) != expect_db_key:
        raise RuntimeError(
            f"{out_dir}: the contig stage's DB (key {str(expect_db_key)[:12]}) differs from the "
            f"one these inputs would build (key {_key_hash(key)[:12]}): bins_dir {bins_dir}, the "
            f"DB parameters (group_ani, group_af, exclusive_rule, contig_preset) or the final "
            f"MAGs changed. Rerun the contig stage with the same inputs first, or use another "
            f"--out-dir")
    os.makedirs(out_dir, exist_ok=True)
    C.write_json(os.path.join(out_dir, "plan.json"), plan)
    db = os.path.join(out_dir, "db")
    t0 = time.time()
    info = build_db(db, mag_fastas, ref_fastas, lin, plan["groups"], threads=threads,
                    preset=p["contig_preset"], key=key)
    verify_db(db, plan, mags, refs)
    genome_leaf, leaves = load_leaves(db, plan, set(plan["targets"]))
    return {"params": p, "plan": plan, "mags": mags, "refs": refs, "db": db, "db_info": info,
            "genome_leaf": genome_leaf, "leaves": leaves, "build_seconds": round(time.time() - t0, 1)}


def recruit_contigs(run_dir, *, bins_dir=None, out_dir=None, threads=4, params=None,
                    query=None, exclude_mags=(), write_bins=True):
    """Step 6 for contigs. bins_dir (default <run>/final/bins) holds the MAG FASTAs put in the DB
    (the held-out driver passes reduced copies); out_dir defaults to <run>/recruit. query: an
    explicit [(name, seq)] pool instead of the unbinned assembly contigs (names
    '<sample>__unbinned|<orig>'). exclude_mags: MAGs left out of the DB with their grouped
    references (absent-MAG control). Writes contig_assignments.tsv, call_evidence.tsv,
    bins/ + membership.tsv (write_bins), plan.json, summary.json; read outputs of another DB are
    deleted. Right before the fresh, ungated table is written, the gate state of the previous
    one is deleted (clear_gate_state; summary.json 'gate_state_cleared' lists it): recruit-qc
    must run again. Returns the summary dict (also <out>/summary.json)."""
    t_start = time.time()
    F = load_final(run_dir)
    bins_dir = os.path.abspath(bins_dir or F["bins"])
    out_dir = os.path.abspath(out_dir or os.path.join(F["run_dir"], "recruit"))
    C.check_writable(os.path.join(out_dir, "summary.json"))
    check_out_dir(out_dir, F["run_dir"], bins_dir)
    ctx = _prepare(F, bins_dir=bins_dir, out_dir=out_dir, threads=threads, params=params,
                   exclude_mags=exclude_mags)
    p, plan = ctx["params"], ctx["plan"]
    targets = set(plan["targets"])
    sample = F["sample"]
    contigs = mag_contigs(bins_dir, set(ctx["mags"]))
    final_orig = {C.split_contig_name(n)[1]
                  for recs in mag_contigs(F["bins"]).values() for n, _ in recs}
    if query is None:
        pool = unbinned_pool(F["run"]["inputs"]["assembly"], final_orig, sample, p["min_len"])
        pool_kind = "unbinned_assembly_contigs"
    else:
        pool, pool_kind = list(query), "explicit"
    cdir = os.path.join(out_dir, "contigs")
    os.makedirs(cdir, exist_ok=True)
    qfa = os.path.join(cdir, "pool.fa")
    C.write_fasta(qfa, pool)
    prefix = os.path.join(cdir, "contigs")
    t0 = time.time()
    csum = run_classify(ctx["db"], qfa, prefix, preset=p["contig_preset"], threads=threads,
                        knobs=p["contig_knobs"], mm_args=p["mm_args"])
    classify_s = round(time.time() - t0, 1)
    rss_self, rss_child = _rss_mb()

    M = _lca()
    gate = {**M.DEFAULT_READ_KNOBS, **(p["contig_knobs"] or {})}
    depth, libs = A.load_depth(F["run"]["inputs"].get("depth_dir"))
    own_lib = F["run"]["inputs"].get("own_library") or sample
    profile = {m: MagProfile(contigs[m], depth, own_lib, p["min_len_tnf"])
               for m in contigs if m in targets}      # z always recorded; applied if comp_cov
    seqs = dict(pool)
    calls = {c["id"]: c for c in iter_calls(prefix + ".reads.tsv.gz")}
    rows, evid, winner, overlap, win_ev = [], [], {}, {}, {}
    gl = ctx["genome_leaf"]
    paf_iter = iter_paf_queries(prefix + ".paf.gz")
    nxt = next(paf_iter, None)
    for name, seq in pool:
        agg = {}
        if nxt is not None and nxt[0] == name:
            _, agg = aggregate_blocks(nxt[1], min_block=gate["min_block"],
                                      id_floor=gate["id_floor"], cov_min=gate["cov_min"])
            nxt = next(paf_iter, None)
        orig = C.split_contig_name(name)[1]
        call = calls.get(M.norm_id(name))
        d = decide_contig(call, agg, gl, ctx["leaves"], orig=orig,
                          removed_by=F["removed_by"], profile=profile, seq=seq, params=p)
        rows.append({"contig": name, "length": len(seq), **d})
        bg = call["best_genome"] if call is not None and call["status"] == "C" else None
        if bg in agg:
            ev = agg[bg]
            ru_id, ru_g = runner_up(agg, gl, gl.get(bg), p["runner_min_frac"])
            evid.append({"contig": name, "length": len(seq), "best_genome": bg,
                         "n_blocks": ev["n_blocks"], "aln_frac": ev["aln_frac"],
                         "span_frac": ev["span_frac"], "ins_bp": ev["ins_bp"],
                         "identity": ev["identity"], "identity_columns": ev["identity_columns"],
                         "matches": ev["matches"], "runner_up_genome": ru_g,
                         "runner_up_identity": ru_id,
                         "runner_up_aln_frac": agg[ru_g]["aln_frac"] if ru_g else None})
        if d["status"] == "RECRUITED":
            winner[name] = WINNERS[0] if bg == d["mag"] else WINNERS[1]
            overlap[name] = (agg.get(d["mag"]) or {}).get("aln_frac", 0.0)
            win_ev[name] = agg[bg]
    if nxt is not None:
        raise RuntimeError(f"{prefix}.paf.gz holds query {nxt[0]} out of the pool's order")
    # a fresh, ungated table: the gate state of the previous one must not survive to describe it
    cleared = clear_gate_state(out_dir)
    C.write_tsv(os.path.join(out_dir, "contig_assignments.tsv"), rows, CONTIG_COLUMNS)
    C.write_tsv(os.path.join(out_dir, "call_evidence.tsv"), evid, CALL_EVIDENCE_COLUMNS)

    recruited = collections.defaultdict(list)
    for r in rows:
        if r["status"] == "RECRUITED":
            recruited[r["mag"]].append(r["contig"])
    if write_bins:
        _write_bins(out_dir, bins_dir, sorted(targets & set(contigs)), contigs, recruited, seqs,
                    winner, overlap)
    summary = _summary(F, ctx, rows, recruited, winner, overlap, pool_kind=pool_kind,
                       bins_dir=bins_dir,
                       out_dir=out_dir, classify_summary=csum,
                       timings={"build_db_s": ctx["build_seconds"], "classify_s": classify_s,
                                "total_s": round(time.time() - t_start, 1),
                                "peak_rss_self_mb": rss_self, "peak_rss_child_mb": rss_child})
    ins_rec = [c for c, ev in win_ev.items() if ev["ins_bp"] >= INS_NOTE_BP]
    lengths = {r["contig"]: r["length"] for r in rows}
    summary["contigs"]["evidence_definition"] = EVIDENCE_DEFINITION
    summary["contigs"]["recruited_with_insertions"] = {
        "min_ins_bp": INS_NOTE_BP, "n": len(ins_rec),
        "bp": sum(lengths[c] for c in ins_rec),
        "ins_bp": sum(win_ev[c]["ins_bp"] for c in ins_rec),
        "note": "recruits whose winning blocks hold inserted query bases (aligned to no base of "
                "the winning genome); aln_frac excludes them (call_evidence.tsv: span_frac, "
                "ins_bp, identity_columns)"}
    summary["gate_state_cleared"] = cleared
    sp = os.path.join(out_dir, "summary.json")
    old = C.read_json(sp) if os.path.exists(sp) else {}
    for k, v in old.items():           # read sections of the same DB (with their parquet) stay
        if _is_reads_section(k) and _reads_valid(out_dir, k, v, summary["db_key"]):
            summary[k] = v
    C.write_json(sp, summary)
    _drop_stale_reads(out_dir, summary["db_key"])
    C.log(f"{sample}: {len(rows)} pool contigs; " + ", ".join(
        f"{k} {v['n']}" for k, v in summary["contigs"]["by_status"].items()), "recruit")
    return summary


def _is_reads_section(key):
    """summary.json keys written by recruit_reads: 'reads' (whole pool), 'reads_head<N>'."""
    return key == "reads" or (key.startswith("reads_head") and key[10:].isdigit())


def _reads_tag(max_pairs):
    return f"head{int(max_pairs)}" if max_pairs else "all"


def reads_paths(out_dir, max_pairs=None):
    """(parquet, summary.json section, done file) of a read stage: the whole pool goes to
    read_assignments.parquet / 'reads'; a head subsample of N pairs to
    read_assignments.head<N>.parquet / 'reads_head<N>' (never the canonical names that step 8
    reads)."""
    tag = _reads_tag(max_pairs)
    pq_name = "read_assignments.parquet" if tag == "all" else f"read_assignments.{tag}.parquet"
    return (os.path.join(out_dir, pq_name), "reads" if tag == "all" else f"reads_{tag}",
            os.path.join(out_dir, "reads", f"reads_{tag}.done.json"))


def _reads_done_ok(out_dir, max_pairs, db_key):
    """True when the read stage's parquet exists and its done file records db_key and that
    parquet's stamp."""
    pqp, _, done = reads_paths(out_dir, max_pairs)
    if not (os.path.exists(pqp) and os.path.exists(done)):
        return False
    dj = C.read_json(done)
    return (dj.get("key") or {}).get("db") == db_key and dj.get("parquet") == _stamp_fast(pqp)


def _reads_valid(out_dir, key, section, db_key):
    """A summary.json read section is kept by a contig rerun only when it was made with db_key
    and its parquet (and done file) are in place."""
    max_pairs = None if key == "reads" else int(key[len("reads_head"):])
    return isinstance(section, dict) and section.get("db_key") == db_key and \
        _reads_done_ok(out_dir, max_pairs, db_key)


def _drop_stale_reads(out_dir, db_key):
    """Delete read_assignments*.parquet (and their done files) of out_dir that were not made
    with the DB db_key (or whose done file is missing): their statuses belong to another DB, and
    step 8 reads read_assignments.parquet without checking."""
    for f in sorted(os.listdir(out_dir)):
        if not (f.startswith("read_assignments") and f.endswith(".parquet")):
            continue
        mid = f[len("read_assignments"):-len(".parquet")]
        if mid == "":
            max_pairs = None
        elif mid.startswith(".head") and mid[5:].isdigit():
            max_pairs = int(mid[5:])
        else:
            continue
        if _reads_done_ok(out_dir, max_pairs, db_key):
            continue
        pqp, _, done = reads_paths(out_dir, max_pairs)
        C.log(f"removing {pqp}: not made with the current DB ({str(db_key)[:12]})", "recruit")
        for x in (pqp, done):
            if os.path.exists(x):
                os.remove(x)


def _write_bins(out_dir, bins_dir, targets, contigs, recruited, seqs, winner, overlap):
    bdir = os.path.join(out_dir, "bins")
    if os.path.isdir(bdir):
        shutil.rmtree(bdir)
    os.makedirs(bdir)
    mem = []
    for m in targets:
        add = recruited.get(m, [])
        for n, s in contigs[m]:
            mem.append({"mag": m, "contig": n, "original_contig": C.split_contig_name(n)[1],
                        "length": len(s), "recruited": False})
        if not add:
            RU.carry_forward(bins_dir, bdir, [m])
            continue
        recs = list(contigs[m])
        for name in add:
            orig = C.split_contig_name(name)[1]
            recs.append((C.contig_name(m, orig), seqs[name]))
            mem.append({"mag": m, "contig": C.contig_name(m, orig), "original_contig": orig,
                        "length": len(seqs[name]), "recruited": True,
                        "recruited_via": winner.get(name), "mag_aln_frac": overlap.get(name)})
        C.write_fasta(os.path.join(bdir, f"{m}.fa"), recs)
    C.write_tsv(os.path.join(out_dir, "membership.tsv"), mem, RECRUIT_MEMBERSHIP_COLUMNS)


def _status_table(rows):
    out = collections.OrderedDict()
    for st in STATUSES:
        sel = [r for r in rows if r["status"] == st]
        if sel:
            out[st] = {"n": len(sel), "bp": sum(r["length"] for r in sel)}
    return out


def _summary(F, ctx, rows, recruited, winner, overlap, *, pool_kind, bins_dir, out_dir,
             classify_summary, timings):
    plan, p = ctx["plan"], ctx["params"]
    contigs_bp = {}
    for m in ctx["mags"]:
        contigs_bp[m] = C.fasta_lengths(os.path.join(bins_dir, f"{m}.fa"))
    per_mag = {}
    by_mag = collections.defaultdict(list)
    for r in rows:
        if isinstance(r["mag"], str):
            by_mag[r["mag"]].append(r)
    lengths = {r["contig"]: r["length"] for r in rows}
    for m in ctx["mags"]:
        pm = plan["per_mag"].get(m, {})
        per_mag[m] = {**pm, "n_contigs": len(contigs_bp[m]), "bp": sum(contigs_bp[m].values()),
                      "n_recruited": len(recruited.get(m, [])),
                      "bp_recruited": sum(lengths[c] for c in recruited.get(m, [])),
                      "candidates": dict(collections.Counter(r["status"] for r in by_mag[m]))}
        for w in WINNERS:
            sel = [c for c in recruited.get(m, []) if winner.get(c) == w]
            per_mag[m][f"n_recruited_{w}"] = len(sel)
            per_mag[m][f"bp_recruited_{w}"] = sum(lengths[c] for c in sel)
        dup = [c for c in recruited.get(m, []) if winner.get(c) == WINNERS[1]
               and overlap.get(c, 0.0) >= OVERLAP_FRAC - EPS]
        per_mag[m]["n_recruited_ref_overlapping_mag"] = len(dup)
        per_mag[m]["bp_recruited_ref_overlapping_mag"] = sum(lengths[c] for c in dup)
    bands = collections.defaultdict(collections.Counter)
    for r in rows:
        bands[length_band(r["length"])][r["status"]] += 1
    return {
        "stage": "mag_pipeline step 6 (recruit)", "created": C.now_ct(),
        "run_dir": F["run_dir"], "sample": F["sample"], "bins_dir": bins_dir,
        "out_dir": out_dir, "pool": pool_kind, "params": p,
        "plan": {"rule": plan["rule"], "exclusive_rule": plan["exclusive_rule"],
                 "n_groups": len(plan["groups"]), "n_clusters": len(plan["clusters"]),
                 "n_decoys": len(plan["decoys"]), "refs_without_dna": plan["refs_without_dna"],
                 "same_species_changes": plan["same_species_changes"],
                 "excluded_mags": plan.get("excluded_mags", []),
                 "targets": len(plan["targets"]), "mags": len(ctx["mags"])},
        "db": {k: ctx["db_info"].get(k) for k in ("genomes", "mags", "refs", "refs_grouped",
                                                  "db_contigs", "db_bases", "taxonomy_nodes")},
        "contigs": {"n": len(rows), "bp": sum(r["length"] for r in rows),
                    "by_status": _status_table(rows),
                    "by_length_band": {b: dict(c) for b, c in sorted(bands.items())},
                    "recruited_mags": len(recruited),
                    "recruited_by_winner": {w: {"n": sum(1 for v in winner.values() if v == w),
                                                "bp": sum(lengths[c] for c, v in winner.items()
                                                          if v == w)} for w in WINNERS},
                    "recruited_ref_overlapping_mag": {
                        "overlap_frac": OVERLAP_FRAC,
                        "n": sum(1 for c, v in winner.items() if v == WINNERS[1]
                                 and overlap.get(c, 0.0) >= OVERLAP_FRAC - EPS),
                        "bp": sum(lengths[c] for c, v in winner.items() if v == WINNERS[1]
                                  and overlap.get(c, 0.0) >= OVERLAP_FRAC - EPS),
                        "note": "grouped-reference wins that also align over >= overlap_frac "
                                "of their length to the MAG's own contigs (duplicated MAG "
                                "sequence, e.g. a strain variant); recruit-qc's gate is the "
                                "guard"},
                    "classify": {k: classify_summary.get(k) for k in
                                 ("reads", "classified", "by_reason", "by_tier", "leaf_reads",
                                  "wall_seconds")}},
        "per_mag": per_mag, "timings": timings, "statuses": STATUSES,
        "db_key": _db_key(ctx["db"]),
        "inputs": {"assembly": F["run"].get("input_stamps", {}).get("assembly"),
                   "final_selection": C.file_stamp(os.path.join(F["final_dir"], "selection.json")),
                   "removed_contigs": C.file_stamp(os.path.join(F["final_dir"],
                                                                "removed_contigs.tsv"))},
        "tools": {"minimap2": C.tool_version(C.MINIMAP2, "--version")},
        "code": C.code_provenance(),
    }


def _db_key(db):
    kp = os.path.join(db, "build_key.json")
    return C.read_json(kp).get("hash") if os.path.exists(kp) else None


# ============================================================================ reads
def load_mask(path, n):
    return np.unpackbits(np.load(path))[:n].astype(bool)


def unbinned_pair_mask(campaign_dir, sample, binned_orig):
    """Boolean mask over the raw pairs: the campaign's unassembled pairs plus assembled pairs
    whose assembly.mappings.parquet rows (pass 0 writes every candidate of every assembled pair,
    read_ordinal = raw pair ordinal) all fall on contigs outside binned_orig (original ids).
    Invariants: the mask popcount equals unassembled.json's count (else RuntimeError); assembled
    pairs without any row and unassembled pairs with rows are counted (an assembled pair without
    rows is left out of the pool: where it mapped is unknown)."""
    import pyarrow.parquet as pq
    cd = campaign_dir
    uj = C.read_json(os.path.join(cd, f"{sample}.unassembled.json"))
    n = int(uj["pairs"])
    un = load_mask(os.path.join(cd, f"{sample}.unassembled.mask.npy"), n)
    if int(un.sum()) != int(uj["unassembled_pairs"]):
        raise RuntimeError(f"{sample}: unassembled mask has {int(un.sum())} pairs, "
                           f"unassembled.json says {uj['unassembled_pairs']}")
    meta = C.read_json(os.path.join(cd, f"{sample}.assembly.mappings.meta.json"))
    names = [c.split("::", 1)[-1] for c in meta["contigs"]]
    binned_c = np.array([c in binned_orig for c in names], bool)
    missing = len(set(binned_orig) - set(names))
    pf = pq.ParquetFile(os.path.join(cd, f"{sample}.assembly.mappings.parquet"))
    any_row = np.zeros(n, bool)
    on_binned = np.zeros(n, bool)
    n_rows = 0
    for g in range(pf.metadata.num_row_groups):
        t = pf.read_row_group(g, columns=["read_ordinal", "contig_id"])
        ro = t.column("read_ordinal").to_numpy()
        ci = t.column("contig_id").to_numpy()
        n_rows += len(ro)
        any_row[ro] = True
        on_binned[ro[binned_c[ci]]] = True
    asm = ~un
    asm_unbinned = asm & any_row & ~on_binned
    mask = un | asm_unbinned
    stats = {"pairs": n, "unassembled": int(un.sum()),
             "assembled_on_unbinned_only": int(asm_unbinned.sum()),
             "assembled_on_binned": int((asm & on_binned).sum()),
             "assembled_without_rows": int((asm & ~any_row).sum()),
             "unassembled_with_rows": int((un & any_row).sum()),
             "unbinned_pairs": int(mask.sum()), "mapping_rows": n_rows,
             "binned_contigs_in_index": int(binned_c.sum()),
             "binned_contigs_not_in_index": missing, "index_contigs": len(names),
             "rule": "unassembled mask OR (assembled AND every assembly.mappings.parquet row on a "
                     "contig outside the final MAGs)"}
    return mask, stats


def _open_gz(path, mode):
    try:
        from isal import igzip as gz
    except ImportError:          # pragma: no cover
        gz = gzip
    return gz.open(path, mode)


def extract_pairs(reads1, reads2, mask, out1, out2, max_pairs=None):
    """Write the pairs selected by mask (raw pair order) to out1/out2 (gz FASTQ) with the raw
    pair ordinal as read id (both mates). Stops after max_pairs selected pairs (a head
    subsample). Returns the number written."""
    for o in (out1, out2):
        C.check_writable(o)
    t1, t2 = out1 + f".tmp.{os.getpid()}", out2 + f".tmp.{os.getpid()}"
    n = i = 0
    try:
        with _open_gz(reads1, "rb") as f1, _open_gz(reads2, "rb") as f2, \
                _open_gz(t1, "wb") as o1, _open_gz(t2, "wb") as o2:
            while True:
                h1 = f1.readline()
                if not h1:
                    break
                s1, _, q1 = f1.readline(), f1.readline(), f1.readline()
                h2 = f2.readline()
                s2, _, q2 = f2.readline(), f2.readline(), f2.readline()
                if not h2:
                    raise RuntimeError(f"{reads2} ends before {reads1} (pair {i})")
                if i < mask.size and mask[i]:
                    tag = b"@%d\n" % i
                    o1.write(tag + s1 + b"+\n" + q1)
                    o2.write(tag + s2 + b"+\n" + q2)
                    n += 1
                    if max_pairs and n >= max_pairs:
                        break
                i += 1
        if not max_pairs and i != mask.size:
            raise RuntimeError(f"{reads1}: {i} pairs, the mask covers {mask.size}")
        os.replace(t1, out1)
        os.replace(t2, out2)
    finally:
        for t in (t1, t2):
            if os.path.exists(t):
                os.remove(t)
    return n


def read_status(call, genome_leaf, leaves):
    """(mag, status) of one read-pair call: species-leaf calls of target MAGs are RECRUITED."""
    if call["status"] != "C":
        return None, "UNCLASSIFIED"
    if call["node_rank"] == "species":
        info = leaves.get(call["taxid"]) or {}
        if info.get("kind") == "mag":
            return info["mag"], "RECRUITED"
        if info.get("kind") == "cluster":
            return ";".join(info["members"]), "CLUSTER_CREDIT"
        return None, "DECOY"
    if call["tier"] != "species":
        bl = leaves.get(genome_leaf.get(call["best_genome"])) or {}
        return (bl.get("mag") if bl.get("kind") == "mag" else None), "LOW_IDENTITY"
    tl = {genome_leaf[g] for g in call["tied"] if g in genome_leaf}
    cl = None if call["tied_truncated"] else _cluster_of(tl, leaves)
    if cl is not None:
        return ";".join(cl["members"]), "CLUSTER_CREDIT"
    return None, "AMBIGUOUS"


def credit_call(call, mag, status, genome_leaf, leaves, read_credit):
    """(mag, status, credit_tier) of one call under the two-tier read credit. A classified call whose
    tie list is complete and whose best and tied genomes all sit on one leaf of a target MAG, at
    best_identity (the parsed call value, not the float32 column) >= t_L, is RECRUITED to that MAG:
    credit_tier P at >= t_P, else L. A species-leaf RECRUITED row keeps its MAG and gets P (or L
    below t_P). Every other status is unchanged (credit_tier None). read_credit None: the species-leaf
    rule alone, credit_tier None everywhere."""
    if not read_credit:
        return mag, status, None
    ident = call["best_identity"]
    if status == "RECRUITED":
        return mag, status, ("P" if ident is not None and ident >= read_credit["t_P"] else "L")
    if status == "CLUSTER_CREDIT" or call["status"] != "C" or ident is None \
            or ident < read_credit["t_L"] or call["tied_truncated"]:
        return mag, status, None
    lv = {genome_leaf.get(g) for g in call["tied"] + [call["best_genome"]]}
    if len(lv) != 1:
        return mag, status, None
    info = leaves.get(lv.pop()) or {}
    if info.get("kind") != "mag":
        return mag, status, None
    return info["mag"], "RECRUITED", ("P" if ident >= read_credit["t_P"] else "L")


def write_read_assignments(reads_tsv, out_parquet, genome_leaf, leaves, chunk=1_000_000,
                           metadata=None, read_credit=None, tiers=None):
    """reads.tsv.gz (read id = raw pair ordinal) -> parquet (READ_COLUMNS). metadata (a JSON-able
    dict, e.g. the subsample size and the pool size) goes to the schema metadata under
    PARQUET_META_KEY. read_credit: the two-tier rule (credit_call). Returns (by_status, by_mag) of
    the final statuses (by_mag: RECRUITED pairs, P and L together); tiers, when a dict, receives
    P / L Counters by MAG and the status transitions {(species-leaf status, final status): n}."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    C.check_writable(out_parquet)
    tmp = out_parquet + f".tmp.{os.getpid()}"
    w = None
    by_status, by_mag = collections.Counter(), collections.Counter()
    buf = {c: [] for c in READ_COLUMNS}

    schema = pa.schema([("read_ordinal", pa.int64()), ("mag", pa.string()),
                        ("identity", pa.float32()), ("tier", pa.string()),
                        ("status", pa.string()), ("credit_tier", pa.string())])
    if metadata is not None:
        schema = schema.with_metadata({PARQUET_META_KEY: json.dumps(metadata, sort_keys=True,
                                                                     default=str).encode()})

    def flush():
        nonlocal w
        if not buf["read_ordinal"]:
            return
        t = pa.table({c: pa.array(buf[c], schema.field(c).type) for c in READ_COLUMNS},
                     schema=schema)
        if w is None:
            w = pq.ParquetWriter(tmp, schema, compression="zstd")
        w.write_table(t)
        for c in buf:
            buf[c].clear()

    try:
        tP, tL, trans = collections.Counter(), collections.Counter(), collections.Counter()
        for call in iter_calls(reads_tsv):
            mag0, st0 = read_status(call, genome_leaf, leaves)
            mag, st, ct = credit_call(call, mag0, st0, genome_leaf, leaves, read_credit)
            buf["read_ordinal"].append(int(call["id"]))
            buf["mag"].append(mag)
            buf["identity"].append(call["best_identity"])
            buf["tier"].append(call["tier"] or None)
            buf["status"].append(st)
            buf["credit_tier"].append(ct)
            by_status[st] += 1
            if st != st0:
                trans[(st0, st)] += 1
            if st == "RECRUITED":
                by_mag[mag] += 1
                (tP if ct == "P" else tL)[mag] += 1
            if len(buf["read_ordinal"]) >= chunk:
                flush()
        flush()
        if w is None:                      # no reads: an empty table with the schema
            w = pq.ParquetWriter(tmp, schema, compression="zstd")
        w.close()
        os.replace(tmp, out_parquet)
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise
    if isinstance(tiers, dict):
        tiers.update(P=tP, L=tL, transitions=trans)
    return by_status, by_mag


def credit_summary(tiers, plan, read_credit):
    """summary.json 'reads' -> 'credit_tiers': thresholds, P / L pairs, per-MAG P / L with the MAG's
    ref_class (MAGs without a grouped reference listed apart: README §1 of read_credit_tiers) and the
    status transitions the tiers made."""
    if not read_credit:
        return {"rule": "species-leaf only (read_credit None)"}
    pm = plan.get("per_mag") or {}
    mags = sorted(set(tiers["P"]) | set(tiers["L"]))
    by_mag = {m: {"P": int(tiers["P"][m]), "L": int(tiers["L"][m]),
                  "ref_class": (pm.get(m) or {}).get("ref_class")} for m in mags}
    return {"t_P": read_credit["t_P"], "t_L": read_credit["t_L"],
            "rule": "best and tied genomes on one target-MAG leaf, parsed best_identity >= t_L; P at >= t_P",
            "pairs": {"P": int(sum(tiers["P"].values())), "L": int(sum(tiers["L"].values()))},
            "by_mag": by_mag,
            "no_reference_mags": {m: v for m, v in by_mag.items() if v["ref_class"] != "grouped"},
            "transitions": {f"{a}->{b}": int(n) for (a, b), n in sorted(tiers["transitions"].items())}}


def _fastq_reusable(r1, r2, kpath, fq_key):
    """pairs_written of extracted FASTQs whose key file matches fq_key, else None."""
    if not (os.path.exists(r1) and os.path.exists(r2) and os.path.exists(kpath)):
        return None
    kj = C.read_json(kpath)
    if kj.get("hash") != _key_hash(fq_key):
        return None
    return kj.get("pairs_written")


def recruit_reads(run_dir, *, bins_dir=None, out_dir=None, threads=4, params=None,
                  max_pairs=None, keep_fastq=False):
    """Step 6 for read pairs (DESIGN 7, 'Unbinned reads'). Uses the contig stage's DB of out_dir:
    bins_dir (default <run>/final/bins) and the DB parameters must give the DB key that
    summary.json records (else RuntimeError, before anything is written); without a contig stage
    the DB is built here. max_pairs: classify only the first N unbinned pairs (a head subsample
    for pilots) into read_assignments.head<N>.parquet and the summary section 'reads_head<N>';
    the whole pool goes to read_assignments.parquet and 'reads' (reads_paths). The unbinned
    pairs are extracted to reads/unbinned_<tag>_{1,2}.fq.gz with a key file (sha256 of the packed
    pool mask, read-file stamps, max_pairs) and re-extracted when it does not match; the mask
    hash is part of the classify key too. A done file (DB, reads, campaign files, binned set,
    preset, knobs, max_pairs) makes a rerun with unchanged inputs reuse the result."""
    F = load_final(run_dir)
    bins_dir = os.path.abspath(bins_dir or F["bins"])
    out_dir = os.path.abspath(out_dir or os.path.join(F["run_dir"], "recruit"))
    out_pq, sec, done = reads_paths(out_dir, max_pairs)
    C.check_writable(out_pq)
    check_out_dir(out_dir, F["run_dir"], bins_dir)
    sp = os.path.join(out_dir, "summary.json")
    old = C.read_json(sp) if os.path.exists(sp) else {}
    ctx = _prepare(F, bins_dir=bins_dir, out_dir=out_dir, threads=threads, params=params,
                   expect_db_key=old.get("db_key"))
    p = ctx["params"]
    inp = F["run"]["inputs"]
    S = F["sample"]
    rdir = os.path.join(out_dir, "reads")
    os.makedirs(rdir, exist_ok=True)
    t0 = time.time()
    final_orig = {C.split_contig_name(n)[1]
                  for recs in mag_contigs(F["bins"]).values() for n, _ in recs}
    tag = _reads_tag(max_pairs)
    cd = inp["campaign_dir"]
    rkey = {"db": _db_key(ctx["db"]), "reads1": _stamp_fast(inp["reads1"]),
            "reads2": _stamp_fast(inp["reads2"]),
            "campaign": {f: _stamp_fast(os.path.join(cd, f"{S}.{x}")) for f, x in (
                ("unassembled_json", "unassembled.json"), ("mask", "unassembled.mask.npy"),
                ("mappings", "assembly.mappings.parquet"),
                ("meta", "assembly.mappings.meta.json"))},
            "binned": _key_hash(sorted(final_orig)), "preset": p["read_preset"],
            "knobs": p["read_knobs"], "mm_args": p["mm_args"], "max_pairs": max_pairs,
            "read_credit": p["read_credit"]}
    if os.path.exists(done) and os.path.exists(out_pq):
        dj = C.read_json(done)
        if dj.get("hash") == _key_hash(rkey) and dj.get("parquet") == _stamp_fast(out_pq):
            C.log(f"reusing read assignments {out_pq} ({tag})", "recruit")
            summ = C.read_json(sp) if os.path.exists(sp) else {}
            summ[sec] = dj["reads"]
            C.write_json(sp, summ)
            return dj["reads"]
    mask, mstats = unbinned_pair_mask(cd, S, final_orig)
    packed = np.packbits(mask)
    mask_sha = hashlib.sha256(packed.tobytes()).hexdigest()
    np.save(os.path.join(rdir, "unbinned.mask.npy.tmp.npy"), packed)
    os.replace(os.path.join(rdir, "unbinned.mask.npy.tmp.npy"),
               os.path.join(rdir, "unbinned.mask.npy"))
    r1, r2 = (os.path.join(rdir, f"unbinned_{tag}_{i}.fq.gz") for i in (1, 2))
    fkey_path = os.path.join(rdir, f"unbinned_{tag}.fq.key.json")
    fq_key = {"mask_sha256": mask_sha, "pairs": int(mask.size), "reads1": rkey["reads1"],
              "reads2": rkey["reads2"], "max_pairs": max_pairs}
    n_written = _fastq_reusable(r1, r2, fkey_path, fq_key)
    fastq_reused = n_written is not None
    if fastq_reused:
        C.log(f"reusing extracted pairs {r1} ({n_written} pairs; key matches)", "recruit")
    else:
        for f in (r1, r2, fkey_path):             # stale or partial: extract again
            if os.path.exists(f):
                os.remove(f)
        n_written = extract_pairs(inp["reads1"], inp["reads2"], mask, r1, r2, max_pairs)
        C.write_json(fkey_path, {"hash": _key_hash(fq_key), "key": fq_key,
                                 "pairs_written": n_written, "created": C.now_ct()})
    extract_s = round(time.time() - t0, 1)
    prefix = os.path.join(rdir, f"reads_{tag}")
    t1 = time.time()
    rsum = run_classify(ctx["db"], r1, prefix, preset=p["read_preset"], threads=threads,
                        knobs=p["read_knobs"], reads2=r2, mm_args=p["mm_args"],
                        key_extra={"max_pairs": max_pairs, "mask_sha256": mask_sha})
    classify_s = round(time.time() - t1, 1)
    meta = {"subsample_pairs": max_pairs, "pairs_written": n_written,
            "unbinned_pairs": mstats["unbinned_pairs"], "pool_mask_sha256": mask_sha,
            "db_key": _db_key(ctx["db"]), "sample": S, "read_credit": p["read_credit"]}
    tiers = {}
    by_status, by_mag = write_read_assignments(prefix + ".reads.tsv.gz", out_pq,
                                               ctx["genome_leaf"], ctx["leaves"], metadata=meta,
                                               read_credit=p["read_credit"], tiers=tiers)
    if not keep_fastq:
        for f in (r1, r2, fkey_path):
            if os.path.exists(f):
                os.remove(f)
    rss_self, rss_child = _rss_mb()
    summ = C.read_json(sp) if os.path.exists(sp) else {"stage": "mag_pipeline step 6 (recruit)"}
    summ[sec] = {
        "created": C.now_ct(), "subsample": (f"first {max_pairs} unbinned pairs in file order"
                                             if max_pairs else None),
        "parquet": os.path.basename(out_pq), "bins_dir": bins_dir,
        "pool": mstats, "pool_mask_sha256": mask_sha,
        "classified_pairs": int(sum(by_status.values())),
        "pairs_written": n_written, "fastq_reused": fastq_reused, "by_status": dict(by_status),
        "recruited_by_mag": dict(by_mag.most_common()),
        "credit_tiers": credit_summary(tiers, ctx["plan"], p["read_credit"]),
        "knobs": p["read_knobs"], "preset": p["read_preset"],
        "classify": {k: rsum.get(k) for k in ("reads", "classified", "by_reason", "by_tier",
                                              "leaf_reads", "wall_seconds")},
        "timings": {"mask_and_extract_s": extract_s, "classify_s": classify_s,
                    "peak_rss_self_mb": rss_self, "peak_rss_child_mb": rss_child},
        "note": "read pairs are a membership table (abundance credit); they never change a FASTA",
        "db_key": _db_key(ctx["db"]),
        "code": C.code_provenance(),
    }
    summ.setdefault("code", summ[sec]["code"])
    C.write_json(sp, summ)
    C.write_json(done, {"hash": _key_hash(rkey), "key": rkey, "parquet": _stamp_fast(out_pq),
                        "reads": summ[sec], "created": C.now_ct()})
    C.log(f"{S}: reads ({tag}) {dict(by_status)}", "recruit")
    return summ[sec]


# ============================================================ reads classified on another host
#: Files of a read job (decision 2, 2026-12-05): step 6's read sub-step for samples whose raw reads
#: live on another host (the 18 salterns R1/SF2 samples, reads on poplar). FM writes the job
#: (export_reads_job: the pool mask and what the classify must match); the reads host extracts the
#: pairs and classifies them (tools/reads_job_remote.py, GPU or CPU backend) and writes a manifest;
#: FM imports the calls (import_reads) after checking them against the job, and writes the same
#: parquet, summary section and done file as recruit_reads.
READS_JOB_DIR = os.path.join("reads", "job")
READS_JOB = "job.json"
READS_JOB_MASK = "unbinned.mask.npy"
IMPORT_BACKENDS = ("gpu", "cpu")


def _read_job_context(run_dir, bins_dir, out_dir, threads, params):
    F = load_final(run_dir)
    bins_dir = os.path.abspath(bins_dir or F["bins"])
    out_dir = os.path.abspath(out_dir or os.path.join(F["run_dir"], "recruit"))
    check_out_dir(out_dir, F["run_dir"], bins_dir)
    sp = os.path.join(out_dir, "summary.json")
    if not os.path.exists(sp) or not C.read_json(sp).get("db_key"):
        raise RuntimeError(f"{out_dir}: no contig stage (summary.json db_key): run recruit first")
    old = C.read_json(sp)
    ctx = _prepare(F, bins_dir=bins_dir, out_dir=out_dir, threads=threads, params=params,
                   expect_db_key=old["db_key"])
    final_orig = {C.split_contig_name(n)[1]
                  for recs in mag_contigs(F["bins"]).values() for n, _ in recs}
    mask, mstats = unbinned_pair_mask(F["run"]["inputs"]["campaign_dir"], F["sample"], final_orig)
    packed = np.packbits(mask)
    return dict(F=F, bins_dir=bins_dir, out_dir=out_dir, sp=sp, ctx=ctx, final_orig=final_orig,
                mask=mask, mstats=mstats, packed=packed,
                mask_sha=hashlib.sha256(packed.tobytes()).hexdigest())


def export_reads_job(run_dir, *, bins_dir=None, out_dir=None, threads=4, params=None,
                     reads1=None, reads2=None):
    """Write <out>/reads/job/{job.json, unbinned.mask.npy}: what a reads host needs to classify
    this run's unbinned pairs as recruit_reads would (the packed pool mask, its sha256 and
    popcount, the DB key, preset, knobs and mag_read_lca's sha256). reads1/reads2: the raw read
    paths on the reads host (default run.json's inputs). The DB itself (out/db, without *.mmi)
    is copied to the host separately; the job names its key."""
    J = _read_job_context(run_dir, bins_dir, out_dir, threads, params)
    p, inp = J["ctx"]["params"], J["F"]["run"]["inputs"]
    jd = os.path.join(J["out_dir"], READS_JOB_DIR)
    os.makedirs(jd, exist_ok=True)
    tmp = os.path.join(jd, READS_JOB_MASK + ".tmp.npy")
    np.save(tmp, J["packed"])
    os.replace(tmp, os.path.join(jd, READS_JOB_MASK))
    job = {"stage": "recruit reads job (classified on the reads host)", "created": C.now_ct(),
           "sample": J["F"]["sample"], "pairs": int(J["mask"].size),
           "unbinned_pairs": int(J["mask"].sum()), "mask_sha256": J["mask_sha"],
           "mask_file": READS_JOB_MASK, "pool": J["mstats"],
           "db_key": _db_key(J["ctx"]["db"]), "preset": p["read_preset"],
           "knobs": p["read_knobs"], "mm_args": p["mm_args"],
           "mag_read_lca_sha256": C.sha256_file(LCA_SCRIPT),
           "reads1": reads1 or inp["reads1"], "reads2": reads2 or inp["reads2"],
           "out_prefix": "reads_all",
           # recruit's own classify command (classify_cmd) with placeholders; the host swaps in
           # its paths and the backend (tools/reads_job_remote.py)
           "classify_args": classify_cmd("{DB}", "{R1}", "{OUT}", preset=p["read_preset"],
                                         threads="{THREADS}", knobs=p["read_knobs"], reads2="{R2}",
                                         mm_args=p["mm_args"])[4:]}
    C.write_json(os.path.join(jd, READS_JOB), job)
    C.log(f"{job['sample']}: read job -> {jd} ({job['unbinned_pairs']:,} of {job['pairs']:,} "
          f"pairs; DB {str(job['db_key'])[:12]})", "recruit")
    return job


def import_problems(job, manifest, cls_summary, want):
    """Why a reads host's result cannot be imported (empty list: it can). job: the job.json the
    host ran; manifest: what the host wrote (reads_job_remote.py); cls_summary: mag_read_lca's
    <prefix>.summary.json; want: what FM computes now (db_key, mask_sha256, unbinned_pairs,
    preset, knobs, mag_read_lca_sha256)."""
    out = []
    for k in ("db_key", "mask_sha256", "unbinned_pairs", "preset", "mag_read_lca_sha256"):
        if job.get(k) != want[k]:
            out.append(f"job.json {k} {job.get(k)!r} != the run's now {want[k]!r}")
        if manifest.get(k) != want[k]:
            out.append(f"manifest {k} {manifest.get(k)!r} != the run's now {want[k]!r}")
    if manifest.get("pairs_written") != want["unbinned_pairs"]:
        out.append(f"the host extracted {manifest.get('pairs_written')} pairs, the pool has "
                   f"{want['unbinned_pairs']}")
    if cls_summary.get("reads") != want["unbinned_pairs"]:
        out.append(f"classify saw {cls_summary.get('reads')} pairs, the pool has "
                   f"{want['unbinned_pairs']}")
    kn = cls_summary.get("knobs") or {}
    for k, v in (want["knobs"] or {}).items():
        if kn.get(k) != v:
            out.append(f"classify knob {k} = {kn.get(k)!r}, step 6 uses {v!r}")
    if cls_summary.get("backend") not in IMPORT_BACKENDS or \
            manifest.get("backend") != cls_summary.get("backend"):
        out.append(f"backend {cls_summary.get('backend')!r} (manifest {manifest.get('backend')!r}); "
                   f"importable: {IMPORT_BACKENDS}")
    return out


def import_reads(run_dir, calls_prefix, *, bins_dir=None, out_dir=None, threads=4, params=None):
    """Import a reads host's classification of this run's unbinned pairs (calls_prefix:
    <prefix>.reads.tsv.gz, <prefix>.summary.json and <prefix>.manifest.json, as
    tools/reads_job_remote.py writes them) after checking it against the run as it is now
    (import_problems: DB key, pool mask sha256 and popcount, preset, knobs, mag_read_lca sha256;
    RuntimeError naming every mismatch, before anything is written). Writes what recruit_reads
    writes for the whole pool: read_assignments.parquet, summary.json 'reads' (with the backend and
    the import record) and the done file (key.db = the DB key, so a contig rerun keeps the table
    only while the DB is unchanged)."""
    t0 = time.time()
    J = _read_job_context(run_dir, bins_dir, out_dir, threads, params)
    ctx, p, S = J["ctx"], J["ctx"]["params"], J["F"]["sample"]
    jd = os.path.join(J["out_dir"], READS_JOB_DIR)
    job = C.read_json(os.path.join(jd, READS_JOB))
    manifest = C.read_json(calls_prefix + ".manifest.json")
    cls = C.read_json(calls_prefix + ".summary.json")
    reads_tsv = calls_prefix + ".reads.tsv.gz"
    db_key = _db_key(ctx["db"])
    want = {"db_key": db_key, "mask_sha256": J["mask_sha"], "unbinned_pairs": int(J["mask"].sum()),
            "preset": p["read_preset"], "knobs": p["read_knobs"],
            "mag_read_lca_sha256": C.sha256_file(LCA_SCRIPT)}
    probs = import_problems(job, manifest, cls, want)
    if probs:
        raise RuntimeError(f"{S}: refusing to import {calls_prefix}: " + "; ".join(probs))
    out_pq, sec, done = reads_paths(J["out_dir"], None)
    C.check_writable(out_pq)
    meta = {"subsample_pairs": None, "pairs_written": manifest["pairs_written"],
            "unbinned_pairs": J["mstats"]["unbinned_pairs"], "pool_mask_sha256": J["mask_sha"],
            "db_key": db_key, "sample": S, "backend": cls["backend"], "imported": True,
            "read_credit": p["read_credit"]}
    tiers = {}
    by_status, by_mag = write_read_assignments(reads_tsv, out_pq, ctx["genome_leaf"], ctx["leaves"],
                                               metadata=meta, read_credit=p["read_credit"], tiers=tiers)
    n = int(sum(by_status.values()))
    if n != want["unbinned_pairs"]:
        os.remove(out_pq)
        raise RuntimeError(f"{S}: {reads_tsv} holds {n} calls, the pool has {want['unbinned_pairs']}")
    cd, inp = J["F"]["run"]["inputs"]["campaign_dir"], J["F"]["run"]["inputs"]
    rkey = {"db": db_key, "reads1": manifest.get("reads1_stamp"), "reads2": manifest.get("reads2_stamp"),
            "campaign": {f: _stamp_fast(os.path.join(cd, f"{S}.{x}")) for f, x in (
                ("unassembled_json", "unassembled.json"), ("mask", "unassembled.mask.npy"),
                ("mappings", "assembly.mappings.parquet"),
                ("meta", "assembly.mappings.meta.json"))},
            "binned": _key_hash(sorted(J["final_orig"])), "preset": p["read_preset"],
            "knobs": p["read_knobs"], "mm_args": p["mm_args"], "max_pairs": None,
            "imported_backend": cls["backend"], "read_credit": p["read_credit"]}
    summ = C.read_json(J["sp"])
    summ[sec] = {
        "created": C.now_ct(), "subsample": None, "parquet": os.path.basename(out_pq),
        "bins_dir": J["bins_dir"], "pool": J["mstats"], "pool_mask_sha256": J["mask_sha"],
        "classified_pairs": n, "pairs_written": manifest["pairs_written"], "fastq_reused": False,
        "by_status": dict(by_status), "recruited_by_mag": dict(by_mag.most_common()),
        "credit_tiers": credit_summary(tiers, ctx["plan"], p["read_credit"]),
        "knobs": p["read_knobs"], "preset": p["read_preset"],
        "classify": {**{k: cls.get(k) for k in ("reads", "classified", "by_reason", "by_tier",
                                                 "leaf_reads", "wall_seconds")},
                     "backend": cls["backend"]},
        "imported": {"from": os.path.abspath(calls_prefix), "host": manifest.get("host"),
                     "reads1": inp.get("reads1"), "reads_on_host": [job["reads1"], job["reads2"]],
                     "manifest": manifest, "files": {x: C.file_stamp(calls_prefix + x) for x in (
                         ".reads.tsv.gz", ".summary.json", ".manifest.json")},
                     "import_seconds": round(time.time() - t0, 1)},
        "note": "read pairs are a membership table (abundance credit); they never change a FASTA. "
                "Classified on the reads host and imported (recruit import-reads)",
        "db_key": db_key, "code": C.code_provenance(),
    }
    C.write_json(J["sp"], summ)
    C.write_json(done, {"hash": _key_hash(rkey), "key": rkey, "parquet": _stamp_fast(out_pq),
                        "reads": summ[sec], "created": C.now_ct()})
    C.log(f"{S}: reads imported ({cls['backend']} backend on {manifest.get('host')}) "
          f"{dict(by_status)}", "recruit")
    return summ[sec]


# ============================================================================ gate
#: recruit-qc's outputs that describe one gate decision over one contig table (paths relative to
#: out_dir), in the order clear_gate_state deletes them: gate.json first, so a deletion cut short
#: leaves gate outputs without gate.json, which gate_state calls 'incomplete' (refused). The
#: digest-keyed CheckM2 / GUNC outputs (qc/input_digest.json, qc/input, qc/checkm2, qc/gunc) are
#: not gate state: the next recruit-qc reuses them while the recruited FASTAs are unchanged.
GATE_STATE = ("qc/gate.json", PREGATE_TABLE, "bins_gated", "membership_gated.tsv", "qc/qc.tsv",
              "qc/before_after.tsv")
_CI = {c: i for i, c in enumerate(CONTIG_COLUMNS)}


def gate_paths(out_dir):
    """The step-6 files of out_dir that the gate reads or writes."""
    j = lambda *p: os.path.join(out_dir, *p)        # noqa: E731
    return {"table": j("contig_assignments.tsv"), "pregate": j(PREGATE_TABLE),
            "gate_json": j("qc", "gate.json"), "bins": j("bins"), "bins_gated": j("bins_gated"),
            "membership": j("membership.tsv"), "membership_gated": j("membership_gated.tsv")}


def clear_gate_state(out_dir):
    """Delete out_dir's gate state (GATE_STATE, gate.json first). The contig stage calls it right
    before it writes a fresh, ungated contig_assignments.tsv, so that no gate.json, pre-gate copy
    or bins_gated/ survives to describe another table. Returns the removed paths (relative)."""
    gone = []
    for rel in GATE_STATE:
        p = os.path.join(out_dir, rel)
        if os.path.isdir(p) and not os.path.islink(p):
            C.check_writable(os.path.join(p, "x"))
            shutil.rmtree(p)
        elif os.path.lexists(p):
            C.check_writable(p)
            os.remove(p)
        else:
            continue
        gone.append(rel)
    if gone:
        C.log(f"{out_dir}: removed the gate state of the previous contig table "
              f"({', '.join(gone)}); recruit-qc must run again", "recruit")
    return gone


def _read_bytes(path):
    with open(path, "rb") as fh:
        return fh.read()


def _fields(line):
    return line.rstrip("\r\n").split("\t")


def _table_lines(data, what):
    """The lines (endings kept) of a contig_assignments table's bytes; ValueError unless the
    header is CONTIG_COLUMNS and every row has that many fields."""
    lines = data.decode("utf-8").splitlines(keepends=True)
    head = _fields(lines[0]) if lines else []
    if tuple(head) != CONTIG_COLUMNS:
        raise ValueError(f"{what}: the header is not CONTIG_COLUMNS ({head[:3]}...)")
    for k, ln in enumerate(lines[1:], 2):
        if len(_fields(ln)) != len(CONTIG_COLUMNS):
            raise ValueError(f"{what}: line {k} does not have {len(CONTIG_COLUMNS)} fields")
    return lines


def _n_status(data, status, what):
    si = _CI["status"]
    return sum(1 for ln in _table_lines(data, what)[1:] if _fields(ln)[si] == status)


def _n_status_loose(path, status):
    """Rows of a TSV whose 'status' field is status, without validating the table (0 when it has
    no status column): gate_state's 'absent' test leaves a malformed table to its reader."""
    with open(path, encoding="utf-8", errors="replace") as fh:
        head = _fields(fh.readline())
        if "status" not in head:
            return 0
        i = head.index("status")
        return sum(1 for ln in fh if (lambda f: len(f) > i and f[i] == status)(_fields(ln)))


def gate_table(data, reverted, what="contig_assignments.tsv"):
    """The gated contig table from the PRE-GATE table's bytes: every row whose status is
    RECRUITED and whose mag is a key of reverted ({mag: the gate's reason}) gets status
    GATE_REVERTED and the reason 'recruit-qc gate reverted <mag>: <gate reason> (step 6:
    RECRUITED <step-6 reason>)'; its mag and every other field are kept, and every other line is
    copied byte for byte. Returns (bytes, {mag: rows changed}, n_rows). A table that holds
    GATE_REVERTED rows already is not a pre-gate table (ValueError)."""
    lines = _table_lines(data, what)
    si, mi, ri = _CI["status"], _CI["mag"], _CI["reason"]
    out, changed = [lines[0]], collections.Counter()
    for ln in lines[1:]:
        f = _fields(ln)
        if f[si] == GATE_REVERTED:
            raise ValueError(f"{what} holds {GATE_REVERTED} rows: not a pre-gate table")
        if f[si] == "RECRUITED" and f[mi] in reverted:
            why = " ".join(str(reverted[f[mi]]).split())
            f[ri] = f"recruit-qc gate reverted {f[mi]}: {why} (step 6: RECRUITED {f[ri]})"
            f[si] = GATE_REVERTED
            changed[f[mi]] += 1
            ln = "\t".join(f) + ln[len(ln.rstrip("\r\n")):]
        out.append(ln)
    return "".join(out).encode("utf-8"), dict(changed), len(lines) - 1


def _is_gating_of(pre, cur):
    """True when cur (bytes) is the pre-gate table pre gated for some set of MAGs: every
    RECRUITED row of those MAGs turned GATE_REVERTED (status and reason changed, every other
    field and the line ending kept), every other line identical. What gate_table writes, by a
    finished gate run or one cut short before its gate.json."""
    try:
        pl, cl = _table_lines(pre, "pre-gate table"), _table_lines(cur, "contig table")
    except (ValueError, UnicodeDecodeError):
        return False
    if len(pl) != len(cl) or pl[0] != cl[0]:
        return False
    si, mi, ri = _CI["status"], _CI["mag"], _CI["reason"]
    turned, kept = set(), set()
    for a, b in zip(pl[1:], cl[1:]):
        fa = _fields(a)
        if fa[si] == GATE_REVERTED:
            return False
        if a == b:
            if fa[si] == "RECRUITED":
                kept.add(fa[mi])
            continue
        fb = _fields(b)
        if fa[si] != "RECRUITED" or fb[si] != GATE_REVERTED or \
                a[len(a.rstrip("\r\n")):] != b[len(b.rstrip("\r\n")):] or \
                any(x != y for i, (x, y) in enumerate(zip(fa, fb)) if i not in (si, ri)):
            return False
        turned.add(fa[mi])
    return not turned & kept


_REDO = "rerun the recruit contig stage (it clears the gate state), then recruit-qc"


def _check_recruited_membership(pre, P):
    """The pre-gate table's RECRUITED rows must be membership.tsv's recruited rows (same MAG and
    original contig): the table and recruit/bins then come from one contig-stage run."""
    si, mi, ci = _CI["status"], _CI["mag"], _CI["contig"]
    rec = {(f[mi], C.split_contig_name(f[ci])[1])
           for f in map(_fields, _table_lines(pre, P["pregate"])[1:]) if f[si] == "RECRUITED"}
    mem = {(r["mag"], r["original_contig"]) for r in C.read_tsv(P["membership"])
           if r.get("recruited") == "1"}
    if rec != mem:
        a, b = sorted(rec - mem), sorted(mem - rec)
        raise StaleGate(
            f"the pre-gate table's {len(rec)} RECRUITED rows are not membership.tsv's {len(mem)} "
            f"recruited rows ({len(a)} only in the table, e.g. {a[:2]}; {len(b)} only in "
            f"membership.tsv, e.g. {b[:2]}): they come from different contig-stage runs; {_REDO}")


def changed_mags(summary):
    """The MAGs recruit-qc checks by default: those that gained contigs in step 6 (summary.json
    per_mag n_recruited, the count of their RECRUITED rows in the contig table)."""
    return sorted(m for m, v in (summary.get("per_mag") or {}).items() if v.get("n_recruited"))


def _check_changed_covers(pre, changed, P):
    """Every MAG with a RECRUITED row in the pre-gate table must be among the changed MAGs (those
    recruit-qc checks): one left out would keep its RECRUITED rows, and its recruited FASTA in
    bins_gated/, without a QC check, under a gate.json that calls the table gated."""
    si, mi = _CI["status"], _CI["mag"]
    rec = {f[mi] for f in map(_fields, _table_lines(pre, P["pregate"])[1:])
           if f[si] == "RECRUITED"}
    miss = sorted(rec - set(changed))
    if miss:
        raise StaleGate(
            f"{len(miss)} MAGs have RECRUITED rows in the pre-gate table but are not among the "
            f"{len(changed)} changed MAGs recruit-qc checks (e.g. {miss[:3]}): summary.json "
            "(per_mag n_recruited) or mags= does not describe the contig table, and their "
            f"recruits would be credited without a QC check; {_REDO}")


def check_pregate(out_dir, changed=None):
    """The pre-gate table of a gate run into out_dir (bytes), checked; writes nothing. When the
    pre-gate copy (PREGATE_TABLE, beside contig_assignments.tsv) exists, the pre-gate table is the
    copy (it must hold no GATE_REVERTED row) and the current table must be the copy itself or a
    gating of it (_is_gating_of: what an earlier gate run wrote, finished or cut short); anything
    else was written after the last gate without clearing the gate state (an older recruit, or by
    hand) and is refused. Without the copy (a first gate) the pre-gate table is the current one,
    which must then hold no GATE_REVERTED row (a gated table whose copy is lost is refused). Its
    RECRUITED rows must be membership.tsv's recruited rows, and with changed (the MAGs recruit-qc
    checks) every MAG that has a RECRUITED row must be changed (_check_changed_covers). Raises
    StaleGate (FileNotFoundError without a table; ValueError on a malformed table)."""
    P = gate_paths(out_dir)
    if not os.path.isfile(P["table"]):
        raise FileNotFoundError(f"{P['table']} missing: run the recruit contig stage first")
    cur = _read_bytes(P["table"])
    if os.path.isfile(P["pregate"]):
        pre = _read_bytes(P["pregate"])
        if _n_status(pre, GATE_REVERTED, P["pregate"]):
            raise StaleGate(f"{P['pregate']} holds {GATE_REVERTED} rows, so it is not a pre-gate "
                            f"table; {_REDO}")
        if cur != pre and not _is_gating_of(pre, cur):
            raise StaleGate(f"{P['table']} is neither the pre-gate copy {PREGATE_TABLE} nor a "
                            "gated version of it: it was rewritten after the last gate without "
                            f"clearing the gate state (an older recruit, or by hand); {_REDO}")
    else:
        n = _n_status(cur, GATE_REVERTED, P["table"])
        if n:
            raise StaleGate(f"{P['table']} holds {n} {GATE_REVERTED} rows but the pre-gate copy "
                            f"{PREGATE_TABLE} is missing, so the ungated table is lost; {_REDO}")
        pre = cur
    _check_recruited_membership(pre, P)
    if changed is not None:
        _check_changed_covers(pre, changed, P)
    return pre


def _drop_gate_json(P):
    """Delete qc/gate.json, the first write of every gate run: from then on a run cut short
    leaves gate outputs without gate.json, which gate_state calls 'incomplete'."""
    C.check_writable(P["gate_json"])
    if os.path.lexists(P["gate_json"]):
        os.remove(P["gate_json"])


def _regate_blocker(out_dir):
    """Why recruit-qc would refuse out_dir's step-6 files as they are (check_pregate with the
    changed MAGs of summary.json, which recruit_qc reads too; the message ends with the remedy),
    or None when it would accept them. gate_state names its remedy from this. Never raises on
    malformed files."""
    try:
        changed = changed_mags(C.read_json(os.path.join(out_dir, "summary.json")))
    except (OSError, ValueError, AttributeError, TypeError) as exc:
        return f"recruit/summary.json is missing or unreadable ({exc}); {_REDO}"
    try:
        check_pregate(out_dir, changed=changed)
    except (StaleGate, OSError, ValueError, KeyError, TypeError) as exc:
        why = str(exc)
        return why if why.endswith(_REDO) else f"{why}; {_REDO}"
    return None


def apply_gate(out_dir, final_bins, verdict, *, changed=None, gate_params=None):
    """Apply recruit-qc's verdict ({mag: {'accepted': bool, 'reason': ..., ...}} over the changed
    MAGs; default changed = the verdict's MAGs, and a changed MAG without a verdict is reverted)
    to out_dir's step-6 outputs. Everything is checked and computed before the first write: the
    pre-gate table (check_pregate, which also requires every MAG that has a RECRUITED row to be
    changed) and the gated table (gate_table). Then, in this order: delete qc/gate.json;
    bins_gated/ (the recruited FASTA of recruit/bins where accepted or not changed, else
    final_bins'); membership_gated.tsv (membership.tsv minus the recruited rows of the reverted
    MAGs); the pre-gate copy PREGATE_TABLE (on a first gate: the current, ungated table);
    contig_assignments.tsv rewritten in place (gate_table of the pre-gate table); qc/gate.json
    last, with the contig_table record and the sha256 of bins_gated/ and membership_gated.tsv.
    A run cut short after its first write leaves gate outputs without gate.json ('incomplete':
    refused downstream) and is repaired by running recruit-qc again. Returns gate.json's dict."""
    from . import qc as Q
    P = gate_paths(out_dir)
    changed = sorted(changed if changed is not None else verdict)
    extra = sorted(set(verdict) - set(changed))
    if extra:
        raise ValueError(f"verdicts for MAGs that are not changed: {extra[:5]}")
    pre = check_pregate(out_dir, changed=changed)
    first = not os.path.isfile(P["pregate"])
    verdict = {m: dict(verdict[m]) if m in verdict else
               {"accepted": False, "reason": "no QC row for the recruited version"}
               for m in changed}
    keep = {m for m, v in verdict.items() if v.get("accepted")}
    reverted = sorted(set(changed) - keep)
    data, rows_changed, n_rows = gate_table(
        pre, {m: verdict[m].get("reason") or "rejected" for m in reverted}, P["pregate"])
    n_rec = _n_status(pre, "RECRUITED", P["pregate"])
    gdir = P["bins_gated"]
    for p in (os.path.join(gdir, "x"), P["membership_gated"], P["pregate"], P["table"]):
        C.check_writable(p)
    _drop_gate_json(P)
    if os.path.isdir(gdir):
        shutil.rmtree(gdir)
    os.makedirs(gdir)
    for m in RU.list_mags(P["bins"]):
        RU.carry_forward(P["bins"] if m not in reverted else final_bins, gdir, [m])
    mem = [r for r in C.read_tsv(P["membership"])
           if r["recruited"] != "1" or r["mag"] not in reverted]
    C.write_tsv(P["membership_gated"], mem, RECRUIT_MEMBERSHIP_COLUMNS)
    if first:
        with C.atomic_open(P["pregate"], "wb") as fh:
            fh.write(pre)
        C.log(f"pre-gate copy of the contig table: {P['pregate']}", "recruit")
    with C.atomic_open(P["table"], "wb") as fh:
        fh.write(data)
    n_changed = sum(rows_changed.values())
    rec = {"created": C.now_ct(), "gate": {**Q.GATE, **(gate_params or {})},
           "accepted": sorted(keep), "reverted": reverted, "detail": verdict,
           "note": "prev = final MAG (accepted refine version), new = MAG + recruited contigs",
           "contig_table": {
               "table": "contig_assignments.tsv", "pregate_copy": PREGATE_TABLE,
               "pregate_sha256": hashlib.sha256(pre).hexdigest(),
               "gated_sha256": hashlib.sha256(data).hexdigest(),
               "n_rows": n_rows, "n_recruited_pregate": n_rec,
               "n_recruited_gated": n_rec - n_changed, "n_gate_reverted": n_changed,
               "changed_by_mag": {m: rows_changed.get(m, 0) for m in reverted},
               "rule": f"rows RECRUITED to a reverted MAG -> {GATE_REVERTED} (mag kept, reason "
                       "names the gate's verdict); every other row byte for byte the pre-gate "
                       "copy's; always derived from the pre-gate copy"},
           "membership_gated_sha256": C.sha256_file(P["membership_gated"]),
           "bins_gated_sha256": {C.fasta_stem(f): C.sha256_file(f)
                                 for f in C.list_fastas(gdir)}}
    C.write_json(P["gate_json"], rec)
    return rec


def gate_state(out_dir):
    """The gate state of a step-6 output directory, judged from its files (writes nothing):
    {'state', 'ok', 'reason', ...} with state
      'applied'     qc/gate.json describes the current files: its contig_table record's gated
                    sha256 is contig_assignments.tsv's and its pregate sha256 the pre-gate
                    copy's, and bins_gated/ and membership_gated.tsv hash as recorded (ok)
      'absent'      no gate.json, no other gate output and no GATE_REVERTED row: recruit-qc
                    has not run (ok: the ungated step-6 output, recruit/bins)
      'legacy'      gate.json without a contig_table record (written by a recruit-qc that did
                    not gate the contig table)
      'stale'       gate.json that does not describe the current files (one of them changed
                    since, or gate.json is unreadable)
      'incomplete'  gate outputs or GATE_REVERTED rows without gate.json (a gate run cut short
                    after its first write, or gate.json deleted)
      'no_table'    no contig_assignments.tsv: the recruit contig stage has not finished
    Only 'applied' and 'absent' are ok. For legacy, stale and incomplete, 'reason' says why and
    names the remedy: rerun recruit-qc when it would accept the files as they are, else
    (_regate_blocker: e.g. a table rewritten after the gate, a gated table whose pre-gate copy is
    lost, a membership.tsv or summary.json of another contig run) rerun the recruit contig stage
    (it clears the gate state), then recruit-qc. A malformed file gives a state, not an error."""
    P = gate_paths(out_dir)
    if not os.path.isfile(P["table"]):
        return {"state": "no_table", "ok": False,
                "reason": f"{P['table']} missing: the recruit contig stage has not finished"}

    def rerun():
        why = _regate_blocker(out_dir)
        if why is None:
            return ("rerun recruit-qc (it reuses the CheckM2/GUNC outputs while "
                    "qc/input_digest.json matches recruit/bins)")
        return f"recruit-qc cannot repair this: {why}"
    tsha = C.sha256_file(P["table"])
    if os.path.isfile(P["gate_json"]):
        try:
            g = C.read_json(P["gate_json"])
        except ValueError as exc:
            return {"state": "stale", "ok": False,
                    "reason": f"{P['gate_json']} is unreadable ({exc}); {rerun()}"}
        ct = g.get("contig_table") if isinstance(g, dict) else None
        if not isinstance(ct, dict) or not ct.get("gated_sha256"):
            made = g.get("created") if isinstance(g, dict) else None
            return {"state": "legacy", "ok": False, "created": made,
                    "reason": f"{P['gate_json']} (created {made}) has no contig_table record: it "
                              "was written by a recruit-qc that did not gate "
                              "contig_assignments.tsv, so the RECRUITED rows of the MAGs it "
                              f"reverted would be credited to no MAG; {rerun()}"}
        bad = []
        if tsha != ct["gated_sha256"]:
            bad.append(f"contig_assignments.tsv (sha256 {tsha[:12]}) is not the gated table "
                       f"gate.json records ({str(ct['gated_sha256'])[:12]})")
        psha = C.sha256_file(P["pregate"]) if os.path.isfile(P["pregate"]) else None
        if psha != ct.get("pregate_sha256"):
            bad.append(f"the pre-gate copy {PREGATE_TABLE} is "
                       f"{'missing' if psha is None else 'sha256 ' + psha[:12]}, gate.json "
                       f"records {str(ct.get('pregate_sha256'))[:12]}")
        if not os.path.isdir(P["bins_gated"]):
            bad.append("bins_gated/ is missing")
        elif {C.fasta_stem(f): C.sha256_file(f) for f in C.list_fastas(P["bins_gated"])} != \
                g.get("bins_gated_sha256"):
            bad.append("bins_gated/ does not hold the FASTAs gate.json records")
        msha = (C.sha256_file(P["membership_gated"]) if os.path.isfile(P["membership_gated"])
                else None)
        if msha != g.get("membership_gated_sha256"):
            bad.append("membership_gated.tsv is not the one gate.json records")
        if bad:
            return {"state": "stale", "ok": False,
                    "reason": "; ".join(bad) + f": the gate does not describe the current "
                                               f"step-6 files; {rerun()}"}
        return {"state": "applied", "ok": True, "gate_json": P["gate_json"],
                "created": g.get("created"), "accepted": g.get("accepted") or [],
                "reverted": g.get("reverted") or [], "table_sha256": tsha,
                "pregate_sha256": psha, "n_recruited_pregate": ct.get("n_recruited_pregate"),
                "n_gate_reverted": ct.get("n_gate_reverted"),
                "changed_by_mag": ct.get("changed_by_mag") or {},
                "reason": f"gate applied (gate.json created {g.get('created')}: "
                          f"{len(g.get('accepted') or [])} MAGs accepted, "
                          f"{len(g.get('reverted') or [])} reverted; "
                          f"{ct.get('n_gate_reverted')} RECRUITED rows -> {GATE_REVERTED}); "
                          "contig_assignments.tsv is the gated table it records"}
    left = [rel for rel in (PREGATE_TABLE, "bins_gated", "membership_gated.tsv")
            if os.path.lexists(os.path.join(out_dir, rel))]
    n_rev = _n_status_loose(P["table"], GATE_REVERTED)
    if left or n_rev:
        what = ", ".join(left + ([f"{n_rev} {GATE_REVERTED} rows in contig_assignments.tsv"]
                                 if n_rev else []))
        return {"state": "incomplete", "ok": False,
                "reason": f"{what} without qc/gate.json: a recruit-qc gate run did not finish "
                          f"(or gate.json was deleted); {rerun()}"}
    return {"state": "absent", "ok": True,
            "reason": "no qc/gate.json: recruit-qc has not run (the ungated step-6 output: "
                      "recruit/bins, every RECRUITED contig credited)"}


# ============================================================================ QC
BEFORE_AFTER_COLUMNS = (
    "mag", "n_recruited", "bp_recruited", "n_recruited_own_contigs",
    "n_recruited_grouped_reference", "checkm2_model", "completeness_before", "completeness_after",
    "contamination_before", "contamination_after", "d_completeness", "d_contamination", "d_q",
    "gunc_pass_before", "gunc_pass_after", "keep_before", "keep_after", "hq_before", "hq_after",
    "gate_pass", "gate_reason")


def recruit_qc(run_dir, *, out_dir=None, threads=16, gunc=True, mags=None, gate_params=None):
    """CheckM2 (+ GUNC) of the MAGs that gained contigs (recruit/bins), into <out>/qc/, then the
    refine loop's QC gate (qc.gate: the final version is 'prev', the recruited one 'new') per
    changed MAG. Writes qc/qc.tsv (qc.QC_COLUMNS: fresh rows with iteration 'recruit' for the
    changed MAGs, the accepted iteration's rows for the unchanged targets), qc/before_after.tsv
    (BEFORE_AFTER_COLUMNS), then applies the verdict (apply_gate): <out>/bins_gated/ +
    membership_gated.tsv, where a MAG whose recruited version fails the gate reverts to its final
    FASTA (like a rejected proposal in the loop), contig_assignments.tsv rewritten in place from
    the pre-gate copy (the RECRUITED rows of a reverted MAG become GATE_REVERTED) and qc/gate.json
    last. Its inputs are checked before any QC work (check_pregate, which writes nothing): a table
    the gate state does not describe, a membership.tsv of another contig run, or a MAG with
    RECRUITED rows outside the changed MAGs (changed_mags of summary.json, or mags) is refused
    (StaleGate) before CheckM2 starts. No gate output is written until CheckM2 / GUNC have given
    their verdict (then gate.json is deleted first, the QC tables written and apply_gate run), so
    a recruit-qc that fails in CheckM2 or GUNC leaves the gate state as it was. summary.json is
    never changed (its per_mag n_recruited, the changed MAGs, stays the contig stage's). CheckM2 /
    GUNC outputs present in qc/ are reused while qc/input_digest.json matches the recruited
    FASTAs, CheckM2 only when it is of the current recipe (qc.checkm2_recipe_state): another is
    rerun, or, once qc/gate.json exists, refused (qc.CheckM2RecipeError) before anything is
    touched. gate_params: qc.GATE overrides (an unknown key is a ValueError)."""
    from . import qc as Q
    bad = sorted(set(gate_params or {}) - set(Q.GATE))
    if bad:
        raise ValueError(f"unknown gate parameter(s) {bad}; known: {sorted(Q.GATE)}")
    F = load_final(run_dir)
    out_dir = os.path.abspath(out_dir or os.path.join(F["run_dir"], "recruit"))
    check_out_dir(out_dir, F["run_dir"], F["bins"])
    summ = C.read_json(os.path.join(out_dir, "summary.json"))
    bins = os.path.join(out_dir, "bins")
    changed = sorted(mags) if mags is not None else changed_mags(summ)
    check_pregate(out_dir, changed=changed)      # refused before any QC work; writes nothing
    qd = os.path.join(out_dir, "qc")
    C.check_writable(os.path.join(qd, "qc.tsv"))
    digest = {m: C.sha256_file(os.path.join(bins, f"{m}.fa")) for m in changed}
    dpath = os.path.join(qd, "input_digest.json")
    if (C.read_json(dpath) if os.path.exists(dpath) else None) != digest:
        for sub in ("input", "checkm2", "gunc"):        # outputs of other FASTAs: never reuse
            if os.path.isdir(os.path.join(qd, sub)):
                shutil.rmtree(os.path.join(qd, sub))
        os.makedirs(qd, exist_ok=True)
        C.write_json(dpath, digest)
    c2 = os.path.join(qd, "checkm2")
    if changed and os.path.exists(os.path.join(c2, "out", "quality_report.tsv")):
        ok, rwhy = Q.checkm2_recipe_state(c2)       # of these FASTAs, but made under another recipe
        if not ok:
            if os.path.exists(os.path.join(qd, "gate.json")):
                raise Q.CheckM2RecipeError(
                    f"{c2} is of the recruited FASTAs but {rwhy}, and the gate decided on it (qc/gate.json): "
                    f"neither reused nor removed. Put a rescored output in its place "
                    f"(analysis/checkm2_rescore_2026-12-30)")
            C.log(f"{c2}: {rwhy}: CheckM2 rerun under the recipe", "recruit")
            shutil.rmtree(c2)
    rows = []
    if changed:
        inp = os.path.join(qd, "input")
        if not os.path.isdir(inp) or sorted(map(C.fasta_stem, C.list_fastas(inp))) != changed:
            if os.path.isdir(inp):
                shutil.rmtree(inp)
            Q.stage_input(bins, inp, changed)
        if not os.path.exists(os.path.join(qd, "checkm2", "out", "quality_report.tsv")):
            Q.run_checkm2(inp, os.path.join(qd, "checkm2"), threads)
        if gunc and not Q._gunc_table(os.path.join(qd, "gunc")):
            Q.run_gunc(inp, os.path.join(qd, "gunc"), threads)
        rows = Q.qc_rows("recruit", bins, qd, changed)
    after = {r["mag"]: r for r in rows}
    for m in sorted(summ["per_mag"]):
        if m not in after and summ["per_mag"][m].get("target") and F["qc_final"].get(m):
            r = {c: F["qc_final"][m].get(c) for c in Q.QC_COLUMNS}
            rows.append(r)
            after[m] = r
    ba, verdict = [], {}
    for m in sorted(after):
        b, a, pm = F["qc_final"].get(m) or {}, after[m], summ["per_mag"][m]
        model = b.get("checkm2_model") or None
        cb = Q._model_completeness(b, model) if b else None
        ca = Q._model_completeness(a, model)
        kb, ka = Q._num(b.get("checkm2_contamination")), Q._num(a.get("checkm2_contamination"))
        row = {"mag": m, "n_recruited": pm.get("n_recruited"),
               "bp_recruited": pm.get("bp_recruited"),
               "n_recruited_own_contigs": pm.get("n_recruited_own_contigs"),
               "n_recruited_grouped_reference": pm.get("n_recruited_grouped_reference"),
               "checkm2_model": model, "completeness_before": cb, "completeness_after": ca,
               "contamination_before": kb, "contamination_after": ka,
               "gunc_pass_before": Q._bool(b.get("gunc_pass")),
               "gunc_pass_after": Q._bool(a.get("gunc_pass")),
               "keep_before": Q._bool(b.get("keep")), "keep_after": Q._bool(a.get("keep")),
               "hq_before": Q._bool(b.get("hq")), "hq_after": Q._bool(a.get("hq"))}
        if m in changed:
            ok, det = Q.gate(b, a, gate_params) if b else (False, {"reason": "no final QC row"})
            verdict[m] = {"accepted": ok, **det}
            row.update(d_completeness=det.get("d_completeness"),
                       d_contamination=det.get("d_contamination"), d_q=det.get("d_q"),
                       gate_pass=ok, gate_reason=det.get("reason"))
        ba.append(row)
    # the verdict is in: the write phase starts with gate.json (from here on a run cut short
    # leaves no gate.json beside the new QC tables), then the QC tables, then apply_gate
    # (bins_gated/, membership_gated.tsv, the pre-gate copy, the contig table, gate.json)
    _drop_gate_json(gate_paths(out_dir))
    C.write_tsv(os.path.join(qd, "qc.tsv"), rows, Q.QC_COLUMNS)
    C.write_tsv(os.path.join(qd, "before_after.tsv"), ba, BEFORE_AFTER_COLUMNS)
    g = apply_gate(out_dir, F["bins"], verdict, changed=changed, gate_params=gate_params)
    ct = g["contig_table"]
    C.log(f"recruit QC: {len(changed)} changed MAGs; gate accepts {len(g['accepted'])}, reverts "
          f"{len(g['reverted'])}; contig table: {ct['n_gate_reverted']} of "
          f"{ct['n_recruited_pregate']} RECRUITED rows -> {GATE_REVERTED}", "recruit")
    return rows


# ============================================================================ CLI
def _params_from(a):
    """CLI --param / --no-comp-cov / --exclusive-rule -> a validated parameter dict (SystemExit
    on an unknown key or an invalid value)."""
    try:
        p = parse_params(a.param)
        if getattr(a, "no_comp_cov", False):
            p["comp_cov"] = False
        if getattr(a, "exclusive_rule", None):
            p["exclusive_rule"] = a.exclusive_rule
        return check_params(p)
    except ValueError as exc:
        raise SystemExit(str(exc))


def add_cli(sub):
    p = sub.add_parser("recruit", help="step 6: recruit unbinned contigs (and reads) to the MAGs")
    p.add_argument("--run-dir", required=True)
    p.add_argument("--out-dir", help="default <run>/recruit")
    p.add_argument("--bins-dir", help="MAG FASTAs for the DB (default <run>/final/bins; the read "
                                      "stage must use the contig stage's)")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--param", action="append", metavar="KEY=VALUE",
                   help="override a DEFAULT_PARAMS entry (repeatable; recorded)")
    p.add_argument("--exclusive-rule", choices=("design", "same_species"))
    p.add_argument("--no-comp-cov", action="store_true",
                   help="do not apply the composition/coverage check (z still recorded)")
    p.add_argument("--no-contigs", action="store_true", help="skip contig recruitment")
    p.add_argument("--reads", action="store_true", help="also classify the unbinned read pairs")
    p.add_argument("--reads-max-pairs", type=int, default=0,
                   help="classify only the first N unbinned pairs (pilot head subsample; written "
                        "to read_assignments.head<N>.parquet, never the canonical parquet)")
    p.add_argument("--keep-fastq", action="store_true")
    p.set_defaults(fn=_cli_recruit)
    j = sub.add_parser("recruit-reads-job", help="write the read job for a reads host (decision 2)")
    j.add_argument("--run-dir", required=True)
    j.add_argument("--out-dir")
    j.add_argument("--bins-dir")
    j.add_argument("--threads", type=int, default=4)
    j.add_argument("--param", action="append", metavar="KEY=VALUE")
    j.add_argument("--reads1", help="raw reads 1 on the reads host (default run.json's)")
    j.add_argument("--reads2")
    j.set_defaults(fn=lambda a: export_reads_job(
        a.run_dir, bins_dir=a.bins_dir, out_dir=a.out_dir, threads=a.threads,
        params=_params_from(argparse_ns(a)), reads1=a.reads1, reads2=a.reads2))
    m = sub.add_parser("recruit-import-reads", help="import a reads host's classification (decision 2)")
    m.add_argument("--run-dir", required=True)
    m.add_argument("--calls", required=True, help="prefix of <prefix>.{reads.tsv.gz,summary.json,"
                                                  "manifest.json}")
    m.add_argument("--out-dir")
    m.add_argument("--bins-dir")
    m.add_argument("--threads", type=int, default=4)
    m.add_argument("--param", action="append", metavar="KEY=VALUE")
    m.set_defaults(fn=lambda a: import_reads(
        a.run_dir, a.calls, bins_dir=a.bins_dir, out_dir=a.out_dir, threads=a.threads,
        params=_params_from(argparse_ns(a))))
    q = sub.add_parser("recruit-qc", help="CheckM2 + GUNC of the MAGs that gained contigs")
    q.add_argument("--run-dir", required=True)
    q.add_argument("--out-dir")
    q.add_argument("--threads", type=int, default=16)
    q.add_argument("--no-gunc", action="store_true")
    q.add_argument("--gate", action="append", metavar="KEY=VALUE",
                   help="override a qc.GATE entry (repeatable; unknown keys refused; recorded in "
                        "qc/gate.json)")
    q.set_defaults(fn=_cli_qc)


def argparse_ns(a):
    """The job/import subcommands take --param only; _params_from reads the other options too."""
    for k in ("no_comp_cov", "exclusive_rule"):
        if not hasattr(a, k):
            setattr(a, k, None)
    return a


def _cli_out_dir(a, bins_dir=None):
    """CLI: check_out_dir on --out-dir before any work (SystemExit with its message); bins_dir
    defaults to <run>/final/bins as in load_final."""
    if a.out_dir:
        bins = bins_dir or os.path.join(os.path.abspath(a.run_dir), "final", "bins")
        try:
            check_out_dir(a.out_dir, a.run_dir, bins)
        except ValueError as exc:
            raise SystemExit(str(exc))


def _cli_qc(a):
    try:
        gate = parse_gate(a.gate)
    except ValueError as exc:
        raise SystemExit(str(exc))
    _cli_out_dir(a)
    recruit_qc(a.run_dir, out_dir=a.out_dir, threads=a.threads, gunc=not a.no_gunc,
               gate_params=gate or None)


def _cli_recruit(a):
    params = _params_from(a)
    _cli_out_dir(a, a.bins_dir)
    if not a.no_contigs:
        recruit_contigs(a.run_dir, bins_dir=a.bins_dir, out_dir=a.out_dir, threads=a.threads,
                        params=params)
    if a.reads:
        recruit_reads(a.run_dir, bins_dir=a.bins_dir, out_dir=a.out_dir, threads=a.threads,
                      params=params, max_pairs=a.reads_max_pairs or None,
                      keep_fastq=a.keep_fastq)
