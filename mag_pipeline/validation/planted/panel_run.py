#!/usr/bin/env python
"""Panel-arm driver of the planted-contaminant benchmark (mag_pipeline DESIGN.md section 6):
step 1, GUNC, contig evidence and scoring of the synthetic panel MAGs that panel_arm.py makes,
mirroring production as run_planted.py does for the real-chimera arm.

    cd ~/Documents/prFBA; PY=~/Documents/py_venv/bin/python; M=mag_pipeline.validation.planted
    $PY -m $M.panel_arm make --out W/panel --n-sources N [--completeness ..] [--doses ..]
    $PY -m $M.panel_run search   --panel W/panel [--threads T]          (skani, <= 50 per call)
    $PY -m $M.panel_run gunc     --panel W/panel [--mode pooled|direct] [--check N] [--threads T]
                                 [--max-genomes N]                   (direct: MAGs per call)
    $PY -m $M.panel_run refs     --panel W/panel [--workers 4]      (reference DNA; network)
    $PY -m $M.panel_run evidence --panel W/panel [--regimes R ..] [--threads T] [--jobs J]
    $PY -m $M.panel_run score    --panel W/panel [--out DIR] [--allow-partial]
    $PY -m $M.panel_run status   --panel W/panel
    $PY -m $M.score_planted ... --panel-summary W/panel/run/score/panel_summary.json

Outputs live in <panel>/run/ (under the planted work dir; the pipeline's cache/ and runs/ are
never written: every path goes through `checked`, which adds a refusal of cache/ to
plib.checked).

Step 1 (`search`). One skani search (synth.skani_search vs GTDB r226, top 100, the production
call) over every panel MAG with dose status ok, dose 0 included, and over the intact source
and donor genomes (upper-cased copies of mag_validation/contigs/<gid>.fna, queries
'panel__genome_<gid>'), in calls of at most run_planted.MAX_SEARCH_QUERIES (50) queries
(run_planted.chunks; from 51 query files skani 0.3.2 builds its ~36 GB full index, which
every call's log is checked for, run_planted.assert_non_indexed). Raw records are stored per
query with the sha256 of the FASTA searched (run/step1/<query>.json), so an interrupted search
resumes. They are read in the canonical hit order (synth.canonical_record, what production's
synth.skani_search returns since 2026-12-04; Step1.raw and self_hit_checks; the files keep
their order): skani lists hits of exactly equal ANI in a run-dependent order, which decides
the record's best hit and build_panel's pick among equal-identity competitors of one genus.
Then, per regime, exactly as production step 1 picks references from a database
without some species: a genome's species in the database is its GTDB accession(s) and every
reference >= 95% ANI to the intact genome (panel_arm.exclusion_set over the intact genome's
raw record); `exclude` removes the source's species from the MAG's raw hits, `donor_absent`
removes the donor's species (never the source's own accessions: an overlap is recorded as
donor_overlap), both before refs.translate_hits and synth.select with synth.knobs_with(None)
(ANI_KNOBS, majority-aware anchor; panel_arm.exclude_hits recomputes best_* as mag_skani_hits
does). A donor genome's own records get the source's exclusion too (the database lacks the
source's species for every genome of the sample). Every panel source and donor is a GTDB r226
species representative (panel_arm takes genomes from the GTDB -> BV-BRC accession map), so
under `include` a MAG's anchor is normally its source genome itself.

GUNC (`gunc`). Each panel MAG gets a GUNC directory in the formats qc.parse_gunc and
qc.gunc_contig_taxonomy read (run/gunc/mags/<mag>/, with gunc.json holding the FASTA sha256).
The run_planted DIAMOND re-use from intact genomes does not apply: fragmentation cuts genes.
Two modes, both from a direct `gunc run` with qc.run_gunc's flags on a staged batch:
  direct  the panel MAGs themselves are staged (qc.stage_input: original contig ids) in
          batches of --max-genomes and each MAG's outputs are split into its own directory;
  pooled  (default) one genome per source holding every distinct contig sequence of that
          source's panel MAGs ('h<sha1>' names) is staged instead; each MAG's gene calls and
          DIAMOND lines are those of its own contigs' sequences (Prodigal -p meta calls genes
          per sequence; DIAMOND reports one line per gene), renamed to the MAG's contig ids in
          the MAG's contig order with the exact gene count, and scored by GUNC 1.1.1's own
          run_gunc() (gunc_rescore.py, the real-chimera arm's re-scorer). No gene is cut
          differently from a direct run. --check N also stages N panel MAGs directly in the
          same GUNC call and compares their direct outputs with the pooled ones (maxCSS row
          values, and their text: a multi-genome call writes a CSS of 0 as 0.0;
          contig-assignment and all-levels files, gene calls per contig, DIAMOND lines, parsed
          qc views) -> run/gunc/check.json.
A GUNC call is reused only for the same staged genomes (out/planted_key.json); it needs
qc.available_gb() >= 60. A MAG's GUNC output is redone when its FASTA changed or it was made
in the other mode.

Evidence (`evidence`). Regimes `<source>.<donor>`: source `include` (the source's species
reference may be selected) | `exclude` (the source's species is not in the database), donor
`donor_present` (the donor's species is in the database, and the donor genome's own step-1
references enter the competitor panel as other_mag_ref: a sample in which the donor organism
was binned too) | `donor_absent` (the donor's species is not in the database: no reference of
it can be the MAG's anchor, a hit-list competitor or an other_mag_ref; DESIGN 6 "donor
references ... excluded from the competitor panel"; checked for every unit before anything is
aligned). Audit units: every panel MAG with dose > 0 under each regime, and its dose-0 MAG
(the retained source alone) once per class under each regime, in that class's database
(unit '<mag>__as_<class>': with that class's donor present or removed). The re-anchoring
reference and the anchor AF_query stratum of a unit are its dose-0 MAG's step-1 anchor in
the unit's database. The sample set is the panel MAG alone (+ the donor genome under
donor_present): contig_audit.build_panel([mag], ...), the reference DNA (read only from
mag_validation/contigs, this arm's own store run/ref_contigs, or the pipeline's cache; missing
genomes are fetched from BV-BRC into run/ref_contigs, never into the cache), _minimap2 with the
production flags (one run per exact target set; a query's alignments do not depend on the
other queries), parse_paf, gather_evidence and decide, as run_planted.evidence does. A unit
whose own-reference DNA is missing is refused (contig_audit.check_own_dna; recorded in
run/evidence/refused.json); a competitor without DNA is dropped. There are no read depths, so
cov_own, cov_z and cov_profile_z are empty and the combined rule's comp-cov channel cannot
fire. The evidence key (run/evidence/<regime>/<unit>.json; plan_units builds it for
`evidence` and `score` alike) holds the schema, regime, the sha256 of contig_audit.py and
qc.py, target and own-reference lists with the sha256 of each target's DNA, the FASTA sha256,
the GUNC output sha256 and mode, the step-1 raw-record hash, exclusion sets and selection of
the MAG, of its dose-0 MAG in the same database and of the donor genome, and the audit
parameters; `evidence` redoes every unit whose key differs (alignments come from the PAF
cache, keyed by the target list, target DNA, query sha256 and minimap2 preset/arguments; query
FASTAs and concatenated targets are removed after each alignment) and removes the evidence of
units that are no longer planned or are refused; `score` refuses evidence whose key differs
from the one `evidence` would give it now, and evidence gathered while panel genomes had no
reference DNA (panel_missing_dna: competitors dropped after a failed fetch), so a failed
BV-BRC fetch never changes a score silently. `refs` fetches the reference DNA of every unit's
panel beforehand (run/ref_contigs_report.json); `evidence` fetches what is still missing
unless --no-fetch.

Scoring (`score`). Truth is the header: '|s<i>' source (genuine), '|x<i>' donor (planted),
checked against truth.tsv. Every rule and point of score_planted.GRID is replayed with
contig_audit.decide on the stored rows (score_planted.decide_chimera / chimera_counts /
finish). No baseline is excluded (clean truth: every source contig is genuine). Cells: rule x
grid point x regime x class x dose x completeness x anchor AF_query stratum (DESIGN 6; the
dose-0 MAG's anchor in the unit's database, constant over a pair's doses as the real-chimera
arm's recipient stratum), with roll-ups; pooled rows per regime and over all regimes (dose >
0, the three panel classes), with the class bp-precision of every class with >= 20 planted
contigs, a breakdown by stratum, and the dose-0 false removals beside them (with the number
of dose-0 audits: each dose-0 MAG is audited once per class). anchors.tsv: per regime x class,
anchor = source / donor, re-anchoring against the dose-0 MAG and the roles in which the donor
genome's references entered the panel (none under donor_absent); donor_regime_diff: units
whose removals differ between the donor regimes at each rule's default. GUNC modes are
counted per distinct MAG from the evidence meta; run/gunc/check.json's summary is reported
only when it compared the GUNC batch the scored pooled outputs come from. Outputs:
run/score/{cells.tsv, pooled.tsv, units.tsv, anchors.tsv, panel_summary.json, REPORT.md};
panel_summary.json has the format score_planted --panel-summary renders
(score_planted.PANEL_SUMMARY_FORMAT): the panel arm's precision for the chosen grid point and
each rule's default beside the real-chimera criterion.
"""
from __future__ import annotations

import argparse
import collections
import concurrent.futures as cf
import contextlib
import copy
import hashlib
import json
import os
import statistics
import subprocess

from mag_pipeline import common as C
from mag_pipeline import contig_audit as A
from mag_pipeline import qc as Q
from mag_pipeline import refs as R
from mag_pipeline import synth as S
from mag_pipeline.validation.planted import panel_arm as PA
from mag_pipeline.validation.planted import plib as P
from mag_pipeline.validation.planted import run_planted as RP
from mag_pipeline.validation.planted import score_planted as SP

RUN_DIR = "run"
SRC_REGIMES = ("include", "exclude")
DONOR_REGIMES = ("donor_present", "donor_absent")
REGIMES = tuple(f"{s}.{d}" for s in SRC_REGIMES for d in DONOR_REGIMES)
GENOME_TAG = "genome_"            # intact genome queries: panel__genome_<gid>
POOL_TAG = "pool_"                # pooled GUNC genomes: panel__pool_<source gid>
DOSE0_TAG = "__as_"               # dose-0 unit of a class: <dose-0 mag>__as_<class>
EVIDENCE_SCHEMA = 2               # this arm's evidence layout (plib.EVIDENCE_SCHEMA is the
                                  # real-chimera arm's); 2: donor_absent = no donor species
GUNC_MODES = ("pooled", "direct")
MIN_FREE_GB = 60                  # FM rule: skip skani / GUNC when less is available
POOLED_CLASSES = PA.PANEL_CLASSES
STRATA = ("<30", "30-60", ">=60", "abstained")      # plib.af_stratum
CELL_COLUMNS = ("rule", "grid_id", "is_default", "params", "regime", "relation", "dose",
                "completeness", "stratum", "median_dose_realized", "min_dose_realized",
                "max_dose_realized") + SP.COUNT_KEYS + SP.METRIC_KEYS
POOLED_COLUMNS = ("rule", "grid_id", "is_default", "params", "regime", "n_units", "n_planted",
                  "planted_bp", "tp_bp", "fp_bp", "fn_bp", "bp_precision", "bp_recall",
                  "precision", "recall", "pre_bp_precision", "pre_bp_recall",
                  "class_bp_precision", "classes_checked", "vacuous_classes", "pooled_ok",
                  "classes_ok", "meets_thresholds", "dose0_units", "dose0_fp", "dose0_fp_bp",
                  "n_reanchored", "strata")
UNIT_COLUMNS = ("unit", "regime", "mag", "source", "relation", "donor", "dose_target",
                "dose_realized", "completeness_target", "completeness_actual", "n_planted",
                "planted_bp", "tier", "anchor_gid", "anchor_af_query", "anchor_ani",
                "anchor_is_source", "anchor_is_donor", "af_stratum", "dose0_tier",
                "dose0_anchor_gid", "dose0_anchor_af_query", "reanchored", "panel_size",
                "own_targets", "donor_step1_refs", "donor_refs_in_panel",
                "n_donor_refs_other_mag_ref", "n_excluded_hits", "n_excluded_donor_hits",
                "excluded_donor", "donor_overlap", "gunc_mode", "gunc_pass", "gunc_css")
NOTES = {
    "baseline": "none: clean truth, every '|s' source contig is genuine; dose-0 false "
                "removals are reported beside the pooled rows",
    "comp_cov": "inactive: the panel arm has no read depths (cov_own, cov_z, cov_profile_z "
                "empty), so REMOVE_COMP_COV cannot fire under `combined`",
    "pooled": "dose > 0 units of the panel classes (same_genus, same_family, diff_phylum); "
              "`all` sums the regimes (each MAG counted once per regime)",
    "sources": "panel sources and donors are GTDB r226 species representatives: under "
               "`include` the anchor is normally the source genome itself",
    "dose0": "each dose-0 MAG is audited once per class under every regime, in that class's "
             "database (donor_present: the class's donor genome binned beside it, its "
             "references as other_mag_ref; donor_absent: the donor's species removed from the "
             "database), so dose-0 false removals sum over up to three audits per dose-0 MAG "
             "and can count a contig up to three times; the number of dose-0 audits is given "
             "beside them",
    "strata": "a unit's anchor AF_query stratum is that of its dose-0 MAG's step-1 anchor in "
              "the unit's database (source regime and, under donor_absent, without the "
              "donor's species): constant over a pair's doses, as the real-chimera arm uses "
              "the recipient's",
}
ANCHOR_COLUMNS = ("regime", "relation", "n_units", "anchor_is_source", "anchor_is_donor",
                  "reanchored", "donor_in_panel", "donor_as_hitlist", "donor_as_own",
                  "donor_as_other_mag_ref")


# ------------------------------------------------------------------------ write guards
def checked(path):
    """plib.checked(path) (common.check_writable, no runs/, no ancestor of a protected root),
    plus: nothing under the pipeline's cache/ (C.CACHE_ROOT) and no ancestor of it."""
    P.checked(path)
    a = os.path.abspath(path)
    target = os.path.join(os.path.realpath(os.path.dirname(a)), os.path.basename(a))
    cache = os.path.realpath(C.CACHE_ROOT)
    if target == cache or target.startswith(cache + os.sep) \
            or os.path.commonpath([cache, target]) == target:
        raise PermissionError(f"the panel arm never writes under {C.CACHE_ROOT}: {path}")
    return path


def guard(path):
    """CLI entry check of an output directory (as plib.guard_work, plus the cache refusal)."""
    checked(os.path.join(os.path.abspath(path), ".write_probe"))
    return os.path.abspath(path)


def makedirs(path):
    checked(path)
    return P.makedirs(path)


def rmtree(path):
    checked(path)
    P.rmtree(path)


def remove(path):
    checked(path)
    P.remove(path)


def symlink(src, dst):
    checked(dst)
    P.symlink(src, dst)


def replace(src, dst):
    checked(src)
    checked(dst)
    P.replace(src, dst)


def copy2(src, dst):
    checked(dst)
    return P.copy2(src, dst)


# --------------------------------------------------------------------------- layout
def run_dir(panel):
    return os.path.join(os.path.abspath(panel), RUN_DIR)


def genome_query(gid):
    return P.check_id(f"{PA.PANEL_SAMPLE}{C.MAG_SEP}{GENOME_TAG}{gid}")


def step1_path(rd, query):
    return os.path.join(rd, "step1", f"{query}.json")


def gunc_view(rd, mag):
    return os.path.join(rd, "gunc", "mags", mag)


def evidence_dir(rd, regime):
    if regime not in REGIMES:
        raise ValueError(f"unknown regime {regime!r} (one of {REGIMES})")
    return os.path.join(rd, "evidence", regime)


def _sha_memo():
    cache = {}

    def sha(path):
        st = os.stat(path)
        k = (os.path.abspath(path), st.st_size, st.st_mtime_ns)
        if k not in cache:
            cache[k] = C.sha256_file(path)
        return cache[k]
    return sha


file_sha = _sha_memo()


class Panel:
    """panel.json of a panel_arm panel, with FASTA sha256 checks (a FASTA that differs from
    its recorded sha256 stops every stage: rerun panel_arm make)."""

    def __init__(self, panel):
        self.dir = os.path.abspath(panel)
        self.man = C.read_json(os.path.join(self.dir, "panel.json"))
        self.mags = self.man["mags"]
        self.settings = self.man.get("settings") or {}
        self.contigs_dir = self.settings.get("contigs_dir") or PA.PANEL_CONTIGS
        for m, e in self.mags.items():
            e.setdefault("fasta", os.path.join(self.dir, "bins", f"{m}.fa"))

    def sha(self, mag):
        e = self.mags[mag]
        sha = file_sha(e["fasta"])
        if e.get("sha256") and sha != e["sha256"]:
            raise RuntimeError(f"{mag}: {e['fasta']} differs from its panel.json entry (rerun "
                               f"panel_arm make)")
        return sha

    def scored(self):
        """MAGs that are searched, GUNC'd, audited and scored: dose status ok (dose 0
        included); `shortfall` MAGs (the donor could not supply the dose) are left out."""
        return sorted(m for m, e in self.mags.items() if e.get("status") == "ok")

    def shortfall(self):
        return sorted(m for m, e in self.mags.items() if e.get("status") != "ok")

    def genomes(self):
        """Intact genomes of the scored MAGs: their sources and donors."""
        out = set()
        for m in self.scored():
            e = self.mags[m]
            out.add(e["source"])
            if e.get("donor"):
                out.add(e["donor"])
        return sorted(out)

    def accessions(self):
        """{gid: GTDB accessions} of the sources and donors (from the manifest)."""
        out = {}
        for e in self.mags.values():
            out[e["source"]] = list(e.get("source_accessions") or [])
            if e.get("donor"):
                out[e["donor"]] = list(e.get("donor_accessions") or [])
        return out


def load_truth(pn):
    """{mag: {contig: (origin, length)}} from truth.tsv, checked against the headers
    ('|s<i>' source, '|x<i>' donor)."""
    out = collections.defaultdict(dict)
    for r in C.read_tsv(os.path.join(pn.dir, "truth.tsv")):
        orig = C.split_contig_name(r["contig"])[1]
        want = "source" if orig.startswith("s") else "donor" if orig.startswith("x") else None
        if r["origin"] != want:
            raise ValueError(f"{r['contig']}: truth origin {r['origin']} contradicts its name")
        out[r["mag"]][r["contig"]] = (r["origin"], int(r["length"]))
    return dict(out)


# ------------------------------------------------------------------------- step 1
def stage_genomes(pn, rd):
    """Upper-cased copies of the intact source and donor genomes (as panel_arm writes the
    panel MAGs: common.read_fasta upper-cases) under run/genomes/<query>.fa, redone when the
    source file's sha256 changes. -> {query: staged FASTA}."""
    out = {}
    for g in pn.genomes():
        src = os.path.join(pn.contigs_dir, f"{g}.fna")
        q = genome_query(g)
        dst = os.path.join(rd, "genomes", f"{q}.fa")
        meta = dst + ".json"
        sha = file_sha(src)
        ok = (os.path.exists(dst) and os.path.exists(meta)
              and C.read_json(meta) == {"source": src, "source_sha256": sha,
                                        "sha256": file_sha(dst)})
        if not ok:
            C.write_fasta(checked(dst), ((n, s) for n, _, s in C.read_fasta(src)))
            C.write_json(checked(meta), {"source": src, "source_sha256": sha,
                                         "sha256": file_sha(dst)})
        out[q] = dst
    return out


def search_queries(pn, rd):
    """{query: FASTA} of the step-1 search: every scored panel MAG and every intact genome."""
    q = {m: pn.mags[m]["fasta"] for m in pn.scored()}
    q.update(stage_genomes(pn, rd))
    return q


def _query_sha(pn, query, path):
    return pn.sha(query) if query in pn.mags else file_sha(path)


def step1_fresh(rd, query, sha):
    p = step1_path(rd, query)
    return os.path.exists(p) and C.read_json(p).get("fasta_sha256") == sha


def search(panel, *, threads=4, chunk=RP.MAX_SEARCH_QUERIES, batch=None, redo=False):
    """skani step 1 of every query without a current record, in calls of <= chunk queries,
    each in its own directory run/search/<batch>/c<NNN>/; records written after each call."""
    if not 1 <= chunk <= RP.MAX_SEARCH_QUERIES:      # > 50 query files: skani's full index
        raise ValueError(f"chunk size {chunk} outside 1..{RP.MAX_SEARCH_QUERIES}")
    pn, rd = Panel(panel), run_dir(panel)
    qs = search_queries(pn, rd)
    shas = {q: _query_sha(pn, q, f) for q, f in qs.items()}
    todo = sorted(q for q in qs if redo or not step1_fresh(rd, q, shas[q]))
    if todo:
        free = Q.available_gb()
        if free < MIN_FREE_GB:
            raise SystemExit(f"only {free:.0f} GB available (< {MIN_FREE_GB}); not starting "
                             f"skani")
        if not batch:                          # a new directory per search
            base = "b" + C.now_ct().replace(" ", "_").replace(":", "").replace("-", "")[:15]
            batch, i = base, 1
            while os.path.exists(os.path.join(rd, "search", batch)):
                batch, i = f"{base}_{i}", i + 1
        bdir = os.path.join(rd, "search", batch)
        parts = RP.chunks(todo, chunk)
        C.log(f"panel search: {len(todo)} queries in {len(parts)} skani call(s) of <= {chunk} "
              f"({bdir})", "planted")
        for i, part in enumerate(parts):
            cdir = os.path.join(bdir, f"c{i:03d}")
            qdir = makedirs(os.path.join(cdir, "bins"))
            for q in part:
                link = os.path.join(qdir, f"{q}.fa")
                if os.path.lexists(link):
                    remove(link)
                symlink(os.path.abspath(qs[q]), link)
            sk = checked(os.path.join(cdir, "skani"))
            raw, hits_json = S.skani_search(qdir, sk, topk=RP.TOPK, threads=threads)
            RP.assert_non_indexed(sk)
            missing = sorted(q for q in part if q not in raw)
            if missing:
                raise RuntimeError(f"skani returned no record for {len(missing)} queries: "
                                   f"{missing[:5]}")
            stamp = {"batch": bdir, "chunk": i, "n_queries": len(part),
                     "hits_json": C.file_stamp(hits_json), "created": C.now_ct()}
            for q in part:
                C.write_json(checked(step1_path(rd, q)),
                             {"query": q, "fasta": os.path.abspath(qs[q]),
                              "fasta_sha256": shas[q], "raw": raw[q], "search": stamp})
            C.log(f"panel search: call {i + 1}/{len(parts)} done ({len(part)} queries)",
                  "planted")
    else:
        C.log("panel search: every record is current", "planted")
    checks = self_hit_checks(pn, rd)
    C.write_json(checked(os.path.join(rd, "step1_checks.json")), checks)
    return checks


def self_hit_checks(pn, rd):
    """Sanity of the search: every intact genome and every dose-0 MAG should have its own
    GTDB accession as best hit (the sources and donors are species representatives). A miss
    is reported, not fatal (the exclusion set always holds the source's own accessions). The
    records are read in the canonical hit order, as Step1.raw reads them, so the best hit of
    an exact-ANI tie is the one production's skani_search names."""
    acc = pn.accessions()
    out = {"genomes": {"n": 0, "self_best": 0, "miss": []},
           "dose0_mags": {"n": 0, "self_best": 0, "miss": []}, "created": C.now_ct()}
    for g in pn.genomes():
        p = step1_path(rd, genome_query(g))
        if not os.path.exists(p):
            continue
        raw = S.canonical_record(C.read_json(p)["raw"])
        out["genomes"]["n"] += 1
        if raw.get("best_ref") in acc.get(g, []):
            out["genomes"]["self_best"] += 1
        else:
            out["genomes"]["miss"].append({"gid": g, "best_ref": raw.get("best_ref"),
                                           "best_ani": raw.get("best_ani")})
    for m in pn.scored():
        e = pn.mags[m]
        if e.get("dose_target", 0) > 0 or not os.path.exists(step1_path(rd, m)):
            continue
        raw = S.canonical_record(C.read_json(step1_path(rd, m))["raw"])
        out["dose0_mags"]["n"] += 1
        if raw.get("best_ref") in acc.get(e["source"], []):
            out["dose0_mags"]["self_best"] += 1
        else:
            out["dose0_mags"]["miss"].append({"mag": m, "best_ref": raw.get("best_ref"),
                                              "best_ani": raw.get("best_ani")})
    C.log(f"panel search checks: intact genomes with their own accession as best hit "
          f"{out['genomes']['self_best']}/{out['genomes']['n']}, dose-0 MAGs "
          f"{out['dose0_mags']['self_best']}/{out['dose0_mags']['n']}", "planted")
    return out


class Step1:
    """Per-regime step-1 records of the panel MAGs and intact genomes, computed from the stored
    raw skani records in the canonical hit order (synth.canonical_record: what production's
    synth.skani_search returns for the same skani output) exactly as production step 1 does
    (translate_hits + select with the production knobs), after removing the species the
    regime's database lacks (the source's under `exclude`, the donor's under `donor_absent`)."""

    def __init__(self, pn, rd):
        self.pn, self.rd = pn, rd
        self.acc = pn.accessions()
        self._raw, self._memo = {}, {}
        self.knobs = S.knobs_with(None)

    def raw(self, query):
        """The query's stored raw skani record (made from its current FASTA) in the canonical
        hit order; the stored file keeps its order."""
        if query not in self._raw:
            p = step1_path(self.rd, query)
            if not os.path.exists(p):
                raise FileNotFoundError(f"{query}: no step-1 record (run `panel_run search`)")
            rec = C.read_json(p)
            sha = (self.pn.sha(query) if query in self.pn.mags
                   else file_sha(os.path.join(self.rd, "genomes", f"{query}.fa")))
            if rec.get("fasta_sha256") != sha:
                raise RuntimeError(f"{query}: step-1 record made from other content (run "
                                   f"`panel_run search`)")
            self._raw[query] = S.canonical_record(rec["raw"])
        return self._raw[query]

    def exclusion(self, gid):
        """GTDB accessions of a panel genome's species in the database: its own accession(s)
        and every reference >= 95% ANI to the intact genome (panel_arm.exclusion_set)."""
        return sorted(PA.exclusion_set(self.acc.get(gid, []), self.raw(genome_query(gid))))

    def regime(self, query, src_regime, source, donor=None):
        """-> {raw_key, excluded, excluded_source, excluded_donor, donor_overlap,
        excluded_hits, mapped, selection} of a query in a regime's database: without the
        source's species under `exclude`, and without the donor's species when `donor` is
        given (donor_absent). The donor's set never removes the source's own accessions (a
        source regime must not change with the donor): those are kept and listed under
        donor_overlap."""
        if src_regime not in SRC_REGIMES:
            raise ValueError(f"unknown source regime {src_regime!r}")
        key = (query, src_regime, source if src_regime == "exclude" else None,
               str(donor) if donor else None)
        if key not in self._memo:
            raw = self.raw(query)
            ex_src = self.exclusion(source) if src_regime == "exclude" else []
            ex_don, overlap = [], []
            if donor:
                own = set(self.acc.get(source, []))
                d = set(self.exclusion(donor))
                ex_don, overlap = sorted(d - own), sorted(d & own)
            excl = sorted(set(ex_src) | set(ex_don))
            rec = PA.exclude_hits(raw, excl) if (excl or src_regime == "exclude") else raw
            mapped, _ = R.translate_hits({query: rec})
            sel = S.select(mapped, self.knobs)
            self._memo[key] = {"raw_key": P.json_key(raw), "excluded": excl,
                               "excluded_source": ex_src, "excluded_donor": ex_don,
                               "donor_overlap": overlap,
                               "excluded_hits": list(rec.get("excluded_hits") or []),
                               "mapped": mapped[query], "selection": sel[query]}
        return self._memo[key]


# ------------------------------------------------------------------------------ units
def units(pn, regimes=REGIMES):
    """Audit units [{unit, regime, src_regime, donor_regime, mag, relation, donor, dose,
    completeness, source}]: every scored MAG with dose > 0 under each regime; each dose-0 MAG
    once per class (unit '<mag>__as_<class>', with that class's donor) under each regime,
    since the donor regimes give each class its own database or sample set."""
    donors = collections.defaultdict(dict)
    for m in pn.scored():
        e = pn.mags[m]
        if e.get("dose_target", 0) > 0:
            donors[e["baseline_mag"]][e["relation"]] = e["donor"]
    out = []
    for reg in regimes:
        if reg not in REGIMES:
            raise ValueError(f"unknown regime {reg!r}")
        s, d = reg.split(".")
        for m in pn.scored():
            e = pn.mags[m]
            base = {"regime": reg, "src_regime": s, "donor_regime": d, "mag": m,
                    "completeness": e["completeness_target"], "source": e["source"],
                    "dose_realized": e.get("dose_realized", 0.0)}
            if e.get("dose_target", 0) > 0:
                out.append(dict(base, unit=m, relation=e["relation"], donor=e["donor"],
                                dose=e["dose_target"]))
            else:
                for cls, donor in sorted(donors.get(m, {}).items()):
                    out.append(dict(base, unit=P.check_id(f"{m}{DOSE0_TAG}{cls}"),
                                    relation=cls, donor=donor, dose=0.0))
    return out


def plan_unit(u, st, pn, p):
    """The unit's database (donor_absent: without the donor's species), sample set (the panel
    MAG, plus the donor genome under donor_present), lineage index and panel
    (contig_audit.build_panel over the panel MAG alone), and the baseline: its dose-0 MAG's
    step-1 record in the same database (re-anchoring reference and AF_query stratum)."""
    m = u["mag"]
    gone = u["donor"] if u["donor_regime"] == "donor_absent" else None
    rm = st.regime(m, u["src_regime"], u["source"], gone)
    m0 = pn.mags[m].get("baseline_mag") or m
    base = st.regime(m0, u["src_regime"], u["source"], gone)
    sel, hm = {m: rm["selection"]}, {m: rm["mapped"]}
    donor_rec, donor_refs = None, []
    if u["donor"]:
        dq = genome_query(u["donor"])
        donor_rec = st.regime(dq, u["src_regime"], u["source"])
        donor_refs = S.own_refs(donor_rec["selection"])
        if u["donor_regime"] == "donor_present":
            sel[dq], hm[dq] = donor_rec["selection"], donor_rec["mapped"]
    sel = {k: sel[k] for k in sorted(sel)}
    hm = {k: hm[k] for k in sorted(hm)}
    lin_idx = A._lineage_index(hm)
    panel, own, _ = A.build_panel([m], sel, hm, lin_idx, p)
    return {"unit": u, "step1": rm, "baseline": base, "donor_step1": donor_rec,
            "donor_refs": donor_refs, "selection": sel, "mapped": hm, "lin_idx": lin_idx,
            "panel": panel, "own": own}


def donor_species_gids(pl):
    """BV-BRC ids of the donor's species in the database (the donor genome and the
    translations of the accessions donor_absent removes), read from the donor genome's own
    translated record; empty outside donor_absent."""
    u = pl["unit"]
    if u["donor_regime"] != "donor_absent" or not u["donor"]:
        return set()
    gone = set(pl["step1"]["excluded_donor"])
    hits = ((pl["donor_step1"] or {}).get("mapped") or {}).get("top20") or []
    return {str(u["donor"])} | {str(h["genome_id"]) for h in hits
                                if (h.get("gtdb_accession") or h["genome_id"]) in gone}


# ------------------------------------------------------------------------ reference DNA
def _fetch_ref(gid, store):
    """BV-BRC genome_sequence of gid into this arm's store, in the format refs.ensure_ref_contig
    writes ('<gid>|<accession>', upper-cased, with a sidecar); never into the pipeline cache."""
    if not R.NUMERIC_GID.match(str(gid)):
        raise ValueError(f"not a BV-BRC genome id: {gid!r}")
    import prefetch_gene_families as PF
    rows = PF.fetch_genome_sequence_rows(str(gid))
    if not rows:
        raise RuntimeError(f"BV-BRC returned no genome_sequence rows for {gid}")
    recs = [(f"{gid}{C.SEP}{r.get('accession') or r['sequence_id']}", r["sequence"].upper())
            for r in rows]
    p = os.path.join(store, f"{gid}.fna")
    C.write_fasta(checked(p), recs)
    C.write_json(checked(os.path.join(store, f"{gid}.json")),
                 {"genome_id": str(gid), "n_contigs": len(recs),
                  "bp": sum(len(s) for _, s in recs), "sha256": C.sha256_file(p),
                  "fetched": C.now_ct(), "source": "BV-BRC genome_sequence"})
    return p


def ref_dna(gids, pn, rd, *, fetch=True, workers=4):
    """({gid: DNA path or None}, {gid: where}, {gid: fetch error}): read only from the panel
    genomes (mag_validation/contigs: BV-BRC genome_sequence, '<gid>|<accession>' headers), this
    arm's own store (run/ref_contigs) or the pipeline cache (cache/ref_contigs, never
    written); anything else is fetched from BV-BRC into run/ref_contigs (fetch=True).
    where: panel_contigs | work_store | cache | fetched | failed | not_fetched."""
    store = os.path.join(rd, "ref_contigs")
    out, where, errors, need = {}, {}, {}, []
    for g in sorted(set(map(str, gids))):
        for kind, path in (("panel_contigs", os.path.join(pn.contigs_dir, f"{g}.fna")),
                           ("work_store", os.path.join(store, f"{g}.fna")),
                           ("cache", R.ref_contigs_path(g))):
            if os.path.exists(path):
                out[g], where[g] = path, kind
                break
        else:
            need.append(g)
    if need and fetch:
        makedirs(store)
        C.log(f"panel refs: fetching {len(need)} reference genomes from BV-BRC into {store}",
              "planted")

        def one(g):
            try:
                return g, _fetch_ref(g, store), None
            except Exception as exc:                 # recorded; the unit or genome is dropped
                return g, None, f"{type(exc).__name__}: {str(exc)[:300]}"
        with cf.ThreadPoolExecutor(max_workers=max(1, workers)) as ex:
            for g, path, err in ex.map(one, need):
                out[g], where[g] = path, ("fetched" if path else "failed")
                if err:
                    errors[g] = err
    for g in need:
        out.setdefault(g, None)
        where.setdefault(g, "not_fetched")
    return out, where, errors


def fetch_refs(panel, *, regimes=REGIMES, workers=4):
    """The reference DNA every audit unit's panel needs (network only; no alignment):
    run/ref_contigs_report.json counts where each genome comes from."""
    pn, rd = Panel(panel), run_dir(panel)
    st = Step1(pn, rd)
    p = dict(A.DEFAULT_PARAMS)
    gids = set()
    for u in units(pn, regimes):
        gids.update(plan_unit(u, st, pn, p)["panel"])
    dna, where, errors = ref_dna(gids, pn, rd, fetch=True, workers=workers)
    rep = {"n_genomes": len(gids), "where": dict(collections.Counter(where.values())),
           "missing": sorted(g for g, path in dna.items() if not path), "errors": errors,
           "bp": sum(os.path.getsize(path) for path in dna.values() if path),
           "created": C.now_ct()}
    C.write_json(checked(os.path.join(rd, "ref_contigs_report.json")), rep)
    C.log(f"panel refs: {len(gids)} panel genomes: {rep['where']}", "planted")
    return rep


# ---------------------------------------------------------------------------- GUNC
def gunc_fresh(rd, mag, sha, mode=None):
    """A GUNC output of the MAG as it is now (gunc.json holds its FASTA sha256) and, when
    `mode` is given, made in that mode (pooled or direct)."""
    d = gunc_view(rd, mag)
    js = os.path.join(d, "gunc.json")
    if not (os.path.exists(os.path.join(d, RP.GUNC_TABLE)) and os.path.exists(js)):
        return False
    meta = C.read_json(js)
    return meta.get("fasta_sha256") == sha and (mode is None or meta.get("mode") == mode)


def gunc_output_sha(rd, mag):
    """sha256 of the MAG's GUNC outputs the audit reads (maxCSS table + contig assignments)."""
    d = gunc_view(rd, mag)
    files = [os.path.join(d, RP.GUNC_TABLE),
             os.path.join(d, "gunc_output", f"{mag}.contig_assignments.tsv")]
    return P.json_key({os.path.basename(f): (C.sha256_file(f) if os.path.exists(f) else None)
                       for f in files})


def gunc_state(rd, mag, sha):
    """The MAG's GUNC output as the audit reads it now: {exists, fresh (made from the MAG as it
    is now), mode, batch (from gunc.json when fresh), key (output sha256, mode, freshness: the
    part of the evidence key)}."""
    d = gunc_view(rd, mag)
    fresh = gunc_fresh(rd, mag, sha)
    meta = C.read_json(os.path.join(d, "gunc.json")) if fresh else {}
    out = {"exists": os.path.isdir(d), "fresh": fresh, "mode": meta.get("mode"),
           "batch": meta.get("batch")}
    out["key"] = {"output_sha256": gunc_output_sha(rd, mag), "mode": out["mode"],
                  "fresh": fresh}
    return out


def build_pools(pn, mags):
    """One genome per source holding every distinct contig sequence of the given MAGs of
    that source, named 'h<sha1[:24]>' (a sequence already pooled for another source is not
    repeated). -> ({pool genome: [(name, seq)]}, {mag: [(original contig id, pool contig)]})."""
    by_src = collections.defaultdict(list)
    for m in mags:
        by_src[pn.mags[m]["source"]].append(m)
    seen, pools, mag_map = set(), {}, {}
    for src in sorted(by_src):
        name = P.check_id(f"{PA.PANEL_SAMPLE}{C.MAG_SEP}{POOL_TAG}{src}")
        recs = []
        for m in sorted(by_src[src]):
            mm = []
            for n, _, s in C.read_fasta(pn.mags[m]["fasta"]):
                pc = "h" + hashlib.sha1(s.encode()).hexdigest()[:24]
                if pc not in seen:
                    seen.add(pc)
                    recs.append((pc, s))
                mm.append((C.split_contig_name(n)[1], pc))
            mag_map[m] = mm
        if recs:
            pools[name] = recs
    return pools, mag_map


def assemble_pooled(src, contigs):
    """(genes_called, DIAMOND lines) of a genome made of `contigs` [(contig id, pool contig)]
    in order: each contig gets its pool contig's genes, renamed '<contig id>_<n>'."""
    n_genes, lines = 0, []
    for orig, pc in contigs:
        for g in src.genes.get(pc, []):
            n_genes += 1
            new = f"{orig}_{g.rpartition('_')[2]}"
            for ln in src.lines.get(g, []):
                lines.append(new + "\t" + ln.split("\t", 1)[1])
    return n_genes, lines


def check_pick(pn, mags, n):
    """n MAGs staged directly beside the pools (pooled mode check): per source the dose-0 MAG
    first, then the planted MAGs in CRC32 order, sources taken in turn."""
    by_src = collections.defaultdict(list)
    for m in sorted(mags, key=lambda x: (P.crc32(x), x)):
        by_src[pn.mags[m]["source"]].append(m)
    queues = []
    for s in sorted(by_src, key=lambda x: (P.crc32(x), x)):
        q = by_src[s]
        z = [m for m in q if pn.mags[m].get("dose_target", 0) == 0]
        queues.append(z + [m for m in q if m not in z])
    out = []
    while len(out) < n and any(queues):
        for q in queues:
            if q and len(out) < n:
                out.append(q.pop(0))
    return sorted(out)


def _run_gunc_batch(rd, name, genomes, threads):
    """A direct `gunc run` (qc.run_gunc) on staged genomes {genome: FASTA records or a MAG to
    stage with original ids}; reused only for the same staged content."""
    bdir = os.path.join(rd, "gunc", name)
    inp, out = os.path.join(bdir, "input"), os.path.join(bdir, "out")
    kpath = os.path.join(out, "planted_key.json")
    want = {g: v["sha256"] for g, v in sorted(genomes.items())}
    if os.path.exists(os.path.join(out, RP.GUNC_TABLE)) and os.path.exists(kpath) \
            and C.read_json(kpath) == want:
        C.log(f"panel gunc: reusing {out}", "planted")
        return out
    free = Q.available_gb()
    if free < MIN_FREE_GB:
        raise SystemExit(f"only {free:.0f} GB available (< {MIN_FREE_GB}); not starting GUNC")
    if os.path.isdir(inp):
        rmtree(inp)
    makedirs(inp)
    for g, v in sorted(genomes.items()):
        C.write_fasta(checked(os.path.join(inp, f"{g}.fa")), v["records"])
        if C.sha256_file(os.path.join(inp, f"{g}.fa")) != v["sha256"]:
            raise RuntimeError(f"{g}: staged GUNC input differs from its planned content")
    if os.path.isdir(out):
        rmtree(out)
    checked(os.path.join(out, "gunc.log"))
    Q.run_gunc(inp, out, threads)
    C.write_json(checked(kpath), want)
    return out


def _staged(records):
    """{'records', 'sha256'} of a GUNC input genome (sha256 of the FASTA common.write_fasta
    writes for these records)."""
    h = hashlib.sha256()
    for name, seq in records:
        h.update(f">{name}\n".encode())
        for i in range(0, len(seq), 80):
            h.update((seq[i:i + 80] + "\n").encode())
    return {"records": records, "sha256": h.hexdigest()}


def _mag_records(pn, m):
    """A panel MAG as qc.stage_input stages it: original contig ids."""
    return [(C.split_contig_name(n)[1], s) for n, _, s in C.read_fasta(pn.mags[m]["fasta"])]


def _rescore(rd, jobs, meta):
    """GUNC 1.1.1's run_gunc() (gunc_rescore.py, GUNC env) on assembled DIAMOND files, then
    each job's tmp dir becomes run/gunc/mags/<mag>/ with gunc.json."""
    spec = os.path.join(rd, "gunc", "rescore_jobs.json")
    C.write_json(checked(spec), {"db": RP.GUNC_DB_TAG, "jobs": jobs})
    r = subprocess.run([RP.GUNC_PY, "-I", RP.RESCORE, spec], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"gunc_rescore failed: {r.stderr[-2000:]}")
    version = json.loads(r.stdout.strip().splitlines()[-1]).get("gunc_version")
    for job in jobs:
        final = gunc_view(rd, job["genome"])
        C.write_json(checked(os.path.join(job["out_dir"], "gunc.json")),
                     dict(meta[job["genome"]], gunc_version=version, created=C.now_ct()))
        if os.path.isdir(final):
            rmtree(final)
        replace(job["out_dir"], final)
    return version


def gunc(panel, *, mode="pooled", check=0, threads=4, max_genomes=None, redo=False):
    """Per-MAG GUNC directories (run/gunc/mags/<mag>/) for every scored MAG whose output is
    missing, stale or made in the other mode. pooled: one GUNC call on per-source sequence
    pools (+ `check` MAGs staged directly for the comparison); direct: GUNC calls on the MAGs
    themselves in batches of max_genomes."""
    if mode not in GUNC_MODES:
        raise ValueError(f"unknown GUNC mode {mode!r}")
    pn, rd = Panel(panel), run_dir(panel)
    mags = pn.scored()
    shas = {m: pn.sha(m) for m in mags}
    todo = [m for m in mags if redo or not gunc_fresh(rd, m, shas[m], mode)]
    if not todo and not check:
        C.log(f"panel gunc: outputs of {len(mags)} MAGs are current", "planted")
        return {}
    if mode == "direct":
        return _gunc_direct(pn, rd, todo, shas, threads, max_genomes)
    pool_for = todo if todo else []
    pools, mag_map = build_pools(pn, mags)        # all MAGs: the pools do not depend on todo
    picks = check_pick(pn, mags, check) if check else []
    genomes = {g: _staged(recs) for g, recs in pools.items()}
    for m in picks:
        genomes[m] = _staged(_mag_records(pn, m))
    name = "batch_" + P.json_key({g: v["sha256"] for g, v in sorted(genomes.items())})[:12]
    C.log(f"panel gunc (pooled): {len(pools)} pools ({sum(len(v) for v in pools.values())} "
          f"distinct contigs) for {len(mags)} MAGs, {len(picks)} MAGs staged directly for the "
          f"check", "planted")
    out = _run_gunc_batch(rd, name, genomes, threads)
    src = RP.GuncSource(out, sorted(pools))
    jobs, meta = [], {}
    for m in pool_for:
        tmp = gunc_view(rd, m) + ".tmp"
        if os.path.isdir(tmp):
            rmtree(tmp)
        n_genes, lines = assemble_pooled(src, mag_map[m])
        dmd = os.path.join(tmp, "diamond_output", f"{m}.diamond.{RP.GUNC_DB_TAG}.out")
        makedirs(os.path.dirname(dmd))
        makedirs(os.path.join(tmp, "gunc_output"))
        with C.atomic_open(checked(dmd)) as fh:
            fh.writelines(lines)
        jobs.append({"genome": m, "diamond_file": dmd, "genes_called": n_genes, "out_dir": tmp})
        meta[m] = {"fasta_sha256": shas[m], "mode": "pooled", "batch": out,
                   "pool": f"{PA.PANEL_SAMPLE}{C.MAG_SEP}{POOL_TAG}{pn.mags[m]['source']}",
                   "genes_called": n_genes, "diamond_lines": len(lines),
                   "contigs_without_genes": sum(1 for _, pc in mag_map[m]
                                                if not src.genes.get(pc))}
    if jobs:
        _rescore(rd, jobs, meta)
        C.log(f"panel gunc: {len(jobs)} MAGs scored from the pools", "planted")
    report = None
    if picks:
        report = pooled_check(pn, rd, out, picks, src, mag_map)
    return {"scored": len(jobs), "batch": out, "check": report}


def _gunc_direct(pn, rd, todo, shas, threads, max_genomes):
    n = max_genomes or len(todo)
    done = 0
    for i in range(0, len(todo), n):
        part = todo[i:i + n]
        genomes = {m: _staged(_mag_records(pn, m)) for m in part}
        name = "batch_" + P.json_key({g: v["sha256"] for g, v in sorted(genomes.items())})[:12]
        out = _run_gunc_batch(rd, name, genomes, threads)
        table = {r["genome"]: r for r in C.read_tsv(os.path.join(out, RP.GUNC_TABLE))}
        for m in part:
            tmp = gunc_view(rd, m) + ".tmp"
            if os.path.isdir(tmp):
                rmtree(tmp)
            _split_view(out, m, table.get(m), tmp)
            C.write_json(checked(os.path.join(tmp, "gunc.json")),
                         {"fasta_sha256": shas[m], "mode": "direct", "batch": out,
                          "created": C.now_ct()})
            final = gunc_view(rd, m)
            if os.path.isdir(final):
                rmtree(final)
            replace(tmp, final)
            done += 1
        C.log(f"panel gunc (direct): {done}/{len(todo)} MAGs", "planted")
    return {"scored": done}


def _split_view(out, m, row, view):
    """One genome's outputs of a multi-genome GUNC run as its own GUNC directory (its maxCSS
    row, contig assignments, all levels, DIAMOND output, gene calls), as qc's parsers read a
    single-MAG directory."""
    makedirs(os.path.join(view, "gunc_output"))
    C.write_tsv(checked(os.path.join(view, RP.GUNC_TABLE)), [row] if row else [],
                list(row.keys()) if row else ["genome"])
    for rel in (f"gunc_output/{m}.contig_assignments.tsv",
                f"gunc_output/{m}.{RP.GUNC_DB_TAG}.all_levels.tsv",
                f"diamond_output/{m}.diamond.{RP.GUNC_DB_TAG}.out",
                f"gene_calls/{m}.genecalls.faa"):
        if os.path.exists(os.path.join(out, rel)):
            makedirs(os.path.dirname(os.path.join(view, rel)))
            copy2(os.path.join(out, rel), os.path.join(view, rel))


def _num_row(row):
    """A GUNC table row with numeric fields as floats: a multi-genome GUNC call writes the
    clade_separation_score of a genome whose CSS is 0 at every level as 0.0 (pandas upcasts
    the column when it concatenates genomes), a one-genome scoring as 0."""
    if row is None:
        return None
    out = {}
    for k, v in row.items():
        try:
            out[k] = float(v)
        except (TypeError, ValueError):
            out[k] = v
    return out


def pooled_check(pn, rd, out, picks, src, mag_map):
    """Direct outputs of the check MAGs (same GUNC call) vs their pooled outputs.
    maxcss_row_equal compares the maxCSS rows' values (numbers as numbers);
    maxcss_row_identical compares their text."""
    table = {r["genome"]: r for r in C.read_tsv(os.path.join(out, RP.GUNC_TABLE))}
    rep = {"batch": out, "mags": {}, "created": C.now_ct()}
    for m in picks:
        mine = gunc_view(rd, m)
        row_d = table.get(m)
        row_m = {r["genome"]: r for r in C.read_tsv(os.path.join(mine, RP.GUNC_TABLE))}.get(m)
        files = {}
        for rel in (f"gunc_output/{m}.contig_assignments.tsv",
                    f"gunc_output/{m}.{RP.GUNC_DB_TAG}.all_levels.tsv"):
            a, b = os.path.join(out, rel), os.path.join(mine, rel)
            files[rel] = (os.path.exists(a) and os.path.exists(b)
                          and C.sha256_file(a) == C.sha256_file(b))
        direct_genes = collections.defaultdict(list)
        with open(os.path.join(out, "gene_calls", f"{m}.genecalls.faa")) as fh:
            for line in fh:
                if line.startswith(">"):
                    g = line[1:].split(" ")[0].strip()
                    direct_genes[g.rpartition("_")[0]].append(g)
        gene_diff = [o for o, pc in mag_map[m]
                     if direct_genes.get(o, []) != [f"{o}_{g.rpartition('_')[2]}"
                                                    for g in src.genes.get(pc, [])]]
        with open(os.path.join(out, "diamond_output",
                               f"{m}.diamond.{RP.GUNC_DB_TAG}.out")) as fh:
            d_lines = fh.readlines()
        with open(os.path.join(mine, "diamond_output",
                               f"{m}.diamond.{RP.GUNC_DB_TAG}.out")) as fh:
            m_lines = fh.readlines()
        view = os.path.join(rd, "gunc", "check_views", m)
        if os.path.isdir(view):
            rmtree(view)
        _split_view(out, m, row_d, view)
        parsed_d = (Q.parse_gunc(view).get(m), Q.gunc_contig_taxonomy(view))
        parsed_m = (Q.parse_gunc(mine).get(m), Q.gunc_contig_taxonomy(mine))
        rep["mags"][m] = {
            "maxcss_row_equal": _num_row(row_d) == _num_row(row_m),
            "maxcss_row_identical": row_d == row_m, "files_identical": files,
            "n_contigs_gene_calls_differ": len(gene_diff), "gene_call_diff": gene_diff[:10],
            "diamond_lines_identical": d_lines == m_lines,
            "diamond_lines_same_set": sorted(d_lines) == sorted(m_lines),
            "n_diamond_lines": [len(d_lines), len(m_lines)],
            "parsed_equal": RP._norm(parsed_d) == RP._norm(parsed_m),
            "direct_row": row_d, "pooled_row": row_m}
    v = rep["mags"].values()
    rep["summary"] = {k: sum(1 for x in v if x[k]) for k in
                      ("maxcss_row_equal", "maxcss_row_identical", "diamond_lines_identical",
                       "diamond_lines_same_set", "parsed_equal")}
    rep["summary"]["files_identical"] = sum(1 for x in v if all(x["files_identical"].values()))
    rep["summary"]["gene_calls_equal"] = sum(1 for x in v if not x["n_contigs_gene_calls_differ"])
    rep["summary"]["n"] = len(rep["mags"])
    rep["all_equal"] = all(x["maxcss_row_equal"] and x["parsed_equal"]
                           and x["diamond_lines_identical"]
                           and all(x["files_identical"].values())
                           and not x["n_contigs_gene_calls_differ"] for x in v)
    C.write_json(checked(os.path.join(rd, "gunc", "check.json")), rep)
    C.log(f"panel gunc check (direct vs pooled): {rep['summary']}", "planted")
    return rep


# ------------------------------------------------------------------------- evidence
def _seqs(pn, mags):
    out = {}
    for m in mags:
        out[m] = [(n, s) for n, _, s in C.read_fasta(pn.mags[m]["fasta"])]
    return out


def align_group(rd, kind, targets, names, seqs, dna, dna_sha, p, threads):
    """minimap2 (contig_audit._minimap2, production flags) of the named contigs (pipeline names)
    against the concatenation of `targets` in that order; cached by (targets, target DNA,
    query sha256, preset, minimap2 arguments). The query FASTA is written (and hashed) on every
    call and removed afterwards, like the concatenated targets: only the PAF and its key stay."""
    base = os.path.join(rd, "aln", f"{kind}_{P.json_key(list(targets))[:16]}")
    q = base + ".query.fa"
    C.write_fasta(checked(q), ((n, seqs[n]) for n in sorted(names)))
    try:
        key = {"targets": list(targets), "target_sha256": [dna_sha[g] for g in targets],
               "query_sha256": C.sha256_file(q), "preset": p["preset"], "mm_args": p["mm_args"]}
        paf = base + ".paf.gz"
        kpath = f"{paf}.key.json"
        if not (os.path.exists(paf) and os.path.exists(kpath) and C.read_json(kpath) == key):
            tgt = A._concat([dna[g] for g in targets], checked(base + ".targets.fna"))
            try:
                A._minimap2(tgt, q, checked(paf), p,
                            threads if kind == "comp" else min(threads, 8), key=key)
            finally:
                with contextlib.suppress(OSError):
                    remove(tgt)
    finally:
        with contextlib.suppress(OSError):
            remove(q)
    return A.parse_paf(paf)


def unit_key(pl, code, p, dna_sha, sha):
    """What one unit's evidence rows and meta depend on (stored as 'key' in its JSON; `score`
    rebuilds it with plan_units and refuses evidence whose key differs)."""
    u = pl["unit"]

    def s1(rec):
        if rec is None:
            return None
        return {"raw": rec["raw_key"], "excluded": rec["excluded"],
                "selection": P.json_key(rec["selection"])}
    return RP._norm({
        "schema": EVIDENCE_SCHEMA, "unit": u["unit"], "regime": u["regime"],
        "audit_code": code, "targets": list(pl["targets"]),
        "target_sha256": [dna_sha[g] for g in pl["targets"]], "own": list(pl["ogs"]),
        "fasta_sha256": sha, "gunc": pl["gunc"]["key"],
        "step1": s1(pl["step1"]), "baseline_step1": s1(pl["baseline"]),
        "donor": u["donor"], "donor_exclusion": list(pl["step1"]["excluded_donor"]),
        "donor_step1": s1(pl["donor_step1"]), "params": p})


def plan_units(pn, rd, regimes=REGIMES, *, fetch=True, allow_missing_gunc=False,
               for_score=False):
    """Everything `evidence` settles before aligning, for every unit of the regimes: its plan
    (plan_unit), the reference DNA, refusals (own-reference DNA missing: no audit, as
    audit_iteration), the donor_absent check (no genome of the donor's species in any panel),
    the GUNC state and the evidence key. `score` calls it too (for_score: no fetching, GUNC
    output that is missing or stale goes into the key instead of stopping), so both use one
    key. -> {plans {(regime, unit): plan}, refused, where, errors, dna, dna_sha, params}."""
    st = Step1(pn, rd)
    p = dict(A.DEFAULT_PARAMS)
    plans = {(u["regime"], u["unit"]): plan_unit(u, st, pn, p) for u in units(pn, regimes)}
    dna, where, errors = ref_dna({g for pl in plans.values() for g in pl["panel"]}, pn, rd,
                                 fetch=fetch)
    dna_sha = {g: file_sha(path) for g, path in dna.items() if path}
    refused = {}
    for k, pl in plans.items():
        m = pl["unit"]["mag"]
        leak = sorted(set(pl["panel"]) & donor_species_gids(pl))
        if leak:                       # a bug, not data: stop before anything is aligned
            raise RuntimeError(f"{k[0]}/{k[1]}: the donor's species is removed from the "
                               f"database, but {leak} entered its panel")
        pl["missing_dna"] = sorted(g for g in pl["panel"] if not dna.get(g))
        try:
            A.check_own_dna(pl["own"], [m], pl["missing_dna"])
        except RuntimeError as exc:                   # as audit_iteration: no audit
            refused[f"{k[0]}/{k[1]}"] = str(exc)
            continue
        for g in pl["missing_dna"]:
            pl["panel"].pop(g, None)
        pl["targets"] = tuple(sorted(pl["panel"]))
        pl["ogs"] = tuple(g for g in pl["own"].get(m, []) if g in pl["panel"])
    plans = {k: pl for k, pl in plans.items() if f"{k[0]}/{k[1]}" not in refused}
    code = P.audit_code()
    for k, pl in plans.items():
        m = pl["unit"]["mag"]
        sha = pn.sha(m)
        pl["gunc"] = gunc_state(rd, m, sha)
        if not pl["gunc"]["fresh"] and not for_score:
            if pl["gunc"]["exists"]:
                raise RuntimeError(f"{m}: GUNC output made from other content (run "
                                   f"`panel_run gunc`)")
            if not allow_missing_gunc:
                raise FileNotFoundError(f"{m}: no GUNC output (run `panel_run gunc` first)")
        pl["key"] = unit_key(pl, code, p, dna_sha, sha)
    return {"plans": plans, "refused": refused, "where": where, "errors": errors, "dna": dna,
            "dna_sha": dna_sha, "params": p}


def prune_evidence(rd, regimes, keep):
    """Remove evidence files (<unit>.tsv / .json) of units that are not planned now (another
    panel, an older unit layout, or refused) from the given regimes' directories."""
    n = 0
    for reg in regimes:
        d = evidence_dir(rd, reg)
        if not os.path.isdir(d):
            continue
        for f in sorted(os.listdir(d)):
            stem, ext = os.path.splitext(f)
            if ext in (".tsv", ".json") and (reg, stem) not in keep:
                remove(os.path.join(d, f))
                n += 1
    if n:
        C.log(f"panel evidence: removed {n} files of units that are not planned now",
              "planted")
    return n


def evidence(panel, *, regimes=REGIMES, threads=4, jobs=1, redo=False, fetch=True,
             allow_missing_gunc=False):
    """Evidence rows of every audit unit under the given regimes
    (run/evidence/<regime>/<unit>.tsv + .json); units whose key is current are kept. Own-
    reference alignments first, then one panel alignment per target set, each followed by
    the evidence of its units (`jobs` alignment groups at a time, `threads` minimap2 threads
    each)."""
    pn, rd = Panel(panel), run_dir(panel)
    pu = plan_units(pn, rd, regimes, fetch=fetch, allow_missing_gunc=allow_missing_gunc)
    plans, refused, where, p = pu["plans"], pu["refused"], pu["where"], pu["params"]
    dna, dna_sha = pu["dna"], pu["dna_sha"]
    C.write_json(checked(os.path.join(rd, "evidence", "refused.json")),
                 {"refused": refused, "dna_sources": dict(collections.Counter(where.values())),
                  "fetch_errors": pu["errors"], "created": C.now_ct()})
    if refused:
        C.log(f"panel evidence: {len(refused)} units refused (own-reference DNA missing); "
              f"see run/evidence/refused.json", "planted")
    prune_evidence(rd, regimes, set(plans))
    todo = []
    for k, pl in plans.items():
        jp = os.path.join(evidence_dir(rd, k[0]), f"{k[1]}.json")
        if not redo and os.path.exists(jp) and os.path.exists(jp[:-5] + ".tsv") \
                and C.read_json(jp).get("key") == pl["key"]:
            continue
        todo.append(k)
    if not todo:
        C.log(f"panel evidence complete for {len(plans)} units", "planted")
        return {}
    mags = sorted({pl["unit"]["mag"] for pl in plans.values()})
    contigs = _seqs(pn, mags)
    seqs = {n: s for m in mags for n, s in contigs[m]}
    comp_groups, own_groups = collections.defaultdict(set), collections.defaultdict(set)
    for pl in plans.values():                  # all units: group query sets do not depend on todo
        names = [n for n, _ in contigs[pl["unit"]["mag"]]]
        comp_groups[pl["targets"]].update(names)
        if pl["ogs"]:
            own_groups[pl["ogs"]].update(names)
    by_group = collections.defaultdict(list)
    for k in todo:
        by_group[plans[k]["targets"]].append(k)
    need_own = sorted({plans[k]["ogs"] for k in todo if plans[k]["ogs"]})
    C.log(f"panel evidence: {len(todo)} of {len(plans)} units to do; {len(by_group)} panel "
          f"and {len(need_own)} own alignment groups ({jobs} at a time, {threads} threads "
          f"each)", "planted")
    jobs = max(1, int(jobs))
    with cf.ThreadPoolExecutor(max_workers=jobs) as ex:
        own_res = dict(zip(need_own, ex.map(
            lambda t: align_group(rd, "own", t, own_groups[t], seqs, dna, dna_sha, p, threads),
            need_own)))

    def one_group(t):
        ch = align_group(rd, "comp", t, comp_groups[t], seqs, dna, dna_sha, p, threads)
        done = []
        for k in by_group[t]:
            meta = write_unit(k, plans[k], pn, rd, contigs, ch, own_res, p, where)
            done.append((meta["n_donor_refs_other_mag_ref"], bool(meta["donor_refs_in_panel"])))
        return done

    written, n_dom, n_in = 0, 0, 0
    groups = sorted(by_group)
    with cf.ThreadPoolExecutor(max_workers=jobs) as ex:
        for i, done in enumerate(ex.map(one_group, groups), 1):
            written += len(done)
            n_dom += sum(d for d, _ in done)
            n_in += sum(1 for _, x in done if x)
            if i % 25 == 0 or i == len(groups):
                C.log(f"panel evidence: {i}/{len(groups)} panel groups, {written} units "
                      f"written", "planted")
    C.log(f"panel evidence: {written} units written; donor references in the panel of "
          f"{n_in}, as other_mag_ref {n_dom} times", "planted")
    return {"written": written, "groups": len(groups), "own_groups": len(need_own),
            "refused": len(refused)}


def write_unit(k, pl, pn, rd, contigs, comp_res, own_res, p, where):
    """gather_evidence + decide of one unit (as run_planted.evidence_sample does for a
    chimera) -> run/evidence/<regime>/<unit>.tsv and .json; returns the meta."""
    u = pl["unit"]
    m = u["mag"]
    view = gunc_view(rd, m)
    gunc_c = Q.gunc_contig_taxonomy(view) if os.path.isdir(view) else {}
    gunc_m = Q.parse_gunc(view) if os.path.isdir(view) else {}
    owners = {g: v["roles"] for g, v in pl["panel"].items()}
    comp_hits = {n: comp_res[n] for n, _ in contigs[m] if n in comp_res}
    own_hits = {}
    if pl["ogs"]:
        oh = own_res[pl["ogs"]]
        own_hits = {n: oh[n] for n, _ in contigs[m] if n in oh}
    status = "built" if pl["ogs"] else "abstained"
    rows = A.gather_evidence(0, m, contigs[m], status, pl["ogs"][0] if pl["ogs"] else None,
                             own_hits, comp_hits, set(pl["ogs"]), owners, pl["lin_idx"],
                             {}, [], PA.PANEL_SAMPLE, gunc_c, p, gunc_mag=gunc_m.get(m))
    summ = {rule: A.decide(copy.deepcopy(rows), rule, p)[m] for rule in sorted(A.RULES)}
    A.decide(rows, A.DEFAULT_RULE, p)
    edir = evidence_dir(rd, k[0])
    C.write_tsv(checked(os.path.join(edir, f"{k[1]}.tsv")), rows, A.EVIDENCE_COLUMNS)
    meta = unit_meta(pl, pn, summ, gunc_m.get(m), len(gunc_c), where)
    C.write_json(checked(os.path.join(edir, f"{k[1]}.json")), meta)   # last: the key
    return meta


def unit_meta(pl, pn, summ, gunc_row, n_gunc_contigs, where):
    u = pl["unit"]
    m, e = u["mag"], pn.mags[u["mag"]]
    sel, mapped = pl["step1"]["selection"], pl["step1"]["mapped"]
    a = P.anchor_info(sel, mapped)
    b = P.anchor_info(pl["baseline"]["selection"], pl["baseline"]["mapped"])
    roles = {g: (pl["panel"].get(g) or {}).get("roles", {}).get(m) or "panel"
             for g in pl["targets"]}
    donor_in = {g: roles[g] for g in pl["donor_refs"] if g in roles}
    return {
        "schema": EVIDENCE_SCHEMA, "unit": u["unit"], "mag": m, "regime": u["regime"],
        "src_regime": u["src_regime"], "donor_regime": u["donor_regime"],
        "key": pl["key"], "created": C.now_ct(),
        "source": e["source"], "relation": u["relation"], "donor": u["donor"],
        "dose_target": u["dose"], "dose_realized": e.get("dose_realized", 0.0),
        "completeness_target": e["completeness_target"],
        "completeness_actual": e.get("completeness_actual"),
        "tier": a["tier"], "n_selected": sel.get("n_selected"), "anchor_gid": a["anchor_gid"],
        "anchor_af_query": a["af_query"], "anchor_ani": a["ani"], "anchor_lineage": a["lineage"],
        "anchor_is_source": a["anchor_gid"] == e["source"],
        "anchor_is_donor": bool(u["donor"]) and a["anchor_gid"] in (pl["donor_refs"]
                                                                    + [u["donor"]]),
        "af_stratum": b["stratum"], "dose0_mag": e.get("baseline_mag") or m,
        "dose0_tier": b["tier"], "dose0_anchor_gid": b["anchor_gid"],
        "dose0_anchor_af_query": b["af_query"],
        "reanchored": u["dose"] > 0 and a["anchor_gid"] != b["anchor_gid"],
        "minority_anchor_avoided": sel.get("minority_anchor_avoided"),
        "n_minority_hits": sel.get("n_minority_hits"),
        "excluded_accessions": pl["step1"]["excluded"],
        "excluded_source": pl["step1"]["excluded_source"],
        "excluded_donor": pl["step1"]["excluded_donor"],
        "donor_overlap": pl["step1"]["donor_overlap"],
        "excluded_hits": pl["step1"]["excluded_hits"],
        "panel_size": len(pl["targets"]), "panel_missing_dna": pl["missing_dna"],
        "dna_sources": dict(collections.Counter(where.get(g) for g in pl["targets"])),
        "role_counts": dict(collections.Counter(roles.values())),
        "own_targets": list(pl["ogs"]), "donor_step1_refs": pl["donor_refs"],
        "donor_refs_in_panel": donor_in,
        "n_donor_refs_other_mag_ref": sum(1 for v in donor_in.values() if v == "other_mag_ref"),
        "gunc_mode": pl["gunc"]["mode"], "gunc_batch": pl["gunc"]["batch"],
        "gunc": gunc_row, "gunc_contigs": n_gunc_contigs, "summaries": summ}


# -------------------------------------------------------------------------- scoring
def load_units(pn, rd, regimes=REGIMES, *, info=None):
    """[{u, meta, rows, truth}] of the units with stored evidence -> (loaded, missing unit
    keys). Every unit's key is rebuilt as `evidence` builds it (plan_units, no fetching):
    evidence of another schema, FASTA or contig_audit.py/qc.py version is refused with that
    reason, and evidence whose key differs in any other input (step-1 records and exclusions of
    the MAG, its dose-0 MAG or the donor genome, targets and their DNA, GUNC output and mode,
    parameters) is refused as stale (rerun `panel_run evidence`). Evidence gathered while
    panel genomes had no reference DNA (a non-empty panel_missing_dna: `evidence` dropped those
    competitors after a failed fetch) is refused too, every such unit and genome named, so a
    failed BV-BRC fetch never changes a score silently (DESIGN 6, 2026-12-04). A unit refused
    for missing own-reference DNA counts as missing. info (a dict) receives the refusals."""
    truth = load_truth(pn)
    code = P.audit_code()
    pu = plan_units(pn, rd, regimes, fetch=False, for_score=True)
    plans = pu["plans"]
    if info is not None:
        info["refused"] = pu["refused"]
    loaded, missing, no_dna = [], [], []
    for u in units(pn, regimes):
        k = (u["regime"], u["unit"])
        name = f"{k[0]}/{k[1]}"
        edir = evidence_dir(rd, u["regime"])
        tsv, js = (os.path.join(edir, f"{u['unit']}.{x}") for x in ("tsv", "json"))
        if not os.path.exists(tsv) or not os.path.exists(js):
            missing.append(name)
            continue
        meta = C.read_json(js)
        key = meta.get("key") or {}
        if meta.get("schema") != EVIDENCE_SCHEMA or key.get("schema") != EVIDENCE_SCHEMA:
            raise ValueError(f"{name}: evidence schema {meta.get('schema')} is not "
                             f"{EVIDENCE_SCHEMA} (rerun `panel_run evidence`)")
        if key.get("fasta_sha256") != pn.sha(u["mag"]):
            raise ValueError(f"{name}: evidence was made from other MAG content (rerun "
                             f"`panel_run evidence`)")
        if key.get("audit_code") != code:
            raise ValueError(f"{name}: evidence was gathered by another version of "
                             f"{'/'.join(P.AUDIT_CODE)} (rerun `panel_run evidence`)")
        if k not in plans:
            raise ValueError(f"{name}: stale evidence of a unit that is refused now "
                             f"({pu['refused'].get(name)}); rerun `panel_run evidence`")
        want = plans[k]["key"]
        if key != want:
            diff = sorted(f for f in set(key) | set(want) if key.get(f) != want.get(f))
            raise ValueError(f"{name}: stale evidence ({', '.join(diff)} changed since it was "
                             f"written; rerun `panel_run evidence`)")
        if meta.get("panel_missing_dna"):
            no_dna.append((name, sorted(map(str, meta["panel_missing_dna"]))))
            continue
        rows = C.read_tsv(tsv)
        t = truth[u["mag"]]
        if {r["contig"] for r in rows} != set(t):
            raise ValueError(f"{name}: evidence contigs differ from truth")
        loaded.append({"u": u, "meta": meta, "rows": rows, "truth": t})
    if no_dna:
        genomes = sorted({g for _, gs in no_dna for g in gs})
        raise ValueError(
            f"{len(no_dna)} panel-arm evidence units were gathered while {len(genomes)} panel "
            f"genomes had no reference DNA (panel_missing_dna: those competitors were left out "
            f"of the panel, so scoring them would change the scores silently). Genomes: "
            f"{', '.join(genomes)}. Units: "
            + "; ".join(f"{n} ({', '.join(gs)})" for n, gs in no_dna[:20])
            + (f"; ... {len(no_dna) - 20} more" if len(no_dna) > 20 else "")
            + f". Fetch the DNA (`panel_run refs --panel {pn.dir}`), then rerun `panel_run "
              f"evidence --panel {pn.dir}` (the evidence key holds the panel targets, so these "
              f"units are redone once their DNA is there).")
    return loaded, missing


def _keys(u, stratum):
    """Cell keys (regime, relation, dose, completeness, stratum) a unit counts in: its own
    stratum and 'all' at every roll-up."""
    reg, rel, dose, comp = u["regime"], u["relation"], u["dose"], u["completeness"]
    if dose <= 0:
        base = [(reg, rel, 0.0, comp), (reg, rel, 0.0, "all"), ("all", "dose0", 0.0, "all"),
                (reg, "dose0", 0.0, "all")]
    else:
        base = [(reg, rel, dose, comp), (reg, rel, dose, "all"), (reg, rel, "all", comp),
                (reg, rel, "all", "all"), ("all", rel, "all", "all")]
        if rel in POOLED_CLASSES:
            base += [(reg, "all", dose, "all"), (reg, "all", "all", comp),
                     (reg, "all", "all", "all"), ("all", "all", "all", "all")]
    return [k + (s,) for k in base for s in (stratum, "all")]


def unit_stratum(x):
    """A loaded unit's anchor AF_query stratum (its dose-0 MAG's anchor in its database)."""
    s = x["meta"].get("af_stratum")
    if s not in STRATA:
        raise ValueError(f"{x['u']['regime']}/{x['u']['unit']}: no anchor AF_query stratum "
                         f"in its evidence meta ({s!r})")
    return s


def score_units(loaded, grid=SP.GRID, regimes=REGIMES):
    """-> (cells, pooled). Replays every grid point on every unit (no baseline: clean truth);
    cells per regime x class x dose x completeness x anchor AF_query stratum with roll-ups."""
    cells, pooled = [], []
    strata = [unit_stratum(x) for x in loaded]
    for gp in grid:
        rule, params = gp["rule"], gp["params"]
        acc = collections.defaultdict(collections.Counter)
        realized = collections.defaultdict(list)
        for x, s in zip(loaded, strata):
            u = x["u"]
            dec, summ = SP.decide_chimera({"chimera": u["mag"], "rows": x["rows"]}, rule, params)
            cnt = SP.chimera_counts({"truth": x["truth"], "meta": x["meta"]}, dec, summ, set())
            for k in _keys(u, s):
                acc[k].update(cnt)
                realized[k].append(u["dose_realized"])
        for k in sorted(acc, key=str):
            m = SP.finish(acc[k])
            cells.append({"rule": rule, "grid_id": gp["grid_id"], "is_default": gp["is_default"],
                          "params": json.dumps(params, sort_keys=True), "regime": k[0],
                          "relation": k[1], "dose": k[2], "completeness": k[3],
                          "stratum": k[4],
                          "median_dose_realized": statistics.median(realized[k]),
                          "min_dose_realized": min(realized[k]),
                          "max_dose_realized": max(realized[k]),
                          **{c: m.get(c, 0) for c in SP.COUNT_KEYS},
                          **{c: m.get(c) for c in SP.METRIC_KEYS}})
        for reg in tuple(regimes) + ("all",):
            pooled.append(pooled_row(gp, reg, acc))
    return cells, pooled


def _stratum_summary(reg, acc):
    """{stratum: pooled counts and metrics} (dose > 0 units of the panel classes; dose-0 false
    removals of the same stratum beside them)."""
    out = {}
    for s in STRATA:
        c = acc.get((reg, "all", "all", "all", s))
        if not c:
            continue
        m = SP.finish(c)
        z = acc.get((reg, "dose0", 0.0, "all", s), collections.Counter())
        out[s] = {"n_units": m.get("n_chimeras", 0), "n_planted": m.get("n_planted", 0),
                  "planted_bp": m.get("planted_bp", 0), "tp_bp": m.get("tp_bp", 0),
                  "fp_bp": m.get("fp_bp", 0), "fn_bp": m.get("fn_bp", 0),
                  "bp_precision": m["bp_precision"], "bp_recall": m["bp_recall"],
                  "precision": m["precision"], "recall": m["recall"],
                  "dose0_units": z.get("n_chimeras", 0), "dose0_fp": z.get("fp", 0),
                  "dose0_fp_bp": z.get("fp_bp", 0)}
    return out


def pooled_row(gp, reg, acc):
    m = SP.finish(acc.get((reg, "all", "all", "all", "all"), collections.Counter()))
    cls_prec, checked_cls, vacuous, cls_ok = {}, [], [], True
    for rel in POOLED_CLASSES:
        c = acc.get((reg, rel, "all", "all", "all"))
        if not c or c["n_planted"] < SP.MIN_CLASS_CONTIGS:
            continue
        checked_cls.append(rel)
        v = SP.finish(c)["bp_precision"]
        cls_prec[rel] = v
        if v is None:
            vacuous.append(rel)
        elif v < SP.CLASS_MIN_PRECISION:
            cls_ok = False
    z = acc.get((reg, "dose0", 0.0, "all", "all"), collections.Counter())
    removes = (m["tp_bp"] + m["fp_bp"]) > 0
    pooled_ok = bool(removes and m["bp_precision"] is not None
                     and m["bp_precision"] >= SP.POOLED_MIN_PRECISION)
    return {"rule": gp["rule"], "grid_id": gp["grid_id"], "is_default": gp["is_default"],
            "params": json.dumps(gp["params"], sort_keys=True), "regime": reg,
            "n_units": m.get("n_chimeras", 0), "n_planted": m.get("n_planted", 0),
            "planted_bp": m.get("planted_bp", 0), "tp_bp": m.get("tp_bp", 0),
            "fp_bp": m.get("fp_bp", 0), "fn_bp": m.get("fn_bp", 0),
            "bp_precision": m["bp_precision"], "bp_recall": m["bp_recall"],
            "precision": m["precision"], "recall": m["recall"],
            "pre_bp_precision": m["pre_bp_precision"], "pre_bp_recall": m["pre_bp_recall"],
            "class_bp_precision": json.dumps(cls_prec, sort_keys=True),
            "classes_checked": checked_cls, "vacuous_classes": vacuous,
            "pooled_ok": pooled_ok, "classes_ok": cls_ok,
            "meets_thresholds": bool(pooled_ok and cls_ok),
            "dose0_units": z.get("n_chimeras", 0), "dose0_fp": z.get("fp", 0),
            "dose0_fp_bp": z.get("fp_bp", 0), "n_reanchored": m.get("n_reanchored", 0),
            "strata": json.dumps(_stratum_summary(reg, acc), sort_keys=True)}


def gunc_mode_counts(loaded):
    """{GUNC mode: distinct MAGs} of the scored units, from their evidence meta (each MAG
    counted once however many units audit it; the key check makes the mode its current
    output's). 'none': evidence made without GUNC output (--allow-missing-gunc)."""
    modes = collections.defaultdict(set)
    for x in loaded:
        modes[x["meta"].get("gunc_mode") or "none"].add(x["u"]["mag"])
    return {k: len(v) for k, v in sorted(modes.items())}


def gunc_check_summary(rd, loaded):
    """run/gunc/check.json's summary (pooled vs direct GUNC) when it compared the GUNC batch
    that scored MAGs' pooled outputs come from, with the number of those MAGs; else why not."""
    chk = os.path.join(rd, "gunc", "check.json")
    if not os.path.exists(chk):
        return None
    rep = C.read_json(chk)
    batch = {}
    for x in loaded:
        if x["meta"].get("gunc_mode") == "pooled":
            batch[x["u"]["mag"]] = x["meta"].get("gunc_batch")
    n = sum(1 for b in batch.values() if b and b == rep.get("batch"))
    if not n:
        return {"not_reported": f"check.json compared GUNC batch {rep.get('batch')}; the "
                                f"scored pooled outputs come from "
                                f"{sorted({str(b) for b in batch.values()})}"}
    return dict(rep.get("summary") or {}, all_equal=rep.get("all_equal"), batch_mags=n,
                pooled_mags=len(batch))


def summary_json(pooled, regimes, n_units, missing, extra, notes=None):
    """The panel summary score_planted --panel-summary renders (SP.PANEL_SUMMARY_FORMAT)."""
    by_grid = {}
    for r in pooled:
        g = by_grid.setdefault(r["grid_id"], {"rule": r["rule"], "is_default": r["is_default"],
                                              "params": json.loads(r["params"]), "regimes": {}})
        g["regimes"][r["regime"]] = {
            k: r[k] for k in ("n_units", "n_planted", "planted_bp", "tp_bp", "fp_bp", "fn_bp",
                              "bp_precision", "bp_recall", "precision", "recall",
                              "pre_bp_precision", "pre_bp_recall", "classes_checked",
                              "meets_thresholds", "dose0_units", "dose0_fp", "dose0_fp_bp",
                              "n_reanchored")}
        g["regimes"][r["regime"]]["class_bp_precision"] = json.loads(r["class_bp_precision"])
        g["regimes"][r["regime"]]["strata"] = json.loads(r["strata"])
    return {"format": SP.PANEL_SUMMARY_FORMAT, "grid_key": SP.grid_key(),
            "regimes": list(regimes) + ["all"],
            "defaults": {g["rule"]: g["grid_id"] for g in SP.GRID if g["is_default"]},
            "n_units": n_units, "partial": bool(missing), "missing_units": missing[:50],
            "notes": notes if notes is not None else NOTES, "by_grid": by_grid,
            "created": C.now_ct(), **extra}


def anchor_table(loaded):
    """Per regime x relation (dose > 0 units): whose reference anchors the MAG, re-anchoring
    against the dose-0 MAG, and how the donor genome's step-1 references entered the panel
    (a unit counts once per role)."""
    acc = {}
    for x in loaded:
        u, m = x["u"], x["meta"]
        if u["dose"] <= 0:
            continue
        roles = set((m.get("donor_refs_in_panel") or {}).values())
        for key in ((u["regime"], u["relation"]), (u["regime"], "all")):
            a = acc.setdefault(key, dict.fromkeys(ANCHOR_COLUMNS[2:], 0))
            a["n_units"] += 1
            a["anchor_is_source"] += bool(m.get("anchor_is_source"))
            a["anchor_is_donor"] += bool(m.get("anchor_is_donor"))
            a["reanchored"] += bool(m.get("reanchored"))
            a["donor_in_panel"] += bool(roles)
            for r in ("hitlist", "own", "other_mag_ref"):
                a[f"donor_as_{r}"] += r in roles
    return [dict(regime=k[0], relation=k[1], **v) for k, v in sorted(acc.items())]


def donor_note(table):
    """What the donor regimes are and did in this run (dose > 0 units), for the notes."""
    parts = []
    for t in table:
        if t["relation"] != "all":
            continue
        parts.append(f"{t['regime']}: donor references in {t['donor_in_panel']} of "
                     f"{t['n_units']} panels (hit list {t['donor_as_hitlist']}, own reference "
                     f"{t['donor_as_own']}, other_mag_ref {t['donor_as_other_mag_ref']}), "
                     f"anchor = donor {t['anchor_is_donor']}")
    return ("donor_present: the donor genome is binned beside the MAG (its step-1 references "
            "are other_mag_ref competitors) and its species is in the database (the MAG's own "
            "step 1 can select it or bring it in as a hit-list competitor); donor_absent: the "
            "donor's species is removed from the database before the MAG's step 1, so none of "
            "its references can be the anchor or a competitor (dose > 0 units; "
            + ("; ".join(parts) or "none scored") + ")")


def donor_regime_diff(loaded, grid=SP.GRID):
    """Units whose removals differ between the donor regimes of a source regime (the same unit
    with the donor's species in the database and the donor binned beside it, and without its
    species), at each rule's production default, over the units scored under both:
    {src_regime: {rule: {units, differ, dose0_units, dose0_differ}}}."""
    pairs = collections.defaultdict(dict)
    for x in loaded:
        u = x["u"]
        pairs[(u["src_regime"], u["unit"])][u["donor_regime"]] = x
    out = {}
    for gp in grid:
        if not gp["is_default"]:
            continue
        for (s, _), d in sorted(pairs.items()):
            if set(d) != set(DONOR_REGIMES):
                continue
            removed = []
            for reg in DONOR_REGIMES:
                x = d[reg]
                dec, _ = SP.decide_chimera({"chimera": x["u"]["mag"], "rows": x["rows"]},
                                           gp["rule"], gp["params"])
                removed.append({c for c, v in dec.items() if SP.is_removed(v)})
            c = out.setdefault(s, {}).setdefault(
                gp["rule"], {"units": 0, "differ": 0, "dose0_units": 0, "dose0_differ": 0})
            tag = "dose0_" if d[DONOR_REGIMES[0]]["u"]["dose"] <= 0 else ""
            c[f"{tag}units"] += 1
            c[f"{tag}differ"] += removed[0] != removed[1]
    return out


def unit_rows(loaded):
    rows = []
    for x in loaded:
        u, m = x["u"], x["meta"]
        donor = [L for o, L in x["truth"].values() if o == "donor"]
        g = m.get("gunc") or {}
        gone = set(m.get("excluded_donor") or [])
        rows.append({"unit": u["unit"], "regime": u["regime"], "mag": u["mag"],
                     "source": u["source"], "relation": u["relation"], "donor": u["donor"],
                     "dose_target": u["dose"], "dose_realized": u["dose_realized"],
                     "completeness_target": u["completeness"],
                     "completeness_actual": m.get("completeness_actual"),
                     "n_planted": len(donor), "planted_bp": sum(donor), "tier": m.get("tier"),
                     "anchor_gid": m.get("anchor_gid"), "anchor_af_query": m.get("anchor_af_query"),
                     "anchor_ani": m.get("anchor_ani"), "anchor_is_source": m.get("anchor_is_source"),
                     "anchor_is_donor": m.get("anchor_is_donor"),
                     "af_stratum": m.get("af_stratum"), "dose0_tier": m.get("dose0_tier"),
                     "dose0_anchor_gid": m.get("dose0_anchor_gid"),
                     "dose0_anchor_af_query": m.get("dose0_anchor_af_query"),
                     "reanchored": m.get("reanchored"), "panel_size": m.get("panel_size"),
                     "own_targets": m.get("own_targets"),
                     "donor_step1_refs": m.get("donor_step1_refs"),
                     "donor_refs_in_panel": ";".join(f"{k}:{v}" for k, v in
                                                     sorted((m.get("donor_refs_in_panel")
                                                             or {}).items())),
                     "n_donor_refs_other_mag_ref": m.get("n_donor_refs_other_mag_ref"),
                     "n_excluded_hits": len(m.get("excluded_hits") or []),
                     "n_excluded_donor_hits": len(gone & set(m.get("excluded_hits") or [])),
                     "excluded_donor": ";".join(sorted(gone)),
                     "donor_overlap": ";".join(m.get("donor_overlap") or []),
                     "gunc_mode": m.get("gunc_mode"),
                     "gunc_pass": g.get("pass"), "gunc_css": g.get("css")})
    return rows


def _fmt(x, nd=3):
    return SP._fmt(x, nd)


def report_md(pn, pooled, cells, loaded, missing, regimes, extra, notes=None, diff=None):
    notes = notes if notes is not None else NOTES
    lines = ["# Panel arm of the planted-contaminant benchmark: clean-truth scores", "",
             f"Panel {pn.dir}; {len(loaded)} audit units scored"
             f"{' (PARTIAL: ' + str(len(missing)) + ' missing)' if missing else ''}; "
             f"{len(pn.shortfall())} shortfall MAGs not scored. Created {C.now_ct()}.", ""]
    lines += [f"* {k}: {v}" for k, v in notes.items()]
    for k, v in extra.items():
        lines.append(f"* {k}: {v}")
    lines += ["", "## Pooled (dose > 0, panel classes) at the production defaults", "",
              "| rule | grid | regime | units | planted | bp-prec | bp-rec | prec | rec | "
              "class bp-prec | dose-0 false removals (bp) / audits | re-anchored |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in pooled:
        if not r["is_default"]:
            continue
        lines.append(f"| {r['rule']} | {r['grid_id']} | {r['regime']} | {r['n_units']} | "
                     f"{r['n_planted']} | {_fmt(r['bp_precision'])} | {_fmt(r['bp_recall'])} | "
                     f"{_fmt(r['precision'])} | {_fmt(r['recall'])} | "
                     f"{r['class_bp_precision']} | {r['dose0_fp']} ({r['dose0_fp_bp']}) / "
                     f"{r['dose0_units']} | {r['n_reanchored']} |")
    lines += ["", "## By anchor AF_query stratum (dose > 0, panel classes; defaults)", "",
              "| rule | regime | stratum | units | planted | bp-prec | bp-rec | "
              "dose-0 false removals (bp) / audits |", "|---|---|---|---|---|---|---|---|"]
    for r in pooled:
        if not r["is_default"]:
            continue
        for s, v in json.loads(r["strata"]).items():
            lines.append(f"| {r['rule']} | {r['regime']} | {s} | {v['n_units']} | "
                         f"{v['n_planted']} | {_fmt(v['bp_precision'])} | "
                         f"{_fmt(v['bp_recall'])} | {v['dose0_fp']} ({v['dose0_fp_bp']}) / "
                         f"{v['dose0_units']} |")
    lines += ["", "## Anchors and donor references (dose > 0 units)", "",
              "| regime | class | units | anchor = source | anchor = donor | re-anchored vs "
              "dose 0 | donor refs in panel | as hit list | as own | as other_mag_ref |",
              "|---|---|---|---|---|---|---|---|---|---|"]
    for t in anchor_table(loaded):
        lines.append("| " + " | ".join(str(t[k]) for k in ANCHOR_COLUMNS) + " |")
    lines += ["", "## Units whose removals differ between donor_present and donor_absent "
                  "(defaults)", "",
              "| source regime | rule | dose > 0 units | differ | dose-0 audits | differ |",
              "|---|---|---|---|---|---|"]
    for s, by_rule in sorted((diff or {}).items()):
        for rule, c in sorted(by_rule.items()):
            lines.append(f"| {s} | {rule} | {c['units']} | {c['differ']} | "
                         f"{c['dose0_units']} | {c['dose0_differ']} |")
    lines += ["", "## Defaults per regime x class x dose (all completeness and strata)", "",
              "| rule | regime | class | dose | units | planted | bp-prec | bp-rec | "
              "genuine bp lost | contaminant bp left | MINORITY_ANCHOR | IDENTITY_CONFLICT |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for c in cells:
        if not c["is_default"] or c["completeness"] != "all" or c["stratum"] != "all" \
                or c["regime"] == "all" or c["relation"] in ("all", "dose0"):
            continue
        lines.append(f"| {c['rule']} | {c['regime']} | {c['relation']} | {c['dose']} | "
                     f"{c['n_chimeras']} | {c['n_planted']} | {_fmt(c['bp_precision'])} | "
                     f"{_fmt(c['bp_recall'])} | {c['genuine_bp_lost']} | "
                     f"{c['contaminant_bp_left']} | {c['guard_MINORITY_ANCHOR']} | "
                     f"{c['guard_IDENTITY_CONFLICT']} |")
    lines += ["", "Full tables: cells.tsv (with the stratum column), pooled.tsv (every grid "
                  "point; strata as JSON), units.tsv, anchors.tsv; panel_summary.json for "
                  "score_planted --panel-summary.", ""]
    return "\n".join(lines)


def score(panel, *, regimes=REGIMES, out=None, allow_partial=False):
    pn, rd = Panel(panel), run_dir(panel)
    out = guard(out or os.path.join(rd, "score"))
    info = {}
    loaded, missing = load_units(pn, rd, regimes, info=info)
    if not loaded:
        raise SystemExit("no panel evidence to score")
    if missing and not allow_partial:
        raise SystemExit(f"{len(missing)} audit units have no evidence (first: {missing[:3]}); "
                         f"finish `panel_run evidence` or pass --allow-partial")
    cells, pooled = score_units(loaded, regimes=regimes)
    diff = donor_regime_diff(loaded)
    extra = {"gunc_modes": gunc_mode_counts(loaded),
             "gunc_check": gunc_check_summary(rd, loaded),
             "shortfall_mags": len(pn.shortfall()),
             "refused_units": sorted(info.get("refused") or {}),
             "donor_regime_diff": diff}
    C.write_tsv(checked(os.path.join(out, "cells.tsv")), cells, CELL_COLUMNS)
    C.write_tsv(checked(os.path.join(out, "pooled.tsv")), pooled, POOLED_COLUMNS)
    C.write_tsv(checked(os.path.join(out, "units.tsv")), unit_rows(loaded), UNIT_COLUMNS)
    anchors = anchor_table(loaded)
    notes = dict(NOTES, donor_regimes=donor_note(anchors))
    summ = summary_json(pooled, regimes, len(loaded), missing,
                        dict(extra, panel=pn.dir, code=C.code_provenance(), anchors=anchors),
                        notes=notes)
    C.write_tsv(checked(os.path.join(out, "anchors.tsv")), anchors, ANCHOR_COLUMNS)
    C.write_json(checked(os.path.join(out, "panel_summary.json")), summ)
    with C.atomic_open(checked(os.path.join(out, "REPORT.md"))) as fh:
        fh.write(report_md(pn, pooled, cells, loaded, missing, regimes,
                           {k: v for k, v in extra.items() if k != "donor_regime_diff"},
                           notes=notes, diff=diff))
    for r in pooled:
        if r["is_default"] and r["regime"] == "all":
            C.log(f"panel {r['rule']} default: bp-precision {_fmt(r['bp_precision'])}, "
                  f"bp-recall {_fmt(r['bp_recall'])} over {r['n_units']} units", "planted")
    return summ


# --------------------------------------------------------------------------- status
def status(panel, regimes=REGIMES):
    """What is current: step-1 records, GUNC outputs, evidence units (no writes)."""
    pn, rd = Panel(panel), run_dir(panel)
    mags = pn.scored()
    gq = [genome_query(g) for g in pn.genomes()]
    s1 = sum(1 for m in mags if step1_fresh(rd, m, pn.sha(m)))
    s1g = sum(1 for q in gq if os.path.exists(step1_path(rd, q)))
    gu = sum(1 for m in mags if gunc_fresh(rd, m, pn.sha(m)))
    us = units(pn, regimes)
    ev = sum(1 for u in us if os.path.exists(os.path.join(evidence_dir(rd, u["regime"]),
                                                          f"{u['unit']}.json")))
    out = {"mags": len(mags), "shortfall": len(pn.shortfall()), "step1_mags": s1,
           "intact_genomes": len(gq), "step1_genomes": s1g, "gunc": gu, "units": len(us),
           "evidence_files": ev}
    print(json.dumps(out, indent=1))
    return out


# ------------------------------------------------------------------------------- CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("search", help="skani step 1 of the panel MAGs and intact genomes")
    p.add_argument("--panel", required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--chunk", type=int, default=RP.MAX_SEARCH_QUERIES)
    p.add_argument("--batch")
    p.add_argument("--redo", action="store_true")
    p = sub.add_parser("gunc", help="per-MAG GUNC outputs (pooled or direct)")
    p.add_argument("--panel", required=True)
    p.add_argument("--mode", choices=GUNC_MODES, default="pooled")
    p.add_argument("--check", type=int, default=0,
                   help="pooled mode: MAGs also staged directly in the same GUNC call")
    p.add_argument("--max-genomes", type=int, help="direct mode: MAGs per GUNC call")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--redo", action="store_true")
    p = sub.add_parser("refs", help="fetch the reference DNA of every unit's panel (network)")
    p.add_argument("--panel", required=True)
    p.add_argument("--regimes", nargs="+", choices=REGIMES, default=list(REGIMES))
    p.add_argument("--workers", type=int, default=4)
    p = sub.add_parser("evidence", help="panels, alignments and evidence rows per audit unit")
    p.add_argument("--panel", required=True)
    p.add_argument("--regimes", nargs="+", choices=REGIMES, default=list(REGIMES))
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--redo", action="store_true")
    p.add_argument("--no-fetch", action="store_true",
                   help="never fetch reference DNA from BV-BRC (missing genomes are dropped)")
    p.add_argument("--jobs", type=int, default=1,
                   help="alignment groups at a time (each with --threads minimap2 threads)")
    p.add_argument("--allow-missing-gunc", action="store_true")
    p = sub.add_parser("score", help="clean-truth scores and the panel summary")
    p.add_argument("--panel", required=True)
    p.add_argument("--regimes", nargs="+", choices=REGIMES, default=list(REGIMES))
    p.add_argument("--out")
    p.add_argument("--allow-partial", action="store_true")
    p = sub.add_parser("status", help="what is current (no writes)")
    p.add_argument("--panel", required=True)
    a = ap.parse_args(argv)
    if a.cmd != "status":
        guard(a.panel)
    if a.cmd == "search":
        search(a.panel, threads=a.threads, chunk=a.chunk, batch=a.batch, redo=a.redo)
    elif a.cmd == "gunc":
        gunc(a.panel, mode=a.mode, check=a.check, threads=a.threads,
             max_genomes=a.max_genomes, redo=a.redo)
    elif a.cmd == "refs":
        fetch_refs(a.panel, regimes=tuple(a.regimes), workers=a.workers)
    elif a.cmd == "evidence":
        evidence(a.panel, regimes=tuple(a.regimes), threads=a.threads, jobs=a.jobs, redo=a.redo,
                 fetch=not a.no_fetch, allow_missing_gunc=a.allow_missing_gunc)
    elif a.cmd == "score":
        score(a.panel, regimes=tuple(a.regimes), out=a.out, allow_partial=a.allow_partial)
    else:
        status(a.panel)


if __name__ == "__main__":
    main()
