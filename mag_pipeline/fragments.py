"""mag_pipeline.fragments: step 7, own synthetic genomes for long-enough leftover fragments
(DESIGN.md section 8.3).

Pool. The leftover contigs of a run: assembly contigs >= 1 kb that are in no MAG and that step 6
did not credit. "In a MAG" means in a FASTA of <run>/final/bins or of step 6's MAG FASTAs (both
when both exist). Step 6's MAG FASTAs are recruit/bins_gated once recruit-qc's gate is applied
(recruit/qc/gate.json and recruit.gate_state 'applied': the gate reverted each MAG whose
recruited version failed QC to its final FASTA and turned that MAG's RECRUITED rows into
GATE_REVERTED), else recruit/bins (no gate.json: recruit-qc has not run; recorded as
recruit_gate.state 'absent', "gate absent", with every RECRUITED row credited as before the
gate). A gate state that does not describe the current contig table (recruit.gate_state
'legacy', 'stale' or 'incomplete', e.g. a gate.json written before recruit-qc gated the table,
or a table rewritten after the gate) refuses with recruit.StaleGate, whose message names the
remedy (rerun recruit-qc, or the recruit contig stage when recruit-qc would refuse the files too:
recruit.gate_state). A recruit-qc that failed in CheckM2 or GUNC wrote no gate output, so the
gate state is the one it found (before a first gate: 'absent', the ungated basis). With the gate
applied, every RECRUITED row must sit in its MAG's FASTA in bins_gated and no GATE_REVERTED
contig in any MAG FASTA (else ValueError). The pool key holds the MAG directories' stamps and
the table's sha256, so a pool built before the gate (or before another gate decision) refuses
with StaleStage and is built again with --redo-from pool. recruit/bins and bins_gated hold
only step 6's target MAGs (IDENTITY_CONFLICT MAGs are final MAGs but not targets, recruit.py),
so either alone would hand their contigs to step 7.
"Credited" means a recruit/contig_assignments.tsv status RECRUITED or CLUSTER_CREDIT;
GATE_REVERTED (a contig recruited into a MAG that the gate reverted) is not credited and enters
the pool like an unbinned contig, with step6_status GATE_REVERTED (step 8 pools it too). Every row
of that table must resolve to an assembly contig (its name is '<sample>__unbinned|<id>'; '<mag>|<id>'
and a bare '<id>' are accepted) with the same length, else the run stops: a silent miss would give
a credited contig its own genome. recruit/ without contig_assignments.tsv is refused (step 6
incomplete); no recruit/ at all is allowed and recorded (step6_present false). Fragments keep
step 6's names, '<sample>__unbinned|<original contig id>' (DESIGN.md section 2; cluster.py joins
routing.tsv to contig_assignments.tsv by them). The union basis is the one consistent with steps
6 and 8: recruit.py builds step 6's pool from every final MAG (IDENTITY_CONFLICT ones included)
and cluster.py pools step-6 rows plus routing.tsv rows, so an IDENTITY_CONFLICT contig stays in
its final MAG only; recruit/bins alone would route it here and pool it again in step 8.
Reads: routing reads is not implemented (step 7 routes contigs), and by decision reads stay out
of step 7 (DESIGN.md 8.3, 2026-12-03 CST) on the engine ground: L* was measured on single windows
mapped with map-ont, production reads are sr pairs and L* is per engine, so the read path has no
measured floor. A read arm of the length study is queued (validation/length_study/read_arm.py:
2 x 150 sr pairs, same genomes, exclusions and scorer); whether resolved reads get their own
genomes here or are clustered in steps 8-9 is the user's call. reads_gate checks whether a read
(pair) could reach the lowest floor: a 2x151 bp library spans 302 bp, below floors of 2000/5000,
so summary.json records reads.status 'too_short' (reads go to step 8); the full study's E1 floor
is 150 bp, which a pair reaches by length, so the run refuses (NotImplementedError) unless
--skip-reads (the driver, pipeline.py, always passes it), which records reads.status
'eligible_skipped' and a summary warning (the pairs then go to step 8 unrouted). The refusal,
the 'eligible_skipped' reason, the warning and the launcher's refusal cite the decision
(READS_DECISION). `fragments --check` and the launcher's pre-flight apply the same gate before
anything starts.

Floors. min_len per engine from the length study's report (validation/length_study/work/full/
report.json; README there) or from --min-len-e1 / --min-len-e2 (a length, or 'off' to switch an
engine off). The report's floor is its 'deciding' block, deciding.<e1|e2>.l_star (DESIGN.md 8.1,
decision 2026-12-03: the excl_v4 exclusion on the common genome set; the full study gives E1
150 bp and E2 2000 bp), never engines.<e>.primary.l_star (literal exclusion: E2 1000 bp, where
excl_v4 has only 8 paired genomes, not estimable). study_report records both (deciding, and
primary with its common-set L*), and a study floor's detail names the deciding L* with its
variant, view and n genomes and the primary L* beside it. A user floor wins for its engine; an
engine without one takes the deciding L*, and the run refuses when the report is missing, is
not a JSON object (or its meta block is not), is a pilot (meta.pilot), has no 'deciding' block
(a report written before it existed), or when that engine's entry is not under the deciding
rule (STUDY_DECIDING_RULE: excl_v4, common set; e.g. a hand-edited entry naming the primary
variant), reached no L*, has an L* that is not a positive whole length, or does not equal the
report's own engines table (which must hold that variant). With both user floors the report is
only recorded (path, sha256 and what parses): a malformed one cannot stop the run.
floor_source is 'panel_length_study' or 'user' (both engines from one source) or
'e1:<src>,e2:<src>' when they differ. Every routing row (at the end of `reason`:
'floor_source=...; min_len_e1=...; min_len_e2=...'), the synthetic genomes' manifest (_meta and
every entry) and summary.json carry it with the floor values.
Transfer assumption: L* is measured on the 9,997-genome panel and applied against GTDB r226 (E2)
and REFDB (E1), whose reference density differs (DESIGN.md 8.1).

Routing (bands by fragment length L):
  e2     L >= min_len_e2: skani search against GTDB r226 (common.GTDB_SKANI_DB, --qi, one query
         per contig: fragsearch.search_skani); hit accessions -> BV-BRC ids through the r226 map
         with refs.translate_record (the step-1 translation); lineage = the accession's GTDB r226
         names (refs.gtdb_lineage), one namespace per record as in step 1.
  e1     min_len_e1 <= L < min_len_e2: minimap2 -x map-ont -c -N 1000 -p 0.2 (E1_MM_EXTRA; -N 50 before
         2026-12-10, -p 0.5 before 2026-12-11) against REFDB (refdb.map, -I 4G --split-prefix); lineage = refdb.lineage (NCBI, as the
         length study).
  below  shorter, or every engine that could take it is off: left for step 8.
Each searched fragment: fragsearch.to_record + select_fragment with FRAGMENT_KNOBS (--knob
overrides are recorded). Unresolved fragments (n_selected 0) go to step 8 (route 'pool'); there
is no fallback from E2 to E1 (the band is a pre-declared rule, not a retry). A resolved fragment
gets its own synthetic genome; fragments selecting the same reference set share one, keyed
'<sample>__frag.<gid>_<gid>...' over the sorted reference ids ('<sample>__frag.n<k>_<sha1[:16]>'
when longer than KEY_MAX; the sample prefix keeps ids unique across samples, as cluster.py's
'<sample>__cluster.NNNN'). The genome is built from a canonical record (selected sorted by gid;
tier, flags and consensus family of the member with the best identity, then the longest, then
by name) through synth.build -> build_for_asv (fast builder, PATRIC annotation, k/n; never the
--hits path). A resolved fragment whose genome failed to build is routed to the pool, and so is
one whose genome was built from only part of its selected references (build_for_asv calls a
build 'built' once one source genome loads; step 7 records it as status 'partial', with
own_refs = the references it was built from and missing_refs, and builds it again when the run
is resumed).

Outputs under <run>/fragments/ (every stage resumes; changed inputs or settings refuse with
StaleStage unless --redo / --redo-from):
  pool.tsv           every leftover contig (POOL_COLUMNS); pool.fa = the routed fragments
                     (all, or the --max-fragments sample); queries_e1.fa, queries_e2.fa;
                     pool.json (stage key, counts, input stamps, size + sha256 of those files)
  e1/hits.paf.gz     + e1/map.json (minimap2 summary; refdb: the REFDB manifest stamp and
                     targets_digest of the exact target list, taken before mapping; size + sha256
                     of the PAF) + e1/targets.tsv (that target list)
  e2/hits.tsv.gz     + e2/search.json (+ size + sha256 of the TSV)
  selection.json.gz  per-fragment outcome (recomputed from the stored hits on every run; a hits
                     file that is missing or differs from its marker's stamp refuses, never
                     reads as 'no hits')
  synth/             genomes (build_for_asv files) + manifest.json (_meta: provenance, floors,
                     floor_source, knobs, engines incl. the REFDB E1 mapped against and whether
                     it changed since, source digests) + progress.json / progress.jsonl (resume:
                     one fsynced line per key built, folded into progress.json at the start
                     after a crash and at the end)
  routing.tsv        fragment length engine resolved tier n_selected genome_key route reason
                     (route 'own_genome' with its genome_key, or 'pool'; step 8 clusters the
                     'pool' rows and every step-6 contig that has no row here)
  summary.json
Durability: every file the stage resumes from is written to a temporary sibling, fsynced, renamed
into place and its directory fsynced (C.atomic_open renames without fsync: on ext4 a power cut
can leave a renamed file empty). On resume: pool files that differ from pool.json's stamps are
written again from the same inputs (they must come out identical); a genome whose files differ
from the sizes recorded at build time, or do not end like JSON, is built again; a source genome
in the pipeline cache that does not parse (build_genome trusts any existing file) is moved
aside (<gid>.json.corrupt.<time>.<pid>, when last written >= 2 min ago) and fetched again.

Reuse (--reuse-from OLD_RUN, 2026-12-26; taxfold relaying Andrew, 12-26 10:44 PM CST: recompute
only what changes). The hits are always searched again (E1's cost is its index, ~75 s per 4-Gbp
part whatever the number of queries; E2's is loading the database), so reuse covers only the
genomes. A key is linked from OLD_RUN's synth/ instead of built when every check holds: OLD_RUN's
build used the same knobs, VERSION and gene-DNA setting (its progress key is recomputed from its
map.json / search.json keys and the current knobs); the key's canonical record from OLD_RUN's
selection equals the new one; the old entry is a complete build (_entry_problem) whose files
still have the sha256 recorded at build time; every source genome's pfunc_estimator.source_digest
in the genome cache equals the one OLD_RUN recorded and its cache file was not written after the
old genome file; the gene-DNA store is the same and no source's store file is newer than the old
genome file. The key's files (KEY_FILES: genome, provenance, genome_objects and taxonomies copies)
are hard links to OLD_RUN's (same filesystem only: across filesystems the run refuses, it never
copies), and the entry records reused_from with its paths rewritten to this run. The builder
writes in place, so before any build every file of the key that is a hard link or a symbolic
link is unlinked first (whether or not --reuse-from is given): a rebuild never writes into
another run's file. Linked runs share those files: nothing may edit one of them in place.
The code that writes a genome's bytes (BUILD_CODE: synth, gene_seqs, build_synthetic_genomes and
the prFBA modules it imports, and the external converter bvbrc_to_kbase_genome) must also have the
sha256 recorded in OLD_RUN's summary.json code: a linked genome is then what a rebuild would
write. When any differs the run refuses, unless each differing module is named with
--reuse-accept-code NAME; the old and new sha256 of every module, and the accepted ones, go into
the manifest and summary (reuse.code). Found 2026-12-27: the converter changed after the
salterns production build (codiffusion d4a2463 / 849e0c8 / d1d167c, 12-16, rank-based taxonomy,
scientific_name and domain), so production genomes differ from a rebuild in those header fields.

Run: ~/Documents/py_venv/bin/python -m mag_pipeline fragments --run-dir RUN [--min-len-e1 N
--min-len-e2 N] [--threads 4]; full-scale runs through `fragments-launcher` (a systemd-run
unit with the estimates in its header). Resources (measured in the 2026-12-03 pilot, RATES):
E1 = one minimap2 index part at a time (refdb.part_rss_gb: ~29 GB for a 4-Gbp part; index
build ~52 s per Gbp of REFDB, mapping ~1.6 s per Mbp of query per Gbp of target at 4 threads);
E2 = skani against GTDB r226, ~36 GB and ~6 min whatever the number of contigs (E2_NEED_GB).
The memory guard refuses either when FM would drop below 40 GB available. Times are US
Central.
"""
from __future__ import annotations

import collections
import contextlib
import hashlib
import json
import os
import re
import shlex
import shutil
import time
import zlib

from . import common as C
from . import fragsearch as F
from . import recruit as RC
from . import refs as R
from . import runs as RU

import mag_skani_hits as MSH            # noqa: E402 (prFBA root on sys.path via common)
import select_references as SR          # noqa: E402

VERSION = 1
ROUTING_COLUMNS = ("fragment", "length", "engine", "resolved", "tier", "n_selected",
                   "genome_key", "route", "reason")
POOL_COLUMNS = ("fragment", "original_contig", "length", "band", "sampled", "origin",
                "origin_mag", "step6_status")
ROUTES = ("own_genome", "pool")
CREDITED = frozenset({"RECRUITED", "CLUSTER_CREDIT"})
#: Every status of recruit/contig_assignments.tsv (recruit.STATUSES, checked in tests):
#: GATE_REVERTED is set by recruit-qc's gate (recruit.apply_gate), never credited.
STEP6_STATUSES = frozenset({"RECRUITED", "CLUSTER_CREDIT", "AMBIGUOUS", "LOW_IDENTITY",
                            "LOW_COVERAGE", "DECOY", "REMOVED_RETURN_BLOCKED",
                            "COMP_COV_OUTLIER", "UNCLASSIFIED", "GATE_REVERTED"})
GATE_REVERTED = "GATE_REVERTED"
GATE_ABSENT = ("gate absent: no recruit/qc/gate.json (recruit-qc has not run): the ungated "
               "step-6 output, every RECRUITED row credited")
MIN_CONTIG = 1000
BANDS = ("below", "e1", "e2")
STUDY_REPORT = os.path.join(C.PKG, "validation", "length_study", "work", "full", "report.json")
#: The block of the study report that sets the default floors (DESIGN.md 8.1, decision
#: 2026-12-03 CST): deciding.<e> = {'variant', 'view', 'l_star', 'n_genomes'}, the L* under the
#: deciding rule (excl_v4 exclusion on the common genome set; report.py DECIDING). The full study
#: gives E1 150 bp and E2 2000 bp there.
STUDY_DECIDING = "deciding"
#: The deciding rule itself (DESIGN.md 8.1, decision 2026-12-03 CST; equal to the study's
#: report.DECIDING, checked in tests): a deciding.<e> entry under any other variant or view (a
#: hand-edited report, or one written after report.DECIDING changed) never sets a floor.
STUDY_DECIDING_RULE = {"variant": "excl_v4", "view": "common"}
#: The literal-exclusion variant, recorded beside the deciding L* for comparison and never a
#: floor: engines.<e>.primary.l_star is E1 150 and E2 1000 in the full study, but at E2 1000 bp
#: excl_v4 has n = 8 paired genomes (not estimable), so 1000 is not a floor the deciding rule backs.
STUDY_PRIMARY = "primary"
E1_PRESET = "map-ont"
#: E1's minimap2 flags: fragsearch.PRODUCTION_MM_EXTRA with -N 1000 (since 2026-12-10). Andrew, ~12:30 AM CST: "i
#: think the 1000 cap should go to step 7 alignments as well, but perform a pilot test there to be certain". The
#: pilot (analysis/step7_ncap, criterion declared before its output) passed at 1:02 AM CST: on R2A_B_H2O.v2's
#: 34,368 E1 fragments every uncapped fragment kept its outcome, and 2 of the 368 that reached the -N 50 cap changed
#: (one gained resolution, one changed its reference set). The run took 1,245 s and peaked at 28.9 GB, against
#: 1,203 s and 33.3 GB at -N 50. fragsearch.py and the length study keep -N 50 (the floor L* was measured there).
#: -p 0.2 since 2026-12-11 (analysis/lost_mates, Amendment 2, Result 3; Andrew ~10:20 AM CST chose -p 0.2, as the
#: pre-declared rule recommended): on SF2_A_H2O's 61,225 E1 fragments, against a -p 0.01 map, -p 0.5 changed 0.61%
#: of informative outcomes and -p 0.2 0.070% (within the 0.1% bound), for 2x PAF rows at the same time and memory.
E1_P = "0.2"
E1_MM_EXTRA = tuple("1000" if i and F.PRODUCTION_MM_EXTRA[i - 1] == "-N" else
                    E1_P if i and F.PRODUCTION_MM_EXTRA[i - 1] == "-p" else x
                    for i, x in enumerate(F.PRODUCTION_MM_EXTRA))
KEY_TAG = "frag"
KEY_MAX = 160
#: Identity band of the best_hit_unmapped flag (DESIGN.md 3.2): refs.TIE_BAND itself (0.005),
#: so step 1 (refs.translate_record) and step 7 (select_e2) use one value. Bound when this
#: module is imported: select_e2 reads this name, so a later change to refs.TIE_BAND (a test's
#: monkeypatch) does not reach it.
TIE_BAND = R.TIE_BAND
KEEP_FREE_GB = 20              # FM keeps this much memory available (CLAUDE.md; 40 before 2026-12-11)
#: skani 0.3.2 search against GTDB r226: peak RSS 36.05 GB measured (2026-12-03 pilot, 100
#: contigs, 4 threads). With --qi skani loads its marker inverted index (default with --qi or
#: > 100 query files; 22 s loading markers + 317 s "full indexing" on FM at load ~90), then
#: searches in ~1 ms per contig, so memory and time hardly depend on the number of queries.
#: DESIGN.md 10's ~12 GB is step 1's search (mag_skani_hits --ql of <= 100 MAG files: no index;
#: R2A_B_H2O iter0, 28 MAGs: 21 s markers + 13.5 s search), not E2's. `--no-marker-index` would
#: skip the index (untested here: less memory, a slower screen per query).
E2_NEED_GB = 38
STAGES = ("pool", "e1", "e2", "build")
PFUNC_NOTE = ("k/n over the fragment's selected references; E3 not applied (16S-calibrated "
              "gates and decay; needs n >= 2). With n = 1 every feature probability is 1.0.")
TRANSFER_NOTE = ("L* is measured against the 9,997-genome panel and applied against GTDB r226 "
                 "(E2) and REFDB (E1), whose reference density differs (DESIGN.md 8.1)")


class StaleStage(RuntimeError):
    """A stage's stored outputs were made with other inputs or settings."""


def _key(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()[:16]


def frag_dir(run_dir):
    return os.path.join(os.path.abspath(run_dir), "fragments")


def paths(run_dir):
    d = frag_dir(run_dir)
    j = lambda *p: os.path.join(d, *p)        # noqa: E731
    return {"dir": d, "pool_tsv": j("pool.tsv"), "pool_fa": j("pool.fa"),
            "pool_json": j("pool.json"), "q_e1": j("queries_e1.fa"), "q_e2": j("queries_e2.fa"),
            "e1_dir": j("e1"), "e1_paf": j("e1", "hits.paf.gz"), "e1_json": j("e1", "map.json"),
            "e1_targets": j("e1", "targets.tsv"),
            "e2_dir": j("e2"), "e2_tsv": j("e2", "hits.tsv.gz"),
            "e2_json": j("e2", "search.json"), "selection": j("selection.json.gz"),
            "synth": j("synth"), "progress": j("synth", "progress.json"),
            "progress_log": j("synth", "progress.jsonl"),
            "manifest": j("synth", "manifest.json"), "routing": j("routing.tsv"),
            "summary": j("summary.json")}


def _mkdir(path):
    C.check_writable(os.path.join(path, "x"))
    os.makedirs(path, exist_ok=True)


# ------------------------------------------------------------------------ durable writes
def _fsync_file(path):
    fd = os.open(path, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def _fsync_dir(path):
    fd = os.open(path or ".", os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def _durable(write_fn, path, *args, **kw):
    """write_fn(tmp, *args, **kw) (C.write_json / write_tsv / write_fasta: their bytes) into a
    hidden sibling, fsync it, os.replace it onto path and fsync the directory, so a power cut
    leaves the old file or the whole new one. (C.atomic_open renames without fsync: on ext4 a
    new file renamed into place can come back empty after a power cut.)"""
    d, base = os.path.split(os.path.abspath(path))
    stem, gz = (base[:-3], ".gz") if base.endswith(".gz") else (base, "")
    tmp = os.path.join(d, f".{stem}.part{os.getpid()}{gz}")
    C.check_writable(path)
    try:
        out = write_fn(tmp, *args, **kw)
        _fsync_file(tmp)
        os.replace(tmp, path)
    except BaseException:
        with contextlib.suppress(OSError):
            os.remove(tmp)
        raise
    _fsync_dir(d)
    return out


def _stamp(path):
    """{'size', 'sha256'} of a file, None when it is missing."""
    if not os.path.isfile(path):
        return None
    return {"size": os.path.getsize(path), "sha256": C.sha256_file(path)}


# --------------------------------------------------------------------------------- floors
def _user_floor(v, eng):
    if v is None:
        return None
    if isinstance(v, str) and v.strip().lower() in ("off", "none"):
        return "off"
    n = int(v)
    if n <= 0:
        raise ValueError(f"--min-len-{eng} must be a positive length or 'off'")
    return n


def _obj(x):
    """x when it is a JSON object, else {}: a malformed report entry reads as absent."""
    return x if isinstance(x, dict) else {}


def _study_primary(rep):
    """{engine: {'variant', 'l_star', 'common_l_star'}}: the literal-exclusion L* of a study
    report (all genomes, and the common genome set), recorded for comparison only (None where
    the report lacks it or is malformed)."""
    out = {}
    for e in ("e1", "e2"):
        v = _obj(_obj(_obj(_obj(rep).get("engines")).get(e)).get(STUDY_PRIMARY))
        out[e] = {"variant": STUDY_PRIMARY, "l_star": v.get("l_star"),
                  "common_l_star": _obj(v.get("common")).get("l_star")}
    return out


def _deciding_text(d):
    return (f"{d.get('variant')} exclusion, {d.get('view')} genome set, n {d.get('n_genomes')} "
            "genomes")


def _deciding_entry(rep, path, e):
    """The report's deciding.<e> entry. It must follow STUDY_DECIDING_RULE (excl_v4 exclusion,
    common genome set), carry a positive whole L* in bp and equal the report's own engines table
    (engines.<e>.<variant>, its common view), which must hold that entry; raises ValueError
    otherwise (the caller adds the --min-len hint)."""
    dec = rep.get(STUDY_DECIDING)
    if not isinstance(dec, dict):
        raise ValueError(f"{path} has no '{STUDY_DECIDING}' block: the floors come from "
                         f"deciding.<engine>.l_star (DESIGN.md 8.1, decision 2026-12-03: excl_v4 "
                         f"exclusion on the common genome set; engines.<engine>.{STUDY_PRIMARY}"
                         ".l_star is not a floor); rebuild the report with validation/"
                         "length_study/report.py")
    d = dec.get(e)
    if not isinstance(d, dict) or not {"variant", "view", "l_star"} <= set(d):
        raise ValueError(f"{path}: {STUDY_DECIDING}.{e} is missing or lacks variant/view/l_star")
    if {k: d[k] for k in STUDY_DECIDING_RULE} != STUDY_DECIDING_RULE:
        raise ValueError(f"{path}: {STUDY_DECIDING}.{e} is {d['variant']!r} exclusion, "
                         f"{d['view']!r} genome set; a floor comes only from the deciding rule "
                         f"({STUDY_DECIDING_RULE['variant']} exclusion, "
                         f"{STUDY_DECIDING_RULE['view']} genome set: DESIGN.md 8.1, decision "
                         "2026-12-03)")
    ls = d["l_star"]
    if ls is None:
        raise ValueError(f"the length study reached no L* for {e} under its deciding rule "
                         f"({_deciding_text(d)}) in {path}")
    if isinstance(ls, bool) or not isinstance(ls, int) or ls <= 0:
        raise ValueError(f"{path}: {STUDY_DECIDING}.{e}.l_star {ls!r} is not a positive whole "
                         "length in bp")
    v = _obj(_obj(rep.get("engines")).get(e)).get(d["variant"])
    src = (v.get("common") if d["view"] == "common" else v) if isinstance(v, dict) else None
    if not isinstance(src, dict) or "l_star" not in src:
        raise ValueError(f"{path}: the engines table has no engines.{e}.{d['variant']} "
                         f"({d['view']}) l_star to check {STUDY_DECIDING}.{e} against")
    if src["l_star"] != ls:                 # the report's own table must agree with its block
        raise ValueError(f"{path}: {STUDY_DECIDING}.{e}.l_star {ls} disagrees with "
                         f"engines.{e}.{d['variant']} ({d['view']}) l_star {src['l_star']}")
    return d


def resolve_floors(min_len_e1=None, min_len_e2=None, study_report=None):
    """{'e1': {'min_len', 'source', 'detail'}, 'e2': {...}, 'floor_source', 'study_report',
    'transfer_assumption'} (module docstring). min_len None = the engine is off. An engine
    without a user floor takes the report's deciding.<e>.l_star; study_report records the
    deciding block and the literal-exclusion primary L* beside it."""
    user = {"e1": _user_floor(min_len_e1, "e1"), "e2": _user_floor(min_len_e2, "e2")}
    path = os.path.abspath(study_report or STUDY_REPORT)
    info = {"path": path, "exists": os.path.isfile(path), "sha256": None, "pilot": None,
            "rule": (f"{STUDY_DECIDING}.<engine>.l_star under {STUDY_DECIDING_RULE['variant']} "
                     f"exclusion on the {STUDY_DECIDING_RULE['view']} genome set (DESIGN.md 8.1, "
                     "decision 2026-12-03)"),
            STUDY_DECIDING: None, STUDY_PRIMARY: None, "l_star": None, "used_for": []}
    rep, bad = None, None
    if info["exists"]:
        info["sha256"] = C.sha256_file(path)
        try:
            rep = C.read_json(path)
        except ValueError as exc:           # not JSON: matters only to engines without a floor
            rep, bad = {}, f"{path} does not parse as JSON ({exc})"
        if not isinstance(rep, dict):
            rep, bad = {}, f"{path} is not a length-study report (not a JSON object)"
        elif "meta" in rep and not isinstance(rep["meta"], dict):
            bad = (f"{path}: its meta block is not a JSON object, so whether it is a pilot "
                   "report cannot be read")
        info["pilot"] = bool(_obj(rep.get("meta")).get("pilot"))
        dec = rep.get(STUDY_DECIDING)
        if isinstance(dec, dict):           # malformed entries are recorded as None
            info[STUDY_DECIDING] = {e: dec.get(e) if isinstance(dec.get(e), dict) else None
                                    for e in ("e1", "e2")}
            info["l_star"] = {e: _obj(dec.get(e)).get("l_star") for e in ("e1", "e2")}
        info[STUDY_PRIMARY] = _study_primary(rep)
    floors = {}
    for e in ("e1", "e2"):
        if user[e] is not None:
            floors[e] = {"min_len": None if user[e] == "off" else user[e], "source": "user",
                         "detail": f"--min-len-{e} {user[e]}"}
            continue
        if rep is None:
            raise ValueError(f"--min-len-{e} is required: no length-study report at {path}")
        if bad:
            raise ValueError(f"{bad}; give --min-len-{e}")
        if info["pilot"]:
            raise ValueError(f"{path} is a pilot report (meta.pilot): it cannot set the {e} "
                             f"floor; give --min-len-{e}")
        try:
            d = _deciding_entry(rep, path, e)
        except ValueError as exc:
            raise ValueError(f"{exc}; give --min-len-{e}") from None
        p = info[STUDY_PRIMARY][e]
        floors[e] = {"min_len": int(d["l_star"]), "source": "panel_length_study",
                     "detail": (f"{path}: {STUDY_DECIDING}.{e}.l_star = {d['l_star']} "
                                f"({_deciding_text(d)}); for comparison, not a floor: "
                                f"engines.{e}.{STUDY_PRIMARY}.l_star = {p['l_star']} (literal "
                                f"exclusion, all genomes; common set {p['common_l_star']})")}
        info["used_for"].append(e)
    e2 = floors["e2"]["min_len"]
    if e2 is not None and e2 < F.E2_MIN_LEN:
        raise ValueError(f"min_len_e2 {e2} < {F.E2_MIN_LEN}: skani (E2) runs only on fragments "
                         f">= {F.E2_MIN_LEN} bp (DESIGN.md 8.2)")
    srcs = {floors[e]["source"] for e in ("e1", "e2")}
    fs = (srcs.pop() if len(srcs) == 1
          else f"e1:{floors['e1']['source']},e2:{floors['e2']['source']}")
    return {"e1": floors["e1"], "e2": floors["e2"], "floor_source": fs, "study_report": info,
            "transfer_assumption": TRANSFER_NOTE}


def band_of(length, floors):
    e1, e2 = floors["e1"]["min_len"], floors["e2"]["min_len"]
    if e2 is not None and length >= e2:
        return "e2"
    if e1 is not None and length >= e1:
        return "e1"
    return "below"


def floor_tokens(floors):
    """The floor provenance every routing row carries at the end of its reason."""
    def v(e):
        x = floors[e]["min_len"]
        return "off" if x is None else str(x)
    return f"floor_source={floors['floor_source']}; min_len_e1={v('e1')}; min_len_e2={v('e2')}"


# ----------------------------------------------------------------------------------- pool
def _headers(path):
    with C.open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                yield line[1:].split(None, 1)[0] if line[1:].strip() else ""


def _content_stamp(path):
    st = os.stat(path)
    return {"path": os.path.abspath(path), "size": st.st_size, "sha256": C.sha256_file(path)}


def _bins_stamp(d):
    return {"dir": os.path.abspath(d),
            "files": {os.path.basename(f): C.sha256_file(f) for f in C.list_fastas(d)}}


def recruit_gate(rec_dir):
    """recruit-qc's gate over step 6's output rec_dir as the pool records it: recruit.gate_state
    reduced to {'state': 'applied', gate.json's record...} or {'state': 'absent', 'note':
    GATE_ABSENT}; any other state (legacy, stale, incomplete) raises recruit.StaleGate."""
    st = RC.gate_state(rec_dir)
    if not st["ok"]:
        raise RC.StaleGate(f"step 6's recruit-qc gate is {st['state']!r}: {st['reason']}. Step 7 "
                           "builds no pool from a contig table the gate does not describe")
    if st["state"] == "absent":
        return {"state": "absent", "note": GATE_ABSENT}
    return {k: st.get(k) for k in ("state", "gate_json", "created", "accepted", "reverted",
                                   "table_sha256", "pregate_sha256", "n_recruited_pregate",
                                   "n_gate_reverted", "changed_by_mag")}


def pool_inputs(run_dir):
    """The pool's inputs and their stamps (no sequence is read). Step 6's MAG FASTAs are
    recruit/bins_gated when recruit-qc's gate is applied, recruit/bins when it is absent
    (recruit_gate; any other gate state raises recruit.StaleGate; module docstring)."""
    run_dir = os.path.abspath(run_dir)
    run = RU.load_run(run_dir)
    asm = (run.get("inputs") or {}).get("assembly")
    if not asm or not os.path.isfile(asm):
        raise FileNotFoundError(f"run.json inputs.assembly missing or absent: {asm}")
    rec = os.path.join(run_dir, "recruit")
    tsv = os.path.join(rec, "contig_assignments.tsv")
    if os.path.isdir(rec) and not os.path.isfile(tsv):
        raise FileNotFoundError(f"{rec} exists but has no contig_assignments.tsv: step 6 is "
                                "incomplete (finish it, or remove recruit/ to route without it)")
    gate = recruit_gate(rec) if os.path.isfile(tsv) else None
    step6_bins = os.path.join(rec, "bins_gated" if gate and gate["state"] == "applied"
                              else "bins")
    bins = [d for d in (os.path.join(run_dir, "final", "bins"), step6_bins)
            if os.path.isdir(d)]
    if not bins:
        raise FileNotFoundError(f"no {run_dir}/final/bins (nor recruit/bins): finish refine "
                                "(steps 4-5) first")
    st = os.stat(asm)
    return {"run_dir": run_dir, "sample": run["sample"], "assembly": asm,
            "assembly_stamp": {"path": asm, "size": st.st_size, "mtime_ns": st.st_mtime_ns},
            "bins": bins, "pool_basis": "+".join(os.path.relpath(d, run_dir) for d in bins),
            "bins_stamp": [_bins_stamp(d) for d in bins],
            "step6_tsv": tsv if os.path.isfile(tsv) else None,
            "step6_stamp": _content_stamp(tsv) if os.path.isfile(tsv) else None,
            "recruit_gate": gate,
            "iter0_membership": os.path.join(RU.iter_dir(run_dir, 0), "membership.tsv")}


def _resolve_original(name, sample, mags, asm_names):
    """Original contig id of a step-6 contig name, or None."""
    if name in asm_names:
        return name
    if C.SEP in name:
        prefix, rest = name.split(C.SEP, 1)
        if (prefix == C.mag_id(sample, C.UNBINNED) or prefix in mags) and rest in asm_names:
            return rest
    return None


def build_pool(inp, floors):
    """(rows, {fragment: sequence}, info): every leftover contig as a pool.tsv row (all
    sampled) and its sequence (module docstring)."""
    sample = inp["sample"]
    binned, mags = {}, set()
    for d in inp["bins"]:
        for f in C.list_fastas(d):
            mag = C.fasta_stem(f)
            mags.add(mag)
            for name in _headers(f):
                binned.setdefault(C.split_contig_name(name)[1], mag)
    lengths, seqs = {}, {}
    for name, _, seq in C.read_fasta(inp["assembly"]):
        if name in lengths:
            raise ValueError(f"{inp['assembly']}: duplicate contig {name}")
        lengths[name] = len(seq)
        if len(seq) >= MIN_CONTIG and name not in binned:
            seqs[name] = seq
    asm_names = set(lengths)
    not_in_asm = sorted(set(binned) - asm_names)
    gate = inp.get("recruit_gate")
    gated = bool(gate) and gate.get("state") == "applied"
    step6, unresolved, len_mismatch, step6_binned = {}, [], [], 0
    gate_binned, rec_not_binned, n_gate_reverted = [], [], 0
    if inp["step6_tsv"]:
        for r in C.read_tsv(inp["step6_tsv"]):
            st = (r.get("status") or "").strip()
            if st not in STEP6_STATUSES:
                raise ValueError(f"{inp['step6_tsv']}: unknown step-6 status {st!r} for "
                                 f"{r.get('contig')}")
            orig = _resolve_original(r["contig"], sample, mags, asm_names)
            if orig is None:
                unresolved.append(r["contig"])
                continue
            if (r.get("length") or "").strip() and int(float(r["length"])) != lengths[orig]:
                len_mismatch.append(r["contig"])
            if orig in binned:
                step6_binned += 1
            if st == GATE_REVERTED:
                n_gate_reverted += 1
                if orig in binned:
                    gate_binned.append(r["contig"])
            elif gated and st == "RECRUITED" and binned.get(orig) != (r.get("mag") or "").strip():
                rec_not_binned.append(r["contig"])
            prev = step6.get(orig)
            if prev is None or (st in CREDITED and prev not in CREDITED):
                step6[orig] = st
        if unresolved or len_mismatch:
            raise ValueError(f"{inp['step6_tsv']}: {len(unresolved)} contigs do not resolve to "
                             f"an assembly contig (e.g. {unresolved[:3]}) and {len(len_mismatch)}"
                             f" disagree on length (e.g. {len_mismatch[:3]})")
        if n_gate_reverted and not gated:
            raise RC.StaleGate(f"{inp['step6_tsv']} holds {n_gate_reverted} {GATE_REVERTED} rows "
                               "but the pool's inputs record no applied recruit-qc gate: rerun "
                               "recruit-qc")
        if gate_binned or rec_not_binned:
            raise ValueError(
                f"{inp['step6_tsv']} and {inp['pool_basis']} disagree under recruit-qc's gate: "
                f"{len(gate_binned)} {GATE_REVERTED} contigs are in a MAG FASTA (e.g. "
                f"{gate_binned[:3]}) and {len(rec_not_binned)} RECRUITED contigs are not in "
                f"their MAG's FASTA (e.g. {rec_not_binned[:3]}); rerun recruit-qc")
    iter0 = {}
    if os.path.isfile(inp["iter0_membership"]):
        for r in C.read_tsv(inp["iter0_membership"]):
            iter0[r["original_contig"]] = r["mag"]
    ub = C.mag_id(sample, C.UNBINNED)
    rows, credited = [], collections.Counter()
    for orig in sorted(seqs):
        st = step6.get(orig)
        if st in CREDITED:
            credited[st] += 1
            continue
        L = lengths[orig]
        om = iter0.get(orig)
        rows.append({"fragment": C.contig_name(ub, orig), "original_contig": orig, "length": L,
                     "band": band_of(L, floors), "sampled": True,
                     "origin": "removed_by_refine" if om else "unbinned", "origin_mag": om,
                     "step6_status": st})
    seq_out = {r["fragment"]: seqs[r["original_contig"]] for r in rows}
    n_missing6 = sum(1 for r in rows if r["step6_status"] is None) if inp["step6_tsv"] else None
    info = {"sample": sample, "pool_basis": inp["pool_basis"],
            "step6_present": bool(inp["step6_tsv"]), "recruit_gate": gate,
            "n_gate_reverted_step6": n_gate_reverted if inp["step6_tsv"] else None,
            "n_mags": len(mags),
            "n_assembly_contigs": len(lengths),
            "n_assembly_ge_1kb": sum(1 for v in lengths.values() if v >= MIN_CONTIG),
            "n_binned": len(binned), "n_binned_not_in_assembly": len(not_in_asm),
            "n_step6_rows_binned": step6_binned,
            "n_credited_step6": dict(credited), "n_pool": len(rows),
            "bp_pool": sum(r["length"] for r in rows),
            "n_pool_not_in_step6": n_missing6,
            "pool_bands": dict(collections.Counter(r["band"] for r in rows)),
            "pool_by_origin": dict(collections.Counter(r["origin"] for r in rows)),
            "pool_step6_status": dict(collections.Counter(r["step6_status"] or "none"
                                                          for r in rows))}
    if not inp["step6_tsv"]:
        C.log("no recruit/contig_assignments.tsv: the pool ignores step 6", "fragments")
    elif gated:
        C.log(f"recruit-qc gate applied (gate.json {gate.get('created')}; reverted "
              f"{len(gate.get('reverted') or [])} MAGs): MAG basis {inp['pool_basis']}; "
              f"{n_gate_reverted} {GATE_REVERTED} step-6 rows, "
              f"{sum(1 for r in rows if r['step6_status'] == GATE_REVERTED)} of them in the pool",
              "fragments")
    else:
        C.log(f"{GATE_ABSENT} (MAG basis {inp['pool_basis']})", "fragments")
    if not_in_asm:
        C.log(f"{len(not_in_asm)} binned contigs are not in the assembly (e.g. {not_in_asm[:3]})",
              "fragments")
    if n_missing6:
        C.log(f"{n_missing6} leftover contigs have no step-6 row (step 8 pools them from "
              "routing.tsv as step-7-only rows)", "fragments")
    return rows, seq_out, info


def stratified_sample(rows, n):
    """Mark at most n rows sampled, split evenly over the bands that have rows (a band's unused
    quota moves to the others), CRC32-ordered within a band (deterministic). Returns
    {band: [population, sampled]}."""
    by = {b: sorted((r for r in rows if r["band"] == b),
                    key=lambda r: (zlib.crc32(r["fragment"].encode()), r["fragment"]))
          for b in BANDS}
    quota = {b: 0 for b in BANDS}
    active = [b for b in BANDS if by[b]]
    left = int(n)
    while left > 0 and active:
        share = max(1, left // len(active))
        nxt = []
        for b in active:
            take = min(share, len(by[b]) - quota[b], left)
            quota[b] += take
            left -= take
            if quota[b] < len(by[b]):
                nxt.append(b)
            if left <= 0:
                break
        active = nxt
    keep = {r["fragment"] for b in BANDS for r in by[b][:quota[b]]}
    for r in rows:
        r["sampled"] = r["fragment"] in keep
    return {b: [len(by[b]), quota[b]] for b in BANDS}


# --------------------------------------------------------------------------------- reads
def _sample_read_len(path, n=2000):
    mx, k = 0, 0
    with C.open_text(path) as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                mx = max(mx, len(line.strip()))
                k += 1
                if k >= n:
                    break
    return mx, k


READS_STATUS = ("no_floor", "no_reads", "too_short", "eligible_skipped")
#: The dated decision the reads gate cites (DESIGN.md 8.3).
READS_DECISION = ("DESIGN.md 8.3, decisions 2026-12-03 CST: reads stay out of step 7. The "
                  "first ground was the engine (L* was measured on single windows mapped with "
                  "map-ont, production reads are sr pairs); the length study's read arm (2 x 150 "
                  "sr pairs, validation/length_study/read_arm.py, 8:36 PM CST) then found "
                  "resolved pairs non-inferior to V4 (excl_v4: +0.038 [+0.015, +0.060], 333 "
                  "genomes), so that ground has fallen away. They stay out because routing read "
                  "pairs is not implemented and would change the step-8 pool that the cluster "
                  "rule tuning and validation use; whether resolved reads get per-reference-set "
                  "genomes (step 7) or are clustered (steps 8-9) is the user's call")


def reads_gate(run, floors, skip_reads=False):
    """Whether unbinned reads could join the pool: only if a read (pair) could reach the lowest
    active floor (a pair counts as len(mate1) + len(mate2), as cluster.py treats it). Routing
    reads is not implemented, and by decision (READS_DECISION: DESIGN.md 8.3, 2026-12-03) reads
    stay out of step 7 on the engine ground until the length study's read arm has measured the
    sr read path, so a library that could reach the floor raises NotImplementedError unless
    skip_reads (the driver always passes it). Returns a record whose 'status' is one of
    READS_STATUS: 'too_short' (no read can reach the floor) is kept apart from
    'eligible_skipped' (reads could reach it by length, but --skip-reads sent them to step 8
    unrouted). Both messages cite the decision."""
    active = [floors[e]["min_len"] for e in ("e1", "e2") if floors[e]["min_len"] is not None]
    inp = run.get("inputs") or {}
    plat = inp.get("read_platform")
    out = {"considered": False, "status": None, "read_platform": plat, "max_read_len": None,
           "max_fragment_len": None, "lowest_floor": min(active) if active else None,
           "routing_reads_implemented": False}
    if not active:
        out["status"] = "no_floor"
        out["reason"] = "no active floor (both engines off): nothing is routed"
        return out
    low = min(active)
    lens, how = [], []
    m = re.search(r"(\d+)$", plat or "")
    if m:
        lens.append(int(m.group(1)))
        how.append(f"read_platform {plat}")
    for key in ("reads1", "reads2"):
        p = inp.get(key)
        if p and os.path.isfile(p):
            mx, k = _sample_read_len(p)
            if k:
                lens.append(mx)
                how.append(f"max of the first {k} reads of {os.path.basename(p)}: {mx}")
    if not lens:
        out["status"] = "no_reads"
        out["reason"] = "no reads in run.json inputs"
        return out
    mx = max(lens)
    paired = bool(inp.get("reads2")) or "pe" in (plat or "").lower()
    frag = 2 * mx if paired else mx
    out.update(max_read_len=mx, max_fragment_len=frag, paired=paired)
    unit = "read pair" if paired else "read"
    if frag < low:
        out["status"] = "too_short"
        out["reason"] = (f"a {unit} spans at most {frag} bp of sequence ({'; '.join(how)}) < the "
                         f"lowest floor {low} bp: no read can reach L*; unbinned reads go to "
                         "step 8")
        return out
    if skip_reads:
        out["status"] = "eligible_skipped"
        out["reason"] = (f"a {unit} spans up to {frag} bp >= the lowest floor {low} bp, so by "
                         "length reads could be routed, but routing reads is not implemented and "
                         "--skip-reads was given: the unbinned reads go to step 8 unrouted ("
                         f"{READS_DECISION})")
        return out
    raise NotImplementedError(
        f"a {unit} spans up to {frag} bp >= the lowest floor {low} bp: by length reads could "
        "reach L*, but routing reads as fragments is not implemented (step 7 routes contigs; "
        f"{READS_DECISION}); rerun with --skip-reads to route contigs only (recorded as "
        "reads.status 'eligible_skipped'; the reads go to step 8 unrouted)")


# ------------------------------------------------------------------------- stage markers
def _check_marker(path, key, stage):
    """True when the stage is done with this key; raise StaleStage on another key or an
    unreadable marker."""
    if not os.path.isfile(path):
        return False
    try:
        d = C.read_json(path)
    except ValueError as exc:
        raise StaleStage(f"stage {stage}: {path} is unreadable ({exc}; cut short by a crash?): "
                         f"rerun with --redo-from {stage}") from exc
    if d.get("key") != key:
        raise StaleStage(f"stage {stage}: {path} was made with other inputs or settings "
                         f"(key {d.get('key')} != {key}); rerun with --redo-from {stage} "
                         "(or --redo)")
    return True


def redo(run_dir, stage):
    """Delete the outputs of `stage` (pool = everything) so it and what depends on it rerun.
    e1/e2 do not invalidate each other; selection and routing are always recomputed."""
    P = paths(run_dir)
    if stage not in STAGES:
        raise ValueError(f"--redo-from takes one of {STAGES}")
    target = {"pool": P["dir"], "e1": P["e1_dir"], "e2": P["e2_dir"], "build": P["synth"]}[stage]
    for t in ([target, P["synth"]] if stage in ("e1", "e2") else [target]):
        if os.path.isdir(t):                   # the genomes depend on the hits
            C.check_writable(os.path.join(t, "x"))
            shutil.rmtree(t)
            C.log(f"removed {t}", "fragments")


def _mem_available_gb():
    with open("/proc/meminfo") as fh:
        for line in fh:
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) / 1048576
    return float("inf")


def guard_memory(need_gb, what, keep_free_gb=KEEP_FREE_GB):
    avail = _mem_available_gb()
    if avail < need_gb + keep_free_gb:
        raise RuntimeError(f"{what}: only {avail:.0f} GB available; needs ~{need_gb:.1f} GB and "
                           f"{keep_free_gb} GB must stay free")
    C.log(f"{what}: {avail:.0f} GB available (need ~{need_gb:.1f}, keep {keep_free_gb})",
          "fragments")
    return round(avail, 1)


def _check_hits(P, stage, n_frags):
    """Before selection: the band's search is recorded (marker), so its hits file must exist
    with the size and sha256 the marker recorded (markers written by the earlier version of
    this module hold no stamp: existence only). A missing or changed file raises StaleStage instead of
    turning every fragment of the band into 'no hit' and its own-genome routes into pool
    routes."""
    if not n_frags:
        return None
    marker, hits = ((P["e1_json"], P["e1_paf"]) if stage == "e1" else
                    (P["e2_json"], P["e2_tsv"]))
    rec = C.read_json(marker)
    if rec.get("skipped"):
        raise StaleStage(f"stage {stage}: {marker} records no search ({rec['skipped']}) but the "
                         f"pool has {n_frags} {stage} fragments; rerun with --redo-from {stage}")
    if not os.path.isfile(hits):
        raise StaleStage(f"stage {stage}: {hits} is missing although {marker} records the "
                         f"search of {rec.get('n_queries')} fragments; rerun with --redo-from "
                         f"{stage}")
    want = rec.get("hits")
    if want and (os.path.getsize(hits) != want["size"] or C.sha256_file(hits) != want["sha256"]):
        raise StaleStage(f"stage {stage}: {hits} changed since the search ({marker} records "
                         f"{want['size']} bytes, sha256 {want['sha256'][:12]}...); rerun with "
                         f"--redo-from {stage}")
    return rec


# ------------------------------------------------------------------------------- search
def _gtdb_acc(ref_file):
    return MSH.ref_id(ref_file, "gtdb")


def translate_skani(frag_hits, amap):
    """{GTDB accession: hit} of one fragment -> ({BV-BRC gid: hit}, info) through the r226 map
    with refs.translate_record (the step-1 translation). Two accessions on one gid keep the
    higher-scoring hit (counted; the r226 map is 1:1 in that direction, so this should not
    happen)."""
    pseudo = {"top20": [dict(h, genome_id=acc, organism=None)
                        for acc, h in sorted(frag_hits.items())], "best_identity": None}
    t = R.translate_record(pseudo, amap)
    out, coll = {}, 0
    for h in t["top20"]:
        g = h["genome_id"]
        hit = {k: h[k] for k in ("aligned_len", "identity", "score", "matches", "n_blocks", "ani",
                                 "af_query", "af_ref") if k in h}
        hit["gtdb_accession"] = h["gtdb_accession"]
        if g in out:
            coll += 1
            if hit["score"] <= out[g]["score"]:
                continue
        out[g] = hit
    return out, {"n_accessions": len(frag_hits), "n_mapped": len(t["top20"]),
                 "unmapped": [{"gtdb_accession": u["gtdb_accession"], "identity": u["identity"],
                               # refs writes match_type (2026-12-03); records written before
                               # carry the same value under its former name, reason
                               "match_type": u.get("match_type", u.get("reason"))}
                              for u in t["unmapped_hits"]],
                 "gid_collisions": coll}


def _gtdb_lineage_fn(hits):
    lin = {}
    for g, h in hits.items():
        x = R.gtdb_lineage(h["gtdb_accession"]) or {}
        lin[g] = {"Family": x.get("family") or None, "Genus": x.get("genus") or None,
                  "Species": x.get("species") or None}
    return lin.get


def _cov(h, L):
    return min(h["aligned_len"] / L, 1.0)


#: Outcome codes of a searched fragment (selection.json 'code'; routing.tsv reason
#: '<engine>_<code>: <detail>' unless a resolved fragment's genome did not build; summary.json
#: routing.outcomes '<engine>:<code>').
OUTCOME_CODES = ("resolved", "no_hit", "hits_unmapped", "low_coverage", "low_identity", "abstain")


def _classify(eng, rec, sel, knobs, extra=None):
    """(code, detail) of one fragment's outcome, read off the selection's own verdict: resolved
    (n_selected > 0); hits_unmapped (E2: GTDB hits, none with a BV-BRC id) or no_hit (no hit at
    all); low_coverage (no hit covers cov_min, coverage rounded to 4 decimals as the gate does);
    low_identity (the selection abstained on identity: flag abstain_below_family, the identity
    it judged < t_family, or abstain_reliability with every judged covering hit < family_floor);
    abstain (any other abstention, detail = its flags). With tie_on 'score' the judged identity
    is that of the best-scoring covering hit(s) (select_fragment's tie set), which can be below
    t_family while a lower-scoring covering hit is above it: such a fragment is low_identity
    (earlier code called it 'abstain' because it compared the record's best covering identity)."""
    cov_min = knobs["cov_min"]
    L = rec["asv_len"]
    if sel["n_selected"]:
        return "resolved", (f"{sel['tier']}, {sel['n_selected']} ref(s), identity "
                            f"{sel['best_identity']:.4f}")
    if not rec["top20"]:
        if extra and extra.get("n_accessions"):
            return "hits_unmapped", (f"{extra['n_accessions']} GTDB hit(s), none with a BV-BRC "
                                     "id in the r226 map")
        return "no_hit", "no alignment" if eng == "e1" else "no skani row"
    bc = max(round(_cov(h, L), 4) for h in rec["top20"])
    bi = F.best_identity(rec, cov_min)
    if bi is None:
        return "low_coverage", f"no hit covers >= {cov_min} of the fragment (best {bc:.4f})"
    flags = list(sel.get("flags") or [])
    judged = sel.get("best_identity")
    what = ("best-scoring covering hit(s)" if knobs.get("tie_on", "identity") == "score"
            else "best covering hit")
    also = f"; best covering identity {bi:.4f} at a lower score" if judged != bi else ""
    if "abstain_below_family" in flags:
        return "low_identity", (f"identity {judged:.4f} of the {what} < t_family "
                                f"{knobs['t_family']}{also}")
    if "abstain_reliability" in flags:
        return "low_identity", (f"identity {judged:.4f} of the {what} < family_floor "
                                f"{knobs.get('family_floor')}{also}")
    return "abstain", ",".join(flags) or "abstained"


def _summarize(eng, rec, sel, knobs, extra=None):
    """One fragment's selection.json entry. best_identity is the record's best covering
    identity (any score); judged_identity is the identity the selection's tier was judged on
    (the best-scoring covering hits under tie_on 'score'; None without a covering hit)."""
    code, detail = _classify(eng, rec, sel, knobs, extra)
    L = rec["asv_len"]
    bi = F.best_identity(rec, knobs["cov_min"])
    out = {"engine": eng, "length": L, "n_hits": len(rec["top20"]),
           "best_identity": bi,
           "judged_identity": sel.get("best_identity") if bi is not None else None,
           "best_coverage": (round(max(_cov(h, L) for h in rec["top20"]), 4)
                             if rec["top20"] else None),
           "tier": sel["tier"], "n_selected": sel["n_selected"],
           "selected": F.selected_gids(sel),
           "selected_full": [{k: s.get(k) for k in ("genome_id", "taxon_id", "organism",
                                                    "identity", "family", "genus", "species",
                                                    "role", "equivalent_genomes")}
                             for s in sel.get("selected") or []],
           "flags": list(sel.get("flags") or []), "consensus_family": sel.get("consensus_family"),
           "code": code, "detail": detail,
           "top": [{"genome_id": h["genome_id"], "identity": h["identity"],
                    "coverage": round(_cov(h, L), 4), "organism": h["organism"]}
                   for h in rec["top20"][:5]]}
    if extra:
        out.update(extra)
    return out


def select_e1(paf, frags, knobs, lineage_fn=None):
    """{fragment: outcome} for the E1 band from a stored PAF (no remapping). A missing PAF is
    an error, never 'no hits' (map_fragments writes one, possibly empty, on every success)."""
    if not os.path.isfile(paf):
        raise FileNotFoundError(f"{paf}: no E1 hits file (rerun with --redo-from e1)")
    hits = F.parse_paf(paf)
    extra_q = set(hits) - set(frags)
    if extra_q:
        raise ValueError(f"{paf}: {len(extra_q)} queries are not E1 fragments (e.g. "
                         f"{sorted(extra_q)[:3]})")
    if lineage_fn is None:
        from . import refdb as RD
        RD.ensure_lineages({g for h in hits.values() for g in h["hits"]})
        lineage_fn = RD.lineage
    out = {}
    for f in sorted(frags):
        L = frags[f]
        h = hits.get(f)
        if h is not None and h["length"] != L:
            raise ValueError(f"{paf}: {f} has length {h['length']} in the PAF, {L} in the pool")
        rec = F.to_record(f, L, h["hits"] if h else {}, lineage_fn, cov_min=knobs["cov_min"])
        sel = F.select_fragment(rec, knobs)
        out[f] = _summarize("e1", rec, sel, knobs, {"lineage_system": "ncbi"})
    return out


def select_e2(tsv, frags, knobs, amap=None):
    """{fragment: outcome} for the E2 band from a stored skani TSV (GTDB r226 accessions). A
    missing TSV is an error, never 'no hits' (search_skani writes one on every success)."""
    if not os.path.isfile(tsv):
        raise FileNotFoundError(f"{tsv}: no E2 hits file (rerun with --redo-from e2)")
    rows = F.parse_skani(tsv, frags, genome_of=_gtdb_acc)
    extra_q = set(rows) - set(frags)
    if extra_q:
        raise ValueError(f"{tsv}: {len(extra_q)} queries are not E2 fragments")
    amap = amap if amap is not None else (R.acc_map() if rows else {})
    out = {}
    for f in sorted(frags):
        L = frags[f]
        raw = (rows.get(f) or {}).get("hits") or {}
        if raw:
            gh, tinfo = translate_skani(raw, amap)
        else:
            gh, tinfo = {}, {"n_accessions": 0, "n_mapped": 0, "unmapped": [],
                             "gid_collisions": 0}
        rec = F.to_record(f, L, gh, _gtdb_lineage_fn(gh), cov_min=knobs["cov_min"])
        sel = F.select_fragment(rec, knobs)
        bi_all = F.best_identity(raw, knobs["cov_min"], length=L) if raw else None
        bi_kept = F.best_identity(gh, knobs["cov_min"], length=L) if gh else None
        # as refs.translate_record: identities carry 4 decimals, so a gap of exactly TIE_BAND
        # is a tie (rounding removes the float error of the subtraction)
        tinfo["best_hit_unmapped"] = bool(bi_all is not None and (
            bi_kept is None or round(bi_all - bi_kept, 6) > TIE_BAND))
        tinfo["lineage_system"] = "gtdb_r226"
        tinfo["n_unmapped"] = len(tinfo["unmapped"])
        tinfo["unmapped"] = tinfo["unmapped"][:10]
        out[f] = _summarize("e2", rec, sel, knobs, tinfo)
    return out


# -------------------------------------------------------------------------------- genomes
def genome_key(sample, gids):
    """'<sample>__frag.<gid>_<gid>...' over the sorted reference ids; the hash form
    '<sample>__frag.n<k>_<sha1[:16]>' when longer than KEY_MAX characters."""
    ids = sorted({str(g) for g in gids})
    if not ids:
        raise ValueError("a genome key needs at least one reference")
    bad = [g for g in ids if not R.NUMERIC_GID.match(g)]
    if bad:
        raise ValueError(f"not BV-BRC genome ids: {bad[:3]}")
    key = C.mag_id(sample, f"{KEY_TAG}." + "_".join(ids))
    if len(key) > KEY_MAX:
        h = hashlib.sha1("\n".join(ids).encode()).hexdigest()[:16]
        key = C.mag_id(sample, f"{KEY_TAG}.n{len(ids)}_{h}")
    return key


def group_by_key(sel, sample):
    """{genome_key: [fragments]} over the resolved fragments."""
    groups = collections.defaultdict(list)
    for f in sorted(sel):
        s = sel[f]
        if s["n_selected"]:
            groups[genome_key(sample, s["selected"])].append(f)
    return dict(groups)


def _representative(members, sel):
    return sorted(members, key=lambda f: (-(sel[f]["best_identity"] or 0.0),
                                          -sel[f]["length"], f))[0]


def canonical_record(members, sel):
    """The selection record a shared genome is built from. Every member selected the same
    references; selected is sorted by gid (build_for_asv builds the sources in that order),
    each entry taken from the member that aligned best to that reference, with the union of the
    members' equivalent genomes; tier, flags and consensus family from the representative
    member (best identity, then length, then name)."""
    rep = _representative(members, sel)
    ids = sorted({g for f in members for g in sel[f]["selected"]})
    best, eq = {}, collections.defaultdict(dict)
    for f in sorted(members):
        for s in sel[f]["selected_full"]:
            g = str(s["genome_id"])
            if g not in best or (s.get("identity") or 0) > (best[g].get("identity") or 0):
                best[g] = s
            for e in s.get("equivalent_genomes") or []:
                eid = str(e.get("genome_id") if isinstance(e, dict) else e)
                eq[g].setdefault(eid, e)
    selected = []
    for g in ids:
        s = dict(best[g])
        s["genome_id"] = g
        s["equivalent_genomes"] = [eq[g][k] for k in sorted(eq[g])]
        selected.append(s)
    r = sel[rep]
    return {"asv_len": r["length"], "best_identity": r["best_identity"], "tier": r["tier"],
            "flags": sorted(set(r["flags"])), "consensus_family": r["consensus_family"],
            "n_selected": len(selected), "selected": selected, "representative": rep}


#: a genome-cache file that does not parse is moved aside only when it was last written at
#: least this long ago (a concurrent writer finishes a few-MB json.dump within a second)
QUARANTINE_MIN_AGE_S = 120
BUILT, PARTIAL = "built", "partial"


def _ends_like_json(path):
    with open(path, "rb") as fh:
        fh.seek(0, os.SEEK_END)
        n = fh.tell()
        fh.seek(max(0, n - 64))
        return fh.read().rstrip().endswith((b"}", b"]"))


def _output_files(synth, key, e):
    """{role: path under synth/} of a build's files that exist (build_for_asv writes the
    genome, its provenance and the converter's genome_objects copy)."""
    rels = {"genome": e.get("genome_file"), "provenance": e.get("provenance_file"),
            "genome_object": os.path.join("genome_objects", f"{key}.json")}
    return {r: p for r, p in rels.items() if p and os.path.isfile(os.path.join(synth, p))}


def _stamp_outputs(synth, key, e):
    """fsync a build's files and their directories; {role: {'path', 'size', 'sha256'}}."""
    out, dirs = {}, set()
    for role, rel in _output_files(synth, key, e).items():
        p = os.path.join(synth, rel)
        _fsync_file(p)
        dirs.add(os.path.dirname(p))
        out[role] = {"path": rel, **_stamp(p)}
    for d in sorted(dirs):
        _fsync_dir(d)
    return out


def _outputs_problem(synth, e):
    """'' when a built entry's files look whole: each recorded file exists with its recorded
    size and ends like JSON. An entry from before the stamps (no 'files'): its genome file
    must parse."""
    files = e.get("files")
    if not files:
        p = os.path.join(synth, e.get("genome_file") or "-")
        if not os.path.isfile(p):
            return "genome file missing"
        try:
            with open(p, "rb") as fh:
                json.load(fh)
        except ValueError:
            return "genome file does not parse"
        return ""
    for role, st in sorted(files.items()):
        p = os.path.join(synth, st["path"])
        if not os.path.isfile(p):
            return f"{role} file missing"
        if os.path.getsize(p) != st["size"]:
            return f"{role} file has {os.path.getsize(p)} bytes, {st['size']} recorded"
        if not _ends_like_json(p):
            return f"{role} file is cut short"
    return ""


def _built_gids(e):
    return [str(g) for g in (e or {}).get("genomes") or []]


def _entry_problem(synth, e, want):
    """'' when entry e is a complete, intact build of exactly the references `want`."""
    if not e:
        return "not built yet"
    if e.get("status") != BUILT:
        return f"status {e.get('status')}"
    if sorted(_built_gids(e)) != sorted(want):
        return f"built from {sorted(_built_gids(e))}, selected {sorted(want)}"
    gd = e.get("gene_dna") or {}
    if gd.get("missing_sources") and gd.get("store") and \
            any(os.path.exists(os.path.join(gd["store"], f"{g}.json.gz"))
                for g in gd["missing_sources"]):
        return f"gene DNA of {gd['missing_sources']} is in the store now"
    return _outputs_problem(synth, e)


#: the files one key's build writes under synth/ (build_for_asv runs with cwd == synth: the genome
#: and its provenance, named by the entry, and the converter's genome_objects and taxonomies
#: copies); _output_files stamps the first three
KEY_FILES = ("{genome_file}", "{provenance_file}", "genome_objects/{key}.json",
             "taxonomies/{key}.json")


def _key_files(key, e):
    """KEY_FILES of one key as paths relative to synth/ (the entry's names when it has them)."""
    e = e or {}
    vals = {"key": key, "genome_file": e.get("genome_file") or f"{key}.json",
            "provenance_file": e.get("provenance_file") or os.path.join("provenance",
                                                                        f"{key}.json")}
    return list(dict.fromkeys(os.path.normpath(t.format(**vals)) for t in KEY_FILES))


def _unlink_shared(synth, key, e):
    """Unlink every file of the key that is a hard link (st_nlink > 1) or a symbolic link, so the
    builder, which writes in place, makes new files instead of writing into another run's
    (module docstring, Reuse). Returns the paths unlinked."""
    out = []
    for rel in _key_files(key, e):
        p = os.path.join(synth, rel)
        if os.path.islink(p) or (os.path.isfile(p) and os.stat(p).st_nlink > 1):
            C.check_writable(p)
            os.unlink(p)
            out.append(rel)
    if out:
        for d in sorted({os.path.dirname(os.path.join(synth, r)) for r in out}):
            _fsync_dir(d)
        C.log(f"{key}: unlinked {len(out)} shared file(s) before building", "fragments")
    return out


def _source_digest(gid):
    """pfunc_estimator.source_digest of the genome cache's dict for gid as build_for_asv loads
    it (build_synthetic_genomes.load_source_genome); None when the cache has no file."""
    import build_synthetic_genomes as BSG
    import pfunc_estimator as PE
    p = os.path.join(C.GENOME_CACHE, f"{gid}.json")
    if not os.path.isfile(p):
        return None
    return PE.source_digest(BSG.load_source_genome(p))


#: the code that writes a step-7 genome's bytes: the driver (synth), the gene-DNA store
#: (gene_seqs), build_for_asv's module and the prFBA modules it imports (prFBA-relative paths, as
#: code_provenance records them), and the converter outside prFBA (external_modules)
BUILD_CODE = ("mag_pipeline/synth.py", "mag_pipeline/gene_seqs.py", "build_synthetic_genomes.py",
              "pfunc_estimator.py", "prefetch_gene_families.py", "select_references.py")
BUILD_EXTERNAL = ("bvbrc_to_kbase_genome",)


def _build_code(code):
    """{name: sha256 or None} of BUILD_CODE and BUILD_EXTERNAL in a code_provenance record."""
    files = (code or {}).get("files") or {}
    ext = (code or {}).get("external_modules") or {}
    out = {f: (files.get(f) or {}).get("sha256") for f in BUILD_CODE}
    out.update({m: (ext.get(m) or {}).get("sha256") for m in BUILD_EXTERNAL})
    return out


def reuse_code_check(old_code, accept=(), new_code=None):
    """{compared, differs: {name: {old, new}}, accepted, refused}: the build code of OLD_RUN's
    summary.json (old_code) against this process's (new_code, default C.code_provenance()).
    refused = the differing names not in accept; an accept name that is no build module raises."""
    unknown = sorted(set(accept) - set(BUILD_CODE) - set(BUILD_EXTERNAL))
    if unknown:
        raise ValueError(f"--reuse-accept-code: {unknown} name no build module (one of "
                         f"{list(BUILD_CODE) + list(BUILD_EXTERNAL)})")
    old = _build_code(old_code)
    new = _build_code(new_code if new_code is not None else C.code_provenance())
    differs = {n: {"old": old[n], "new": new[n]} for n in old if old[n] != new[n]}
    return {"compared": list(old), "differs": differs,
            "accepted": sorted(n for n in differs if n in accept),
            "refused": sorted(n for n in differs if n not in accept)}


def load_reuse(old_run, *, sample, kn, new_synth, accept_code=()):
    """OLD_RUN's step-7 genomes for --reuse-from (module docstring, Reuse): {run_dir, synth,
    sel, groups, entries, digests, conflicts, build_key}. Refuses (ValueError / StaleStage /
    OSError EXDEV) when OLD_RUN is another sample, its build is not compacted, its build used
    other knobs, VERSION or gene-DNA setting, or other build code (reuse_code_check; names in
    accept_code are linked anyway and recorded), or its synth/ is on another filesystem."""
    import errno
    old_run = os.path.abspath(old_run)
    O = paths(old_run)
    for k in ("pool_json", "e1_json", "e2_json", "selection", "progress", "summary"):
        if not os.path.isfile(O[k]):
            raise FileNotFoundError(f"--reuse-from {old_run}: no {O[k]}")
    if os.path.exists(O["progress_log"]):
        raise StaleStage(f"--reuse-from {old_run}: {O['progress_log']} exists (its build did not "
                         "finish): finish it there first")
    pool = C.read_json(O["pool_json"])
    if pool.get("sample") != sample:
        raise ValueError(f"--reuse-from {old_run}: sample {pool.get('sample')}, not {sample}")
    bk = _key({"e1": C.read_json(O["e1_json"])["key"], "e2": C.read_json(O["e2_json"])["key"],
               "knobs": kn, "v": VERSION, **({"gene_dna": 1} if C.GENE_SEQS_STORE else {})})
    prog = C.read_json(O["progress"])
    if prog.get("key") != bk:
        raise StaleStage(f"--reuse-from {old_run}: its genomes were built with other knobs, "
                         "fragments VERSION or gene-DNA setting (progress key "
                         f"{prog.get('key')} != {bk})")
    sel = C.read_json(O["selection"])
    meta = sel.pop("_meta", {}) or {}
    if meta.get("knobs") != kn:
        raise StaleStage(f"--reuse-from {old_run}: its selection used other knobs")
    code = reuse_code_check(C.read_json(O["summary"]).get("code"), accept_code)
    if code["refused"]:
        raise StaleStage(
            f"--reuse-from {old_run}: the code that writes genome bytes differs from its build's: "
            + "; ".join(f"{n} {code['differs'][n]['old']} -> {code['differs'][n]['new']}"
                        for n in code["refused"])
            + ". A linked genome would not be what a rebuild writes; name each with "
              "--reuse-accept-code NAME to link anyway (recorded in the manifest)")
    if code["differs"]:
        C.log(f"reuse: build code differs from {old_run}'s, accepted: {code['accepted']}")
    if os.stat(O["synth"]).st_dev != os.stat(new_synth).st_dev:
        raise OSError(errno.EXDEV, f"--reuse-from {old_run}: {O['synth']} is on another "
                      f"filesystem than {new_synth}; hard links need the same one (put this "
                      "run's fragments/ there; files are never copied)")
    return {"run_dir": old_run, "synth": O["synth"], "sel": sel,
            "groups": group_by_key(sel, sample), "entries": dict(prog.get("entries") or {}),
            "digests": dict(prog.get("digests") or {}),
            "conflicts": set(prog.get("conflicts") or []), "build_key": bk, "code": code}


def _canon(obj):
    return json.dumps(obj, sort_keys=True, default=str)


def _try_reuse(R, key, rec, want, synth, memo):
    """(entry, digests, '') when key can be linked from R (load_reuse) instead of built, else
    (None, None, reason). memo caches the per-source checks."""
    om = R["groups"].get(key)
    if not om:
        return None, None, "new key"
    if _canon(canonical_record(om, R["sel"])) != _canon(rec):
        return None, None, "record differs"
    oe = R["entries"].get(key)
    why = _entry_problem(R["synth"], oe, want)
    if why:
        return None, None, f"old build: {why}"
    files = oe.get("files") or {}
    if "genome" not in files:
        return None, None, "old build has no file stamps"
    for role, st in sorted(files.items()):
        if C.sha256_file(os.path.join(R["synth"], st["path"])) != st["sha256"]:
            return None, None, f"old {role} file changed since its build"
    built = os.stat(os.path.join(R["synth"], files["genome"]["path"])).st_mtime_ns
    gd = oe.get("gene_dna") or {}
    store = C.GENE_SEQS_STORE or None
    if (gd.get("store") or None) != store:
        return None, None, "gene-DNA store differs"
    for g in want:
        if g in R["conflicts"] or not R["digests"].get(g):
            return None, None, "source digest not recorded"
        p = os.path.join(C.GENOME_CACHE, f"{g}.json")
        if not os.path.isfile(p) or os.stat(p).st_mtime_ns > built:
            return None, None, "source cache file written since the build"
        if store:
            sp = os.path.join(store, f"{g}.json.gz")
            if os.path.exists(sp) and os.stat(sp).st_mtime_ns > built:
                return None, None, "source gene DNA written since the build"
        if g not in memo:
            memo[g] = _source_digest(g)
        if memo[g] != R["digests"][g]:
            return None, None, "source genome changed"
    linked = []
    for rel in _key_files(key, oe):
        src = os.path.join(R["synth"], rel)
        if not os.path.isfile(src):
            continue
        dst = os.path.join(synth, rel)
        C.check_writable(dst)
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        if os.path.lexists(dst):
            if os.path.isfile(dst) and os.path.samefile(src, dst):
                linked.append(rel)
                continue
            os.unlink(dst)
        os.link(src, dst)
        linked.append(rel)
    for d in sorted({os.path.dirname(os.path.join(synth, r)) for r in linked}):
        _fsync_dir(d)
    e = dict(oe)
    e["genome_path"] = os.path.join(synth, e["genome_file"])
    e["provenance_path"] = os.path.join(synth, e["provenance_file"])
    e["genome_object_path"] = os.path.join(synth, "genome_objects", f"{key}.json")
    e["reused_from"] = {"run_dir": R["run_dir"], "build_key": R["build_key"],
                        "attempted": oe.get("attempted"), "linked": linked,
                        "checked": C.now_ct()}
    return e, {g: R["digests"][g] for g in want}, ""


def _quarantine_unreadable(gids, min_age_s=None):
    """Move the pipeline genome-cache files of `gids` that exist but do not parse
    (<gid>.json.corrupt.<time>.<pid>) so the next build places them again (build_genomes
    builds the key again at once). With the default builder, synth.build, refs.ensure_genomes
    does that before build_for_asv runs: ensure_genome, finding no file, fetches the genome
    from BV-BRC and writes it atomically (C.write_json: a temporary file renamed into place,
    not fsynced; _fsync_sources syncs it after the build), or links prFBA's shared cache copy
    when there is one. build_for_asv is handed only references whose cache file exists, so its
    build_genome never fetches. ensure_genome (it checks only that the file exists) and
    build_genome both trust any existing cache file, so a file cut short by a power cut would
    otherwise fail every build that uses it. Only regular files (never a link into the shared
    cache) last written >= QUARANTINE_MIN_AGE_S ago are moved. Returns [{genome_id, path,
    error, moved_to}]."""
    min_age_s = QUARANTINE_MIN_AGE_S if min_age_s is None else min_age_s
    out = []
    for g in sorted({str(x) for x in gids}):
        p = os.path.join(C.GENOME_CACHE, f"{g}.json")
        if os.path.islink(p) or not os.path.isfile(p):
            continue
        try:
            with open(p, "rb") as fh:
                json.load(fh)
            continue
        except ValueError as exc:                # JSONDecodeError, UnicodeDecodeError
            err = f"{type(exc).__name__}: {str(exc)[:120]}"
        rec = {"genome_id": g, "path": p, "error": err, "moved_to": None}
        age = time.time() - os.stat(p).st_mtime
        if age < min_age_s:
            rec["note"] = f"written {age:.0f} s ago (< {min_age_s} s): left in place"
        else:
            dst = f"{p}.corrupt.{time.strftime('%Y%m%d-%H%M%S')}.{os.getpid()}"
            C.check_writable(dst)
            os.replace(p, dst)
            _fsync_dir(C.GENOME_CACHE)
            rec["moved_to"] = dst
        C.log(f"genome cache {p} does not parse ({err}): "
              + (f"moved to {dst}, fetched again" if rec["moved_to"] else rec["note"]),
              "fragments")
        out.append(rec)
    return out


def _fsync_sources(gids):
    """fsync the pipeline genome-cache files a build read (fetched ones were renamed into
    place without fsync), so a power cut cannot hand them to the next build cut short."""
    done = False
    for g in gids:
        p = os.path.join(C.GENOME_CACHE, f"{g}.json")
        if os.path.isfile(p) and not os.path.islink(p):
            _fsync_file(p)
            done = True
    if done:
        _fsync_dir(C.GENOME_CACHE)


def _try_build(builder, key, rec, synth):
    try:
        got, dig, conf = builder({key: rec}, synth, [key])
        return dict(got[key]), dict(dig or {}), set(conf or ())
    except Exception as exc:                      # noqa: BLE001 - recorded, routed to the pool
        e = {"status": "failed", "error": f"{type(exc).__name__}: {str(exc)[:300]}"}
        C.log(f"{key}: build failed: {e['error']}", "fragments")
        return e, {}, set()


def _load_progress(P, build_key):
    """(entries, digests, conflicts, n_log_lines) from synth/progress.json (compacted) plus
    the lines of synth/progress.jsonl appended since (one per key built; a line cut short by
    a crash is skipped, so that key is built again)."""
    import build_synthetic_genomes as BSG
    entries, digests, conflicts = {}, {}, set()
    if os.path.isfile(P["progress"]):
        try:
            prog = C.read_json(P["progress"])
        except ValueError as exc:
            raise StaleStage(f"stage build: {P['progress']} is unreadable ({exc}); rerun with "
                             "--redo-from build") from exc
        if prog.get("key") != build_key:
            raise StaleStage(f"stage build: {P['progress']} was made with other selections or "
                             "knobs; rerun with --redo-from build")
        entries = dict(prog.get("entries") or {})
        digests = dict(prog.get("digests") or {})
        conflicts = set(prog.get("conflicts") or [])
    n_lines = n_torn = 0
    if os.path.isfile(P["progress_log"]):
        with open(P["progress_log"], "rb") as fh:
            for raw in fh:
                if not raw.strip():
                    continue
                try:
                    d = json.loads(raw)
                except ValueError:
                    n_torn += 1
                    continue
                if d.get("key") != build_key:
                    raise StaleStage(f"stage build: {P['progress_log']} was made with other "
                                     "selections or knobs; rerun with --redo-from build")
                entries[d["genome_key"]] = d["entry"]
                BSG.merge_source_digests(digests, d.get("digests") or {}, conflicts)
                conflicts |= set(d.get("conflicts") or [])
                n_lines += 1
        C.log(f"progress: {n_lines} key(s) replayed from {P['progress_log']}"
              + (f", {n_torn} line(s) cut short ignored (those keys are built again)"
                 if n_torn else ""), "fragments")
    return entries, digests, conflicts, n_lines + n_torn


def _compact_progress(P, build_key, entries, digests, conflicts):
    """Fold everything into progress.json (durably), then drop progress.jsonl."""
    _durable(C.write_json, P["progress"], {"key": build_key, "entries": entries,
                                           "digests": digests, "conflicts": sorted(conflicts),
                                           "updated": C.now_ct()})
    if os.path.exists(P["progress_log"]):
        os.remove(P["progress_log"])
        _fsync_dir(P["synth"])


def _append_progress(P, fh, line):
    """One fsynced JSON line per key (O(1) per key: progress.json is rewritten only when the
    stage starts after a crash and when it ends)."""
    new = fh is None
    if new:
        C.check_writable(P["progress_log"], in_place=True)     # appended to, never replaced
        fh = open(P["progress_log"], "a")
    fh.write(json.dumps(line, default=C._json_default, separators=(",", ":")) + "\n")
    fh.flush()
    os.fsync(fh.fileno())
    if new:
        _fsync_dir(P["synth"])
    return fh


def build_genomes(run_dir, groups, sel, build_key, *, builder=None, reuse=None, stats=None):
    """Build every genome key that is not a complete, intact build yet, one key at a time.

    Complete = status 'built' from exactly the selected references (build_for_asv calls a
    build 'built' as soon as one source genome loads; with a reference missing the entry is
    stored as status 'partial', its fragments go to the pool, and the key is built again on
    the next run, as are 'failed' keys) and its files whole (the sizes recorded when it was
    built; entries written by the earlier version of this module: the genome file parses). A source genome
    whose pipeline cache file does not parse is moved aside and the key built once more at
    once (_quarantine_unreadable). After each key its files and source cache files are
    fsynced and one line is appended to synth/progress.jsonl; progress.json is compacted when
    the stage starts after a crash and when it ends, so a killed build resumes and the cost
    per key does not grow with the number of keys.
    builder(selection, synth_dir, keys) -> (entries, digests, conflicts); default synth.build.
    reuse: load_reuse's dict (--reuse-from): a key that passes _try_reuse is linked instead of
    built (one progress line, like a build); stats (a dict) receives {'reused', 'built',
    'not_reused': {reason: n}}. Before any build the key's linked files are unlinked
    (_unlink_shared). Returns ({key: entry}, digests, conflicts, n_built_now)."""
    import build_synthetic_genomes as BSG
    P = paths(run_dir)
    _mkdir(P["synth"])
    if builder is None:
        from . import synth as SY
        builder = SY.build
    entries, digests, conflicts, n_log = _load_progress(P, build_key)
    if n_log or not os.path.isfile(P["progress"]):
        _compact_progress(P, build_key, entries, digests, conflicts)
    n_new, dirty, fh = 0, False, None
    n_reused, not_reused, memo = 0, collections.Counter(), {}
    try:
        for key in sorted(groups):
            rec = canonical_record(groups[key], sel)
            want = [str(s["genome_id"]) for s in rec["selected"]]
            e = entries.get(key)
            why = _entry_problem(P["synth"], e, want)
            if not why:
                if not e.get("files"):            # built before the stamps: record them
                    e = dict(e, files=_stamp_outputs(P["synth"], key, e), selected_refs=want,
                             missing_refs=[])
                    entries[key] = e
                    fh = _append_progress(P, fh, {"key": build_key, "genome_key": key,
                                                  "entry": e, "digests": {}, "conflicts": []})
                    dirty = True
                continue
            if reuse is not None:
                got, dig, reason = _try_reuse(reuse, key, rec, want, P["synth"], memo)
                if got is not None:
                    entries[key] = got
                    BSG.merge_source_digests(digests, dig, conflicts)
                    fh = _append_progress(P, fh, {"key": build_key, "genome_key": key,
                                                  "entry": got, "digests": dig,
                                                  "conflicts": []})
                    n_reused += 1
                    dirty = True
                    continue
                not_reused[reason] += 1
            if e:
                C.log(f"{key}: building again ({why})", "fragments")
            _unlink_shared(P["synth"], key, e)
            e, dig, conf = _try_build(builder, key, rec, P["synth"])
            missing = [g for g in want if g not in set(_built_gids(e))]
            moved = _quarantine_unreadable(missing) if missing else []
            if any(m["moved_to"] for m in moved):
                e, dig, conf = _try_build(builder, key, rec, P["synth"])
                missing = [g for g in want if g not in set(_built_gids(e))]
            e["selected_refs"], e["missing_refs"] = want, missing
            if e.get("status") == BUILT and missing:
                e["status"] = PARTIAL
                C.log(f"{key}: built from {len(want) - len(missing)} of {len(want)} references "
                      f"(missing {missing}): partial, its fragments go to the pool", "fragments")
            if moved:
                e["quarantined"] = moved
            if e.get("status") in (BUILT, PARTIAL):
                e["files"] = _stamp_outputs(P["synth"], key, e)
                _fsync_sources(_built_gids(e))
            e["attempted"] = C.now_ct()
            BSG.merge_source_digests(digests, dig, conflicts)
            conflicts |= conf
            entries[key] = e
            fh = _append_progress(P, fh, {"key": build_key, "genome_key": key, "entry": e,
                                          "digests": dig, "conflicts": sorted(conf)})
            n_new += 1
            dirty = True
    finally:
        if fh is not None:
            fh.close()
    if dirty:
        _compact_progress(P, build_key, entries, digests, conflicts)
    if stats is not None:
        stats.update(reused=n_reused, built=n_new, not_reused=dict(sorted(not_reused.items())))
    C.log(f"genomes: {len(groups)} keys, {n_new} built now"
          + (f", {n_reused} linked from {reuse['run_dir']} (not linked: "
             f"{dict(not_reused)})" if reuse is not None else ""), "fragments")
    return entries, digests, conflicts, n_new


# ------------------------------------------------------------------------------ the run
POOL_OUTPUTS = ("pool_tsv", "pool_fa", "q_e1", "q_e2")


def _write_pool_outputs(P, inp, floors, max_fragments):
    """build_pool + the sample, written durably; returns (rows, sampled rows, info, strata,
    {output: stamp})."""
    rows, seqs, pinfo = build_pool(inp, floors)
    strata = stratified_sample(rows, max_fragments) if max_fragments else None
    samp = [r for r in rows if r["sampled"]]
    _durable(C.write_tsv, P["pool_tsv"], rows, POOL_COLUMNS)
    _durable(C.write_fasta, P["pool_fa"], [(r["fragment"], seqs[r["fragment"]]) for r in samp])
    for b, q in (("e1", P["q_e1"]), ("e2", P["q_e2"])):
        _durable(C.write_fasta, q, [(r["fragment"], seqs[r["fragment"]]) for r in samp
                                    if r["band"] == b])
    return rows, samp, pinfo, strata, {k: _stamp(P[k]) for k in POOL_OUTPUTS}


def _verify_pool_outputs(P, inp, floors, max_fragments):
    """A resumed pool stage: its files must match pool.json's stamps (a pool.json written by
    the earlier version of this module holds none: not checked). A mismatch (a file cut short by a crash) is
    repaired by writing the pool again from the same stamped inputs, which must give the same
    bytes, else StaleStage: the searches were made from other queries."""
    want = C.read_json(P["pool_json"]).get("outputs")
    if not want:
        return
    bad = [k for k in POOL_OUTPUTS if _stamp(P[k]) != want.get(k)]
    if not bad:
        return
    C.log(f"pool: {bad} differ from pool.json's stamps (cut short by a crash?): writing them "
          "again from the same inputs", "fragments")
    stamps = _write_pool_outputs(P, inp, floors, max_fragments)[4]
    if stamps != want:
        raise StaleStage(f"stage pool: {bad} written again from the same inputs differ from "
                         f"pool.json's stamps; rerun with --redo-from pool")


def settings_knobs(overrides=None):
    k = dict(F.FRAGMENT_KNOBS)
    for key, val in (overrides or {}).items():
        if key not in k and key not in SR.DEFAULT_KNOBS:
            raise KeyError(f"unknown selection knob {key!r}")
        k[key] = val
    return k


def run(run_dir, *, min_len_e1=None, min_len_e2=None, study_report=None, threads=4,
        split_index="4G", refdb_gids=None, max_fragments=None, knobs=None, skip_reads=False,
        redo_all=False, redo_from=None, until=None, mem_guard=True, e2_db=None, builder=None,
        reuse_from=None, reuse_accept_code=()):
    """Step 7 for one run (module docstring). Returns summary.json's dict, or None when
    stopped early by `until` ('pool', 'e1', 'e2', 'select'). reuse_from: an earlier run of the
    same sample whose genomes may be linked (module docstring, Reuse); reuse_accept_code: the
    build modules allowed to differ from its build's (reuse_code_check)."""
    run_dir = os.path.abspath(run_dir)
    P = paths(run_dir)
    C.check_writable(P["summary"])
    if redo_all:
        redo(run_dir, "pool")
    elif redo_from:
        redo(run_dir, redo_from)
    _mkdir(P["dir"])
    floors = resolve_floors(min_len_e1, min_len_e2, study_report)
    kn = settings_knobs(knobs)
    run_json = RU.load_run(run_dir)
    reads = reads_gate(run_json, floors, skip_reads)
    e2_db = os.path.abspath(e2_db or C.GTDB_SKANI_DB)
    gids_sub = sorted({str(g) for g in refdb_gids}) if refdb_gids else None
    ran = []

    # ---- pool
    inp = pool_inputs(run_dir)
    pool_key = _key({"v": VERSION, "assembly": inp["assembly_stamp"], "bins": inp["bins_stamp"],
                     "step6": inp["step6_stamp"], "min_contig": MIN_CONTIG,
                     "floors": {e: floors[e]["min_len"] for e in ("e1", "e2")},
                     "max_fragments": max_fragments})
    try:
        pool_done = _check_marker(P["pool_json"], pool_key, "pool")
    except StaleStage as exc:
        raise StaleStage(f"{exc}{_gate_hint(P['pool_json'], inp)}") from None
    if not pool_done:
        rows, samp, pinfo, strata, stamps = _write_pool_outputs(P, inp, floors, max_fragments)
        _durable(C.write_json, P["pool_json"], {
            "key": pool_key, "created": C.now_ct(), **pinfo, "inputs": {
                k: inp[k] for k in ("assembly_stamp", "bins_stamp", "step6_stamp")},
            "max_fragments": max_fragments, "strata": strata, "n_sampled": len(samp),
            "sampled_bands": dict(collections.Counter(r["band"] for r in samp)),
            "floors": {e: floors[e] for e in ("e1", "e2")}, "outputs": stamps})
        ran.append("pool")
        C.log(f"pool: {len(rows)} leftover contigs, {len(samp)} routed "
              f"({dict(collections.Counter(r['band'] for r in samp))})", "fragments")
    else:
        _verify_pool_outputs(P, inp, floors, max_fragments)
    pool = C.read_json(P["pool_json"])
    prow = [r for r in C.read_tsv(P["pool_tsv"]) if r["sampled"] == "1"]
    lengths = {r["fragment"]: int(r["length"]) for r in prow}
    band = {r["fragment"]: r["band"] for r in prow}
    if until == "pool":
        return None

    # ---- E1: minimap2 vs REFDB
    e1_frags = {f: L for f, L in lengths.items() if band[f] == "e1"}
    e1_key = _key({"pool": pool_key, "refdb_gids": _key(gids_sub) if gids_sub else None,
                   "preset": E1_PRESET, "extra": list(E1_MM_EXTRA),
                   "split_index": split_index})
    if not _check_marker(P["e1_json"], e1_key, "e1"):
        _mkdir(P["e1_dir"])
        if e1_frags:
            from . import refdb as RD
            gset = set(gids_sub) if gids_sub else None
            tbp = sum(r["bp"] for r in RD.manifest() if gset is None or r["gid"] in gset)
            avail = guard_memory(RD.part_rss_gb(tbp, split_index), "E1 minimap2") \
                if mem_guard else None
            pre = _targets_digest(gids_sub)
            s = RD.map(P["q_e1"], P["e1_paf"], preset=E1_PRESET, threads=threads,
                       split_index=split_index, gids=gids_sub, targets_listing=P["e1_targets"],
                       extra=E1_MM_EXTRA)
            # the digest of the exact list minimap2 mapped, taken before mapping (refdb.map):
            # genomes joining REFDB while E1 runs make the summary warn
            s["targets_digest"] = (s.get("refdb") or {}).get("targets_digest") or pre
            s["expected_peak_rss_gb"] = round(RD.part_rss_gb(tbp, split_index), 2)
            s["mem_available_gb_at_start"] = avail
            _fsync_file(P["e1_paf"])
            s["hits"] = _stamp(P["e1_paf"])
        else:
            s = {"skipped": "no E1 fragments"}
        _durable(C.write_json, P["e1_json"], {"key": e1_key, "n_queries": len(e1_frags), **s})
        ran.append("e1")
    if until == "e1":
        return None

    # ---- E2: skani vs GTDB r226
    e2_frags = {f: L for f, L in lengths.items() if band[f] == "e2"}
    e2_key = _key({"pool": pool_key, "db": e2_db, "min_af": 0})
    if not _check_marker(P["e2_json"], e2_key, "e2"):
        _mkdir(P["e2_dir"])
        if e2_frags:
            avail = guard_memory(E2_NEED_GB, "E2 skani") if mem_guard else None
            s = F.search_skani(P["q_e2"], P["e2_tsv"], db=e2_db, threads=threads, min_af=0)
            s["db"] = e2_db
            s["mem_available_gb_at_start"] = avail
            _fsync_file(P["e2_tsv"])
            s["hits"] = _stamp(P["e2_tsv"])
        else:
            s = {"skipped": "no E2 fragments"}
        _durable(C.write_json, P["e2_json"], {"key": e2_key, "n_queries": len(e2_frags), **s})
        ran.append("e2")
    if until == "e2":
        return None

    # ---- selection: a pure function of the stored hits
    sel = {}
    if e1_frags:
        _check_hits(P, "e1", len(e1_frags))
        sel.update(select_e1(P["e1_paf"], e1_frags, kn))
    if e2_frags:
        _check_hits(P, "e2", len(e2_frags))
        sel.update(select_e2(P["e2_tsv"], e2_frags, kn))
    groups = group_by_key(sel, pool["sample"])
    _durable(C.write_json, P["selection"], {"_meta": {
        "knobs": kn, "floor_source": floors["floor_source"], "n": len(sel),
        "n_keys": len(groups)}, **sel}, indent=None)
    if until == "select":
        return None

    # ---- genomes
    # gene_dna: genomes built with their genes' DNA (synth.build with common.GENE_SEQS_STORE, since
    # 2026-12-10); an earlier build key lacks it, so those genomes are built again with DNA
    build_key = _key({"e1": e1_key, "e2": e2_key, "knobs": kn, "v": VERSION,
                      **({"gene_dna": 1} if C.GENE_SEQS_STORE else {})})
    entries, digests, conflicts = {}, {}, set()
    reuse_info = None
    if groups:
        reuse, rstats = None, {}
        if reuse_from:
            _mkdir(P["synth"])
            reuse = load_reuse(reuse_from, sample=pool["sample"], kn=kn, new_synth=P["synth"],
                               accept_code=reuse_accept_code)
        entries, digests, conflicts, n_new = build_genomes(run_dir, groups, sel, build_key,
                                                           builder=builder, reuse=reuse,
                                                           stats=rstats)
        if n_new:
            ran.append("build")
        if reuse is not None:
            reuse_info = {"from": reuse["run_dir"], "old_build_key": reuse["build_key"],
                          "code": reuse["code"],
                          "now": rstats,
                          "linked_keys": sum(1 for k in groups
                                             if (entries.get(k) or {}).get("reused_from"))}
    routing = finalize_routing(lengths, band, sel, groups, entries, floors)
    _durable(C.write_tsv, P["routing"], routing, ROUTING_COLUMNS)
    if groups:
        write_manifest(run_dir, groups, sel, entries, digests, conflicts, floors, kn,
                       knobs or {}, pool, gids_sub, e2_db, reuse=reuse_info)
    summary = _summary(run_dir, pool, floors, kn, knobs or {}, reads, sel, groups, entries,
                       routing, gids_sub, max_fragments, ran, reuse=reuse_info)
    _durable(C.write_json, P["summary"], summary)
    C.log(f"routing: {summary['routing']['by_route']}; genomes {summary['genomes']['n_keys']} "
          f"keys ({summary['genomes']['built']} built); stages run now: {ran or 'none'}",
          "fragments")
    return summary


def _gate_hint(pool_json, inp):
    """Why a stored pool's key differs, when step 6's MAG basis or contig table changed since
    (e.g. recruit-qc's gate applied after the pool was built); '' otherwise."""
    try:
        old = C.read_json(pool_json)
    except (OSError, ValueError):
        return ""
    old6 = ((old.get("inputs") or {}).get("step6_stamp") or {}).get("sha256")
    new6 = (inp.get("step6_stamp") or {}).get("sha256")
    if old.get("pool_basis") == inp["pool_basis"] and old6 == new6:
        return ""
    return (f". The pool was built from {old.get('pool_basis')} and a contig table with sha256 "
            f"{str(old6)[:12]}; step 6 is now {inp['pool_basis']} with {str(new6)[:12]} "
            f"(recruit-qc's gate: {(inp.get('recruit_gate') or {}).get('state')}): rebuild the "
            "pool and everything after it with --redo-from pool")


def check(run_dir, *, min_len_e1=None, min_len_e2=None, study_report=None, skip_reads=False):
    """Pre-flight that writes nothing: the floors resolve, the reads gate passes (or
    skip_reads) and the pool's inputs exist (pool_inputs, which refuses a recruit-qc gate that
    does not describe the contig table: recruit.StaleGate). Raises as run() would; returns
    {'run_dir', 'floor_source', 'floors', 'reads', 'pool_basis', 'step6_present',
    'recruit_gate'}. The launcher script runs it (`fragments --check`) before systemd-run, so a
    unit never starts only to stop at a floor, the reads gate, the gate state or a missing
    input."""
    run_dir = os.path.abspath(run_dir)
    floors = resolve_floors(min_len_e1, min_len_e2, study_report)
    reads = reads_gate(RU.load_run(run_dir), floors, skip_reads)
    inp = pool_inputs(run_dir)
    return {"run_dir": run_dir, "floor_source": floors["floor_source"],
            "floors": {e: floors[e]["min_len"] for e in ("e1", "e2")}, "reads": reads,
            "pool_basis": inp["pool_basis"], "step6_present": inp["step6_tsv"] is not None,
            "recruit_gate": inp["recruit_gate"]}


def _targets_digest(gids_sub):
    """refdb.targets_digest of the current E1 targets (REFDB, or the --refdb-gids subset; a
    subset gid that left REFDB just changes the digest), to tell whether the PAF of a resumed
    run still matches REFDB."""
    from . import refdb as RD
    return RD.targets_digest(RD.target_rows(gids_sub, strict=False))


def finalize_routing(lengths, band, sel, groups, entries, floors):
    """routing.tsv rows, sorted by fragment. A resolved fragment whose genome did not build,
    or built from only part of its references (status 'partial'), goes to the pool (route
    'pool', empty genome_key: cluster.py treats a non-empty key as routed)."""
    key_of = {f: k for k, fs in groups.items() for f in fs}
    tok = floor_tokens(floors)
    rows = []
    for f in sorted(lengths):
        L, b = lengths[f], band[f]
        if b == "below":
            act = [f"{e} {floors[e]['min_len']}" for e in ("e1", "e2")
                   if floors[e]["min_len"] is not None]
            why = (f"below_floor: L {L} < min_len ({', '.join(act)})" if act
                   else "below_floor: both engines off")
            rows.append({"fragment": f, "length": L, "engine": None, "resolved": False,
                         "tier": None, "n_selected": 0, "genome_key": None, "route": "pool",
                         "reason": f"{why}; {tok}"})
            continue
        s = sel[f]
        resolved = bool(s["n_selected"])
        reason = f"{b}_{s['code']}: {s['detail']}"
        if s.get("best_hit_unmapped"):
            reason += " (the best covering GTDB hit has no BV-BRC id)"
        route, key = "pool", None
        if resolved:
            k = key_of[f]
            e = entries.get(k) or {}
            if e.get("status") == BUILT:
                route, key = "own_genome", k
            elif e.get("status") == PARTIAL:
                reason = (f"{b}_build_partial: {k}: built from {len(_built_gids(e))} of "
                          f"{len(e.get('selected_refs') or [])} selected references (missing "
                          f"{','.join(e.get('missing_refs') or [])}); built again when the run "
                          "is resumed")
            else:
                reason = (f"{b}_build_failed: {k}: "
                          f"{e.get('error') or e.get('reason') or e.get('status') or 'not built'}")
        rows.append({"fragment": f, "length": L, "engine": b, "resolved": resolved,
                     "tier": s["tier"], "n_selected": s["n_selected"], "genome_key": key,
                     "route": route, "reason": f"{reason}; {tok}"})
    return rows


def write_manifest(run_dir, groups, sel, entries, digests, conflicts, floors, kn, overrides,
                   pool, gids_sub, e2_db, reuse=None):
    """synth/manifest.json: _meta provenance + one entry per genome key."""
    import build_synthetic_genomes as BSG
    from . import refdb as RD
    P = paths(run_dir)
    fl = {x: floors[x]["min_len"] for x in ("e1", "e2")}
    man = {}
    for key in sorted(groups):
        members = groups[key]
        e = dict(entries.get(key) or {"status": "missing"})
        rec = canonical_record(members, sel)
        if e.get("status") == BUILT:
            e["genome_path"] = os.path.join(P["synth"], e["genome_file"])
            e["provenance_path"] = os.path.join(P["synth"], e["provenance_file"])
            e["genome_object_path"] = os.path.join(P["synth"], "genome_objects", f"{key}.json")
        want = [str(s["genome_id"]) for s in rec["selected"]]
        own = _built_gids(e) if e.get("status") in (BUILT, PARTIAL) else []
        # own_refs: the references the genome was built from; selected_refs: the selection
        e.update(own_refs=own, selected_refs=want, missing_refs=[g for g in want if g not in own],
                 members=members,
                 n_members=len(members), member_bp=sum(sel[f]["length"] for f in members),
                 representative=rec["representative"],
                 engines=dict(collections.Counter(sel[f]["engine"] for f in members)),
                 member_tiers=dict(collections.Counter(sel[f]["tier"] for f in members)),
                 floor_source=floors["floor_source"], floors=fl)
        man[key] = e
    e1rec = C.read_json(P["e1_json"]) if os.path.isfile(P["e1_json"]) else {}
    now_digest = _targets_digest(gids_sub) if e1rec.get("targets_digest") else None
    meta = {
        "stage": "mag_pipeline step 7 (fragments)", "created": C.now_ct(), "builder": "fast",
        "annotation": BSG.ANNOTATION_STAMP, "pfunc": {"mode": "kn", "note": PFUNC_NOTE},
        "knobs": kn, "knob_overrides": overrides,
        "floors": {x: floors[x] for x in ("e1", "e2")}, "floor_source": floors["floor_source"],
        "study_report": floors["study_report"], "transfer_assumption": TRANSFER_NOTE,
        "key_rule": f"'<sample>__{KEY_TAG}.' + '_'.join(sorted reference ids); "
                    f"'<sample>__{KEY_TAG}.n<k>_<sha1[:16]>' when longer than {KEY_MAX}",
        "engines": {
            "e1": {"tool": "minimap2", "preset": E1_PRESET, "extra": list(E1_MM_EXTRA),
                   "db": "REFDB (refdb.py)",
                   # the REFDB E1 mapped against (recorded before mapping), and REFDB now
                   "refdb": e1rec.get("refdb"), "targets_digest": e1rec.get("targets_digest"),
                   "targets_listing": (P["e1_targets"] if os.path.isfile(P["e1_targets"])
                                       else None),
                   "refdb_changed_since_e1": (None if now_digest is None
                                              else now_digest != e1rec["targets_digest"]),
                   "refdb_now": RD.describe(),
                   "refdb_subset_n": len(gids_sub) if gids_sub else None,
                   "lineage": "refdb.lineage (NCBI)"},
            "e2": {"tool": "skani search --qi", "db": e2_db, "db_name": C.GTDB_DB_NAME,
                   "translation": C.ACC_MAP, "lineage": "refs.gtdb_lineage (GTDB r226)"}},
        "pool": {k: pool.get(k) for k in ("sample", "pool_basis", "n_pool", "n_sampled",
                                         "max_fragments")},
        "source_digests": (BSG.write_source_digests(P["synth"], digests, conflicts)
                           if digests else None),
        "code": C.code_provenance(),
    }
    if reuse:
        meta["reuse"] = reuse
    _durable(C.write_json, P["manifest"], {"_meta": meta, **man})


def _summary(run_dir, pool, floors, kn, overrides, reads, sel, groups, entries, routing,
             gids_sub, max_fragments, ran, reuse=None):
    P = paths(run_dir)
    by_eng = collections.defaultdict(collections.Counter)
    for r in routing:
        by_eng[r["engine"] or "below"]["resolved" if r["resolved"] else "unresolved"] += 1
        by_eng[r["engine"] or "below"][f"route_{r['route']}"] += 1
    e1 = C.read_json(P["e1_json"]) if os.path.isfile(P["e1_json"]) else None
    e2 = C.read_json(P["e2_json"]) if os.path.isfile(P["e2_json"]) else None
    warnings = []
    if e1 and e1.get("targets_digest") and e1["targets_digest"] != _targets_digest(gids_sub):
        warnings.append("the E1 targets changed since E1 ran (REFDB's reference cache grows): "
                        "rerun with --redo-from e1 to map against the current REFDB")
    elif e1 and e1.get("cmd") and not e1.get("targets_digest"):
        warnings.append("e1/map.json records no targets digest (written by an earlier "
                        "version of fragments.py): whether REFDB changed since E1 cannot be "
                        "checked; --redo-from e1 records it")
    gent = {k: entries.get(k) or {} for k in groups}
    partial = sorted(k for k, e in gent.items() if e.get("status") == PARTIAL)
    failed = sorted(k for k, e in gent.items() if e.get("status") not in (BUILT, PARTIAL))
    missing_refs = sorted({g for k in partial for g in gent[k].get("missing_refs") or []})
    quarantined = [q for e in gent.values() for q in e.get("quarantined") or []]
    if partial:
        warnings.append(f"{len(partial)} genome key(s) were built from only part of their "
                        f"selected references ({len(missing_refs)} genome(s) could not be "
                        f"loaded, e.g. {missing_refs[:3]}): their fragments go to the pool "
                        "(reason *_build_partial); rerun the same command to build them again")
    if failed:
        warnings.append(f"{len(failed)} genome key(s) failed to build (e.g. {failed[:3]}): "
                        "their fragments go to the pool (reason *_build_failed); rerun the same "
                        "command to build them again")
    if any(not q.get("moved_to") for q in quarantined):
        warnings.append("a genome-cache file that does not parse was written too recently to "
                        "be moved aside (genomes.quarantined): rerun later")
    if reads.get("status") == "eligible_skipped":
        warnings.append(f"reads could reach the floor by length ({reads.get('max_fragment_len')} "
                        f"bp >= {reads.get('lowest_floor')} bp) but routing reads is not "
                        "implemented (--skip-reads): the unbinned reads go to step 8 unrouted "
                        f"({READS_DECISION})")
    e2_sel = [s for s in sel.values() if s["engine"] == "e2"]
    sizes = collections.Counter(len(fs) for fs in groups.values())
    return {
        "stage": "mag_pipeline step 7 (fragments)", "created": C.now_ct(), "run_dir": run_dir,
        "sample": pool.get("sample"), "stages_run_now": ran,
        "pilot": bool(max_fragments or gids_sub),
        "pilot_restrictions": {"max_fragments": max_fragments,
                               "refdb_subset_n": len(gids_sub) if gids_sub else None},
        "floors": {x: floors[x] for x in ("e1", "e2")}, "floor_source": floors["floor_source"],
        "study_report": floors["study_report"], "transfer_assumption": TRANSFER_NOTE,
        "knobs": kn, "knob_overrides": overrides, "reads": reads,
        "pool": {k: pool.get(k) for k in (
            "pool_basis", "step6_present", "recruit_gate", "n_gate_reverted_step6", "n_mags",
            "n_assembly_contigs", "n_assembly_ge_1kb",
            "n_binned", "n_binned_not_in_assembly", "n_step6_rows_binned", "n_credited_step6",
            "n_pool", "bp_pool", "n_pool_not_in_step6", "pool_bands", "pool_by_origin",
            "pool_step6_status", "strata", "n_sampled", "sampled_bands")},
        "routing": {
            "n": len(routing), "by_route": dict(collections.Counter(r["route"] for r in routing)),
            "by_engine": {k: dict(v) for k, v in sorted(by_eng.items())},
            "outcomes": dict(sorted(collections.Counter(
                f"{s['engine']}:{s['code']}" for s in sel.values()).items())),
            # routing.tsv's reason codes (the text before the first ':'): <engine>_<code> for
            # every outcome code, except that a resolved fragment whose genome did not build
            # reads <engine>_build_failed / _build_partial; below_floor rows have no outcome.
            # So outcomes['<e>:resolved'] = reasons['<e>_resolved'] + ['<e>_build_failed'] +
            # ['<e>_build_partial'], and every other outcome equals its reason count.
            "reasons": dict(sorted(collections.Counter(
                r["reason"].split(":", 1)[0] for r in routing).items())),
            "tiers_resolved": dict(sorted(collections.Counter(
                f"{s['engine']}:{s['tier']}" for s in sel.values() if s["n_selected"]).items())),
            "n_selected_resolved": dict(sorted(collections.Counter(
                f"{s['engine']}:{s['n_selected']}" for s in sel.values()
                if s["n_selected"]).items()))},
        "genomes": {"n_keys": len(groups),
                    "built": sum(1 for e in gent.values() if e.get("status") == BUILT),
                    "partial": partial, "failed": failed,
                    "partial_missing_refs": {k: gent[k].get("missing_refs") for k in partial},
                    "quarantined": quarantined,
                    "members_per_key": {str(k): v for k, v in sorted(sizes.items())},
                    "bp_own_genome": sum(r["length"] for r in routing
                                         if r["route"] == "own_genome"),
                    **({"reuse": reuse} if reuse else {})},
        "e2_translation": {
            "n_fragments_with_hits": sum(1 for s in e2_sel if s.get("n_accessions")),
            "n_accession_hits": sum(s.get("n_accessions", 0) for s in e2_sel),
            "n_unmapped_hits": sum(s.get("n_unmapped", 0) for s in e2_sel),
            "n_best_hit_unmapped": sum(1 for s in e2_sel if s.get("best_hit_unmapped")),
            "gid_collisions": sum(s.get("gid_collisions", 0) for s in e2_sel)},
        "lineage_systems": {"e1": "ncbi (refdb.lineage)", "e2": "gtdb_r226 (refs.gtdb_lineage)"},
        "engines": {"e1": e1, "e2": e2}, "warnings": warnings,
        "outputs": {k: P[k] for k in ("routing", "pool_tsv", "pool_fa", "selection", "manifest")},
        "code": C.code_provenance(),
    }


# ------------------------------------------------------------------------------ launcher
#: wall-time rates for estimate(), measured 2026-12-03 on FM (load 75-90 on 64 threads, nice 10,
#: 4 threads): E1 0.400 Gbp subset x 100 contigs (0.31 Mbp) in 20.8 s (index-bound: ~52 s per
#: Gbp); 0.200 Gbp x 11,685 contigs (34.3 Mbp) in 21.4 s (-> ~1.6 s per Mbp of query per Gbp of
#: target for mapping, 45% of the contigs with a hit); E2 339 s load/index + 0.09 s for 100
#: contigs. Extrapolating the mapping rate to all of REFDB is optimistic (more hits per contig
#: against 41.5 Gbp, up to -N 50 alignments each): estimate() reports it as a lower bound x 1-3. At -N 1000 (since
#: 2026-12-10) the step-7 pilot's E1 took 1,245 s against 1,203 s at -N 50, so these rates still hold.
#: Genomes: 69 of 200 searched contigs resolved (34.5%) into 35 keys (0.51 per resolved
#: contig); 35 builds incl. 23 BV-BRC fetches took 27 s (~0.8 s per key) and 106 MB (~3 MB per
#: genome). Only ~10% of REFDB genomes have a cached genome dict, so most keys fetch one.
RATES = {"e1_index_s_per_gbp": 52.0, "e1_map_s_per_mbp_gbp": 1.6, "e2_load_s": 340.0,
         "e2_s_per_query": 0.001, "threads_measured": 4, "resolved_frac": 0.345,
         "keys_per_resolved": 0.51, "build_s_per_key": 0.8, "genome_mb": 3.0,
         "measured": True, "note": "2026-12-03 pilot (R2A_B_H2O stand-in), FM under load"}


def estimate(run_dir, *, split_index="4G", threads=16, pool_tsv=None, floors=None):
    """Runtime / RAM / disk estimate of a full step-7 run from a pool.tsv (the run's own, after
    `--until pool`, or pool_tsv: e.g. a stand-in's for the same assembly, whose pool can only
    shrink once step 6 credits contigs) and RATES. floors: (min_len_e1, min_len_e2), None for an
    engine that is off, to re-band the pool's lengths for that scenario (default: the pool.tsv's
    own bands). e1_hours is a range: the measured mapping rate x 1 to x 3 (denser hits against
    all of REFDB)."""
    from . import refdb as RD
    P = paths(run_dir)
    src = pool_tsv or P["pool_tsv"]
    if os.path.isfile(src):
        rows = C.read_tsv(src)
        if floors is not None:
            fl = {"e1": {"min_len": floors[0]}, "e2": {"min_len": floors[1]}}
            for r in rows:
                r["band"] = band_of(int(r["length"]), fl)
        e1 = [int(r["length"]) for r in rows if r["band"] == "e1"]
        e2 = [int(r["length"]) for r in rows if r["band"] == "e2"]
        basis = f"{'lengths' if floors is not None else 'bands'} of {src}"
    else:
        e1, e2, basis = [], [], "no pool.tsv yet (run with --until pool first for real numbers)"
    info = RD.manifest_info()
    tgbp = info["total_bp"] / 1e9
    parts = max(1, -(-int(info["total_bp"]) // int(RD._size_bp(split_index))))
    scale = RATES["threads_measured"] / max(1, min(threads, 16))
    idx_s = tgbp * RATES["e1_index_s_per_gbp"] if e1 else 0.0
    map_s = (sum(e1) / 1e6) * tgbp * RATES["e1_map_s_per_mbp_gbp"] * scale
    e2_s = (RATES["e2_load_s"] + len(e2) * RATES["e2_s_per_query"] * scale) if e2 else 0.0
    e1_peak = RD.part_rss_gb(info["total_bp"], split_index)
    n_search = len(e1) + len(e2)
    keys = [round(n_search * RATES["resolved_frac"] * RATES["keys_per_resolved"]), n_search]
    return {"basis": basis, "rates": "measured (pilot)" if RATES["measured"] else "provisional",
            "floors": list(floors) if floors is not None else "pool.tsv bands",
            "refdb_gbp": round(tgbp, 2), "e1_parts": parts, "e1_queries": len(e1),
            "e1_mbp": round(sum(e1) / 1e6, 2), "e1_peak_gb": round(e1_peak, 1),
            "e1_hours": [round((idx_s + map_s) / 3600, 2), round((idx_s + 3 * map_s) / 3600, 2)],
            "e2_queries": len(e2),
            "e2_mbp": round(sum(e2) / 1e6, 2), "e2_peak_gb": E2_NEED_GB,
            "e2_hours": round(e2_s / 3600, 2), "peak_gb": round(max(e1_peak, E2_NEED_GB), 1),
            "genome_keys": keys,
            "build_hours": [round(k * RATES["build_s_per_key"] / 3600, 2) for k in keys],
            "disk_gb": [round(0.5 + (sum(e1) + sum(e2)) / 1e9 * 2 + k * RATES["genome_mb"] / 1e3,
                              1) for k in keys]}


PILOT_REPORT = os.path.join(C.PKG, "validation", "length_study", "work", "pilot", "report.json")


def _pilot_scenario():
    """(label, e1, e2) from the length study's pilot report (its deciding L*, else the primary
    L* of a report written before the deciding block existed), for estimates only (a pilot
    report never sets a floor: resolve_floors refuses it), or None."""
    if not os.path.isfile(PILOT_REPORT):
        return None
    rep = _obj(C.read_json(PILOT_REPORT))
    dec = rep.get(STUDY_DECIDING)
    if isinstance(dec, dict):
        ls, how = {e: _obj(dec.get(e)).get("l_star") for e in ("e1", "e2")}, "deciding"
    else:
        ls, how = {e: p["l_star"] for e, p in _study_primary(rep).items()}, STUDY_PRIMARY
    if ls["e1"] is None and ls["e2"] is None:
        return None
    return (f"length-study pilot {how} L* (provisional)", ls["e1"], ls["e2"])


def _primary_scenario(floors):
    """(label, e1, e2) at the study report's literal-exclusion primary L* for the engines whose
    floor came from the study (user floors kept), when that differs from the floors: estimates
    only, to show what the deciding rule changed (E2 1000 -> 2000 moves 1-2 kb contigs to E1)."""
    prim = floors["study_report"].get(STUDY_PRIMARY) or {}
    got = {}
    for e in ("e1", "e2"):
        fl = floors[e]["min_len"]
        if floors[e]["source"] == "panel_length_study":
            p = (prim.get(e) or {}).get("common_l_star") or (prim.get(e) or {}).get("l_star")
            got[e] = p if p is not None else fl
        else:
            got[e] = fl
    if (got["e1"], got["e2"]) == (floors["e1"]["min_len"], floors["e2"]["min_len"]):
        return None
    if got["e2"] is not None and got["e2"] < F.E2_MIN_LEN:
        return None
    return ("primary L* (literal exclusion; comparison only, not a floor)", got["e1"], got["e2"])


def launcher(run_dir, script_path, *, threads=16, min_len_e1=None, min_len_e2=None,
             study_report=None, skip_reads=False, split_index="4G", unit=None, extra_args=(),
             pool_tsv=None, scenarios=None):
    """Write a bash launcher that starts step 7 for run_dir as a systemd-run --user unit
    (LimitNOFILE=1048576, nice 10, MemoryMax) after checking that step 6 finished
    (recruit/contig_assignments.tsv; ALLOW_NO_STEP6=1 to route without it), FM's available
    memory and a pre-flight (`fragments --check`: floors, reads gate, inputs) with the unit's
    own arguments. Floors are passed only when given (default: the length study's deciding L*,
    resolved when the unit starts). The reads gate is applied here as well when the floors
    resolve now: reads that could reach them refuse generation unless skip_reads. The header
    carries the floors' provenance (deciding L* and, beside it, the primary L*) and estimate()'s
    runtime / RAM / disk numbers per scenario: scenarios = [(label, e1, e2)], by default the
    floors as resolved now plus, when a study floor differs from the study's literal-exclusion
    primary L*, that primary scenario (comparison only); else the length-study pilot's L*
    (provisional) and the given user floors. Nothing is started here. Returns (script_path,
    {label: estimate})."""
    run_dir = os.path.abspath(run_dir)
    P = paths(run_dir)
    unit = unit or "magp-fragments-" + re.sub(r"[^A-Za-z0-9_.-]", "_", os.path.basename(run_dir))
    try:
        floors = resolve_floors(min_len_e1, min_len_e2, study_report)
        why = None
    except ValueError as exc:
        floors, why = None, str(exc)
    if floors is not None:
        gate = reads_gate(RU.load_run(run_dir), floors, skip_reads=True)
        if gate["status"] == "eligible_skipped" and not skip_reads:
            raise ValueError(f"{gate['max_fragment_len']}-bp read fragments reach the lowest floor "
                             f"{gate['lowest_floor']} bp and routing reads is not implemented "
                             f"({READS_DECISION}): the run would stop at the reads gate. "
                             "Regenerate with skip_reads (--skip-reads: reads go to step 8 "
                             "unrouted, recorded) or other floors")
        fl_text = (f"floors now: {floor_tokens(floors)}; reads gate: {gate['status']} "
                   f"({gate['reason']})")
        fl_text += "".join(f"\n# floor {e}: {floors[e]['detail']}" for e in ("e1", "e2"))
    else:
        fl_text = (f"floors unresolved now ({why}); the pre-flight resolves them at launch and "
                   "refuses until they resolve")
    if scenarios is None:
        if floors is not None:
            scenarios = [("as launched", floors["e1"]["min_len"], floors["e2"]["min_len"])]
            scenarios += [x for x in (_primary_scenario(floors),) if x]
        else:
            scenarios = [x for x in (_pilot_scenario(),) if x]
            u1, u2 = _user_floor(min_len_e1, "e1"), _user_floor(min_len_e2, "e2")
            if u1 is not None and u2 is not None:
                scenarios.append(("user floors", None if u1 == "off" else u1,
                                  None if u2 == "off" else u2))
    ests = {lab: estimate(run_dir, split_index=split_index, threads=threads, pool_tsv=pool_tsv,
                          floors=(e1, e2)) for lab, e1, e2 in scenarios}
    if not ests:
        ests = {"pool.tsv bands": estimate(run_dir, split_index=split_index, threads=threads,
                                           pool_tsv=pool_tsv)}
    peak = max(max(e["peak_gb"] for e in ests.values()), E2_NEED_GB)
    mem_max = int(peak + 6)
    need = mem_max + KEEP_FREE_GB
    args = ["--run-dir", run_dir, "--threads", str(threads), "--split-index", split_index]
    if min_len_e1 is not None:
        args += ["--min-len-e1", str(min_len_e1)]
    if min_len_e2 is not None:
        args += ["--min-len-e2", str(min_len_e2)]
    if study_report:
        args += ["--study-report", os.path.abspath(study_report)]
    if skip_reads:
        args += ["--skip-reads"]
    args += list(extra_args)
    base = [C.PYTHON, "-m", "mag_pipeline", "fragments", *args]
    cmd = " ".join(shlex.quote(str(x)) for x in base)
    est_lines = []
    for lab, est in ests.items():
        f = est["floors"]
        ftxt = (f"min_len_e1={f[0] if f[0] is not None else 'off'}, "
                f"min_len_e2={f[1] if f[1] is not None else 'off'}" if isinstance(f, list) else f)
        est_lines += [
            f"# [{lab}: {ftxt}] ({est['basis']}; rates {est['rates']})",
            f"#   E1 minimap2 vs REFDB ({est['refdb_gbp']} Gbp, {est['e1_parts']} parts of <= "
            f"{split_index}): {est['e1_queries']} contigs, {est['e1_mbp']} Mbp; peak RSS "
            f"~{est['e1_peak_gb']} GB; ~{est['e1_hours'][0]}-{est['e1_hours'][1]} h at {threads} "
            "threads",
            f"#   E2 skani vs GTDB r226: {est['e2_queries']} contigs, {est['e2_mbp']} Mbp; peak RSS "
            f"~{E2_NEED_GB} GB (36 GB measured); ~{est['e2_hours']} h",
            f"#   genome builds: ~{est['genome_keys'][0]} keys at the pilot's resolve and sharing "
            f"rates (at most {est['genome_keys'][1]}); ~{est['build_hours'][0]} h (at most "
            f"{est['build_hours'][1]} h), mostly BV-BRC genome fetches",
            f"#   disk: ~{est['disk_gb'][0]} GB (at most {est['disk_gb'][1]} GB) under {P['dir']}"]
    est_text = "\n".join(est_lines)
    text = f"""#!/bin/bash
# mag_pipeline step 7 (fragments) for {run_dir}
# generated {C.now_ct()} by mag_pipeline.fragments.launcher; the orchestrator runs it.
# {fl_text}
# Estimates per scenario:
{est_text}
# MemoryMax {mem_max}G, MemorySwapMax=0 (at the cap the unit is stopped, never pushed into
# FM's swap); this script refuses to start unless MemAvailable >= {need} GB (MemoryMax + the
# {KEEP_FREE_GB} GB FM keeps free). Resumable: re-running it continues.
set -euo pipefail
cd {shlex.quote(C.PRFBA)}
if [ ! -f {shlex.quote(os.path.join(run_dir, "recruit", "contig_assignments.tsv"))} ] && [ "${{ALLOW_NO_STEP6:-0}}" != 1 ]; then
  echo "step 6 has not run (no recruit/contig_assignments.tsv): run recruit first, or ALLOW_NO_STEP6=1" >&2; exit 1
fi
# pre-flight with the unit's own arguments: floors resolve, reads gate, inputs (writes nothing)
{cmd} --check || {{ echo "pre-flight failed (message above): not launching" >&2; exit 1; }}
AVAIL=$(awk '/^MemAvailable:/ {{print int($2/1048576)}}' /proc/meminfo)
echo "FM now: $(uptime)"; echo "MemAvailable: $AVAIL GB"
if [ "$AVAIL" -lt {need} ]; then echo "only $AVAIL GB available (< {need}); not launching" >&2; exit 1; fi
systemd-run --user --unit={shlex.quote(unit)} --collect --nice=10 \\
  -p LimitNOFILE=1048576 -p MemoryMax={mem_max}G -p MemorySwapMax=0 \\
  --working-directory={shlex.quote(C.PRFBA)} \\
  {cmd}
echo "started {unit}; follow: journalctl --user -u {unit} -f ; result: {P['summary']}"
"""
    with C.atomic_open(script_path) as fh:
        fh.write(text)
    os.chmod(script_path, 0o755)
    return script_path, ests


# ----------------------------------------------------------------------------------- CLI
def _read_ids(path):
    if not path:
        return None
    with open(path) as fh:
        return [x.split()[0] for x in fh if x.strip() and not x.startswith("#")]


def add_cli(sub):
    from . import refdb as RD
    RD.add_cli(sub)                        # refdb is not in __main__.STAGE_MODULES
    p = sub.add_parser("fragments", help="step 7: own synthetic genomes for long leftover "
                                         "fragments (skani E2 / minimap2 E1)")
    p.add_argument("--run-dir", required=True)
    p.add_argument("--min-len-e1", help="E1 floor in bp or 'off' (default: the length study's "
                                        "L*)")
    p.add_argument("--min-len-e2", help="E2 floor in bp (>= 1000) or 'off' (default: L*)")
    p.add_argument("--study-report", help=f"length-study report.json (default {STUDY_REPORT})")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--split-index", default="4G")
    p.add_argument("--refdb-gids", help="file of REFDB gids: map E1 against them only (pilot)")
    p.add_argument("--max-fragments", type=int, help="route at most N leftover contigs, "
                   "stratified over the bands (pilot)")
    p.add_argument("--knob", action="append", default=[], metavar="NAME=VALUE",
                   help="override a FRAGMENT_KNOBS entry (recorded)")
    p.add_argument("--skip-reads", action="store_true",
                   help="route contigs only even when reads could reach the floor")
    p.add_argument("--redo", action="store_true", help="delete fragments/ first")
    p.add_argument("--redo-from", choices=STAGES)
    p.add_argument("--until", choices=("pool", "e1", "e2", "select"))
    p.add_argument("--no-mem-guard", action="store_true")
    p.add_argument("--reuse-from", metavar="OLD_RUN",
                   help="link the genomes of an earlier run of the same sample whose record, "
                        "files and sources are unchanged instead of building them (same "
                        "filesystem; module docstring, Reuse)")
    p.add_argument("--reuse-accept-code", action="append", default=[], metavar="NAME",
                   help="with --reuse-from: link even though this build module differs from the "
                        "old build's (one of BUILD_CODE / BUILD_EXTERNAL; repeatable; recorded)")
    p.add_argument("--check", action="store_true",
                   help="pre-flight only (floors, reads gate, inputs; writes nothing): print "
                        "the result as JSON, exit non-zero on a refusal")
    p.set_defaults(fn=_cli_fragments)
    q = sub.add_parser("fragments-launcher", help="write a systemd-run launcher for step 7")
    q.add_argument("--run-dir", required=True)
    q.add_argument("--out", required=True, help="script path to write")
    q.add_argument("--threads", type=int, default=16)
    q.add_argument("--min-len-e1", help="pass this E1 floor (default: the study's L* at launch)")
    q.add_argument("--min-len-e2", help="pass this E2 floor (default: the study's L* at launch)")
    q.add_argument("--study-report")
    q.add_argument("--skip-reads", action="store_true",
                   help="pass --skip-reads (needed when reads could reach the floors)")
    q.add_argument("--split-index", default="4G")
    q.add_argument("--pool-tsv", help="estimate from this pool.tsv (e.g. a stand-in's)")
    q.add_argument("--scenario", action="append", default=[], metavar="LABEL:E1:E2",
                   help="estimate this floor scenario too (E1/E2 in bp or 'off'; repeatable)")
    q.set_defaults(fn=_cli_launcher)


def _scenario(text):
    lab, e1, e2 = text.rsplit(":", 2)
    conv = {e: (None if v.strip().lower() == "off" else int(v)) for e, v in (("e1", e1), ("e2", e2))}
    return (lab, conv["e1"], conv["e2"])


def _cli_fragments(a):
    from .synth import parse_knob
    if a.check:
        print(json.dumps(check(a.run_dir, min_len_e1=a.min_len_e1, min_len_e2=a.min_len_e2,
                               study_report=a.study_report, skip_reads=a.skip_reads), indent=1))
        return
    run(a.run_dir, min_len_e1=a.min_len_e1, min_len_e2=a.min_len_e2,
        study_report=a.study_report, threads=a.threads, split_index=a.split_index,
        refdb_gids=_read_ids(a.refdb_gids), max_fragments=a.max_fragments,
        knobs=dict(parse_knob(x) for x in a.knob), skip_reads=a.skip_reads,
        redo_all=a.redo, redo_from=a.redo_from, until=a.until, mem_guard=not a.no_mem_guard,
        reuse_from=a.reuse_from, reuse_accept_code=tuple(a.reuse_accept_code))


def _cli_launcher(a):
    path, ests = launcher(a.run_dir, a.out, threads=a.threads, min_len_e1=a.min_len_e1,
                          min_len_e2=a.min_len_e2, study_report=a.study_report,
                          skip_reads=a.skip_reads, split_index=a.split_index,
                          pool_tsv=a.pool_tsv,
                          scenarios=[_scenario(x) for x in a.scenario] or None)
    print(json.dumps({"script": path, "estimates": ests}, indent=1))
