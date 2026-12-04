#!/usr/bin/env python
"""Protocol driver of the planted-contaminant benchmark (mag_pipeline DESIGN.md section 6).

    cd ~/Documents/prFBA
    PY=~/Documents/py_venv/bin/python; M=mag_pipeline.validation.planted
    $PY -m $M.run_planted sample-step1 --sample S [--from-run RUN] [--threads T]
    $PY -m $M.run_planted prefetch-refs [--samples S ...] [--out JSON] [--retries 3] [--workers 4]
    $PY -m $M.make_chimeras --samples S ...
    $PY -m $M.run_planted search     --samples S ... [--threads T]  (skani, <= 50 per call)
    $PY -m $M.run_planted gunc       --sample S [--source-gunc DIR] [--threads T]
    $PY -m $M.run_planted evidence   --sample S [--scope chimera|sample] [--threads T]
    $PY -m $M.run_planted fidelity   --sample S --chimeras C1 .. C5 [--scope ..] [--threads T]
    $PY -m $M.run_planted fidelity-compare --sample S [--scope ..]  (re-compare saved audits)
    $PY -m $M.run_planted gunc-check --sample S --chimeras C1 C2 C3 [--threads 4]
    $PY -m $M.score_planted --samples S ...
    $PY -m $M.score_planted --compare-scopes --samples S ...

Protocol per chimera c (recipient r, donor d), as in DESIGN 6 and the W3 brief:
  * step 1 on c itself: skani search vs GTDB r226 (synth.skani_search, at most 50 chimeras
    per call: above 50 query files skani 0.3.2 builds its full marker index, ~38 GB RSS and
    ~5 min (measured 2026-12-03: 50 files no index, 51 files index; its help text says 100);
    the index also changes hits (2026-12-03: 80 dose-0 records differed between the modes,
    mostly very-low-AF hits, AF_query 0.02-0.05%, that only the no-index mode reported), so
    every search here runs without it, as production step 1 does (synth.skani_search: calls
    of <= synth.SKANI_MAX_QUERIES MAGs, hits in the canonical order); each call's log is checked),
    refs.translate_hits,
    synth.select (majority-aware anchor, ANI_KNOBS). The record keeps the FASTA's sha256.
  * stored raw skani records are read in the canonical hit order (synth.canonical_record, what
    production's synth.skani_search returns since 2026-12-04): the sample step 1's bin records
    (sample_step1, before translate_hits), the chimeras' records (load_chimera_step1, which
    re-derives the mapped hits and the selection from them: a selection stored from another
    order is never used) and the records fidelity serves to its mini runs (served_skani). skani
    lists hits of exactly equal ANI in a run-dependent order, which decides the record's best
    hit and contig_audit.build_panel's pick among equal-identity competitors of one genus. The
    stored files keep their order; a sample step 1 derived before this (no raw_hit_order in its
    pointer) is refused by `evidence`, `fidelity` and `prefetch-refs`.
  * the sample set is every DAS Tool bin of the sample minus r and d plus c (the per-sample
    step 1 of all bins supplies the others' records; MAG records are dropped, not genome ids,
    so another bin that shares the donor's reference keeps it).
  * panel scope `chimera` (default; DESIGN 6 / the brief): only c is audited, so the panel is
    contig_audit.build_panel([c], ...) over that set: c's own references, c's hit-list
    competitors and the own references of the other bins (other_mag_ref). Scope `sample`: the
    panel of the production iter-0 audit of that set, build_panel(every MAG of the set), which
    adds the other bins' hit-list competitors (role `panel` in c's evidence). Outputs of the
    two scopes are kept apart (evidence/ and evidence_sample/); score_planted --compare-scopes
    reports the decision deltas.
  * evidence with contig_audit's own functions: _minimap2 (same flags) -> parse_paf ->
    gather_evidence with the sample's depth tables (load_depth) and c's own GUNC output
    (qc.parse_gunc / qc.gunc_contig_taxonomy) -> decide. As audit_iteration does, c is refused
    when its own-reference DNA could not be fetched (contig_audit.check_own_dna); a competitor
    without DNA is dropped from the panel and listed in the evidence meta's panel_missing_dna.
Batching is exact: a minimap2 run is shared only by chimeras whose target set (the sorted
panel, or the own-reference list) is identical; a query's alignment does not depend on the
other queries of the batch. `fidelity` checks this against contig_audit.audit_iteration on mini
run dirs (init_run + synth.run_step1 + audit_iteration).

Reference DNA: `prefetch-refs` (run before the evidence stages) fetches into the pipeline's
reference store (cache/ref_contigs; refs.ensure_ref_contigs, BV-BRC) the DNA of every genome
the evidence and fidelity stages will read, from the current step-1 records: each bin's own
references and hit-list competitors, and the panel of every chimera with a current step-1
record in both scopes (a chimera searched later adds its own: rerun it after `search`).
Failed fetches are retried (up to --retries attempts, waiting 20 s, 40 s, ...); the report
(default work/prefetch_refs.json) lists the genomes needed, present, fetched and still
missing, and the command exits 2 when any is still missing.

Freshness: every stage checks that a chimera's FASTA still has its manifest sha256, and step-1
records and GUNC outputs store the sha256 of the FASTA they were made from: `search` and `gunc`
redo stale ones, `evidence` refuses them, and the evidence key holds the FASTA, GUNC and
step-1 hashes, the panel scope, the step-1 hit order, the evidence schema, the audit
parameters and the sha256 of the evidence-making code (plib.AUDIT_CODE: contig_audit.py,
qc.py), so `evidence` redoes what another code version made and `fidelity` and score_planted
refuse it. Dose-0 records must equal their recipients' records (else `search` and `evidence`
stop). `sample-step1` refuses a stored search that is not production's: one whose skani log
shows the full-index mode, or with a call of more than 50 queries (skani_calls.json, or the
query list mag_skani_hits wrote in a call directory).

GUNC: each chimera gets its own GUNC directory. Its DIAMOND hits are re-used from one GUNC run
on the sample's HQ bins (Prodigal -p meta calls genes per contig, gene ids are
'<contig>_<n>', DIAMOND reports one line per gene in gene order), concatenated in the
chimera's contig order with the exact gene count, and scored by GUNC 1.1.1's own run_gunc()
in the GUNC env (gunc_rescore.py). `gunc-check` compares this with a direct `gunc run`.
"""
from __future__ import annotations

import argparse
import collections
import contextlib
import copy
import json
import os
import subprocess
import time

from mag_pipeline import common as C
from mag_pipeline import contig_audit as A
from mag_pipeline import qc as Q
from mag_pipeline import refs as R
from mag_pipeline import runs as RU
from mag_pipeline import synth as S
from mag_pipeline.validation.planted import plib as P

TOPK = 100
MAX_SEARCH_QUERIES = S.SKANI_MAX_QUERIES   # 50: skani 0.3.2 loads its full marker index above
                                # 50 query files (measured 2026-12-03 CST: 50 none, 51 index;
                                # its help says 100); one value with production step 1
FULL_INDEX_MARK = S.SKANI_FULL_INDEX_MARK
RAW_HIT_ORDER = S.CANONICAL_HIT_ORDER   # stored raw skani records are read in this order
RAW_HITS_NAME = f"mag_top{TOPK}_skani_hits.{C.GTDB_DB_NAME}.json"
GUNC_DB_TAG = "progenomes_2.1"
GUNC_PY = os.path.join(C.GUNC_ENV, "bin", "python")
RESCORE = os.path.join(P.HERE, "gunc_rescore.py")
GUNC_TABLE = f"GUNC.{GUNC_DB_TAG}.maxCSS_level.tsv"
PREFETCH_REPORT = "prefetch_refs.json"  # prefetch-refs' report in the work dir (default)
PREFETCH_BACKOFF_S = 20                 # prefetch-refs waits 20 s, 40 s, ... between attempts


# ----------------------------------------------------------------- per-sample step 1
def _norm(obj):
    return json.loads(json.dumps(obj, sort_keys=True, default=str))


def canonical_records(raw):
    """{mag: stored raw skani record} -> the records (sorted by MAG) with their hits in
    synth.canonical_record's order: what production's synth.skani_search returns for the same
    skani output. Applied to every stored record the benchmark reads; the stored files keep
    their order. Idempotent: a record already in canonical order comes back equal."""
    return {m: S.canonical_record(raw[m]) for m in sorted(raw)}


def derive_step1(raw):
    """{mag: raw record in the canonical order} -> (hits_mapped, selection, translation
    stats), as synth.run_step1 derives them (refs.translate_hits, then synth.select with the
    production knobs)."""
    mapped, stats = R.translate_hits(raw)
    return mapped, S.select(mapped, S.knobs_with(None)), stats


def sample_raw_hits(s1):
    """{bin: raw skani record} of a per-sample step 1 (plib.load_sample_step1), in the
    canonical hit order."""
    return canonical_records(C.read_json(s1["raw_hits"]))


def load_sample_step1(work, sample):
    """plib.load_sample_step1, refused when its hits_mapped and selection were derived from the
    raw records in their stored order (a pointer without raw_hit_order: written before the
    canonical order was applied on read); rerun `sample-step1 --sample S`."""
    s1 = P.load_sample_step1(work, sample)
    if (s1.get("source") or {}).get("raw_hit_order") != RAW_HIT_ORDER:
        raise RuntimeError(f"{sample}: its per-sample step 1 was derived from the raw skani "
                           f"records in their stored hit order, not the canonical order "
                           f"{RAW_HIT_ORDER}; rerun `sample-step1 --sample {sample}` (it "
                           f"re-applies translate + select to the stored search)")
    return s1


def sample_step1(work, sample, *, from_run=None, threads=4, topk=TOPK):
    """Step 1 of every DAS Tool bin of the sample, as production runs it, snapshotted into
    work/<S>/sample_step1/ with the pointer work/<S>/sample_step1.json.

    from_run: an existing production run dir of this sample whose iter0 holds step 1 (the
    orchestrator's pilot for R2A_B_H2O; read only, the iter0 files are copied). Otherwise a run
    dir is initialised under work/<S>/sample_run and synth.run_step1(run, 0) runs there.
    A stored search that is not production's (stored_search_problems: skani's full-index mode,
    or a call of more than MAX_SEARCH_QUERIES queries) is refused before anything is written.
    In both cases translate_hits + select are re-applied with the current code to the stored
    raw skani records in the canonical hit order (canonical_records; the copied raw file keeps
    its order); the recomputed hits_mapped/selection are the benchmark's inputs (equal to what
    a fresh run_step1 on the same search returns). The pointer records raw_hit_order, the bins
    whose stored record was not in that order (`raw_not_canonical_as_stored`) and any
    difference from the run's own files (`recomputed_differs`)."""
    inputs = RU.salterns_inputs(sample)
    snap = P.sdir(work, sample, "sample_step1")
    if from_run:
        run_dir, source = os.path.abspath(from_run), "existing_run"
    else:
        run_dir, source = P.sdir(work, sample, "sample_run"), "computed"
        if not os.path.exists(os.path.join(RU.iter_dir(run_dir, 0), "step1.json")):
            P.checked(os.path.join(run_dir, "run.json"))
            RU.init_run(run_dir, inputs, force=os.path.exists(os.path.join(run_dir, "run.json")))
            S.run_step1(run_dir, 0, threads=threads, topk=topk)
    it = RU.iter_dir(run_dir, 0)
    bad = stored_search_problems(os.path.join(it, "skani"))
    if bad:     # e.g. > 50 bins in one call (before 2026-12-04): not production's mode
        redo = (f"Rerun `sample-step1 --sample {sample}` without --from-run (step 1 of its own "
                f"run dir {P.sdir(work, sample, 'sample_run')}, computed when absent)"
                if from_run else
                f"Move {run_dir} aside, rerun `sample-step1 --sample {sample}`")
        raise RuntimeError(
            f"{sample}: the stored step-1 search {bad[0]}; production step 1 searches in calls "
            f"of <= {MAX_SEARCH_QUERIES} MAGs (DESIGN 6). {redo}, then `search` and `evidence`")
    want = {C.mag_id(sample, C.fasta_stem(f)) for f in C.list_fastas(inputs["bins_src"])}
    have = set(RU.list_mags(RU.bins_dir(run_dir, 0)))
    if want != have:
        raise RuntimeError(f"{run_dir} iter0 bins differ from {sample}'s DAS Tool bins")
    files = {"selection": os.path.join(it, "selection.json"),
             "hits_mapped": os.path.join(it, "hits_mapped.json"),
             "raw_hits": os.path.join(it, "skani", f"mag_top{topk}_skani_hits.{C.GTDB_DB_NAME}.json"),
             "step1": os.path.join(it, "step1.json")}
    ptr = {"sample": sample, "source": source, "run_dir": run_dir, "created": C.now_ct(),
           "origin_stamps": {k: C.file_stamp(v) for k, v in files.items()}}
    for k, src in files.items():
        dst = os.path.join(snap, ("run_" if k in ("selection", "hits_mapped") else "")
                           + os.path.basename(src))
        C.write_json(P.checked(dst), C.read_json(src))
        ptr[f"run_{k}" if k in ("selection", "hits_mapped") else k] = dst
    raw = C.read_json(ptr["raw_hits"])
    if set(raw) != want:
        raise RuntimeError(f"{files['raw_hits']} does not cover every bin of {sample}")
    canon = canonical_records(raw)
    mapped, sel, _ = derive_step1(canon)
    ptr["hits_mapped"] = C.write_json(os.path.join(snap, "hits_mapped.json"), mapped)
    ptr["selection"] = C.write_json(os.path.join(snap, "selection.json"), sel)
    ptr["raw_hit_order"] = RAW_HIT_ORDER
    ptr["raw_not_canonical_as_stored"] = sorted(m for m in want if canon[m] != raw[m])
    run_sel, run_map = C.read_json(ptr["run_selection"]), C.read_json(ptr["run_hits_mapped"])
    ptr["recomputed_differs"] = {
        "selection": sorted(m for m in want if _norm(sel[m]) != _norm(run_sel.get(m))),
        "hits_mapped": sorted(m for m in want if _norm(mapped[m]) != _norm(run_map.get(m)))}
    C.write_json(P.sdir(work, sample, "sample_step1.json"), ptr)
    tiers = collections.Counter(r["tier"] for r in sel.values())
    C.log(f"{sample}: step 1 of {len(sel)} bins from {source} {run_dir}; tiers {dict(tiers)}; "
          f"{len(ptr['raw_not_canonical_as_stored'])} stored records put in the canonical hit "
          f"order; recomputed selection differs for "
          f"{len(ptr['recomputed_differs']['selection'])}", "planted")
    return ptr


# ------------------------------------------------------------------------ freshness
def fasta_sha(entry):
    """sha256 of a chimera FASTA; it must equal the manifest's (else make_chimeras is stale)."""
    sha = C.sha256_file(entry["fasta"])
    if sha != entry["sha256"]:
        raise RuntimeError(f"{entry['chimera']}: {entry['fasta']} differs from its manifest "
                           f"entry (rerun make_chimeras)")
    return sha


def _step1_path(work, sample, cid):
    return P.sdir(work, sample, "step1", f"{cid}.json")


def chimera_raw(work, sample, cid):
    """The chimera's stored raw skani record, in the canonical hit order."""
    return S.canonical_record(C.read_json(_step1_path(work, sample, cid))["raw"])


def load_chimera_step1(work, sample, cid):
    """The chimera's step-1 record as production step 1 makes it from the same skani output:
    the stored raw record in the canonical hit order, and the mapped hits and the selection
    re-derived from it (derive_step1); the mapped/selection stored by `search` are never used
    (a record stored before 2026-12-04 has them from skani's order). fasta_sha256 and the
    search stamp as stored."""
    rec = C.read_json(_step1_path(work, sample, cid))
    raw = canonical_records({cid: rec["raw"]})
    mapped, sel, _ = derive_step1(raw)
    return dict(rec, raw=raw[cid], mapped=mapped[cid], selection=sel[cid],
                raw_hit_order=RAW_HIT_ORDER)


def step1_fresh(work, sample, entry):
    """The chimera's step-1 record exists and was searched with the manifest's content."""
    p = _step1_path(work, sample, entry["chimera"])
    return os.path.exists(p) and C.read_json(p).get("fasta_sha256") == entry["sha256"]


def gunc_dir(work, sample, cid):
    return P.sdir(work, sample, "gunc", cid)


def gunc_fresh(work, sample, entry):
    """The chimera's GUNC output exists and was assembled from the manifest's content."""
    d = gunc_dir(work, sample, entry["chimera"])
    rj = os.path.join(d, "rescore.json")
    return (os.path.exists(os.path.join(d, GUNC_TABLE)) and os.path.exists(rj)
            and C.read_json(rj).get("fasta_sha256") == entry["sha256"])


# --------------------------------------------------------------- chimera step 1 search
def pending_search(work, samples, *, redo=False, chimeras=None):
    """[(sample, cid, entry)] of the chimeras whose step-1 record is missing or stale."""
    todo = []
    for s in samples:
        man = P.load_manifest(work, s)
        if not man:
            continue
        for cid, e in sorted(man["chimeras"].items()):
            if chimeras and cid not in chimeras:
                continue
            fasta_sha(e)
            if redo or not step1_fresh(work, s, e):
                todo.append((s, cid, e))
    return todo


def chunks(items, n=MAX_SEARCH_QUERIES):
    """Consecutive slices of at most n items (n <= MAX_SEARCH_QUERIES)."""
    if not 1 <= n <= MAX_SEARCH_QUERIES:
        raise ValueError(f"chunk size {n} outside 1..{MAX_SEARCH_QUERIES}")
    return [items[i:i + n] for i in range(0, len(items), n)]


def _call_dirs(skani_dir):
    """skani_dir and its c<NNN>/ call dirs (synth.skani_search runs more than `chunk` MAGs as
    calls there)."""
    return [skani_dir] + [os.path.join(skani_dir, d) for d in sorted(os.listdir(skani_dir))
                          if len(d) == 4 and d[0] == "c" and d[1:].isdigit()
                          and os.path.isdir(os.path.join(skani_dir, d))]


def indexed_search_logs(skani_dir):
    """The skani logs of a stored step-1 search (skani_dir itself and its c<NNN>/ call dirs)
    that say skani built its full marker index; [] when there are none or no such dir."""
    if not os.path.isdir(skani_dir):
        return []
    found = []
    for d in _call_dirs(skani_dir):
        for f in sorted(os.listdir(d)):
            p = os.path.join(d, f)
            if f.endswith(".log") and os.path.isfile(p):
                with open(p, errors="replace") as fh:
                    if any(FULL_INDEX_MARK in line for line in fh):
                        found.append(p)
    return found


def oversized_search_calls(skani_dir, db_name=C.GTDB_DB_NAME, limit=MAX_SEARCH_QUERIES):
    """[(source, n_queries)] of the calls of a stored step-1 search that searched more than
    `limit` queries (skani 0.3.2 builds its full marker index above 50 query files), counted
    from what the dir holds: skani_calls.json (synth.skani_search since 2026-12-04: each call's
    n_queries; its top-level n_queries is the total) and, in skani_dir and each c<NNN>/ call
    dir, the query list mag_skani_hits gave skani (query_mags.<db>.txt, one FASTA per line) or,
    without it, that call's run_stats.<db>.json n_mags. A dir that holds none of these and no
    call dirs was one call: its hits JSON's record count. [] when there is no such dir."""
    if not os.path.isdir(skani_dir):
        return []
    found, counted = [], False
    calls_json = os.path.join(skani_dir, "skani_calls.json")
    if os.path.isfile(calls_json):
        counted = True
        for c in C.read_json(calls_json).get("calls") or []:
            n = c.get("n_queries")
            n = len(c.get("mags") or []) if n is None else n
            if n > limit:
                found.append((f"{calls_json}: call {c.get('dir')}", n))
    dirs = _call_dirs(skani_dir)
    for d in dirs:
        qlist = os.path.join(d, f"query_mags.{db_name}.txt")
        stats = os.path.join(d, f"run_stats.{db_name}.json")
        if os.path.isfile(qlist):
            with open(qlist) as fh:
                n, src = sum(1 for line in fh if line.strip()), qlist
        elif os.path.isfile(stats) and C.read_json(stats).get("n_mags") is not None:
            n, src = C.read_json(stats)["n_mags"], stats
        else:
            continue
        counted = True
        if n > limit:
            found.append((src, n))
    hits = os.path.join(skani_dir, f"mag_top{TOPK}_skani_hits.{db_name}.json")
    if not counted and len(dirs) == 1 and os.path.isfile(hits):
        n = len(C.read_json(hits))
        if n > limit:
            found.append((hits, n))
    return found


def stored_search_problems(skani_dir):
    """Why a stored step-1 search is not production's ([] when it is): a skani log with the
    full-index mark (indexed_search_logs), or a call of more than MAX_SEARCH_QUERIES queries
    (oversized_search_calls)."""
    return ([f"ran in skani's full-index mode ({p})" for p in indexed_search_logs(skani_dir)]
            + [f"searched {n} queries in one call ({src})"
               for src, n in oversized_search_calls(skani_dir)])


def assert_non_indexed(skani_outdir):
    """Fail if skani logged its full-index mode (it must run as production step 1 does)."""
    for f in sorted(os.listdir(skani_outdir)):
        if not f.endswith(".log"):
            continue
        with open(os.path.join(skani_outdir, f), errors="replace") as fh:
            if any(FULL_INDEX_MARK in line for line in fh):
                raise RuntimeError(f"{os.path.join(skani_outdir, f)}: skani built its full marker "
                                   f"index (> {MAX_SEARCH_QUERIES} query files?)")


def search_chimeras(work, samples, *, threads=4, batch=None, redo=False, chimeras=None,
                    chunk=MAX_SEARCH_QUERIES):
    """skani searches (synth.skani_search, at most `chunk` <= MAX_SEARCH_QUERIES chimeras per
    call, each call in its own directory work/search/<batch>/c<NNN>/) over every chimera of the
    given samples whose step-1 record is missing or stale, then translate + majority-aware
    selection per chimera. Writes work/<S>/step1/<cid>.json = {chimera, fasta_sha256, raw,
    mapped, selection, search} after each call (an interrupted stage resumes with the remaining
    chimeras). Then every dose-0 record must equal its recipient's, up to the order of hits
    (_hit_sig; RuntimeError otherwise)."""
    todo = pending_search(work, samples, redo=redo, chimeras=chimeras)
    if not todo:
        C.log("search: nothing to do", "planted")
        return require_dose0(check_dose0_records(work, samples))
    batch = batch or ("b" + C.now_ct().replace(" ", "_").replace(":", "").replace("-", "")[:15])
    bdir = os.path.join(os.path.abspath(work), "search", batch)
    parts = chunks(todo, chunk)
    C.log(f"search: {len(todo)} chimeras in {len(parts)} skani call(s) of <= {chunk} ({bdir})",
          "planted")
    for i, part in enumerate(parts):
        cdir = os.path.join(bdir, f"c{i:03d}")
        qdir = P.makedirs(os.path.join(cdir, "bins"))
        for _, cid, e in part:
            link = os.path.join(qdir, f"{cid}.fa")
            if os.path.lexists(link):
                P.remove(link)
            P.symlink(os.path.abspath(e["fasta"]), link)
        sk = os.path.join(cdir, "skani")
        raw, hits_json = S.skani_search(qdir, sk, topk=TOPK, threads=threads)
        assert_non_indexed(sk)
        missing = sorted(cid for _, cid, _ in part if cid not in raw)
        if missing:
            raise RuntimeError(f"skani returned no record for {len(missing)} chimeras: "
                               f"{missing[:5]}")
        mapped, tstats = R.translate_hits({cid: raw[cid] for _, cid, _ in part})
        sel = S.select(mapped, S.knobs_with(None))
        stamp = {"batch": bdir, "chunk": i, "n_queries": len(part),
                 "hits_json": C.file_stamp(hits_json), "translation": tstats,
                 "knobs": S.knobs_with(None), "created": C.now_ct()}
        for s, cid, e in part:
            C.write_json(_step1_path(work, s, cid),
                         {"chimera": cid, "fasta_sha256": e["sha256"], "raw": raw[cid],
                          "mapped": mapped[cid], "selection": sel[cid], "search": stamp})
        C.log(f"search: call {i + 1}/{len(parts)} done ({len(part)} chimeras)", "planted")
    checks = check_dose0_records(work, samples)
    C.write_json(os.path.join(bdir, "checks.json"), checks)
    return require_dose0(checks)


def _hit_sig(rec):
    """The record's hits as (genome_id, ANI, AF_query, AF_ref), in the canonical order
    (-ANI, -AF_query, -AF_ref, genome_id). skani lists hits of exactly equal ANI in an order
    that can differ between runs, and selection takes the exact-ANI-tie union, so that order
    carries no information; any difference in the hits themselves still counts."""
    sig = [(str(h["genome_id"]), h.get("ani"), h.get("af_query"), h.get("af_ref"))
           for h in (rec or {}).get("top20") or []]
    return sorted(sig, key=lambda t: (-(t[1] or 0.0), -(t[2] or 0.0), -(t[3] or 0.0), t[0]))


def check_dose0_records(work, samples):
    """A dose-0 chimera has the recipient's content, so its skani record must equal the
    recipient's record in the per-sample step 1 (catches a lost or mis-keyed query, or a
    search mode that differs from step 1's). Like with like: both records are read in the
    canonical hit order (chimera_raw, sample_raw_hits), as every later stage reads them, and
    compared as _hit_sig lists."""
    out = {"n": 0, "equal": 0, "differ": []}
    for s in samples:
        man = P.load_manifest(work, s)
        if not man:
            continue
        try:
            raw = sample_raw_hits(P.load_sample_step1(work, s))
        except FileNotFoundError:
            continue
        for cid, e in sorted(man["chimeras"].items()):
            if e["dose_target"] != 0 or not step1_fresh(work, s, e):
                continue
            rec = chimera_raw(work, s, cid)
            out["n"] += 1
            if _hit_sig(rec) == _hit_sig(raw.get(e["recipient"])):
                out["equal"] += 1
            else:
                out["differ"].append(cid)
    C.log(f"dose-0 skani records equal to the recipient's: {out['equal']}/{out['n']}", "planted")
    return out


def require_dose0(checks):
    if checks["differ"]:
        raise RuntimeError(f"{len(checks['differ'])} dose-0 skani records differ from their "
                           f"recipients' (first: {checks['differ'][:5]}); evidence must not use "
                           f"these searches")
    return checks


# ---------------------------------------------------------------------------- GUNC
def ensure_gunc_source(work, sample, *, source=None, threads=4):
    """A GUNC output dir holding gene_calls/<mag>.genecalls.faa and
    diamond_output/<mag>.diamond.<db>.out for every HQ bin of the sample. `source` (e.g. the
    pilot run's iter0/qc/gunc, read only) is used when it covers them; otherwise GUNC runs
    once on the HQ bins (staged as <mag>.fa with original contig names, as qc.run_qc stages)
    into work/<S>/gunc_source/gunc."""
    hq = sorted(P.hq_bins(sample))

    def covers(d):
        return d and all(os.path.exists(os.path.join(d, "gene_calls", f"{m}.genecalls.faa"))
                         and os.path.exists(os.path.join(d, "diamond_output",
                                                         f"{m}.diamond.{GUNC_DB_TAG}.out"))
                         for m in hq)
    if source:
        if not covers(source):
            raise FileNotFoundError(f"{source} lacks gene calls / DIAMOND output of HQ bins")
        return os.path.abspath(source)
    out = P.sdir(work, sample, "gunc_source", "gunc")
    if covers(out):
        return out
    inp = P.sdir(work, sample, "gunc_source", "input")
    if os.path.isdir(inp):
        P.rmtree(inp)
    P.makedirs(inp)
    for m in hq:
        P.symlink(P.bin_fasta(sample, m), os.path.join(inp, f"{m}.fa"))
    if os.path.isdir(out):
        P.rmtree(out)
    P.checked(out)
    Q.run_gunc(inp, out, threads)
    if not covers(out):
        raise RuntimeError(f"GUNC on {inp} did not produce gene calls / DIAMOND output")
    return out


class GuncSource:
    """Per-contig gene ids (gene-call order) and per-gene DIAMOND lines of a GUNC run."""

    def __init__(self, gdir, mags):
        self.gdir, self.genes, self.lines = gdir, collections.defaultdict(list), {}
        for m in mags:
            with open(os.path.join(gdir, "gene_calls", f"{m}.genecalls.faa")) as fh:
                for line in fh:
                    if line.startswith(">"):
                        gene = line[1:].split(" ")[0].strip()
                        self.genes[gene.rpartition("_")[0]].append(gene)
            with open(os.path.join(gdir, "diamond_output", f"{m}.diamond.{GUNC_DB_TAG}.out")) as fh:
                for line in fh:
                    q = line.split("\t", 1)[0]
                    if q in self.lines:
                        raise ValueError(f"{gdir}: gene {q} has DIAMOND lines in two genomes")
                    self.lines.setdefault(q, []).append(line if line.endswith("\n") else line + "\n")

    def assemble(self, contigs):
        """(genes_called, DIAMOND lines) of a genome made of these original contigs (in order)."""
        missing = [c for c in contigs if c not in self.genes]
        genes = [g for c in contigs for g in self.genes.get(c, [])]
        lines = [ln for g in genes for ln in self.lines.get(g, [])]
        return len(genes), lines, missing


def _chimera_original_contigs(fasta):
    return [C.split_contig_name(n)[1] for n, _, _ in C.read_fasta(fasta)]


def pending_gunc(work, sample, man, *, redo=False, chimeras=None):
    """[(cid, entry)] of the chimeras whose GUNC output is missing or stale."""
    todo = []
    for cid, e in sorted(man["chimeras"].items()):
        if chimeras and cid not in chimeras:
            continue
        fasta_sha(e)
        if redo or not gunc_fresh(work, sample, e):
            todo.append((cid, e))
    return todo


def gunc_sample(work, sample, *, source=None, threads=4, chimeras=None, redo=False):
    """Per-chimera GUNC outputs (work/<S>/gunc/<cid>/) re-scored from re-used DIAMOND hits,
    for the chimeras whose output is missing or stale (rescore.json keeps the FASTA sha256)."""
    man = P.load_manifest(work, sample)
    todo = pending_gunc(work, sample, man, redo=redo, chimeras=chimeras)
    if not todo:
        C.log(f"{sample}: GUNC outputs complete", "planted")
        return {}
    src = ensure_gunc_source(work, sample, source=source, threads=threads)
    gs = GuncSource(src, sorted(P.hq_bins(sample)))
    jobs, meta = [], {}
    for cid, e in todo:
        tmp = gunc_dir(work, sample, cid) + ".tmp"
        if os.path.isdir(tmp):
            P.rmtree(tmp)
        contigs = _chimera_original_contigs(e["fasta"])
        n_genes, lines, missing = gs.assemble(contigs)
        dmd = os.path.join(tmp, "diamond_output", f"{cid}.diamond.{GUNC_DB_TAG}.out")
        P.makedirs(os.path.dirname(dmd))
        P.checked(os.path.join(tmp, "gunc_output", f"{cid}.contig_assignments.tsv"))
        with C.atomic_open(P.checked(dmd)) as fh:
            fh.writelines(lines)
        C.write_json(os.path.join(tmp, "gene_counts.json"), {cid: n_genes})
        jobs.append({"genome": cid, "diamond_file": dmd, "genes_called": n_genes, "out_dir": tmp})
        meta[cid] = {"genes_called": n_genes, "diamond_lines": len(lines),
                     "contigs_without_genes": len(missing), "source": src,
                     "fasta_sha256": e["sha256"]}
    spec = P.sdir(work, sample, "gunc", "rescore_jobs.json")
    C.write_json(spec, {"db": GUNC_DB_TAG, "jobs": jobs})
    r = subprocess.run([GUNC_PY, "-I", RESCORE, spec], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"gunc_rescore failed: {r.stderr[-2000:]}")
    version = json.loads(r.stdout.strip().splitlines()[-1]).get("gunc_version")
    for job in jobs:
        final = gunc_dir(work, sample, job["genome"])
        C.write_json(os.path.join(job["out_dir"], "rescore.json"),
                     dict(meta[job["genome"]], gunc_version=version, created=C.now_ct()))
        if os.path.isdir(final):
            P.rmtree(final)
        P.replace(job["out_dir"], final)
    C.log(f"{sample}: GUNC re-scored for {len(jobs)} chimeras", "planted")
    return meta


def gunc_check(work, sample, chimeras, *, threads=4):
    """Direct `gunc run` (qc.run_gunc flags) over the given chimeras in ONE run, compared with
    their re-scored outputs: maxCSS rows, contig assignment files, gene calls per contig,
    DIAMOND lines, and the parsed qc views (parse_gunc, gunc_contig_taxonomy). The direct run
    is reused only for the same chimeras with the same FASTA sha256 (out/planted_key.json)."""
    man = P.load_manifest(work, sample)
    d = P.sdir(work, sample, "gunc_direct")
    inp, out = os.path.join(d, "input"), os.path.join(d, "out")
    want = {cid: fasta_sha(man["chimeras"][cid]) for cid in chimeras}
    for cid in chimeras:
        if not gunc_fresh(work, sample, man["chimeras"][cid]):
            raise RuntimeError(f"{cid}: no current re-scored GUNC output (run `gunc` first)")
    kpath = os.path.join(out, "planted_key.json")
    if not (os.path.exists(os.path.join(out, GUNC_TABLE)) and os.path.exists(kpath)
            and C.read_json(kpath) == want):
        if os.path.isdir(inp):
            P.rmtree(inp)
        P.makedirs(inp)
        for cid in chimeras:
            C.write_fasta(os.path.join(inp, f"{cid}.fa"),
                          ((C.split_contig_name(n)[1], s)
                           for n, _, s in C.read_fasta(man["chimeras"][cid]["fasta"])))
        if os.path.isdir(out):
            P.rmtree(out)
        P.checked(out)
        Q.run_gunc(inp, out, threads)
        C.write_json(kpath, want)
    src = GuncSource(ensure_gunc_source(work, sample, source=_pilot_gunc(sample)),
                     sorted(P.hq_bins(sample)))
    direct_tab = {r["genome"]: r for r in C.read_tsv(os.path.join(out, GUNC_TABLE))}
    report = {"sample": sample, "chimeras": {}, "created": C.now_ct()}
    for cid in chimeras:
        mine = gunc_dir(work, sample, cid)
        row_d = direct_tab.get(cid)
        row_m = {r["genome"]: r for r in C.read_tsv(os.path.join(mine, GUNC_TABLE))}.get(cid)
        ca = f"gunc_output/{cid}.contig_assignments.tsv"
        al = f"gunc_output/{cid}.{GUNC_DB_TAG}.all_levels.tsv"
        same_file = {f: _same_bytes(os.path.join(out, f), os.path.join(mine, f)) for f in (ca, al)}
        # gene calls per contig: direct faa vs the source bins' faa
        faa = collections.defaultdict(list)
        with open(os.path.join(out, "gene_calls", f"{cid}.genecalls.faa")) as fh:
            for line in fh:
                if line.startswith(">"):
                    g = line[1:].split(" ")[0].strip()
                    faa[g.rpartition("_")[0]].append(g)
        contigs = _chimera_original_contigs(man["chimeras"][cid]["fasta"])
        gene_diff = [c for c in contigs if faa.get(c, []) != src.genes.get(c, [])]
        with open(os.path.join(out, "diamond_output", f"{cid}.diamond.{GUNC_DB_TAG}.out")) as fh:
            d_lines = fh.readlines()
        with open(os.path.join(mine, "diamond_output", f"{cid}.diamond.{GUNC_DB_TAG}.out")) as fh:
            m_lines = fh.readlines()
        d_by = {ln.split("\t", 1)[0]: ln.split("\t")[1:3] for ln in d_lines}
        m_by = {ln.split("\t", 1)[0]: ln.split("\t")[1:3] for ln in m_lines}
        hit_diff = sorted(g for g in set(d_by) | set(m_by) if d_by.get(g) != m_by.get(g))
        # the direct run holds several chimeras that share contig ids: parse each one from its
        # own view (its maxCSS row + its contig file), as the audit sees a chimera's GUNC dir
        view = os.path.join(d, "split", cid)
        if os.path.isdir(view):
            P.rmtree(view)
        P.makedirs(os.path.join(view, "gunc_output"))
        C.write_tsv(os.path.join(view, GUNC_TABLE), [row_d] if row_d else [],
                    list(row_d.keys()) if row_d else ["genome"])
        P.copy2(os.path.join(out, ca), os.path.join(view, ca))
        parsed_d = (Q.parse_gunc(view).get(cid), Q.gunc_contig_taxonomy(view))
        parsed_m = (Q.parse_gunc(mine).get(cid), Q.gunc_contig_taxonomy(mine))
        report["chimeras"][cid] = {
            "fasta_sha256": want[cid],
            "maxcss_row_equal": row_d == row_m, "direct_row": row_d, "rescored_row": row_m,
            "files_identical": same_file,
            "contigs_with_different_gene_calls": gene_diff[:20], "n_gene_call_diff": len(gene_diff),
            "diamond_lines_identical": d_lines == m_lines,
            "n_genes_with_different_top_hit": len(hit_diff), "hit_diff_examples": hit_diff[:10],
            "parsed_equal": _norm(parsed_d) == _norm(parsed_m),
        }
    report["all_equal"] = all(v["maxcss_row_equal"] and v["parsed_equal"]
                              for v in report["chimeras"].values())
    C.write_json(os.path.join(d, "report.json"), report)
    C.log(f"GUNC check: re-scored == direct for "
          f"{sum(v['maxcss_row_equal'] and v['parsed_equal'] for v in report['chimeras'].values())}"
          f"/{len(chimeras)} chimeras", "planted")
    return report


def _same_bytes(a, b):
    if not (os.path.exists(a) and os.path.exists(b)):
        return None
    return C.sha256_file(a) == C.sha256_file(b)


def _pilot_gunc(sample):
    """The orchestrator pilot's iter0 GUNC dir when it belongs to this sample (read only)."""
    d = os.path.join(RU.iter_dir(P.PILOT_RUN, 0), "qc", "gunc")
    if os.path.isdir(d) and os.path.exists(os.path.join(P.PILOT_RUN, "run.json")) \
            and RU.load_run(P.PILOT_RUN).get("sample") == sample:
        return d
    return None


# ------------------------------------------------------------------------ evidence
def chimera_sets(s1, cs, entry):
    """(selection, mapped) of the chimera's sample set: every bin but the recipient and the
    donor, plus the chimera, in sorted MAG order (the order run_step1 writes them)."""
    drop = {entry["recipient"], entry["donor"]}
    cid = entry["chimera"]
    sel = {m: r for m, r in s1["selection"].items() if m not in drop}
    hm = {m: r for m, r in s1["hits_mapped"].items() if m not in drop}
    sel[cid], hm[cid] = cs["selection"], cs["mapped"]
    return ({m: sel[m] for m in sorted(sel)}, {m: hm[m] for m in sorted(hm)})


def step1_refs(s1, mag):
    """The genome ids a MAG selected in the per-sample step 1 (its own references)."""
    return [str(x["genome_id"]) for x in (s1["selection"].get(mag) or {}).get("selected", [])]


def _group_files(work, sample, kind, targets):
    h = P.json_key(list(targets))[:16]
    return P.sdir(work, sample, "aln", f"{kind}_{h}")


def _align_group(work, sample, kind, targets, origs, seqs, dna, p, threads):
    """minimap2 (contig_audit._minimap2, production flags) of the given original contigs against
    the concatenation of `targets` in that order; cached by (targets, query sha)."""
    base = _group_files(work, sample, kind, targets)
    q = base + ".query.fa"
    C.write_fasta(P.checked(q), ((o, seqs[o]) for o in sorted(origs)))
    key = {"targets": list(targets), "query_sha256": C.sha256_file(q), "preset": p["preset"],
           "mm_args": p["mm_args"]}
    paf = base + ".paf.gz"
    kpath = f"{paf}.key.json"
    if not (os.path.exists(paf) and os.path.exists(kpath) and C.read_json(kpath) == key):
        tgt = A._concat([dna[g] for g in targets], P.checked(base + ".targets.fna"))
        try:
            A._minimap2(tgt, q, P.checked(paf), p,
                        threads if kind == "comp" else min(threads, 8), key=key)
        finally:
            with contextlib.suppress(OSError):
                P.remove(tgt)
    return A.parse_paf(paf)


def plan_chimeras(work, sample, man, s1, p, chimeras=None, scope="chimera"):
    """Per chimera: its sample set, lineage index and panel under the given scope ('chimera':
    build_panel([c]); 'sample': build_panel(every MAG of the set), the production iter-0
    scope), plus the recipient's and the chimera's step-1 anchors and the recipient's and
    donor's own references from the per-sample step 1 (taken before they are dropped)."""
    if scope not in P.SCOPES:
        raise ValueError(f"unknown panel scope {scope!r}")
    plans = {}
    for cid, e in sorted(man["chimeras"].items()):
        if chimeras and cid not in chimeras:
            continue
        if not step1_fresh(work, sample, e):
            raise FileNotFoundError(f"{cid}: no step-1 record made from the current FASTA "
                                    f"(run `search`)")
        cs = load_chimera_step1(work, sample, cid)
        sel, hm = chimera_sets(s1, cs, e)
        lin_idx = A._lineage_index(hm)
        panel, own, _ = A.build_panel([cid] if scope == "chimera" else sorted(sel),
                                      sel, hm, lin_idx, p)
        plans[cid] = {"entry": e, "cs": cs, "selection": sel, "mapped": hm, "lin_idx": lin_idx,
                      "panel": panel, "own": own, "scope": scope,
                      "recipient_anchor": P.anchor_info(s1["selection"].get(e["recipient"]),
                                                        s1["hits_mapped"].get(e["recipient"])),
                      "chimera_anchor": P.anchor_info(cs["selection"], cs["mapped"]),
                      "recipient_refs": step1_refs(s1, e["recipient"]),
                      "donor_refs": step1_refs(s1, e["donor"])}
    return plans


def evidence_key(pl, scope, code, gunc_table, params):
    """What one chimera's evidence rows depend on (stored as 'key' in evidence*/<cid>.json,
    JSON-normalised): evidence schema, panel scope, sha256 of the evidence-making code
    (`code` = plib.audit_code()), the target and own-reference lists, the FASTA, GUNC table
    and step-1 selection hashes, the hit order the step-1 records were read in (evidence made
    from records in their stored order is redone) and the audit parameters."""
    return _norm({"schema": P.EVIDENCE_SCHEMA, "scope": scope, "audit_code": code,
                  "targets": list(pl["targets"]), "own": list(pl["ogs"]),
                  "fasta_sha256": fasta_sha(pl["entry"]),
                  "gunc": C.sha256_file(gunc_table) if os.path.exists(gunc_table) else None,
                  "step1": P.json_key(pl["cs"]["selection"]),
                  "step1_fasta_sha256": pl["cs"].get("fasta_sha256"),
                  "raw_hit_order": RAW_HIT_ORDER, "params": params})


def require_current_evidence(cid, meta, sha, scope="chimera"):
    """Stored evidence meta of a chimera must be of the current schema, made from the FASTA with
    this sha256, from step-1 records read in the canonical hit order (raw_hit_order in its key)
    and by the current contig_audit.py/qc.py (else RuntimeError: run `evidence`)."""
    key = (meta or {}).get("key") or {}
    if (meta or {}).get("schema") != P.EVIDENCE_SCHEMA or key.get("fasta_sha256") != sha \
            or key.get("audit_code") != P.audit_code() \
            or key.get("raw_hit_order") != RAW_HIT_ORDER:
        raise RuntimeError(f"{cid}: {scope}-scope evidence is stale (other schema, FASTA, "
                           f"step-1 hit order or contig_audit/qc code; run `evidence`)")
    return meta


def evidence_sample(work, sample, *, threads=4, chimeras=None, redo=False,
                    allow_missing_gunc=False, scope="chimera"):
    """Evidence rows of every chimera of the sample under a panel scope
    (work/<S>/evidence[_<scope>]/<cid>.tsv + .json)."""
    man = P.load_manifest(work, sample)
    s1 = load_sample_step1(work, sample)
    require_dose0(check_dose0_records(work, [sample]))
    inputs = RU.salterns_inputs(sample)
    p = dict(A.DEFAULT_PARAMS)
    plans = plan_chimeras(work, sample, man, s1, p, scope=scope)   # all: stable group keys
    dna = R.ensure_ref_contigs({g for pl in plans.values() for g in pl["panel"]})
    for cid, pl in plans.items():
        pl["missing_dna"] = sorted(g for g in pl["panel"] if not dna.get(g))
        A.check_own_dna(pl["own"], [cid], pl["missing_dna"])   # as audit_iteration: refuse
        for g in pl["missing_dna"]:            # competitors only (they can only weaken evidence)
            pl["panel"].pop(g, None)
        pl["targets"] = tuple(sorted(pl["panel"]))
        pl["ogs"] = tuple(g for g in pl["own"].get(cid, []) if g in pl["panel"])
        pl["contigs"] = [(n, s) for n, _, s in C.read_fasta(pl["entry"]["fasta"])]
        pl["origs"] = [C.split_contig_name(n)[1] for n, _ in pl["contigs"]]
    edir = P.evidence_dir(work, sample, scope)
    code = P.audit_code()
    todo = []
    for cid, pl in plans.items():
        if chimeras and cid not in chimeras:
            continue
        gd = gunc_dir(work, sample, cid)
        table = os.path.join(gd, GUNC_TABLE)
        if os.path.exists(table) and not gunc_fresh(work, sample, pl["entry"]):
            raise RuntimeError(f"{cid}: GUNC output in {gd} was made from other content "
                               f"(run `gunc`)")
        if not os.path.exists(table) and not allow_missing_gunc:
            raise FileNotFoundError(f"{cid}: no GUNC output in {gd} (run `gunc` first)")
        pl["key"] = evidence_key(pl, scope, code, table, p)
        jp = os.path.join(edir, f"{cid}.json")
        if not redo and os.path.exists(jp) and C.read_json(jp).get("key") == pl["key"]:
            continue
        todo.append(cid)
    if not todo:
        C.log(f"{sample}: evidence ({scope} scope) complete for {len(plans)} chimeras", "planted")
        return {}
    seqs = {o: s for pl in plans.values() for o, (_, s) in zip(pl["origs"], pl["contigs"])}
    comp_groups, own_groups = collections.defaultdict(set), collections.defaultdict(set)
    for pl in plans.values():
        comp_groups[pl["targets"]].update(pl["origs"])
        if pl["ogs"]:
            own_groups[pl["ogs"]].update(pl["origs"])
    need_comp = {plans[c]["targets"] for c in todo}
    need_own = {plans[c]["ogs"] for c in todo if plans[c]["ogs"]}
    comp_res = {t: _align_group(work, sample, "comp", t, comp_groups[t], seqs, dna, p, threads)
                for t in sorted(need_comp)}
    own_res = {t: _align_group(work, sample, "own", t, own_groups[t], seqs, dna, p, threads)
               for t in sorted(need_own)}
    depth, libs = A.load_depth(inputs["depth_dir"])
    own_lib = inputs.get("own_library") or sample
    out = {}
    for cid in todo:
        pl = plans[cid]
        gd = gunc_dir(work, sample, cid)
        gunc = Q.gunc_contig_taxonomy(gd) if os.path.isdir(gd) else {}
        gunc_mags = Q.parse_gunc(gd) if os.path.isdir(gd) else {}
        owners = {g: v["roles"] for g, v in pl["panel"].items()}
        ch = comp_res[pl["targets"]]
        comp_hits = {f"{cid}{C.SEP}{o}": ch[o] for o in pl["origs"] if o in ch}
        own_hits = {}
        if pl["ogs"]:
            oh = own_res[pl["ogs"]]
            own_hits = {f"{cid}{C.SEP}{o}": oh[o] for o in pl["origs"] if o in oh}
        status = "built" if pl["ogs"] else "abstained"
        rows = A.gather_evidence(0, cid, pl["contigs"], status,
                                 pl["ogs"][0] if pl["ogs"] else None, own_hits, comp_hits,
                                 set(pl["ogs"]), owners, pl["lin_idx"], depth, libs, own_lib,
                                 gunc, p, gunc_mag=gunc_mags.get(cid))
        summ = {}
        for rule in sorted(A.RULES):
            summ[rule] = A.decide(copy.deepcopy(rows), rule, p)[cid]
        A.decide(rows, A.DEFAULT_RULE, p)
        C.write_tsv(os.path.join(edir, f"{cid}.tsv"), rows, A.EVIDENCE_COLUMNS)
        out[cid] = _evidence_meta(pl, cid, summ, gunc_mags.get(cid), len(gunc))
        C.write_json(os.path.join(edir, f"{cid}.json"), out[cid])
    n_dom = sum(v["n_donor_refs_other_mag_ref"] for v in out.values())
    n_dhl = sum(1 for v in out.values() if v["donor_refs_in_panel"])
    C.log(f"{sample}: evidence ({scope} scope) for {len(todo)} chimeras ({len(need_comp)} panel "
          f"alignments, {len(need_own)} own alignments); donor references in the panel of "
          f"{n_dhl} chimeras, as other_mag_ref {n_dom} times", "planted")
    return out


def _evidence_meta(pl, cid, summ, gunc_row, n_gunc_contigs):
    """Per-chimera evidence metadata. `af_stratum` is the RECIPIENT's step-1 anchor stratum
    (constant over a pair's doses); the chimera's own anchor keeps the plain names (tier,
    anchor_*) plus chimera_af_stratum, and `reanchored` says its anchor differs from the
    recipient's (dilution by the donor or a move to the donor's reference)."""
    e, sel = pl["entry"], pl["cs"]["selection"]
    rec, ch = pl["recipient_anchor"], pl["chimera_anchor"]
    roles = {g: (pl["panel"].get(g) or {}).get("roles", {}).get(cid) or "panel"
             for g in pl["targets"]}
    donor_in_panel = {g: roles[g] for g in pl["donor_refs"] if g in roles}
    return {
        "schema": P.EVIDENCE_SCHEMA, "chimera": cid, "key": _norm(pl["key"]),
        "created": C.now_ct(), "scope": pl["scope"],
        "recipient": e["recipient"], "donor": e["donor"], "relation": e["relation"],
        "dose_target": e["dose_target"], "dose_realized": e["dose_realized"],
        "af_stratum": rec["stratum"], "recipient_tier": rec["tier"],
        "recipient_anchor_gid": rec["anchor_gid"], "recipient_af_query": rec["af_query"],
        "recipient_anchor_ani": rec["ani"],
        "tier": ch["tier"], "n_selected": sel.get("n_selected"),
        "anchor_gid": ch["anchor_gid"], "anchor_af_query": ch["af_query"],
        "anchor_ani": ch["ani"], "anchor_lineage": ch["lineage"],
        "chimera_af_stratum": ch["stratum"], "reanchored": ch["anchor_gid"] != rec["anchor_gid"],
        "minority_anchor_avoided": sel.get("minority_anchor_avoided"),
        "n_minority_hits": sel.get("n_minority_hits"),
        "panel_size": len(pl["targets"]), "panel_missing_dna": pl["missing_dna"],
        "role_counts": dict(collections.Counter(roles.values())),
        "own_targets": list(pl["ogs"]),
        "recipient_step1_refs": pl["recipient_refs"],
        "donor_step1_refs": pl["donor_refs"],
        "donor_refs_in_panel": donor_in_panel,
        "n_donor_refs_other_mag_ref": sum(1 for v in donor_in_panel.values()
                                          if v == "other_mag_ref"),
        "gunc": gunc_row, "gunc_contigs": n_gunc_contigs,
        "summaries": summ,
    }


# ------------------------------------------------------------------------ fidelity
@contextlib.contextmanager
def served_skani(records):
    """Replace synth.skani_search for the duration: it serves stored raw records (the batched
    search's chimera records and the sample step 1's bin records) in the canonical hit order
    (synth.canonical_record), i.e. what production's skani_search returns for the same skani
    output, writing the hits JSON the real search writes, so run_step1 runs unchanged
    (translate, select, build, DNA) without another skani call."""
    real = S.skani_search

    def fake(bins, outdir, mags=None, *, topk=100, threads=16, db=C.GTDB_SKANI_DB,
             db_name=C.GTDB_DB_NAME, **kw):
        if os.path.isdir(outdir) and os.listdir(outdir):
            raise FileExistsError(f"skani outdir {outdir} is not empty")
        P.makedirs(outdir)
        names = sorted(mags) if mags is not None else RU.list_mags(bins)
        recs = {m: S.canonical_record(records[m]) for m in names}
        hj = C.write_json(os.path.join(outdir, f"mag_top{topk}_skani_hits.{db_name}.json"), recs)
        C.write_json(os.path.join(outdir, "served_records.json"),
                     {"note": "records served from stored searches (no skani call)",
                      "hit_order": RAW_HIT_ORDER, "mags": names})
        return recs, hj
    S.skani_search = fake
    try:
        yield
    finally:
        S.skani_search = real


def _tsv_cells(rows):
    """Rows -> list of {column: TSV cell string} exactly as common.write_tsv renders them."""
    return [{c: C._cell(r.get(c)) for c in A.EVIDENCE_COLUMNS} for r in rows]


def fidelity_dir(work, sample, scope="chimera"):
    if scope not in P.SCOPES:
        raise ValueError(f"unknown panel scope {scope!r}")
    return P.sdir(work, sample, "fidelity" if scope == "chimera" else f"fidelity_{scope}")


def fidelity(work, sample, chimeras, *, threads=4, scope="chimera"):
    """For each chimera: a mini run dir (runs.init_run with every bin of the sample but the
    recipient and donor, plus the chimera), synth.run_step1 with skani served from the stored
    records (in the canonical hit order), the chimera's own GUNC outputs as iter0/qc/gunc, then
    contig_audit.audit_iteration under each rule (mags=[chimera] for scope 'chimera'; every MAG
    for scope 'sample', as production iter 0 audits); the chimera's rows of its
    contig_evidence.tsv are compared cell by cell with the batched evidence of that scope
    replayed under the same rule."""
    man = P.load_manifest(work, sample)
    s1 = load_sample_step1(work, sample)
    raw_bins = sample_raw_hits(s1)
    inputs = RU.salterns_inputs(sample)
    fdir, edir = fidelity_dir(work, sample, scope), P.evidence_dir(work, sample, scope)
    report = {"sample": sample, "scope": scope, "created": C.now_ct(), "chimeras": {}}
    for cid in chimeras:
        e = man["chimeras"][cid]
        sha = fasta_sha(e)
        if not (step1_fresh(work, sample, e) and gunc_fresh(work, sample, e)):
            raise RuntimeError(f"{cid}: step-1 record or GUNC output is stale (run search/gunc)")
        require_current_evidence(cid, C.read_json(os.path.join(edir, f"{cid}.json")), sha, scope)
        fd = os.path.join(fdir, cid)
        src = os.path.join(fd, "bins_src")
        if os.path.isdir(src):
            P.rmtree(src)
        P.makedirs(src)
        for f in C.list_fastas(inputs["bins_src"]):
            m = C.mag_id(sample, C.fasta_stem(f))
            if m not in (e["recipient"], e["donor"]):
                P.symlink(f, os.path.join(src, os.path.basename(f)))
        stem = cid.split(C.MAG_SEP, 1)[1]
        C.write_fasta(os.path.join(src, f"{stem}.fa"),
                      ((C.split_contig_name(n)[1], s) for n, _, s in C.read_fasta(e["fasta"])))
        run_dir = os.path.join(fd, "run")
        if os.path.isdir(run_dir):
            P.rmtree(run_dir)
        P.checked(os.path.join(run_dir, "run.json"))
        RU.init_run(run_dir, {"sample": sample, "bins_src": src,
                              "depth_dir": inputs["depth_dir"], "own_library": sample})
        records = {m: raw_bins[m] for m in raw_bins if m not in (e["recipient"], e["donor"])}
        records[cid] = chimera_raw(work, sample, cid)
        with served_skani(records):
            S.run_step1(run_dir, 0, threads=threads)
        it = RU.iter_dir(run_dir, 0)
        P.copytree(gunc_dir(work, sample, cid), os.path.join(it, "qc", "gunc"))
        mine = C.read_tsv(os.path.join(edir, f"{cid}.tsv"))
        res = {"fasta_sha256": sha, "step1_selection_equal": None, "rules": {}}
        sel_run = C.read_json(os.path.join(it, "selection.json"))
        cs = load_chimera_step1(work, sample, cid)
        ref_sel = {m: r for m, r in s1["selection"].items() if m not in (e["recipient"], e["donor"])}
        ref_sel[cid] = cs["selection"]
        res["step1_selection_equal"] = _norm(sel_run) == _norm(ref_sel)
        res["step1_selection_differs"] = sorted(m for m in sel_run
                                                if _norm(sel_run[m]) != _norm(ref_sel.get(m)))
        for rule in sorted(A.RULES):
            A.audit_iteration(run_dir, 0, mags=[cid] if scope == "chimera" else None,
                              rule=rule, threads=threads)
            direct = [r for r in C.read_tsv(os.path.join(it, "audit", "contig_evidence.tsv"))
                      if r["mag"] == cid]
            C.write_tsv(os.path.join(fd, f"direct_{rule}.tsv"), direct, A.EVIDENCE_COLUMNS)
            batched = copy.deepcopy(mine)
            A.decide(batched, rule, A.DEFAULT_PARAMS)
            b_cells = _tsv_cells(batched)
            d_cells = [{c: r.get(c, "") for c in A.EVIDENCE_COLUMNS} for r in direct]
            diffs = collections.Counter()
            examples = []
            dmap = {r["contig"]: r for r in d_cells}
            for r in b_cells:
                d = dmap.get(r["contig"])
                if d is None:
                    diffs["missing_in_direct"] += 1
                    continue
                for c in A.EVIDENCE_COLUMNS:
                    if r[c] != d[c]:
                        diffs[c] += 1
                        if len(examples) < 10:
                            examples.append({"contig": r["contig"], "column": c,
                                             "batched": r[c], "direct": d[c]})
            dec_b = collections.Counter(r["decision"] for r in b_cells)
            dec_d = collections.Counter(r["decision"] for r in d_cells)
            # like with like: the direct TSV replayed from its rounded cells, as score replays
            d_rep = copy.deepcopy(direct)
            A.decide(d_rep, rule, A.DEFAULT_PARAMS)
            d_rep = {r["contig"]: r["decision"] for r in d_rep}
            res["rules"][rule] = {
                "n_contigs": [len(b_cells), len(d_cells)],
                "cells_differing": dict(diffs), "examples": examples,
                "decisions_equal": all(dmap.get(r["contig"], {}).get("decision") == r["decision"]
                                       for r in b_cells) and len(b_cells) == len(d_cells),
                "decisions_equal_replayed": all(d_rep.get(r["contig"]) == r["decision"]
                                                for r in b_cells),
                "direct_written_vs_replayed_differs": sum(
                    1 for r in d_cells if d_rep.get(r["contig"]) != r["decision"]),
                "decision_counts_batched": dict(dec_b), "decision_counts_direct": dict(dec_d),
                "audit_json_panel_size": C.read_json(os.path.join(it, "audit", "audit.json"))
                .get("panel_size"),
            }
        res["all_cells_equal"] = all(not v["cells_differing"] for v in res["rules"].values())
        res["all_decisions_equal"] = all(v["decisions_equal"] for v in res["rules"].values())
        report["chimeras"][cid] = res
        C.log(f"fidelity {cid}: cells equal {res['all_cells_equal']}, decisions equal "
              f"{res['all_decisions_equal']}", "planted")
    report["all_cells_equal"] = all(v["all_cells_equal"] for v in report["chimeras"].values())
    report["all_decisions_equal"] = all(v["all_decisions_equal"]
                                        for v in report["chimeras"].values())
    C.write_json(os.path.join(fdir, "report.json"), report)
    return report


EVIDENCE_ONLY = tuple(c for c in A.EVIDENCE_COLUMNS if c not in ("decision", "rule", "reason"))


def compare_fidelity(work, sample, chimeras=None, scope="chimera"):
    """Re-compare the saved direct audits (fidelity[_<scope>]/<cid>/direct_<rule>.tsv) with the
    batched evidence of that scope, separating what can differ:
      evidence_cells_equal   every evidence column (all but decision/rule/reason), as written;
      decisions_equal        batched rows replayed (decide) vs the direct decisions as written;
      replayed_equal         both TSVs replayed under the rule: decisions and reasons equal;
      reason_text_diffs      direct-as-written vs batched-replayed 'reason' strings that differ
                             (decide embeds some z-scores unformatted, so a reason written from
                             unrounded floats differs from one replayed from the 6-digit TSV).
    -> fidelity[_<scope>]/compare.json"""
    fdir, edir = fidelity_dir(work, sample, scope), P.evidence_dir(work, sample, scope)
    cids = chimeras or sorted(d for d in os.listdir(fdir)
                              if os.path.isdir(os.path.join(fdir, d)))
    out = {"sample": sample, "scope": scope, "created": C.now_ct(), "chimeras": {}}
    for cid in cids:
        batched = C.read_tsv(os.path.join(edir, f"{cid}.tsv"))
        res = {}
        for rule in sorted(A.RULES):
            p = os.path.join(fdir, cid, f"direct_{rule}.tsv")
            if not os.path.exists(p):
                res[rule] = None
                continue
            direct = [r for r in C.read_tsv(p) if r["mag"] == cid]
            dmap = {r["contig"]: r for r in direct}
            ev_diff = collections.Counter()
            for r in batched:
                d = dmap.get(r["contig"])
                for c in EVIDENCE_ONLY:
                    if d is None or r[c] != d[c]:
                        ev_diff[c] += 1
            b_rep = copy.deepcopy(batched)
            A.decide(b_rep, rule, A.DEFAULT_PARAMS)
            d_rep = copy.deepcopy(direct)
            A.decide(d_rep, rule, A.DEFAULT_PARAMS)
            d_rep = {r["contig"]: r for r in d_rep}
            reason_diffs = [{"contig": r["contig"], "batched": r["reason"],
                             "direct": dmap[r["contig"]]["reason"]}
                            for r in b_rep if r["contig"] in dmap
                            and C._cell(r["reason"]) != dmap[r["contig"]]["reason"]]
            res[rule] = {
                "n_contigs": [len(batched), len(direct)],
                "evidence_cells_equal": not ev_diff and len(batched) == len(direct),
                "evidence_cells_differing": dict(ev_diff),
                "decisions_equal": len(batched) == len(direct) and all(
                    dmap.get(r["contig"], {}).get("decision") == r["decision"] for r in b_rep),
                "replayed_equal": all(
                    (d_rep.get(r["contig"]) or {}).get("decision") == r["decision"]
                    and (d_rep.get(r["contig"]) or {}).get("reason") == r["reason"]
                    for r in b_rep),
                "reason_text_diffs": len(reason_diffs),
                "reason_examples": reason_diffs[:3],
                "decision_counts": dict(collections.Counter(r["decision"] for r in b_rep)),
            }
        done = [v for v in res.values() if v]
        out["chimeras"][cid] = {
            "rules": res, "n_rules": len(done),
            "evidence_cells_equal": bool(done) and all(v["evidence_cells_equal"] for v in done),
            "decisions_equal": bool(done) and all(v["decisions_equal"] for v in done),
            "replayed_equal": bool(done) and all(v["replayed_equal"] for v in done)}
    ch = out["chimeras"].values()
    out["summary"] = {k: sum(1 for v in ch if v[k]) for k in
                      ("evidence_cells_equal", "decisions_equal", "replayed_equal")}
    out["summary"]["n"] = len(out["chimeras"])
    C.write_json(os.path.join(fdir, "compare.json"), out)
    C.log(f"fidelity compare ({scope} scope): {out['summary']}", "planted")
    return out


# -------------------------------------------------------------------- reference DNA
def has_ref_dna(gid):
    """The pipeline's reference store holds gid's DNA (cache/ref_contigs/<gid>.fna as
    refs.ensure_ref_contig writes it, non-empty)."""
    p = R.ref_contigs_path(gid)
    return os.path.isfile(p) and os.path.getsize(p) > 0


def needed_refs(work, samples):
    """The reference genomes whose DNA the later stages read, from the current step-1 records:
    every bin's own references in the per-sample step 1 (fidelity's mini runs fetch them in
    synth.run_step1), the bins' own hit-list competitors (contig_audit.build_panel over every
    bin of the per-sample step 1: they enter the scope-sample panel of every chimera whose
    sample set holds the bin, and fidelity's sample-scope audits; known before any chimera is
    searched) and, for every chimera with a current step-1 record, its panel in both scopes as
    evidence_sample plans it (plan_chimeras: contig_audit.build_panel over the scope's MAGs;
    its own references, hit-list competitors, other_mag_ref and, in scope sample, the other
    bins' competitors). A chimera without a current step-1 record adds nothing of its own
    (listed under chimeras_without_step1: rerun prefetch-refs after `search`); a sample without
    a chimera manifest adds nothing. -> ({gid: roles}, {sample: counts}); roles: 'own' (a
    chimera's own reference: `evidence` refuses the chimera without its DNA), 'bin_own',
    'competitor_bins', 'competitor_chimera', 'competitor_sample' (dropped from that scope's
    panel without DNA)."""
    p = dict(A.DEFAULT_PARAMS)
    need, info = collections.defaultdict(set), {}
    for s in samples:
        man = P.load_manifest(work, s)
        if not man:
            info[s] = {"manifest": False}
            continue
        s1 = load_sample_step1(work, s)
        for rec in s1["selection"].values():
            for g in S.own_refs(rec):
                need[g].add("bin_own")
        bins, _, _ = A.build_panel(sorted(s1["selection"]), s1["selection"], s1["hits_mapped"],
                                   A._lineage_index(s1["hits_mapped"]), p)
        for g, v in bins.items():
            if "own" not in v["roles"].values():
                need[g].add("competitor_bins")
        fresh = [c for c, e in sorted(man["chimeras"].items()) if step1_fresh(work, s, e)]
        per = {"manifest": True, "chimeras": len(man["chimeras"]),
               "chimeras_without_step1": sorted(set(man["chimeras"]) - set(fresh)),
               "panel_genomes_bins": len(bins)}
        for scope in P.SCOPES:
            plans = plan_chimeras(work, s, man, s1, p, chimeras=fresh, scope=scope) if fresh \
                else {}
            genomes = set()
            for cid, pl in plans.items():
                for g, v in pl["panel"].items():
                    need[g].add("own" if v["roles"].get(cid) == "own" else f"competitor_{scope}")
                    genomes.add(g)
            per[f"panel_genomes_{scope}"] = len(genomes)
        info[s] = per
    return {g: sorted(r) for g, r in sorted(need.items())}, info


def fetch_missing_refs(gids, *, retries=3, workers=4, backoff=PREFETCH_BACKOFF_S, sleep=None):
    """refs.ensure_ref_contigs on the genomes without DNA in the store, up to `retries`
    attempts (it returns None for a failed fetch and never retries; 0 attempts: report only),
    waiting backoff * i seconds before attempt i + 1.
    -> (present before, fetched, still missing, [per-attempt counts])."""
    sleep = sleep or time.sleep
    present = sorted(g for g in set(gids) if has_ref_dna(g))
    missing = sorted(set(gids) - set(present))
    fetched, attempts = [], []
    for i in range(max(0, retries)):
        if not missing:
            break
        if i:
            sleep(backoff * i)
        got = R.ensure_ref_contigs(missing, workers=workers)
        now = sorted(g for g in missing if got.get(g) and has_ref_dna(g))
        attempts.append({"attempt": i + 1, "tried": len(missing), "fetched": len(now),
                         "at": C.now_ct()})
        fetched += now
        missing = sorted(set(missing) - set(now))
    return present, sorted(fetched), missing, attempts


def prefetch_refs(work, samples=None, *, out=None, retries=3, workers=4,
                  backoff=PREFETCH_BACKOFF_S):
    """Fetch, before the evidence stages, the DNA of every reference genome they will read
    (needed_refs) into the pipeline's reference store, retrying failed fetches: evidence
    would otherwise drop a competitor whose fetch failed once and change the scores (DESIGN 6,
    2026-12-04). Writes the report {samples, counts, needed, present, fetched, failed,
    failed_own, roles, by_sample, attempts, ...} to `out` (default work/prefetch_refs.json) and
    returns it; `main` exits 2 when `failed` is not empty. counts also gives the chimeras
    without a current step-1 record and the samples without a manifest, whose genomes are not
    in the set (rerun after `search`). samples: default every sample with a chimera manifest."""
    samples = list(samples or [s for s in P.SAMPLES if P.load_manifest(work, s)])
    need, info = needed_refs(work, samples)
    present, fetched, failed, attempts = fetch_missing_refs(
        sorted(need), retries=retries, workers=workers, backoff=backoff)
    own = {g for g, roles in need.items() if "own" in roles or "bin_own" in roles}
    n_wo = sum(len(v.get("chimeras_without_step1") or []) for v in info.values())
    no_man = sorted(s for s, v in info.items() if not v.get("manifest"))
    rep = {"samples": samples, "store": C.REF_CONTIGS, "retries": retries,
           "counts": {"needed": len(need), "present": len(present), "fetched": len(fetched),
                      "failed": len(failed), "chimeras_without_step1": n_wo,
                      "samples_without_manifest": len(no_man)},
           "needed": sorted(need), "present": present, "fetched": fetched, "failed": failed,
           "failed_own": sorted(set(failed) & own), "roles": need, "by_sample": info,
           "attempts": attempts, "created": C.now_ct()}
    out = out or os.path.join(os.path.abspath(work), PREFETCH_REPORT)
    C.write_json(P.checked(out), rep)
    C.log(f"prefetch-refs: {len(need)} reference genomes needed by {len(samples)} samples: "
          f"{len(present)} present, {len(fetched)} fetched, {len(failed)} still missing "
          f"({len(rep['failed_own'])} of them own references); not counted: {n_wo} chimeras "
          f"without a current step-1 record, samples without a manifest {no_man} -> {out}",
          "planted")
    return rep


# ------------------------------------------------------------------------- driver
def run_sample(work, sample, *, threads=4, gunc_source=None, scope="chimera"):
    """gunc + evidence for one sample (after sample-step1, make_chimeras and search)."""
    gunc_sample(work, sample, source=gunc_source or _pilot_gunc(sample), threads=threads)
    return evidence_sample(work, sample, threads=threads, scope=scope)


# ------------------------------------------------------------------------------- CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", default=P.WORK_DEFAULT)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("sample-step1", help="step 1 of every DAS Tool bin of a sample")
    p.add_argument("--sample", required=True)
    p.add_argument("--from-run", help="existing run dir whose iter0 has step 1 (read only)")
    p.add_argument("--threads", type=int, default=4)

    p = sub.add_parser("prefetch-refs", help="fetch the reference DNA the evidence and "
                                             "fidelity stages will read (BV-BRC, retried); "
                                             "exit 2 when any genome is still missing")
    p.add_argument("--samples", nargs="+", help="default: every sample with a manifest")
    p.add_argument("--out", help=f"JSON report (default: <work>/{PREFETCH_REPORT})")
    p.add_argument("--retries", type=int, default=3,
                   help="fetch attempts per missing genome (0: report only)")
    p.add_argument("--workers", type=int, default=4)

    p = sub.add_parser("search", help=f"skani searches (<= {MAX_SEARCH_QUERIES} chimeras per "
                                      "call) for the chimeras without a current step-1 record")
    p.add_argument("--samples", nargs="+", required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--batch", help="batch directory name under work/search/")
    p.add_argument("--redo", action="store_true")

    p = sub.add_parser("gunc", help="per-chimera GUNC outputs from re-used DIAMOND hits")
    p.add_argument("--sample", required=True)
    p.add_argument("--source-gunc", help="GUNC dir with gene_calls/ and diamond_output/ of the "
                                         "sample's HQ bins (default: pilot iter0 for its sample, "
                                         "else run GUNC on the HQ bins)")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--redo", action="store_true")

    p = sub.add_parser("gunc-check", help="direct GUNC run vs re-scored outputs")
    p.add_argument("--sample", required=True)
    p.add_argument("--chimeras", nargs="+", required=True)
    p.add_argument("--threads", type=int, default=4)

    p = sub.add_parser("evidence", help="panels, alignments, evidence rows per chimera")
    p.add_argument("--sample", required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--chimeras", nargs="*")
    p.add_argument("--scope", choices=P.SCOPES, default="chimera")
    p.add_argument("--redo", action="store_true")
    p.add_argument("--allow-missing-gunc", action="store_true")

    p = sub.add_parser("fidelity", help="batched evidence vs audit_iteration on mini runs")
    p.add_argument("--sample", required=True)
    p.add_argument("--chimeras", nargs="+", required=True)
    p.add_argument("--scope", choices=P.SCOPES, default="chimera")
    p.add_argument("--threads", type=int, default=4)

    p = sub.add_parser("fidelity-compare", help="re-compare saved direct audits with the "
                                                "batched evidence (no realignment)")
    p.add_argument("--sample", required=True)
    p.add_argument("--chimeras", nargs="*")
    p.add_argument("--scope", choices=P.SCOPES, default="chimera")

    p = sub.add_parser("sample", help="gunc + evidence for one sample")
    p.add_argument("--sample", required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--source-gunc")
    p.add_argument("--scope", choices=P.SCOPES, default="chimera")

    a = ap.parse_args(argv)
    work = P.guard_work(a.work)
    if a.cmd == "sample-step1":
        sample_step1(work, a.sample, from_run=a.from_run, threads=a.threads)
    elif a.cmd == "search":
        search_chimeras(work, a.samples, threads=a.threads, batch=a.batch, redo=a.redo)
    elif a.cmd == "prefetch-refs":
        rep = prefetch_refs(work, a.samples, out=a.out, retries=a.retries, workers=a.workers)
        if rep["failed"]:
            raise SystemExit(2)
    elif a.cmd == "gunc":
        gunc_sample(work, a.sample, source=a.source_gunc or _pilot_gunc(a.sample),
                    threads=a.threads, redo=a.redo)
    elif a.cmd == "gunc-check":
        gunc_check(work, a.sample, a.chimeras, threads=a.threads)
    elif a.cmd == "evidence":
        evidence_sample(work, a.sample, threads=a.threads, chimeras=a.chimeras or None,
                        redo=a.redo, allow_missing_gunc=a.allow_missing_gunc, scope=a.scope)
    elif a.cmd == "fidelity":
        fidelity(work, a.sample, a.chimeras, threads=a.threads, scope=a.scope)
    elif a.cmd == "fidelity-compare":
        compare_fidelity(work, a.sample, a.chimeras or None, scope=a.scope)
    elif a.cmd == "sample":
        run_sample(work, a.sample, threads=a.threads, gunc_source=a.source_gunc, scope=a.scope)


if __name__ == "__main__":
    main()
