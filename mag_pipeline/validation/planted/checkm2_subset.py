#!/usr/bin/env python
"""CheckM2 before/after removal on a subset of real chimeras (mag_pipeline DESIGN.md section 6:
"Metrics per rule ... and for a subset CheckM2 before/after"). Runs after score_planted, whose
criterion.json supplies the chosen grid point.

    cd ~/Documents/prFBA; PY=~/Documents/py_venv/bin/python
    M=mag_pipeline.validation.planted.checkm2_subset
    $PY -m $M stage   --work W --samples S .. --out W/checkm2_subset [--per-cell 3]
                      [--criterion W/score_sample/criterion.json] [--scope sample]
    $PY -m $M checkm2 --out W/checkm2_subset --threads 16      (CheckM2; needs >= 60 GB free)
    $PY -m $M report  --out W/checkm2_subset

stage: the dose > 0 chimeras of the four known classes in CRC32(chimera id) order, the first
`per_cell` of every (class, dose) cell. Each chimera's rows (its evidence of panel scope
--scope, default chimera) are replayed (contig_audit.decide, as score_planted does) under each
rule's production default and, with --criterion, the chosen grid point. That point must have
been chosen on the same scope: the criterion.json's `scope` (score_planted writes it; a file
without one counts as `chimera`, score_planted's default) must equal --scope, else `stage`
refuses before writing anything (a point chosen on one scope, replayed on the other scope's
evidence, would describe neither). full_run.sh's checkm2 stage stages scope `sample`, which
decides (DESIGN 6), with score_sample/criterion.json. Genomes staged in one input dir, contigs
under their original ids (as qc.stage_input stages them; each source FASTA must still have its
manifest sha256):
  <chimera>              before: the chimera itself;
  <chimera>__rm_<hash>   after: the chimera minus a setting's REMOVE_* contigs (one genome per
                         distinct removal set; an empty removal set is the chimera itself);
  <dose-0 chimera>       the recipient alone (= the chimera minus exactly its planted contigs).
checkm2: qc.run_checkm2 (CheckM2 predict --allmodels, CPU only, production settings) on that
dir, once qc.available_gb() >= 60 GB (wait_for_memory, as need_free in run/full_run.sh: without
NEED_FREE_WAIT_MIN it stops at once; with it, as postmerge_chain.sh sets it, it polls every
NEED_FREE_POLL_S seconds, default 60, for up to that many minutes; a memory stop exits 3).
report: per chimera x setting, CheckM2 completeness / contamination before, after and of the
recipient, d = after - before, residual = after - recipient, and qc.gate(before, after)
(the GUNC clause is inactive: GUNC is not run on these genomes) -> report.tsv; means and gate
acceptance per setting x class x dose -> summary.json.

Freshness: subset.json keeps a key (every staged genome's source sha256 and removed contigs,
and the settings with their parameters) and the scope. `stage` always recomputes the key
(seconds): when it differs from the stored key, or the stored subset was staged for the other
scope, every source FASTA is checked against its manifest sha256, then subset.json, input/ and
checkm2/ are removed and the genomes staged afresh (subset.json, with the new key, is written
last); `checkm2` reuses a quality report only when checkm2/subset_key.json equals the key, and
`report` refuses a report made for other genomes.
"""
from __future__ import annotations

import argparse
import collections
import hashlib
import json
import os
import re
import statistics
import time

from mag_pipeline import common as C
from mag_pipeline import qc as Q
from mag_pipeline.validation.planted import plib as P
from mag_pipeline.validation.planted import score_planted as SP

MIN_FREE_GB = 60                   # FM rule: keep >= 40 GB free; CheckM2 needs ~15 GB
REPORT_COLUMNS = ("chimera", "sample", "relation", "dose_target", "dose_realized", "setting",
                  "rule", "grid_id", "n_removed", "removed_bp", "removed_planted_bp",
                  "planted_bp", "after_genome", "model", "before_completeness",
                  "before_contamination", "after_completeness", "after_contamination",
                  "recipient_completeness", "recipient_contamination", "d_completeness",
                  "d_contamination", "residual_contamination", "gate_accepted", "gate_reason")


def settings_from(criterion=None):
    """[(setting name, rule, grid_id, params)]: every rule's production default, plus the
    criterion's chosen grid point when a criterion.json is given."""
    out = [(f"{g['rule']}:default", g["rule"], g["grid_id"], g["params"])
           for g in SP.GRID if g["is_default"]]
    if criterion:
        ch = (C.read_json(criterion).get("decision") or {}).get("chosen")
        if ch:
            gp = next(g for g in SP.GRID if g["grid_id"] == ch["grid_id"])
            out.append((f"chosen:{gp['grid_id']}", gp["rule"], gp["grid_id"], gp["params"]))
    return out


def pick(chims, per_cell=3):
    """The first `per_cell` dose > 0 chimeras of each (known class, dose) in CRC32 order."""
    cells = collections.defaultdict(list)
    for ch in sorted(chims, key=lambda c: (P.crc32(c["chimera"]), c["chimera"])):
        e = ch["entry"]
        if e["dose_target"] > 0 and e["relation"] in P.CLASSES:
            key = (e["relation"], e["dose_target"])
            if len(cells[key]) < per_cell:
                cells[key].append(ch)
    return [ch for key in sorted(cells) for ch in cells[key]]


def _rm_name(cid, removed):
    h = hashlib.sha256("\n".join(sorted(removed)).encode()).hexdigest()[:10]
    return f"{cid}__rm_{h}"


def plan(chims, settings, per_cell=3):
    """-> {chimera: {...entry fields, recipient genome, settings: {name: {...}}}} and the
    genomes to stage {genome name: (source FASTA, its manifest sha256, contigs to leave out)}."""
    by_cid = {ch["chimera"]: ch for ch in chims}
    out, genomes = {}, {}
    for ch in pick(chims, per_cell):
        e, cid = ch["entry"], ch["chimera"]
        zero = P.chimera_id(e["recipient"], e["relation"], 0.0)
        if zero not in by_cid:
            raise ValueError(f"{cid}: its dose-0 chimera {zero} has no evidence/entry")
        genomes[cid] = (e["fasta"], e["sha256"], ())
        z = by_cid[zero]["entry"]
        genomes[zero] = (z["fasta"], z["sha256"], ())
        planted = {c for c, (o, _) in ch["truth"].items() if o == "donor"}
        rec = {"sample": ch["sample"], "relation": e["relation"], "dose_target": e["dose_target"],
               "dose_realized": e["dose_realized"], "recipient_genome": zero,
               "planted_bp": sum(ch["truth"][c][1] for c in planted), "settings": {}}
        for name, rule, gid, params in settings:
            dec, _ = SP.decide_chimera(ch, rule, params)
            removed = sorted(c for c, d in dec.items() if SP.is_removed(d))
            after = _rm_name(cid, removed) if removed else cid
            if removed:
                genomes[after] = (e["fasta"], e["sha256"], tuple(removed))
            rec["settings"][name] = {
                "rule": rule, "grid_id": gid, "after_genome": after, "n_removed": len(removed),
                "removed_bp": sum(ch["truth"][c][1] for c in removed),
                "removed_planted_bp": sum(ch["truth"][c][1] for c in removed if c in planted)}
        out[cid] = rec
    return out, genomes


def subset_key(genomes, settings):
    """What the staged genomes and the CheckM2 report depend on (JSON-normalised)."""
    return json.loads(json.dumps({
        "genomes": {g: {"sha256": sha, "removed": sorted(drop)}
                    for g, (_, sha, drop) in sorted(genomes.items())},
        "settings": [[n, r, gid, params] for n, r, gid, params in settings]}, sort_keys=True))


def check_criterion_scope(criterion, scope):
    """The panel scope on whose evidence criterion.json chose its grid point (its `scope`,
    written by score_planted; a file without one counts as `chimera`, score_planted's default)
    must be `scope`: replayed on the other scope's evidence, the chosen point would describe
    neither scope. -> that scope; ValueError otherwise."""
    rec = C.read_json(criterion).get("scope") or "chimera"
    if rec != scope:
        raise ValueError(f"{criterion} holds the grid point chosen on {rec}-scope evidence, but "
                         f"the subset would replay it on {scope}-scope evidence (--scope "
                         f"{scope}); nothing staged: pass --scope {rec}, or the criterion.json "
                         f"of a {scope}-scope score (score_planted --scope {scope})")
    return rec


def stage(work, samples, out, *, per_cell=3, criterion=None, scope="chimera"):
    if criterion:
        check_criterion_scope(criterion, scope)          # before anything is read or written
    chims = [ch for s in samples for ch in SP.load_sample(work, s, scope)]
    sets = settings_from(criterion)
    picked, genomes = plan(chims, sets, per_cell)
    key = subset_key(genomes, sets)
    meta_path = os.path.join(out, "subset.json")
    inp = os.path.join(out, "input")
    old = C.read_json(meta_path) if os.path.exists(meta_path) else {}
    if old.get("key") == key and old.get("scope") == scope \
            and all(os.path.exists(os.path.join(inp, f"{g}.fa")) for g in genomes):
        C.log(f"checkm2 subset: {len(genomes)} staged genomes are current", "planted")
        return picked
    for name, (fasta, sha, _) in sorted(genomes.items()):     # before anything is removed
        if C.sha256_file(fasta) != sha:
            raise ValueError(f"{fasta} differs from its manifest entry (rerun make_chimeras)")
    if os.path.exists(meta_path):
        P.remove(meta_path)               # no key until every genome of the new key is staged
    for d in ("input", "checkm2"):
        if os.path.isdir(os.path.join(out, d)):
            P.rmtree(os.path.join(out, d))
    P.makedirs(inp)
    for name, (fasta, _, drop) in sorted(genomes.items()):
        drop = set(drop)
        recs = [(C.split_contig_name(n)[1], s) for n, _, s in C.read_fasta(fasta) if n not in drop]
        C.write_fasta(os.path.join(inp, f"{P.check_id(name)}.fa"), recs)
    C.write_json(meta_path, {
        "chimeras": picked, "genomes": sorted(genomes), "settings": [s[0] for s in sets],
        "key": key, "per_cell": per_cell, "scope": scope, "criterion": criterion,
        "work": os.path.abspath(work), "created": C.now_ct(), "code": C.code_provenance()})
    C.log(f"checkm2 subset: {len(picked)} chimeras, {len(genomes)} genomes staged", "planted")
    return picked


def _key_path(out):
    return os.path.join(out, "checkm2", "subset_key.json")


_WHOLE = re.compile(r"[0-9]+")


def wait_for_memory(min_gb, what, *, env=None, sleep=None, available=None):
    """Return once qc.available_gb() >= min_gb (FM rule: keep >= 40 GB free), with need_free's
    contract (run/full_run.sh, run/panel_gate.sh): without NEED_FREE_WAIT_MIN a shortfall stops
    at once; with it (minutes; postmerge_chain.sh sets it to its WAIT_MIN) the memory is polled
    every NEED_FREE_POLL_S seconds (default 60) until that many minutes have passed. A stop logs
    the GB available and exits 3 (SystemExit(3)); a setting that is not a whole number, or a
    poll below 1 s, exits 2. env/sleep/available: os.environ, time.sleep, qc.available_gb.
    -> the GB available."""
    env = os.environ if env is None else env
    sleep = sleep or time.sleep
    available = available or Q.available_gb
    wait_min = env.get("NEED_FREE_WAIT_MIN") or ""
    poll = env.get("NEED_FREE_POLL_S") or "60"
    limit = None
    if wait_min:
        if not (_WHOLE.fullmatch(wait_min) and _WHOLE.fullmatch(poll) and int(poll) >= 1):
            C.log(f"NEED_FREE_WAIT_MIN={wait_min!r} (minutes) and NEED_FREE_POLL_S={poll!r} "
                  f"(seconds, >= 1) must be whole numbers: not starting {what}", "planted")
            raise SystemExit(2)
        limit = int(wait_min) * 60
    waited = 0
    while True:
        free = available()
        if free >= min_gb:
            if waited:
                C.log(f"{free:.1f} GB available after {waited} s: starting {what}", "planted")
            return free
        if limit is None or waited >= limit:
            after = "" if limit is None else f" after {waited} s"
            C.log(f"only {free:.1f} GB available (< {min_gb} GB){after}: not starting {what}",
                  "planted")
            raise SystemExit(3)
        if not waited:
            C.log(f"only {free:.1f} GB available (< {min_gb} GB): waiting up to {wait_min} min "
                  f"before {what}", "planted")
        sleep(int(poll))
        waited += int(poll)


def checkm2(out, threads=16):
    """CheckM2 on the staged genomes, unless a report made for exactly these genomes exists;
    first waits for MIN_FREE_GB available (wait_for_memory: exit 3 when it does not come)."""
    key = C.read_json(os.path.join(out, "subset.json"))["key"]
    rep = os.path.join(out, "checkm2", "out", "quality_report.tsv")
    if os.path.exists(rep) and os.path.exists(_key_path(out)) \
            and C.read_json(_key_path(out)) == key:
        return rep
    wait_for_memory(MIN_FREE_GB, "CheckM2")
    if os.path.isdir(os.path.join(out, "checkm2")):
        P.rmtree(os.path.join(out, "checkm2"))
    P.makedirs(os.path.join(out, "checkm2"))
    rep = Q.run_checkm2(os.path.join(out, "input"), os.path.join(out, "checkm2"), threads)
    C.write_json(_key_path(out), key)
    return rep


def _qc_row(v):
    """A qc.QC_COLUMNS-like row from one parse_checkm2 record (no GUNC)."""
    return {"checkm2_model": v.get("model"), "checkm2_completeness": v.get("completeness"),
            "checkm2_contamination": v.get("contamination"),
            "checkm2_general_completeness": v.get("general_completeness"),
            "checkm2_specific_completeness": v.get("specific_completeness"), "gunc_pass": None}


def _mean(xs):
    xs = [x for x in xs if x is not None]
    return round(statistics.mean(xs), 3) if xs else None


def report(out):
    meta = C.read_json(os.path.join(out, "subset.json"))
    if not os.path.exists(_key_path(out)) or C.read_json(_key_path(out)) != meta["key"]:
        raise ValueError(f"{out}/checkm2 was not made for the staged genomes (run `checkm2`)")
    c2 = Q.parse_checkm2(os.path.join(out, "checkm2", "out", "quality_report.tsv"))
    missing = sorted(set(meta["genomes"]) - set(c2))
    if missing:
        raise ValueError(f"CheckM2 report lacks {len(missing)} staged genomes: {missing[:5]}")
    rows = []
    for cid, rec in sorted(meta["chimeras"].items()):
        b, r0 = c2[cid], c2[rec["recipient_genome"]]
        for name, st in rec["settings"].items():
            a = c2[st["after_genome"]]
            ok, d = Q.gate(_qc_row(b), _qc_row(a))
            rows.append({
                "chimera": cid, "sample": rec["sample"], "relation": rec["relation"],
                "dose_target": rec["dose_target"], "dose_realized": rec["dose_realized"],
                "setting": name, "rule": st["rule"], "grid_id": st["grid_id"],
                "n_removed": st["n_removed"], "removed_bp": st["removed_bp"],
                "removed_planted_bp": st["removed_planted_bp"], "planted_bp": rec["planted_bp"],
                "after_genome": st["after_genome"], "model": d.get("model"),
                "before_completeness": b["completeness"], "before_contamination": b["contamination"],
                "after_completeness": a["completeness"], "after_contamination": a["contamination"],
                "recipient_completeness": r0["completeness"],
                "recipient_contamination": r0["contamination"],
                "d_completeness": d.get("d_completeness"), "d_contamination": d.get("d_contamination"),
                "residual_contamination": (round(a["contamination"] - r0["contamination"], 3)
                                           if None not in (a["contamination"], r0["contamination"])
                                           else None),
                "gate_accepted": ok, "gate_reason": d.get("reason")})
    C.write_tsv(os.path.join(out, "report.tsv"), rows, REPORT_COLUMNS)
    cells = collections.defaultdict(list)
    for r in rows:
        cells[(r["setting"], r["relation"], r["dose_target"])].append(r)
    summ = {"n_chimeras": len(meta["chimeras"]), "settings": meta["settings"],
            "gunc_clause": "inactive (GUNC not run on these genomes)", "created": C.now_ct(),
            "cells": [{"setting": k[0], "relation": k[1], "dose": k[2], "n": len(v),
                       "gate_accepted": sum(1 for r in v if r["gate_accepted"]),
                       "mean_d_contamination": _mean(r["d_contamination"] for r in v),
                       "mean_d_completeness": _mean(r["d_completeness"] for r in v),
                       "mean_residual_contamination": _mean(r["residual_contamination"]
                                                            for r in v)}
                      for k, v in sorted(cells.items(), key=str)]}
    C.write_json(os.path.join(out, "summary.json"), summ)
    C.log(f"checkm2 subset: {sum(1 for r in rows if r['gate_accepted'])}/{len(rows)} "
          f"(chimera x setting) removals accepted by qc.gate", "planted")
    return rows, summ


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("stage")
    p.add_argument("--work", default=P.WORK_DEFAULT)
    p.add_argument("--samples", nargs="+", default=list(P.SAMPLES))
    p.add_argument("--out", required=True)
    p.add_argument("--per-cell", type=int, default=3)
    p.add_argument("--criterion", help="score_planted's criterion.json (adds the chosen point)")
    p.add_argument("--scope", choices=P.SCOPES, default="chimera")
    p = sub.add_parser("checkm2")
    p.add_argument("--out", required=True)
    p.add_argument("--threads", type=int, default=16)
    p = sub.add_parser("report")
    p.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    out = P.guard_work(a.out)
    if a.cmd == "stage":
        stage(a.work, a.samples, out, per_cell=a.per_cell, criterion=a.criterion, scope=a.scope)
    elif a.cmd == "checkm2":
        checkm2(out, a.threads)
    else:
        report(out)


if __name__ == "__main__":
    main()
