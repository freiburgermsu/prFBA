#!/usr/bin/env python
"""QC-gate check on panel-arm bins (mag_pipeline DESIGN.md sections 5.2 and 6): "The QC gate
(5.2) is checked on panel-arm bins at 50-70% completeness: removing exactly the planted contigs
must be accepted."

    cd ~/Documents/prFBA; M=mag_pipeline.validation.planted.gate_check
    ~/Documents/py_venv/bin/python -m $M stage   --panel W/panel --out W/gate [--max-mags N]
    ~/Documents/py_venv/bin/python -m $M checkm2 --out W/gate --threads 8      (CheckM2 runs)
    ~/Documents/py_venv/bin/python -m $M gate    --out W/gate [--gunc-dir W/panel/run/gunc/mags]

stage: every panel MAG with completeness target 0.5-0.7, dose > 0 and dose status 'ok'
('before' = the planted MAG) and its dose-0 MAG ('after' = the same retained source fragments
without the planted '|x' contigs: removing exactly the planted contigs gives the dose-0 MAG
byte for byte, which stage verifies, so one CheckM2 run per (source, completeness) serves every
class and dose), the first --max-mags in CRC32(MAG id) order. Inputs are staged as qc.run_qc
stages them (qc.stage_input: <mag>.fa with original contig ids).
checkm2: qc.run_checkm2 (CheckM2 predict --allmodels, CPU only, production settings) on the
'before' and 'after' inputs, once qc.available_gb() >= 60 GB (checkm2_subset.wait_for_memory,
as need_free in run/panel_gate.sh: it polls when NEED_FREE_WAIT_MIN is set; a stop exits 3).
gate: qc.qc_rows for both sides, then qc.gate(before, after) per planted MAG -> gate.tsv and
gate_summary.json. GUNC: when --gunc-dir (default <panel>/run/gunc/mags, written by
panel_run.py `gunc`) holds a current GUNC output for both MAGs of a pair (its gunc.json
records the FASTA sha256 the MAG has now), their maxCSS rows are written to
<side>/gunc/GUNC.progenomes_2.1.maxCSS_level.tsv, which qc.qc_rows reads, and the gate's GUNC
clause (pass True -> False) is active for that pair; otherwise gunc_pass is empty and only the
CheckM2 clauses are tested. The summary says which.

Freshness (as checkm2_subset.py): pairs.json keeps a key (sha256 of panel.json, the panel
path, max_mags, the completeness range, the staged pairs and the sha256 of every staged MAG's
FASTA). `stage` always recomputes it (seconds): when it differs from the stored key, every
FASTA is checked against its panel.json sha256 (when recorded), then pairs.json, before/ and
after/ are removed and the inputs staged afresh (pairs.json, with the new key, is written
last); `checkm2` reuses a side's quality report only when <side>/checkm2/stage_key.json equals
the key; `gate` refuses staging that is stale against the panel as it is now and CheckM2
reports made for other inputs.
"""
from __future__ import annotations

import argparse
import collections
import os

from mag_pipeline import common as C
from mag_pipeline import qc as Q
from mag_pipeline.validation.planted import plib as P

GATE_COLUMNS = ("mag", "after_mag", "source", "relation", "completeness_target",
                "dose_target", "dose_realized", "model", "before_completeness",
                "before_contamination", "after_completeness", "after_contamination",
                "d_completeness", "d_contamination", "d_q", "before_gunc_pass",
                "after_gunc_pass", "accepted", "reason")
COMP_RANGE = (0.5, 0.7)
CHECKM2_MIN_FREE_GB = 60          # FM rule: skip heavy work when less is available
SIDES = ("before", "after")
GUNC_TABLE = "GUNC.progenomes_2.1.maxCSS_level.tsv"
KEY_SCHEMA = 1


def _seqs(path):
    return [(n, s) for n, _, s in C.read_fasta(path)]


def select_pairs(man, max_mags=None):
    """{planted MAG: its dose-0 MAG}: dose > 0, status ok, completeness in COMP_RANGE, the
    first max_mags in CRC32 order."""
    pick = sorted((m for m, e in man.items()
                   if e.get("dose_target", 0) > 0 and e.get("status") == "ok"
                   and COMP_RANGE[0] <= e["completeness_target"] <= COMP_RANGE[1]),
                  key=lambda m: (P.crc32(m), m))
    if max_mags:
        pick = pick[:max_mags]
    return {m: man[m]["baseline_mag"] for m in sorted(pick)}


def stage_key(panel, max_mags=None):
    """(key, pairs, manifest) of the staging the panel asks for now (JSON-normalised key)."""
    panel = os.path.abspath(panel)
    mpath = os.path.join(panel, "panel.json")
    man = C.read_json(mpath)["mags"]
    pairs = select_pairs(man, max_mags)
    bins = os.path.join(panel, "bins")
    shas = {m: C.sha256_file(os.path.join(bins, f"{m}.fa"))
            for m in sorted(set(pairs) | set(pairs.values()))}
    key = P.json_key({"schema": KEY_SCHEMA, "panel": panel,
                      "panel_json_sha256": C.sha256_file(mpath), "max_mags": max_mags,
                      "comp_range": list(COMP_RANGE), "pairs": pairs, "fasta_sha256": shas})
    return key, pairs, man, shas


def _staged_ok(out, pairs):
    return all(os.path.exists(os.path.join(out, "before", "input", f"{m}.fa")) for m in pairs) \
        and all(os.path.exists(os.path.join(out, "after", "input", f"{m0}.fa"))
                for m0 in set(pairs.values()))


def stage(panel, out, max_mags=None):
    key, pairs, man, shas = stage_key(panel, max_mags)
    meta_path = os.path.join(out, "pairs.json")
    old = C.read_json(meta_path) if os.path.exists(meta_path) else {}
    if old.get("key") == key and _staged_ok(out, pairs):
        C.log(f"gate: staging of {len(pairs)} pairs is current", "planted")
        return pairs
    if old:
        C.log("gate: staged inputs are stale (other panel, selection or max_mags); "
              "restaging", "planted")
    bins = os.path.join(panel, "bins")
    for m, sha in shas.items():                    # before anything is removed
        want = (man.get(m) or {}).get("sha256")
        if want and sha != want:
            raise ValueError(f"{m}: {bins}/{m}.fa differs from its panel.json entry (rerun "
                             f"panel_arm make)")
    for m, m0 in pairs.items():
        kept = [(C.split_contig_name(n)[1], s) for n, s in _seqs(os.path.join(bins, f"{m}.fa"))
                if C.split_contig_name(n)[1].startswith("s")]
        base = [(C.split_contig_name(n)[1], s) for n, s in _seqs(os.path.join(bins, f"{m0}.fa"))]
        if kept != base:
            raise ValueError(f"{m}: removing the '|x' contigs does not give {m0}")
    if os.path.exists(meta_path):
        P.remove(meta_path)                # no key until every input of the new key is staged
    for side in SIDES:
        if os.path.isdir(os.path.join(out, side)):
            P.rmtree(os.path.join(out, side))
    P.makedirs(os.path.join(out, "before", "input"))
    P.makedirs(os.path.join(out, "after", "input"))
    n_b = Q.stage_input(bins, os.path.join(out, "before", "input"), sorted(pairs))
    n_a = Q.stage_input(bins, os.path.join(out, "after", "input"), sorted(set(pairs.values())))
    C.write_json(os.path.join(out, "pairs.json"), {
        "pairs": pairs, "panel": os.path.abspath(panel), "max_mags": max_mags,
        "comp_range": list(COMP_RANGE), "fasta_sha256": shas, "key": key,
        "created": C.now_ct()})
    C.log(f"gate: staged {n_b} planted MAGs and {n_a} dose-0 MAGs", "planted")
    return pairs


def _key_path(out, side):
    return os.path.join(out, side, "checkm2", "stage_key.json")


def checkm2(out, threads=8):
    """CheckM2 per side, unless that side's report was made for the staged inputs; each run
    first waits for CHECKM2_MIN_FREE_GB available (checkm2_subset.wait_for_memory: exit 3)."""
    from mag_pipeline.validation.planted import checkm2_subset as CS     # heavy: only here
    key = C.read_json(os.path.join(out, "pairs.json"))["key"]
    for side in SIDES:
        rep = os.path.join(out, side, "checkm2", "out", "quality_report.tsv")
        kp = _key_path(out, side)
        if os.path.exists(rep) and os.path.exists(kp) and C.read_json(kp) == key:
            continue
        CS.wait_for_memory(CHECKM2_MIN_FREE_GB, f"CheckM2 ({side})")
        if os.path.isdir(os.path.join(out, side, "checkm2")):
            P.rmtree(os.path.join(out, side, "checkm2"))
        P.makedirs(os.path.join(out, side, "checkm2"))
        Q.run_checkm2(os.path.join(out, side, "input"), os.path.join(out, side, "checkm2"),
                      threads)
        C.write_json(kp, key)


def gunc_rows(gunc_dir, mags, man, panel):
    """{mag: (maxCSS row, sha256 of that MAG's GUNC table)} of the MAGs whose GUNC output in
    gunc_dir/<mag>/ is current (gunc.json fasta_sha256 = the MAG's FASTA sha256 now)."""
    out = {}
    if not gunc_dir or not os.path.isdir(gunc_dir):
        return out
    for m in mags:
        d = os.path.join(gunc_dir, m)
        tab, js = os.path.join(d, GUNC_TABLE), os.path.join(d, "gunc.json")
        if not (os.path.exists(tab) and os.path.exists(js)):
            continue
        fasta = (man.get(m) or {}).get("fasta") or os.path.join(panel, "bins", f"{m}.fa")
        if C.read_json(js).get("fasta_sha256") != C.sha256_file(fasta):
            continue
        rows = [r for r in C.read_tsv(tab) if Q._genome_key(r.get("genome")) == m]
        if rows:
            out[m] = (rows[0], C.sha256_file(tab))
    return out


def _write_gunc(out, side, rows):
    """<side>/gunc/<GUNC_TABLE> with the given maxCSS rows (rewritten on every `gate`)."""
    d = os.path.join(out, side, "gunc")
    if os.path.isdir(d):
        P.rmtree(d)
    if not rows:
        return None
    P.makedirs(d)
    cols = list(rows[0].keys())
    for r in rows[1:]:
        cols += [c for c in r if c not in cols]
    C.write_tsv(os.path.join(d, GUNC_TABLE), rows, cols)
    return d


def gate(out, gunc_dir=None):
    meta = C.read_json(os.path.join(out, "pairs.json"))
    pairs, panel = meta["pairs"], meta["panel"]
    key_now = stage_key(panel, meta.get("max_mags"))[0]
    if meta.get("key") != key_now:
        raise ValueError(f"{out}: staged inputs are stale against {panel} as it is now (run "
                         f"`stage`)")
    for side in SIDES:
        kp = _key_path(out, side)
        if not os.path.exists(kp) or C.read_json(kp) != meta["key"]:
            raise ValueError(f"{out}/{side}/checkm2 was not made for the staged inputs (run "
                             f"`checkm2`)")
    man = C.read_json(os.path.join(panel, "panel.json"))["mags"]
    bins = os.path.join(panel, "bins")
    gdir = gunc_dir if gunc_dir is not None else os.path.join(panel, "run", "gunc", "mags")
    gu = gunc_rows(gdir, sorted(set(pairs) | set(pairs.values())), man, panel)
    active = {m for m, m0 in pairs.items() if m in gu and m0 in gu}
    _write_gunc(out, "before", [gu[m][0] for m in sorted(active)])
    _write_gunc(out, "after", [gu[m0][0] for m0 in sorted({pairs[m] for m in active})])
    before = {r["mag"]: r for r in Q.qc_rows(0, bins, os.path.join(out, "before"),
                                              sorted(pairs))}
    after = {r["mag"]: r for r in Q.qc_rows(1, bins, os.path.join(out, "after"),
                                             sorted(set(pairs.values())))}
    rows = []
    for m, m0 in sorted(pairs.items()):
        b, a, e = before[m], after[m0], man[m]
        if m not in active:              # GUNC clause inactive for this pair
            b, a = dict(b, gunc_pass=None), dict(a, gunc_pass=None)
        ok, d = Q.gate(b, a)
        rows.append({"mag": m, "after_mag": m0, "source": e["source"], "relation": e["relation"],
                     "completeness_target": e["completeness_target"],
                     "dose_target": e["dose_target"], "dose_realized": e["dose_realized"],
                     "model": d.get("model"),
                     "before_completeness": b["checkm2_completeness"],
                     "before_contamination": b["checkm2_contamination"],
                     "after_completeness": a["checkm2_completeness"],
                     "after_contamination": a["checkm2_contamination"],
                     "d_completeness": d.get("d_completeness"),
                     "d_contamination": d.get("d_contamination"), "d_q": d.get("d_q"),
                     "before_gunc_pass": b.get("gunc_pass"), "after_gunc_pass": a.get("gunc_pass"),
                     "accepted": ok, "reason": d.get("reason")})
    C.write_tsv(os.path.join(out, "gate.tsv"), rows, GATE_COLUMNS)
    by = collections.defaultdict(lambda: [0, 0])
    for r in rows:
        k = f"{r['relation']}|{r['dose_target']}"
        by[k][0] += 1
        by[k][1] += bool(r["accepted"])
    clause = (f"active for {len(active)} of {len(pairs)} pairs (GUNC outputs of panel_run.py "
              f"in {gdir})" if active else
              "inactive (no current panel_run GUNC output for the staged MAGs)")
    summ = {"n": len(rows), "accepted": sum(1 for r in rows if r["accepted"]),
            "by_class_dose": {k: {"n": v[0], "accepted": v[1]} for k, v in sorted(by.items())},
            "rejected": [{"mag": r["mag"], "reason": r["reason"]} for r in rows
                         if not r["accepted"]],
            "gunc_clause": clause, "gunc_dir": gdir if active else None,
            "gunc_tables": {m: gu[m][1] for m in sorted(gu)},
            "gunc_pass_true_to_false": sum(1 for r in rows if r["before_gunc_pass"] is True
                                           and r["after_gunc_pass"] is False),
            "key": meta["key"], "created": C.now_ct()}
    C.write_json(os.path.join(out, "gate_summary.json"), summ)
    C.log(f"gate: {summ['accepted']}/{summ['n']} removals of exactly the planted contigs "
          f"accepted; GUNC clause {clause}", "planted")
    return rows, summ


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("stage")
    p.add_argument("--panel", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--max-mags", type=int)
    p = sub.add_parser("checkm2")
    p.add_argument("--out", required=True)
    p.add_argument("--threads", type=int, default=8)
    p = sub.add_parser("gate")
    p.add_argument("--out", required=True)
    p.add_argument("--gunc-dir", help="per-MAG GUNC outputs (default <panel>/run/gunc/mags)")
    a = ap.parse_args(argv)
    P.guard_work(a.out)
    try:
        if a.cmd == "stage":
            stage(a.panel, a.out, a.max_mags)
        elif a.cmd == "checkm2":
            checkm2(a.out, a.threads)
        else:
            gate(a.out, a.gunc_dir)
    except (ValueError, FileNotFoundError) as e:      # stale or missing inputs: a clear stop
        raise SystemExit(f"gate_check {a.cmd}: {e}") from e


if __name__ == "__main__":
    main()
