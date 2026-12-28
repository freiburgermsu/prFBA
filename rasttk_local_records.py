#!/usr/bin/env python
"""
rasttk_local_records.py -- write 'fv1-rasttk-local' records (function_strings.rasttk_local_record)
for BV-BRC genomes whose own PATRIC CDS proteins were named again by the local RASTtk run.

The run's outputs (one folder, made outside this repository):
  table/genes.tsv.gz    one row per own PATRIC CDS row of every target genome: genome_id,
                        patric_id, aa_sequence_md5, protein_sha256, has_sequence, function, step,
                        hits, bvbrc_product
  table/genomes.tsv     per genome: n_rows_own, n_no_sequence, n_blank, n_kmer_v1, n_functions,
                        n_functions_informative, n_bvbrc_named_not_used (checked, never copied)
  out/functions.parquet the run's result: sha256 (32 raw bytes), function, stage, hits
  out/run_facts.json    the run's facts: the record's 'annotator', verbatim
  inputs/<gid>.proteins.json.gz   the BV-BRC rows and protein sequences that were sent

For each genome the record is built from the table, and refused (nothing written for it) unless:
every protein sent has a row in functions.parquet; each gene's protein_sha256 is the sha256 of its
BV-BRC sequence (inputs/); the table's names and steps are the parquet's; and the record's counts
equal genomes.tsv. Records go into their own directory (function_strings.write_rasttk_local_record
marks it and refuses any record store), and a report of what was written and refused goes next to
them (BUILD_REPORT.json).

  rasttk_local_records.py --run DIR --out RECORDS_DIR [--ids FILE] [--vote-steps kmer_v2,kmer_v1]
                          [--overwrite] [--dry-run]

Interpreter: ~/Documents/py_venv/bin/python
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import sys
from collections import Counter

import function_strings as F

ROWS_QUERY = ("genome_feature: eq(genome_id,<gid>)&eq(feature_type,CDS)&eq(annotation,PATRIC)"
              "&select(feature_id,patric_id,aa_sequence_md5,product,pgfam_id,start,end,strand,"
              "accession,na_length,aa_length)&sort(+feature_id), paged (function_strings' "
              "completeness checks); rows kept: patric_id 'fig|<gid>.' only")
SEQ_QUERY = "feature_sequence: in(md5,(<200 md5s>))&select(md5,sequence)"


def _none(v):
    return None if v is None or v == "" else v


def load_table(path, ids=None):
    """{gid: [gene dict]} from table/genes.tsv.gz, each gene in rasttk_local_record's form plus
    has_sequence and aa_sequence_md5 (for the checks; dropped before the build)."""
    import pandas as pd
    t = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    need = {"genome_id", "patric_id", "aa_sequence_md5", "protein_sha256", "has_sequence",
            "function", "step", "hits", "bvbrc_product"}
    if need - set(t.columns):
        raise SystemExit(f"{path}: columns {sorted(need - set(t.columns))} missing")
    if ids is not None:
        t = t[t.genome_id.isin(ids)]
    out = {}
    for r in t.itertuples(index=False):
        hits = _none(r.hits)
        out.setdefault(r.genome_id, []).append({
            "patric_id": r.patric_id, "sha256": _none(r.protein_sha256), "function": _none(r.function),
            "step": _none(r.step), "hits": None if hits is None else int(float(hits)),
            "bvbrc_product": _none(r.bvbrc_product),
            "_has_sequence": {"True": True, "False": False}[r.has_sequence],
            "_md5": _none(r.aa_sequence_md5)})
    return out


def load_results(path):
    """{sha256 hex: (function or None, step or None)} from functions.parquet."""
    import pyarrow.parquet as pq
    d = pq.read_table(path, columns=["sha256", "function", "stage"]).to_pydict()
    out = {}
    for b, fn, st in zip(d["sha256"], d["function"], d["stage"]):
        h = b.hex()
        if h in out:
            raise SystemExit(f"{path}: protein {h} twice")
        fn = (fn or "").strip() or None
        out[h] = (fn, st if fn else None)
    return out


def check_genome(gid, genes, results, inputs_dir):
    """The checks that are not the record's own (module docstring); [problems]."""
    bad = []
    p = os.path.join(inputs_dir, f"{gid}.proteins.json.gz")
    with gzip.open(p, "rt") as fh:
        inp = json.load(fh)
    rows = {r["patric_id"]: r for r in inp["rows"]}
    if set(rows) != {g["patric_id"] for g in genes} or len(rows) != len(genes):
        bad.append(f"the table's genes are not the {len(rows)} rows sent (inputs)")
    for g in genes:
        r = rows.get(g["patric_id"]) or {}
        seq = inp["seq"].get(r.get("aa_sequence_md5") or "")
        sha = F.protein_sha256(seq) if seq else None
        if g["sha256"] != sha or g["_has_sequence"] != (sha is not None) or g["_md5"] != r.get("aa_sequence_md5"):
            bad.append(f"{g['patric_id']}: protein sha256 / md5 / has_sequence disagree with inputs")
        if g["sha256"] is not None:
            got = results.get(g["sha256"])
            if got is None:
                bad.append(f"{g['patric_id']}: no result row")
            elif got != ((g["function"] or "").strip() or None, g["step"] if g["function"] else None):
                bad.append(f"{g['patric_id']}: the table's name / step are not the result's")
        if len(bad) >= 5:
            break
    return bad, inp["fetched_at"]


def check_counts(rec, row):
    """The record's counts against genomes.tsv; [problems]."""
    fns = [x["function"] for x in rec["genes"].values() if x["function"]]
    mine = {"n_rows_own": rec["n_rows_own"], "n_no_sequence": rec["n_no_sequence"],
            "n_blank": rec["n_blank"], "n_kmer_v1": rec["n_kmer_v1"],
            "n_bvbrc_named_not_used": rec["n_bvbrc_named_not_used"], "n_functions": len(set(fns)),
            "n_functions_informative": len({f for f in fns if not F.is_hypothetical(f, wide=True)})}
    return [f"{k}: record {v}, genomes.tsv {row.get(k)}" for k, v in mine.items()
            if str(v) != str(row.get(k))]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0].strip())
    ap.add_argument("--run", required=True, help="the run's folder (table/, out/, inputs/)")
    ap.add_argument("--out", required=True, help="the RASTtk (local) record directory")
    ap.add_argument("--ids", help="file of genome ids to write (default: every genome of the table)")
    ap.add_argument("--vote-steps", default=",".join(F.RASTTK_STEPS),
                    help="steps whose names vote (default %(default)s)")
    ap.add_argument("--overwrite", action="store_true", help="replace existing records")
    ap.add_argument("--dry-run", action="store_true", help="build and check, write nothing")
    a = ap.parse_args(argv)
    run = os.path.realpath(a.run)
    ids = None
    if a.ids:
        with open(a.ids) as fh:
            ids = set(fh.read().split())
    with open(os.path.join(run, "out", "run_facts.json")) as fh:
        facts = json.load(fh)
    annotated_at = facts.get("last_pack_finished") or facts.get("ended")
    import csv
    with open(os.path.join(run, "table", "genomes.tsv")) as fh:
        counts = {r["genome_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    genes = load_table(os.path.join(run, "table", "genes.tsv.gz"), ids)
    results = load_results(os.path.join(run, "out", "functions.parquet"))
    steps = tuple(s for s in a.vote_steps.split(",") if s)
    written, refused, totals = [], {}, Counter()
    for gid in sorted(genes, key=lambda g: tuple(int(x) for x in g.split("."))):
        gl = genes[gid]
        problems, fetched_at = check_genome(gid, gl, results, os.path.join(run, "inputs"))
        if problems:
            refused[gid] = problems
            continue
        try:
            rec = F.rasttk_local_record(
                gid, [{k: v for k, v in g.items() if not k.startswith("_")} for g in gl],
                returned=results, annotator=facts, annotated_at=annotated_at, vote_steps=steps,
                gene_source={"fetched_at": fetched_at, "queries": [ROWS_QUERY, SEQ_QUERY],
                             "inputs_file": f"inputs/{gid}.proteins.json.gz"})
        except ValueError as exc:
            refused[gid] = [str(exc)]
            continue
        problems = check_counts(rec, counts.get(gid) or {})
        if problems:
            refused[gid] = problems
            continue
        if not a.dry_run:
            F.write_rasttk_local_record(rec, a.out, overwrite=a.overwrite)
        written.append(gid)
        totals.update({k: rec[k] for k in ("n_rows_own", "n_no_sequence", "n_blank", "n_kmer_v1",
                                           "n_rows_with_product", "n_bvbrc_named_not_used")})
        totals["n_functions"] += len(rec["fn"])
    missing = sorted(set(counts) - set(genes)) if ids is None else sorted(ids - set(genes))
    report = {"run": run, "out": os.path.realpath(a.out), "vote_steps": list(steps),
              "annotated_at": annotated_at, "dry_run": a.dry_run, "n_written": len(written),
              "n_refused": len(refused), "refused": refused, "not_in_table": missing,
              "totals": dict(totals), "written": written, "made_at": F.now_ct(),
              "code": "rasttk_local_records.py + function_strings.rasttk_local_record"}
    if not a.dry_run and written:
        tmp = os.path.join(a.out, "BUILD_REPORT.json.tmp")
        with open(tmp, "w") as fh:
            json.dump(report, fh, indent=1)
        os.replace(tmp, os.path.join(a.out, "BUILD_REPORT.json"))
    print(json.dumps({k: v for k, v in report.items() if k not in ("written", "refused")}, indent=1))
    for g, p in list(refused.items())[:20]:
        print(f"REFUSED {g}: {'; '.join(p)[:300]}", file=sys.stderr)
    return 1 if refused or missing else 0


if __name__ == "__main__":
    sys.exit(main())
