#!/usr/bin/env python
"""Extract a small, self-contained fixture of real V4 exclude_0.987 cells so a test can prove
that the length study's scorer reproduces the V4 arm's gene-capture numbers.

Where the V4 exclude_0.987 cells come from (region_validation_d100, scored 2026-11-15 by
score_genecap.py, byte-identical in region_validation/scripts and region_validation_d100/scripts):
they are NOT read from selection.json (that holds the include-mode selection). Each cell is a
re-selection: score_genecap.exclude_self_record(hit record from
region_validation_d100/data/hits/asv_top20_alignment_hits.json) -> select_references
.select_representatives(default union knobs) -> score_one, with PGFam sets from the shared
BV-BRC cache bvbrc_cache/genome_gene_families.json (the V4 references mostly lie outside the
10,000-genome panel, so the panel index cannot score them).

The 4 GB hits JSON and the 5 GB cache are single-line JSON objects; each wanted record is
located with mmap.find of its '"<key>": ' prefix and decoded alone (json raw_decode), so neither
file is loaded. Reads only; writes the fixture (gzip JSON, PGFams int-encoded with a local
vocabulary, which preserves set sizes and intersections).

    ~/Documents/py_venv/bin/python -m mag_pipeline.validation.length_study.build_fidelity_fixture
"""
from __future__ import annotations

import argparse
import json
import mmap
import os
import zlib

from mag_pipeline import common as C
from mag_pipeline.validation.length_study import scorer as S

HERE = os.path.dirname(os.path.abspath(__file__))
FIXTURE = os.path.join(HERE, "fixtures", "v4_fidelity.json.gz")
HITS_D100 = os.path.join(C.PRFBA, "region_validation_d100", "data", "hits",
                         "asv_top20_alignment_hits.json")
PGFAM_CACHE = os.path.join(C.PRFBA, "bvbrc_cache", "genome_gene_families.json")  # read only
CELL_COLS = ("ampliconKey", "src_genome_id", "region", "self_mode", "tier", "n_selected",
             "n_removed_self", "truth_size", "pred_size", "intersection", "recall", "precision",
             "f1", "jaccard", "outcome")
QUOTAS = (("ok_n1", 3), ("ok_n2_4", 3), ("ok_n5plus", 2), ("abstained", 2), ("pred_empty", 2),
          ("truth_empty", 1))
HIT_KEYS = ("rank", "genome_id", "taxon_id", "identity", "align_score", "aligned_len",
            "edlib_identity", "organism")


def _stratum(r):
    o = r["outcome"]
    if o != "ok":
        return o
    n = int(r["n_selected"] or 0)
    return "ok_n1" if n == 1 else ("ok_n2_4" if n <= 4 else "ok_n5plus")


def pick_cells(cells_csv, seed="v4fid-1"):
    import csv
    pools = {}
    with open(cells_csv, newline="") as fh:
        for r in csv.DictReader(fh):
            if r["region"] == S.V4_REGION and r["self_mode"] == S.V4_MODE:
                pools.setdefault(_stratum(r), []).append({k: r[k] for k in CELL_COLS})
    out = []
    for name, k in QUOTAS:
        pool = sorted(pools.get(name, []),
                      key=lambda r: zlib.crc32(f"{seed}|{r['ampliconKey']}".encode()))
        out += [dict(r, stratum=name) for r in pool[:k]]
    return out


def mmap_values(path, keys, key_re):
    """{key: decoded JSON value} for the wanted top-level keys of a huge single-object JSON
    file, in one regex pass over an mmap (key_re: bytes regex whose group 1 is a key and which
    ends right before the value's opening bracket)."""
    import re
    want = set(keys)
    dec = json.JSONDecoder()
    out = {}
    with open(path, "rb") as fh, mmap.mmap(fh.fileno(), 0, access=mmap.ACCESS_READ) as mm:
        if hasattr(mm, "madvise") and hasattr(mmap, "MADV_SEQUENTIAL"):
            mm.madvise(mmap.MADV_SEQUENTIAL)        # page cache only; nothing is loaded
        for m in re.finditer(key_re, mm):
            k = m.group(1).decode()
            if k not in want or k in out:
                continue
            start, width = m.end(), 1 << 20
            while True:
                chunk = mm[start:start + width].decode("utf-8", errors="ignore")
                try:
                    out[k], _ = dec.raw_decode(chunk)
                    break
                except json.JSONDecodeError:
                    if start + width >= mm.size():
                        raise
                    width *= 4
            if len(out) == len(want):
                break
    return out


KEY_AMPLICON = rb'"([^"]+__[^"]+)": (?=\{)'
KEY_GENOME = rb'"(\d+\.\d+)": (?=\[)'


def trim_record(rec):
    top = []
    for h in rec.get("top20", []) or []:
        t = {k: h.get(k) for k in HIT_KEYS}
        lin = h.get("lineage") or {}
        t["lineage"] = {k: lin.get(k) for k in ("Family", "Genus", "Species")}
        top.append(t)
    return dict(asv_len=rec["asv_len"], best_identity=rec.get("best_identity"),
                midas_taxonomy=rec.get("midas_taxonomy"), rel_ab=rec.get("rel_ab"), top20=top)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cells", default=S.V4_CELLS)
    ap.add_argument("--hits", default=HITS_D100)
    ap.add_argument("--cache", default=PGFAM_CACHE)
    ap.add_argument("--panel-index", default=S.PGFAM_PANEL)
    ap.add_argument("--out", default=FIXTURE)
    a = ap.parse_args()

    import select_references as SR
    SG = S.genecap()
    cells = pick_cells(a.cells)
    C.log(f"{len(cells)} V4 cells picked: "
          + ", ".join(f"{c['ampliconKey']}({c['stratum']})" for c in cells), "fixture")
    recs = mmap_values(a.hits, [c["ampliconKey"] for c in cells], KEY_AMPLICON)
    missing = [c["ampliconKey"] for c in cells if c["ampliconKey"] not in recs]
    if missing:
        raise SystemExit(f"hit records not found: {missing}")
    recs = {k: trim_record(v) for k, v in recs.items()}
    need = set()
    for c in cells:
        g = c["src_genome_id"]
        need.add(g)
        ex, _ = SG.exclude_self_record(recs[c["ampliconKey"]], g, SG._src_taxon_id(g))
        sel = SR.select_representatives(ex)          # union mode: provider not needed to select
        need |= {str(s["genome_id"]) for s in sel["selected"]}
    C.log(f"{len(need)} genomes need PGFam sets", "fixture")
    pg = mmap_values(a.cache, sorted(need), KEY_GENOME)
    vocab, enc = {}, {}
    for g in sorted(pg):
        enc[g] = sorted({vocab.setdefault(x, len(vocab)) for x in pg[g]})
    panel = mmap_values(a.panel_index, sorted({c["src_genome_id"] for c in cells}), KEY_GENOME)
    panel_sizes = {g: len(set(v)) for g, v in panel.items()}
    fixture = dict(
        meta=dict(what="real V4 exclude_0.987 cells for the length-study scorer fidelity test",
                  cells_csv=C.file_stamp(a.cells), hits_json=a.hits, pgfam_cache=a.cache,
                  score_genecap_sha256=C.sha256_file(os.path.join(S.GENECAP_SCRIPTS,
                                                                  "score_genecap.py")),
                  select_references_sha256=C.sha256_file(os.path.join(C.PRFBA,
                                                                      "select_references.py")),
                  built=C.now_ct(), n_vocab=len(vocab),
                  note="pgfams are int-encoded with a fixture-local vocabulary; "
                       "panel_truth_sizes are len(pgfam_panel.json[gid]) for the sources"),
        cells=cells, records=recs, pgfams=enc, missing_pgfams=sorted(need - set(pg)),
        panel_truth_sizes=panel_sizes)
    with C.atomic_open(a.out) as fh:
        json.dump(fixture, fh, separators=(",", ":"))
    C.log(f"wrote {a.out} ({os.path.getsize(a.out) / 1e6:.2f} MB; {len(enc)} genomes, "
          f"{len(vocab)} PGFams)", "fixture")


if __name__ == "__main__":
    main()
