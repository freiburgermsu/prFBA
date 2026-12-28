#!/usr/bin/env python
"""
edlib_biopython_hits.py — two-stage alignment mapping of the EmilyKin EBPR 16S
V4-V5 ASVs against the BV-BRC 16S reference database.

Pipeline (per ASV, fully parallelized across all cores):
  Stage 1 — edlib (infix / "HW" mode) edit-distance scan over EVERY unique BV-BRC
            16S reference sequence; keep the top-K1 (default 500) lowest-distance
            references. An adaptive k-band (edlib `k` = current K1-th best distance)
            makes the >99% of clearly-dissimilar references reject in microseconds.
  Stage 2 — Biopython PairwiseAligner local Smith-Waterman rescoring of those K1
            candidates; keep the top-K2 (default 20) by alignment score, then
            re-align each to record % identity, aligned length, and reference coords.

References are the DEDUPLICATED unique sequences from 16S_md5_seq.json (md5 -> seq);
each unique sequence is mapped back to a representative genome via 16S_md5_ID.json,
with taxon_id parsed from the BV-BRC genome_id and a full NCBI lineage attached via
taxopy (prFBA taxdump). Identical reference sequences (same md5) collapse to one hit.

NCBI TAXDUMP AND RETIRED TAXON IDS (2026-12-28)
  The lineage is read from nodes.dmp + names.dmp + merged.dmp (TAXDUMP_NODES / TAXDUMP_NAMES /
  TAXDUMP_MERGED, module globals read at call time) through ncbi_taxdump.LineageResolver, the
  same function the selection's lineage repair uses. A genome that BV-BRC files under a taxon
  id NCBI has retired (merged.dmp: old -> current) gets the lineage of the current id; before
  this fix merged.dmp was not read and such a hit got an all-None lineage. The hit's taxon_id
  stays the BV-BRC id (the genome-id prefix, possibly a retired id): every consumer that keys or
  compares taxon ids maps it with ncbi_taxdump.current_taxid first. A taxon id that is in
  neither nodes.dmp nor merged.dmp (a taxon NCBI deleted outright, e.g. 2461416) keeps the
  all-None lineage; enrich_and_write prints how many there were and the first few.
  main() checks the trio first (require_taxdump_files: exit 2, 'No alignment was run.', before
  --outdir is created), as align_hits.py and gpu_align.py --full do.

REFERENCE-DB OVERRIDE (why it exists)
  Those two DB paths used to be module constants with no way in, so every alignment was
  against the whole ~112k-genome BV-BRC 16S set. A cross-validated benchmark cannot work
  that way: for fold i the held-out genomes and their near-identical neighbours must be
  absent from the reference *at alignment time*, because post-hoc deletion of hits from a
  record already truncated to the top k2 empties the record instead of demoting it (the
  measured k2-truncation artifact behind 94.6% of self-exclusion abstentions). So
  `load_references(min_ref_len, db_path=...)` and
  `enrich_and_write(..., id_db_path=..., midas_csv=...)` take explicit paths, and the
  module constants are only the defaults. Pass a restricted md5->seq JSON and the method
  re-aligns against exactly that set; nothing else about the pipeline changes and the
  output schema is byte-for-byte the same. `midas_csv` is separable for the same reason:
  a benchmark must be able to hand in an EMPTY MiDAS table so no external taxonomic prior
  for the held-out organism leaks in through `midas_taxonomy`.
  The three paths are read at CALL time from the module namespace, so rebinding
  `edlib_biopython_hits.DB_MD5_SEQ` (as align_hits.py --ref-db does) is equivalent and
  supported; the explicit parameters exist so neither route is an accident of import order.

Outputs (in --outdir):
  asv_top20_alignment_hits.json   per-ASV mapping: asv_len, midas_taxonomy, rel_ab,
                                  best_align_score, best_identity, n_edlib_candidates,
                                  and top20[] each with align_score, identity,
                                  aligned_len, edlib_distance, edlib_identity,
                                  organism, genome_id, taxon_id, feature_id, md5,
                                  ref_seq_len, ref_aln_start/end, lineage{Kingdom..Species}
  asv_alignment_summary.csv       one row per ASV (best hit + key fields)
  run_stats.json                  parameters, counts, per-stage CPU time, wall time

Interpreter: ~/Documents/py_venv/bin/python   (per project convention)
"""
from __future__ import annotations
import argparse, csv, heapq, json, os, re, sys, time
from multiprocessing import Pool

import numpy as np


def _load_ncbi_taxdump():
    """ncbi_taxdump.py of THIS tree (the file beside this one), whichever directory comes first
    on sys.path: several benchmark scripts put the live tree there, and a module imported by
    path has none of its tree on it. Registered as 'ncbi_taxdump' when no module of that name is
    loaded yet; when another tree's copy already is, this tree's is loaded under a private name
    beside it, so the producer always resolves lineages with its own tree's rules."""
    import importlib.util
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ncbi_taxdump.py")
    have = sys.modules.get("ncbi_taxdump")
    if have is not None and os.path.realpath(getattr(have, "__file__", None) or "") == os.path.realpath(path):
        return have
    name = ("ncbi_taxdump" if have is None
            else "_ncbi_taxdump_of_" + re.sub(r"\W", "_", os.path.dirname(path)))
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    try:
        spec.loader.exec_module(mod)
    except BaseException:
        sys.modules.pop(name, None)
        raise
    return mod


NT = _load_ncbi_taxdump()   # the taxdump trio, retired ids and the alignment's lineage format

# ----------------------------------------------------------------------------- paths
CODIF = "/home/freiburger/Documents/codiffusion_bioreactor/model_inputs"
DB_MD5_SEQ = os.path.join(CODIF, "16S_md5_seq.json")      # md5 -> unique sequence
DB_MD5_ID  = os.path.join(CODIF, "16S_md5_ID.json")       # md5 -> representative BV-BRC header
EMILYKIN   = "/home/freiburger/Documents/EmilyKin"
ASVS_FASTA = os.path.join(EMILYKIN, "asvs.fasta")
TAXONOMY_CSV = os.path.join(EMILYKIN, "bvbrc_embedding_hits/inputs/taxonomy.csv")  # MiDAS lineage + rel_ab
TAXDUMP_NODES = "/home/freiburger/Documents/prFBA/nodes.dmp"
TAXDUMP_NAMES = "/home/freiburger/Documents/prFBA/names.dmp"
TAXDUMP_MERGED = "/home/freiburger/Documents/prFBA/merged.dmp"   # retired id -> current id

RANKS = ["Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"]
# biopython local (Smith-Waterman) scoring — BLASTN-like nucleotide scheme
MATCH, MISMATCH, GAP_OPEN, GAP_EXTEND = 2.0, -3.0, -5.0, -2.0

# --------------------------------------------------------------- shared (fork) globals
REF_BLOB: bytes = b""          # all uppercased reference sequences concatenated
REF_OFF: np.ndarray = None     # int64[N+1] offsets into REF_BLOB
REF_LEN: np.ndarray = None     # int32[N] lengths
ALIGNER = None                 # per-worker Bio.Align.PairwiseAligner
#: what the last enrich_and_write resolved its lineages with, set at its end:
#: {"taxdump": (nodes, names, merged), "unresolved": sorted taxon ids in neither nodes.dmp nor
#: merged.dmp}. align_hits.py stamps method_selection.json from it.
LAST_LINEAGE: dict | None = None


# ----------------------------------------------------------------------------- loaders
def load_references(min_ref_len: int, db_path: str | None = None):
    """Parse an md5->seq JSON -> (md5_list, blob bytes, offsets, lengths). Filters short seqs.

    `db_path` defaults to the module-level DB_MD5_SEQ (the full BV-BRC 16S set); pass a
    restricted md5->seq JSON to align against a subset of the reference database (see the
    module docstring). The md5 keys are unchanged, so every downstream join still works.
    """
    with open(db_path or DB_MD5_SEQ) as fh:
        md5_seq = json.load(fh)
    md5s, offsets, ba = [], [0], bytearray()
    for md5, seq in md5_seq.items():
        if len(seq) < min_ref_len:
            continue
        ba += seq.upper().encode("ascii", "ignore")
        md5s.append(md5)
        offsets.append(len(ba))
    blob = bytes(ba)
    off = np.asarray(offsets, dtype=np.int64)
    lens = np.diff(off).astype(np.int32)
    return md5s, blob, off, lens


def load_asvs(path: str):
    ids, seqs, cur, buf = [], [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line[0] == ">":
                if cur is not None:
                    seqs.append("".join(buf).upper())
                cur = line[1:].split()[0]
                ids.append(cur); buf = []
            else:
                buf.append(line)
    if cur is not None:
        seqs.append("".join(buf).upper())
    return ids, seqs


def load_midas(path: str):
    """seq-hash -> (midas_taxonomy string, rel_ab)."""
    out = {}
    with open(path) as fh:
        for row in csv.DictReader(fh):
            lineage = " ".join(row[r] for r in RANKS if row.get(r))
            try:
                rel = float(row.get("rel_ab", "") or 0.0)
            except ValueError:
                rel = 0.0
            out[row["seq"]] = (lineage, rel)
    return out


# --------------------------------------------------------------------- BV-BRC metadata
_HDR_TAIL = re.compile(r"\[(.+?)\s*\|\s*([0-9]+\.[0-9]+)\]\s*$")
_HDR_FEAT = re.compile(r"^fig\|([^|]+)\|")


def parse_header(hdr: str):
    """BV-BRC header -> (organism, genome_id, taxon_id, feature_id)."""
    organism, genome_id, taxon_id = None, None, None
    m = _HDR_TAIL.search(hdr)
    if m:
        organism, genome_id = m.group(1).strip(), m.group(2)
        taxon_id = int(genome_id.split(".")[0])
    fm = _HDR_FEAT.search(hdr)
    feature_id = fm.group(1) if fm else None
    return organism, genome_id, taxon_id, feature_id


# --------------------------------------------------------------------------- alignment
def make_aligner():
    from Bio import Align
    a = Align.PairwiseAligner()
    a.mode = "local"
    a.match_score = MATCH
    a.mismatch_score = MISMATCH
    a.open_gap_score = GAP_OPEN
    a.extend_gap_score = GAP_EXTEND
    return a


def init_worker():
    global ALIGNER
    ALIGNER = make_aligner()


def _identity_and_coords(aln):
    """(% identity over aligned columns, n_matches, aligned_len, ref_start, ref_end)."""
    rows = [str(s) for s in aln]
    q, t = rows[0], rows[1]
    matches = sum(1 for a, b in zip(q, t) if a == b and a != "-")
    alen = len(q)
    ref_start = ref_end = None
    try:
        tblocks = aln.aligned[1]
        ref_start = int(tblocks[0][0]); ref_end = int(tblocks[-1][1])
    except Exception:
        pass
    return (matches / alen if alen else 0.0), matches, alen, ref_start, ref_end


def _scan_asv(asv_seq, k1):
    """Stage 1 (edlib infix scan, adaptive-k): top-k1 (dist, ref_idx) ascending + t_edlib."""
    import edlib
    q = asv_seq.encode("ascii", "ignore")
    n = REF_LEN.shape[0]
    t0 = time.perf_counter()
    heap = []          # max-heap of (-dist, ref_idx); size <= k1
    kthr = -1          # edlib k threshold (-1 = unbounded until heap fills)
    worst = None       # current k1-th best distance (= -heap[0][0]) once full
    for i in range(n):
        s = REF_OFF[i]
        ref = REF_BLOB[s:REF_OFF[i + 1]]
        d = edlib.align(q, ref, mode="HW", task="distance", k=kthr)["editDistance"]
        if d == -1:                       # exceeded band -> not a candidate
            continue
        if len(heap) < k1:
            heapq.heappush(heap, (-d, i))
            if len(heap) == k1:
                worst = -heap[0][0]; kthr = worst
        elif d < worst:
            heapq.heapreplace(heap, (-d, i))
            worst = -heap[0][0]; kthr = worst
    cand = sorted(((-nd, idx) for nd, idx in heap))   # (dist, ref_idx) ascending
    return cand, time.perf_counter() - t0


def _rescore(asv_seq, cand, k2):
    """Stage 2 (Biopython local SW): rescore candidate (dist, ref_idx) pairs, keep top-k2.

    `cand` is an iterable of (dist, ref_idx); `dist` may be None when no edlib prefilter
    was run (full-Biopython / GPU paths) — it is then only a stable tie-break and the
    emitted `edlib_distance` is None. Returns a list of best-first record dicts.
    """
    scored = []
    for dist, idx in cand:
        ref = REF_BLOB[REF_OFF[idx]:REF_OFF[idx + 1]].decode("ascii")
        sc = ALIGNER.score(asv_seq, ref)
        scored.append((sc, dist, idx, ref))
    # score desc, edlib dist asc (None -> 0), idx asc
    scored.sort(key=lambda x: (-x[0], (x[1] if x[1] is not None else 0), x[2]))
    out = []
    for sc, dist, idx, ref in scored[:k2]:
        aln = ALIGNER.align(asv_seq, ref)[0]
        ident, matches, alen, rs, re_ = _identity_and_coords(aln)
        out.append({
            "ref_idx": int(idx), "align_score": float(sc),
            "identity": round(ident, 4), "n_matches": matches, "aligned_len": alen,
            "ref_aln_start": rs, "ref_aln_end": re_,
            "edlib_distance": (int(dist) if dist is not None else None),
            "ref_seq_len": int(REF_LEN[idx]),
        })
    return out


def _align_top(asv_seq, ranked, k2):
    """GPU-path stage 3 without a re-score. `ranked` holds (gpu_score, dist, ref_idx) best
    first under the rescore's own order (score desc, edlib dist asc, ref idx asc); only the
    top k2 are aligned, for identity, aligned length and coordinates. Each alignment's score
    must equal its GPU score, so a record is the one _rescore gives on the same candidates;
    on any disagreement this returns None and the caller re-scores instead."""
    out = []
    for gsc, dist, idx in ranked[:k2]:
        ref = REF_BLOB[REF_OFF[idx]:REF_OFF[idx + 1]].decode("ascii")
        aln = ALIGNER.align(asv_seq, ref)[0]
        if float(aln.score) != float(gsc):
            return None
        ident, matches, alen, rs, re_ = _identity_and_coords(aln)
        out.append({
            "ref_idx": int(idx), "align_score": float(aln.score),
            "identity": round(ident, 4), "n_matches": matches, "aligned_len": alen,
            "ref_aln_start": rs, "ref_aln_end": re_,
            "edlib_distance": (int(dist) if dist is not None else None),
            "ref_seq_len": int(REF_LEN[idx]),
        })
    return out


def process_asv(task):
    """One ASV through both stages. Returns (asv_index, top-k2 records, t_edlib, t_bio)."""
    asv_idx, asv_seq, k1, k2 = task
    cand, t_edlib = _scan_asv(asv_seq, k1)
    t1 = time.perf_counter()
    out = _rescore(asv_seq, cand, k2)
    return asv_idx, out, t_edlib, time.perf_counter() - t1


def process_asv_savecand(task):
    """Like process_asv but also returns the full k1 edlib shortlist for on-disk caching.

    Returns (asv_index, top-k2 records, cand[(dist, ref_idx), ...], t_edlib, t_bio).
    """
    asv_idx, asv_seq, k1, k2 = task
    cand, t_edlib = _scan_asv(asv_seq, k1)
    t1 = time.perf_counter()
    out = _rescore(asv_seq, cand, k2)
    return asv_idx, out, cand, t_edlib, time.perf_counter() - t1


def process_asv_biopython_full(task):
    """Prefilter-free path: Biopython local SW of one ASV against EVERY reference.

    Returns (asv_index, top-k2 records, 0.0, t_bio) — same shape as process_asv so the
    same scan loop / enrichment can consume it (t_edlib is 0: no edlib stage).
    """
    asv_idx, asv_seq, _k1, k2 = task
    n = REF_LEN.shape[0]
    t1 = time.perf_counter()
    out = _rescore(asv_seq, ((None, i) for i in range(n)), k2)
    return asv_idx, out, 0.0, time.perf_counter() - t1


# ------------------------------------------------------------------------ NCBI lineage
def taxdump_files():
    """(nodes.dmp, names.dmp, merged.dmp) the hit lineages are resolved with: the module globals
    TAXDUMP_NODES / TAXDUMP_NAMES / TAXDUMP_MERGED, read at call time (a test or a caller may
    rebind all three). Raises ncbi_taxdump.TaxdumpNotFound when nodes.dmp or names.dmp is
    missing, and ncbi_taxdump.MergedDmpMissing when merged.dmp is missing or is not the one beside
    nodes.dmp (or beside its real path): a merged.dmp of another dump is never paired with these
    nodes, and a two-file load is never made."""
    n, m, g = TAXDUMP_NODES, TAXDUMP_NAMES, TAXDUMP_MERGED
    missing = [p for p in (n, m) if not p or not os.path.exists(p)]
    if missing:
        raise NT.TaxdumpNotFound(f"[lineage] NCBI taxdump file(s) missing: {missing} "
                                 f"(edlib_biopython_hits.TAXDUMP_NODES / TAXDUMP_NAMES)")
    beside = {os.path.realpath(os.path.join(d, "merged.dmp"))
              for d in (os.path.dirname(os.path.abspath(n)), os.path.dirname(os.path.realpath(n)))}
    if not g or not os.path.exists(g) or os.path.realpath(g) not in beside:
        raise NT.MergedDmpMissing(
            f"[lineage] TAXDUMP_MERGED={g!r} is missing or is not the merged.dmp beside "
            f"TAXDUMP_NODES={n!r}: the lineage needs merged.dmp of the SAME NCBI dump, or every "
            f"genome filed under a retired taxon id gets an empty lineage")
    return n, m, g


def require_taxdump_files():
    """taxdump_files() for a command line that is about to align (edlib_biopython_hits.main,
    align_hits.main, gpu_align.main --full): a missing trio or a merged.dmp that is not the one
    beside nodes.dmp prints '[abort] ... No alignment was run.' to stderr and exits 2 BEFORE any
    alignment work or output, so hours of alignment never end in a failed enrichment. Returns
    the trio and prints it."""
    try:
        paths = taxdump_files()
    except (NT.TaxdumpNotFound, NT.MergedDmpMissing) as exc:
        print(f"[abort] {exc}. No alignment was run.", file=sys.stderr, flush=True)
        raise SystemExit(2)
    print(f"[taxdump] {' + '.join(paths)}", flush=True)
    return paths


def lineage_resolver(paths=None):
    """ncbi_taxdump.LineageResolver on the taxdump `paths` (default taxdump_files()): taxid ->
    {Kingdom..Species} in the alignment's format (Kingdom = superkingdom or kingdom or domain),
    a retired id resolved through merged.dmp to its current id, a taxid the dump does not hold
    (taxopy TaxidError only) -> the all-None lineage, counted in `.unresolved`. The TaxDb is
    loaded once per process (ncbi_taxdump.load_taxdb). gpu_align.py uses this one too."""
    n, m, g = paths or taxdump_files()
    resolver = NT.LineageResolver(NT.load_taxdb(n, m, g))
    resolver.paths = (n, m, g)
    return resolver


def report_unresolved(resolver, tag="[lineage]", show=10):
    """Print how many taxon ids the resolver could not resolve, and the first few."""
    bad = sorted(resolver.unresolved, key=lambda t: (0, t) if isinstance(t, int) else (1, str(t)))
    if not bad:
        print(f"{tag} every taxon id resolved (nodes.dmp + merged.dmp of "
              f"{os.path.dirname(resolver.paths[0])})", flush=True)
    else:
        print(f"{tag} {len(bad)} taxon ids in neither nodes.dmp nor merged.dmp (taxa NCBI deleted) "
              f"keep an all-None lineage: {', '.join(map(str, bad[:show]))}"
              f"{' ...' if len(bad) > show else ''}", flush=True)
    return bad


# ------------------------------------------------------------------- enrichment + output
def enrich_and_write(outdir, asv_ids, asv_seqs, md5s, results, *,
                     k2=20, n_cand_per_asv=None, search_label=None,
                     list_key="top20", json_name="asv_top20_alignment_hits.json",
                     csv_name="asv_alignment_summary.csv",
                     id_db_path: str | None = None, midas_csv: str | None = None):
    """Stage 3, shared by every method: map ref_idx -> md5 -> BV-BRC genome + NCBI
    lineage and write the per-ASV hits JSON and one-row-per-ASV summary CSV.

    `results[i]` is a best-first list of record dicts as emitted by `_rescore`
    (keys: ref_idx, align_score, identity, n_matches, aligned_len, ref_aln_start,
    ref_aln_end, edlib_distance, ref_seq_len). `edlib_distance` may be None when no
    edlib prefilter was run. Returns (mapping, summary_rows).

    `id_db_path` defaults to DB_MD5_ID and MUST key the same md5 space as the md5->seq DB
    used for `load_references`; `midas_csv` defaults to TAXONOMY_CSV and may be a
    header-only CSV to assert that no external MiDAS lineage enters the records.
    """
    global LAST_LINEAGE
    print("[enrich] loading md5->header + taxdump (nodes.dmp, names.dmp, merged.dmp) ...", flush=True)
    with open(id_db_path or DB_MD5_ID) as fh:
        md5_hdr = json.load(fh)
    midas = load_midas(midas_csv or TAXONOMY_CSV)
    # the shared resolver (ncbi_taxdump): retired ids through merged.dmp, TaxidError only -> None
    lineage_for = lineage_resolver()

    mapping, summary_rows = {}, []
    for i, asv in enumerate(asv_ids):
        recs = results.get(i, [])
        midas_tax, rel_ab = midas.get(asv, ("", 0.0))
        top = []
        for rank, r in enumerate(recs, 1):
            md5 = md5s[r["ref_idx"]]
            org, gid, taxid, feat = parse_header(md5_hdr.get(md5, ""))
            ed = r["edlib_distance"]
            top.append({
                "rank": rank,
                "align_score": r["align_score"],
                "identity": r["identity"],
                "n_matches": r["n_matches"],
                "aligned_len": r["aligned_len"],
                "edlib_distance": ed,
                "edlib_identity": (round(1 - ed / max(1, len(asv_seqs[i])), 4)
                                   if ed is not None else None),
                "organism": org,
                "genome_id": gid,
                "taxon_id": taxid,
                "feature_id": feat,
                "md5": md5,
                "ref_seq_len": r["ref_seq_len"],
                "ref_aln_start": r["ref_aln_start"],
                "ref_aln_end": r["ref_aln_end"],
                "lineage": lineage_for(taxid),
            })
        best = top[0] if top else {}
        entry = {
            "asv_len": len(asv_seqs[i]),
            "midas_taxonomy": midas_tax,
            "rel_ab": rel_ab,
            "best_align_score": best.get("align_score"),
            "best_identity": best.get("identity"),
        }
        if search_label is not None:
            entry["search"] = search_label
        if n_cand_per_asv is not None:
            entry["n_edlib_candidates"] = n_cand_per_asv
        entry[list_key] = top
        mapping[asv] = entry
        summary_rows.append({
            "asv": asv, "asv_len": len(asv_seqs[i]), "rel_ab": rel_ab,
            "midas_taxonomy": midas_tax,
            "best_organism": best.get("organism"), "best_genome_id": best.get("genome_id"),
            "best_align_score": best.get("align_score"), "best_identity": best.get("identity"),
            "best_edlib_distance": best.get("edlib_distance"),
            "best_genus": best.get("lineage", {}).get("Genus"),
            "best_family": best.get("lineage", {}).get("Family"),
        })

    os.makedirs(outdir, exist_ok=True)
    out_json = os.path.join(outdir, json_name)
    with open(out_json, "w") as fh:
        json.dump(mapping, fh)
    out_csv = os.path.join(outdir, csv_name)
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()))
        w.writeheader(); w.writerows(summary_rows)
    print(f"[done] wrote {out_json}\n        {out_csv}", flush=True)
    unresolved = report_unresolved(lineage_for)
    LAST_LINEAGE = {"taxdump": lineage_for.paths, "unresolved": unresolved}
    return mapping, summary_rows


# --------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=os.path.join(EMILYKIN, "bvbrc_alignment_hits"))
    ap.add_argument("--fasta", default=ASVS_FASTA,
                    help="ASV FASTA to align (hash-keyed headers); default = EmilyKin asvs.fasta")
    ap.add_argument("--taxonomy-csv", default=None,
                    help="per-ASV MiDAS lineage + rel_ab (cols: seq,Kingdom..Species,rel_ab); default keeps module TAXONOMY_CSV")
    ap.add_argument("--midas-csv", default=None,
                    help="synonym of --taxonomy-csv (takes precedence); pass a header-only CSV to "
                         "run with NO external MiDAS lineage prior")
    ap.add_argument("--ref-db", default=None,
                    help="md5->seq JSON replacing the default BV-BRC reference DB (restricted reference)")
    ap.add_argument("--ref-id-db", default=None,
                    help="md5->BV-BRC header JSON matching --ref-db")
    ap.add_argument("--workers", type=int, default=max(1, os.cpu_count() - 4))
    ap.add_argument("--k1", type=int, default=500, help="edlib candidates per ASV")
    ap.add_argument("--k2", type=int, default=100, help="final biopython hits per ASV (default 100)")
    ap.add_argument("--min-ref-len", type=int, default=200)
    ap.add_argument("--limit", type=int, default=0, help="benchmark on first N ASVs (0=all)")
    ap.add_argument("--chunksize", type=int, default=2)
    args = ap.parse_args()
    require_taxdump_files()   # the trio the enrichment will read: exit 2 now, before --outdir
    os.makedirs(args.outdir, exist_ok=True)
    global REF_BLOB, REF_OFF, REF_LEN, TAXONOMY_CSV, DB_MD5_SEQ, DB_MD5_ID
    midas_csv = args.midas_csv or args.taxonomy_csv
    if midas_csv:
        TAXONOMY_CSV = midas_csv          # enrich_and_write reads this module global
    if args.ref_db:
        DB_MD5_SEQ = args.ref_db          # read at call time by load_references
    if args.ref_id_db:
        DB_MD5_ID = args.ref_id_db        # read at call time by enrich_and_write

    wall0 = time.perf_counter()
    print(f"[load] references from {os.path.basename(DB_MD5_SEQ)} ...", flush=True)
    md5s, REF_BLOB, REF_OFF, REF_LEN = load_references(args.min_ref_len, db_path=args.ref_db)
    n_ref = len(md5s)
    print(f"[load] {n_ref:,} unique refs kept (>= {args.min_ref_len} bp), "
          f"blob {len(REF_BLOB)/1e6:.0f} MB", flush=True)

    asv_ids, asv_seqs = load_asvs(args.fasta)
    if args.limit:
        asv_ids, asv_seqs = asv_ids[:args.limit], asv_seqs[:args.limit]
    n_asv = len(asv_ids)
    print(f"[load] {n_asv:,} ASVs | workers={args.workers} | k1={args.k1} k2={args.k2}", flush=True)

    tasks = [(i, asv_seqs[i], args.k1, args.k2) for i in range(n_asv)]
    results = {}
    cpu_edlib = cpu_bio = 0.0
    t_scan = time.perf_counter()
    with Pool(args.workers, initializer=init_worker) as pool:
        done = 0
        for asv_idx, recs, te, tb in pool.imap_unordered(process_asv, tasks, chunksize=args.chunksize):
            results[asv_idx] = recs
            cpu_edlib += te; cpu_bio += tb
            done += 1
            if done % 100 == 0 or done == n_asv:
                el = time.perf_counter() - t_scan
                eta = el / done * (n_asv - done)
                print(f"[scan] {done}/{n_asv}  elapsed={el:6.0f}s  eta={eta:6.0f}s  "
                      f"(cpu edlib={cpu_edlib:,.0f}s bio={cpu_bio:,.0f}s)", flush=True)
    scan_wall = time.perf_counter() - t_scan

    enrich_and_write(
        args.outdir, asv_ids, asv_seqs, md5s, results,
        k2=args.k2, n_cand_per_asv=min(args.k1, n_ref),
        search_label="edlib_HW_prefilter+biopython_local_SW",
        id_db_path=args.ref_id_db, midas_csv=midas_csv,
    )

    wall = time.perf_counter() - wall0
    stats = {
        "n_asvs": n_asv, "n_unique_refs": n_ref, "min_ref_len": args.min_ref_len,
        "k1_edlib_candidates": args.k1, "k2_final_hits": args.k2, "workers": args.workers,
        "edlib_mode": "HW (infix) adaptive-k", "edlib_task": "distance",
        "biopython": {"mode": "local", "match": MATCH, "mismatch": MISMATCH,
                      "gap_open": GAP_OPEN, "gap_extend": GAP_EXTEND},
        "cpu_seconds_edlib_stage1": round(cpu_edlib, 1),
        "cpu_seconds_biopython_stage2": round(cpu_bio, 1),
        "wall_seconds_scan": round(scan_wall, 1),
        "wall_seconds_total": round(wall, 1),
        "parallel_speedup_scan": round((cpu_edlib + cpu_bio) / max(scan_wall, 1e-9), 1),
    }
    with open(os.path.join(args.outdir, "run_stats.json"), "w") as fh:
        json.dump(stats, fh, indent=2)
    print(f"[done] wrote run_stats.json in {args.outdir}", flush=True)
    print(f"[time] scan wall={scan_wall:.0f}s  total wall={wall:.0f}s  "
          f"cpu edlib={cpu_edlib:,.0f}s bio={cpu_bio:,.0f}s", flush=True)


if __name__ == "__main__":
    main()
