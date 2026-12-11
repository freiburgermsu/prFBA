"""mag_pipeline.refdb: REFDB, the local BV-BRC nucleotide reference collection that steps 7-9
search with minimap2 (DESIGN.md sections 8.3 and 9).

REFDB is every local BV-BRC genome FASTA, one file per genome named '<gid>.fna':

  source  directory                          genomes  headers / notes
  panel   prFBA/mag_validation/contigs       9,997    '<gid>|<accession>'; the length-study panel
  cache   mag_pipeline/cache/ref_contigs     grows    '<gid>|<accession>'; the pipeline's fetched
                                                      references (refs.ensure_ref_contig, sidecar
                                                      <gid>.json with n_contigs/bp)
  sludge  ~/Documents/sludge_genomes         2,161    '<accession>' only (renamed '<gid>|<accession>'
                                                      on the fly when mapped); 1733.9522 and
                                                      1733.9680 are truncated at 25,000 contigs and
                                                      are excluded (1352.9102 is empty: excluded by
                                                      the generic guard)

Dedup by gid, precedence panel > cache > sludge: the first non-excluded copy in that order is
used and the others are listed in `also_in`. The copies are the same BV-BRC genome_sequence rows
(checked 2026-12-03: the 255 panel/sludge duplicates have identical accessions and lengths, the
panel/cache duplicates identical bytes); the panel copy wins because it is what the length study
mapped against and needs no renaming. Generic guard: any copy with exactly 25,000 records (the
BV-BRC page cap that truncated the two sludge files) or none is excluded too, so a lower-precedence
copy can stand in. First build (2026-12-03 14:16 CST, 4 min 15 s, 0.1 GB RSS, I/O-bound): 11,979
genomes, 41.52 Gbp (panel 9,997 / 33.14 Gbp, sludge 1,903 / 8.24 Gbp, cache 79 / 0.14 Gbp), 3
excluded, 261 duplicate copies (255 panel/sludge, 6 panel/cache). The cache source grows as
step 1 and step 6 fetch references, so the counts move: at 15:01 CST the same day (manifest
rebuilt 14:44:57 CST) 11,982 genomes, 41.53 Gbp (cache 82 / 0.150 Gbp, 89 cache files of which
7 are panel copies), 262 duplicate copies. Report REFDB counts with the time of the manifest.

API (stable; cluster.py imports this module lazily):

  manifest(rebuild=False) -> [{'gid', 'path', 'bp', 'source', 'n_contigs', 'bp_source', 'size',
                               'mtime_ns', 'also_in'}], sorted by gid. Cached as
      cache/refdb/manifest.tsv with manifest.stamp.json (per source: file count, total size, max
      mtime and a sha256 of the (name, size, mtime) listing, plus the exclusion config). A call
      whose stamp differs (the cache grows while the refine loop fetches references) rebuilds
      incrementally: per-file stats (cache/refdb/filestats.tsv) are reused for files whose size
      and mtime did not change (a row taken from contig_counts.tsv only while that table is the
      one the stored manifest used). bp: panel from mag_validation/data/contig_counts.tsv
      (verified exact on a 15-genome sample), cache from the sidecar, otherwise counted.
      Crash safety: filestats, manifest and stamp are each fsynced before the next is written
      (stamp last); a stored manifest is used only when it parses and holds the stamp record's
      n_genomes and total_bp, else it is built again (never returned short); filestats and
      lineage rows cut short are dropped (counted / resolved again).
  targets(gids=None, exclude=None, *, strict=True) -> [path], sorted by gid, for
      fragsearch.map_fragments. gids restricts to those genomes (an unknown gid raises KeyError
      when strict); exclude removes genomes (e.g. held-out sources in a validation).
  lineage(gid) -> {'Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species',
                   'taxon_id', 'organism', 'system', 'source', 'gtdb_accession', 'gtdb_Family',
                   'gtdb_Genus', 'gtdb_Species', 'gtdb_source'}
      for select_references records (fragsearch.to_record reads Family/Genus/Species). One
      namespace for every REFDB genome: NCBI (system 'ncbi'), because select_references dedups
      species by the Species string and the sources disagree otherwise (the old-GTDB sludge
      names differ from the NCBI names for 159 of the 253 panel/sludge genomes; the sludge file
      is a pre-r226 release, 135 of 993 genomes renamed in r226). NCBI is also what the length
      study used for the panel (benchmark_truth.json, built by _common.lineage_for; equal to
      taxopy for 300/300 sampled genomes), so production E1 selection matches the calibration
      of L*. source: 'panel_truth' (region_validation/data/benchmark_truth.json), 'taxopy'
      (_common.lineage_for of the gid's taxon id, prFBA taxdump), 'unresolved' (taxopy knows no
      ranks) or 'missing' (gid not in the lineage table; run `refdb lineages`). GTDB names ride
      along for reports only: gtdb_source 'gtdb_r226_acc_map' (reverse of
      reference_maps/gtdb_r226_acc_to_bvbrc.tsv.gz, 1:1, then the r226 taxonomy) or
      'sludge_gtdb_pre_r226' (~/Documents/sludge/gtdb_taxonomy.json). lineage() reads only the
      table cache/refdb/lineages.tsv; build_lineages() fills it (taxopy needs ~2.7 GB and ~30 s,
      so it runs once, in a child interpreter started with subprocess, never at import; not a
      multiprocessing pool, which hangs when the caller runs from stdin). First build (2026-12-03, 44 s,
      2.7 GB peak): 11,979 genomes, NCBI source panel_truth 9,743 / taxopy 2,186 / unresolved
      50 (panel truth = taxopy for all 9,743); GTDB names r226 5,409, pre-r226 sludge 1,164,
      none 5,406. Later calls resolve only genomes new to the table (ensure_lineages).
  map(query_fa, out_paf_gz, *, preset, threads, split_index='4G', exclude=None, gids=None,
      tmp_dir=None, log_path=None, extra=None, targets_listing=None) -> summary dict.
      fragsearch.map_fragments over targets() with preset_extra(preset) (PRODUCTION_MM_EXTRA
      -c -N 50 -p 0.5; for sr cluster.READ_MM_EXTRA, -c -N 1000 -p 0.2 --secondary=yes --frag=no) and a
      split index (always --split-prefix, see fragsearch). Targets, bp, digest and stamp come
      from one manifest scan taken before mapping. The summary gains 'refdb' (targets, bp,
      targets_digest of the exact list mapped, manifest stamp digest); targets_listing writes
      that list (LISTING_COLUMNS).
  targets_digest(rows), target_rows(gids, exclude): the digest compares a mapping's targets
      with the current REFDB (fragments.py warns when E1's targets changed since it ran).

Helpers: build_lineages(), ensure_lineages(), subset() (genomes sharing a rank with seeds, up
to a bp budget), describe(), poplar_script() (read-scale mapping on poplar; refuses to start
without an ssh master, enough memory or /scratch space, with 5 of our jobs running, or while
this job's tmux session runs).

Resources of map() (minimap2 2.28; MAP_RESOURCES, part_rss_gb()):
  * RAM: one index part at a time. With -I 4G each part holds up to 4 Gbases of targets; REFDB
    (41.5 Gbp) is 11 parts. Peak RSS ~ 0.4 GB + 7.2 GB per Gbp of part (length study,
    measured): ~29 GB for a 4-Gbp part, ~3.3 GB for a 0.4-Gbp pilot subset (see MAP_RESOURCES
    ['pilot'] for this module's own check). Keep -I at 4G on FM (DESIGN 11: never build the
    panel or REFDB index whole on FM); with FM's 40 GB free rule a REFDB map needs ~70 GB
    available.
  * Disk: --split-prefix writes one temporary file per part (under the output directory, or
    tmp_dir) holding every alignment of every query against that part (with -c the CIGAR too),
    kept until the final merge: for contigs tens of MB; for reads about reads x hits/read x
    ~150 B per part summed over the 11 parts, which is why read-scale queries go to poplar
    (poplar_script(); /scratch1 has TBs). The gzipped PAF without cg/cs/MD is ~1/4 of that.
  * Time: every part re-reads the query and builds its index from scratch (~2-4 min per 4-Gbp
    map-ont part on a loaded FM; the mapping itself scales with query bp).

Interpreter: ~/Documents/py_venv/bin/python. Times in logs are US Central.
"""
from __future__ import annotations

import functools
import gzip
import hashlib
import json
import os
import re
import shlex
import sys

from . import common as C
from . import fragsearch as F
from . import refs as R

NUMERIC_GID = re.compile(r"^\d+\.\d+$")
MANIFEST_VERSION = 1
LINEAGE_VERSION = 1

# ------------------------------------------------------------------------ configuration
# Read at call time (never bound as default arguments), so tests and other machines can
# monkeypatch them.
SOURCES = (                                  # precedence order (dedup by gid)
    ("panel", os.path.join(C.PRFBA, "mag_validation", "contigs")),
    ("cache", C.REF_CONTIGS),
    ("sludge", os.path.join(C.DOCS, "sludge_genomes")),
)
EXCLUDED = {                                 # (source, gid) -> reason
    ("sludge", "1733.9522"): "truncated at 25,000 contigs (BV-BRC page cap at fetch time)",
    ("sludge", "1733.9680"): "truncated at 25,000 contigs (BV-BRC page cap at fetch time)",
}
TRUNCATION_N_CONTIGS = 25000                 # a copy with exactly this many records is suspect
REFDB_DIR = os.path.join(C.CACHE_ROOT, "refdb")
PANEL_COUNTS = os.path.join(C.PRFBA, "mag_validation", "data", "contig_counts.tsv")
PANEL_TRUTH = os.path.join(C.PRFBA, "region_validation", "data", "benchmark_truth.json")
SLUDGE_GTDB_TAXONOMY = os.path.join(C.DOCS, "sludge", "gtdb_taxonomy.json")
TAXDUMP = (os.path.join(C.PRFBA, "nodes.dmp"), os.path.join(C.PRFBA, "names.dmp"))
GENECAP_SCRIPTS = os.path.join(C.PRFBA, "region_validation", "scripts")

#: minimap2 2.28 peak RSS of one index part: base_gb + rss_gb_per_gbp x part Gbp (with -I 4G a
#: part holds <= 4 Gbases). From the length study (README: "0.4 + 7.2 GB per Gbp of index part,
#: measured", map-ont, panel parts); checked against this module's own pilot (see `pilot`).
MAP_RESOURCES = {"base_gb": 0.4, "rss_gb_per_gbp": 7.2,
                 "source": "validation/length_study/README.md (map-ont, -I 4G parts of the panel)",
                 "pilot": {"date": "2026-12-03", "host": "FM (load 75-90 on 64 threads, nice 10)",
                           "runs": [{"target_gbp": 0.400, "n_targets": 169, "queries": 100,
                                     "query_mbp": 0.31, "threads": 4, "seconds": 20.8,
                                     "peak_rss_gb": 3.19, "model_gb": 3.28},
                                    {"target_gbp": 0.200, "n_targets": 102, "queries": 11685,
                                     "query_mbp": 34.28, "threads": 4, "seconds": 21.4,
                                     "peak_rss_gb": 1.76, "model_gb": 1.84}],
                           "note": "map-ont -c -N 50 -p 0.5 -I 4G --split-prefix, one part; "
                                   "the model is within 3-5% of both"}}


def part_rss_gb(target_bp, split_index="4G"):
    """Expected peak RSS (GB) of minimap2 over target_bp bases with -I split_index."""
    part = min(float(target_bp), _size_bp(split_index)) / 1e9
    return MAP_RESOURCES["base_gb"] + MAP_RESOURCES["rss_gb_per_gbp"] * part


def _size_bp(size):
    m = re.match(r"^(\d+(?:\.\d+)?)([KMG]?)$", str(size).strip().upper())
    if not m:
        raise ValueError(f"not a minimap2 -I size: {size!r}")
    return float(m.group(1)) * {"": 1, "K": 1e3, "M": 1e6, "G": 1e9}[m.group(2)]

MANIFEST_COLUMNS = ("gid", "source", "path", "bp", "n_contigs", "bp_source", "size", "mtime_ns",
                    "also_in")
FILESTATS_COLUMNS = ("path", "size", "mtime_ns", "n_contigs", "bp", "bp_source")
NCBI_RANKS = ("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
GTDB_RANKS = ("Family", "Genus", "Species")
LINEAGE_COLUMNS = ("gid", "taxon_id", *NCBI_RANKS, "organism", "source", "gtdb_accession",
                   *(f"gtdb_{r}" for r in GTDB_RANKS), "gtdb_source")


def _paths():
    d = REFDB_DIR
    return {"manifest": os.path.join(d, "manifest.tsv"),
            "stamp": os.path.join(d, "manifest.stamp.json"),
            "filestats": os.path.join(d, "filestats.tsv"),
            "lineages": os.path.join(d, "lineages.tsv"),
            "lineages_stamp": os.path.join(d, "lineages.stamp.json")}


def _file_sig(path):
    """{size, mtime_ns} of a file or None (input stamps of lookup tables)."""
    if not path or not os.path.isfile(path):
        return None
    st = os.stat(path)
    return {"path": os.path.abspath(path), "size": st.st_size, "mtime_ns": st.st_mtime_ns}


def _taxon(gid):
    return int(str(gid).split(".", 1)[0])


# ------------------------------------------------------------------------------ manifest
def _scan(directory):
    """[(gid, path, size, mtime_ns)] of the FASTAs in a source directory (sorted by path).
    Files whose stem is not a numeric BV-BRC id are skipped (returned separately)."""
    out, odd = [], []
    if not os.path.isdir(directory):
        return out, odd
    with os.scandir(directory) as it:
        for e in it:
            if e.name.startswith(".") or not C.FASTA_EXT.search(e.name):
                continue
            try:
                if not e.is_file():
                    continue
                st = e.stat()
            except OSError:
                continue
            gid = C.fasta_stem(e.name)
            if not NUMERIC_GID.match(gid):
                odd.append(e.path)
                continue
            out.append((gid, os.path.abspath(e.path), st.st_size, st.st_mtime_ns))
    out.sort(key=lambda x: x[1])
    return out, sorted(odd)


def _dir_stamp(entries, directory):
    h = hashlib.sha256()
    for _, p, size, mt in entries:
        h.update(f"{os.path.basename(p)}\t{size}\t{mt}\n".encode())
    return {"dir": os.path.abspath(directory), "exists": os.path.isdir(directory),
            "n_files": len(entries), "total_size": sum(e[2] for e in entries),
            "max_mtime_ns": max((e[3] for e in entries), default=None),
            "listing_sha256": h.hexdigest()}


def _config_stamp():
    return {"version": MANIFEST_VERSION,
            "precedence": [name for name, _ in SOURCES],
            "excluded": sorted(f"{s}:{g}" for s, g in EXCLUDED),
            "truncation_n_contigs": TRUNCATION_N_CONTIGS,
            "panel_counts": _file_sig(PANEL_COUNTS)}


_HDR_LINE = re.compile(rb"^>[^\n]*\n?", re.M)
_HDR_START = re.compile(rb"^>", re.M)


def count_fasta(path):
    """(n_records, bp) of a FASTA (.gz allowed); bp counts every non-whitespace sequence
    character, as common.fasta_lengths does."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rb") as fh:
        data = fh.read()
    n = len(_HDR_START.findall(data))
    seq = _HDR_LINE.sub(b"", data)
    ws = sum(seq.count(c) for c in (b"\n", b"\r", b" ", b"\t"))
    return n, len(seq) - ws


def _panel_counts():
    """{gid: (n_contigs, bp)} from contig_counts.tsv and its mtime_ns (or ({}, None))."""
    sig = _file_sig(PANEL_COUNTS)
    if sig is None:
        return {}, None
    out = {}
    for r in C.read_tsv(PANEL_COUNTS):
        out[r["genome_id"]] = (int(r["n_contigs"]), int(r["total_bp"]))
    return out, sig["mtime_ns"]


def _sidecar(path, mtime_ns):
    """(n_contigs, bp) from refs' sidecar <gid>.json when it is not older than the FASTA."""
    side = re.sub(r"\.(fa|fna|fasta)(\.gz)?$", ".json", path)
    if side == path or not os.path.isfile(side):
        return None
    if os.stat(side).st_mtime_ns < mtime_ns:
        return None
    try:
        d = C.read_json(side)
        return int(d["n_contigs"]), int(d["bp"])
    except Exception:                       # noqa: BLE001 - a broken sidecar means: count
        return None


BP_SOURCES = ("contig_counts.tsv", "sidecar", "counted")


def _whole_rows(rows):
    """The rows of a TSV read with csv.DictReader minus any a crash cut short: a short row has
    None for its missing trailing columns (an empty cell is ''), a garbled one extra fields
    under the key None."""
    return [r for r in rows if None not in r and None not in r.values()]


def _load_filestats(path):
    """{path: stats} from filestats.tsv. It is only a cache of counts: a row that does not
    parse (cut short by a crash) is left out, so that file is counted again."""
    if not os.path.exists(path):
        return {}
    out = {}
    for r in _whole_rows(C.read_tsv(path)):
        try:
            if r["bp_source"] not in BP_SOURCES:
                continue
            out[r["path"]] = dict(size=int(r["size"]), mtime_ns=int(r["mtime_ns"]),
                                  n_contigs=int(r["n_contigs"]), bp=int(r["bp"]),
                                  bp_source=r["bp_source"])
        except (KeyError, TypeError, ValueError):
            continue
    return out


def _stats(source, path, size, mtime_ns, cache, panel, panel_mtime, counters,
           table_changed=False):
    """(n_contigs, bp, bp_source) of one file, reusing filestats when size/mtime match (not
    for a 'contig_counts.tsv' row when that table changed since the stored manifest:
    table_changed)."""
    old = cache.get(path)
    if old and old["size"] == size and old["mtime_ns"] == mtime_ns and not (
            table_changed and old["bp_source"] == "contig_counts.tsv"):
        counters["reused"] += 1
        return old["n_contigs"], old["bp"], old["bp_source"]
    gid = C.fasta_stem(path)
    got = None
    if source == "panel" and gid in panel and panel_mtime is not None and mtime_ns <= panel_mtime:
        got = (*panel[gid], "contig_counts.tsv")
    if got is None and source == "cache":
        sc = _sidecar(path, mtime_ns)
        if sc:
            got = (*sc, "sidecar")
    if got is None:
        n, bp = count_fasta(path)
        got = (n, bp, "counted")
        counters["counted"] += 1
    else:
        counters["table"] += 1
    cache[path] = dict(size=size, mtime_ns=mtime_ns, n_contigs=got[0], bp=got[1],
                       bp_source=got[2])
    return got


def _read_manifest(path):
    rows = []
    for r in C.read_tsv(path):
        rows.append(dict(gid=r["gid"], source=r["source"], path=r["path"], bp=int(r["bp"]),
                         n_contigs=int(r["n_contigs"]), bp_source=r["bp_source"],
                         size=int(r["size"]), mtime_ns=int(r["mtime_ns"]),
                         also_in=[x for x in r["also_in"].split(";") if x]))
    return rows


def _checked_manifest(path, rec):
    """(rows, '') when manifest.tsv parses and holds the n_genomes and total_bp its stamp record
    counts, else (None, why): a manifest cut short by a crash or a power cut is built again,
    never returned short (E1 would map fewer genomes without a word)."""
    try:
        rows = _read_manifest(path)
    except (AttributeError, KeyError, TypeError, ValueError) as exc:
        return None, f"does not parse ({type(exc).__name__}: {exc})"
    n, bp = len(rows), sum(r["bp"] for r in rows)
    if n != rec.get("n_genomes") or bp != rec.get("total_bp"):
        return None, (f"holds {n} genomes / {bp} bp, its stamp record {rec.get('n_genomes')} / "
                      f"{rec.get('total_bp')}")
    return rows, ""


def manifest(rebuild=False):
    """The REFDB manifest (module docstring), rebuilt when the sources' stamp changed."""
    return _manifest_snapshot(rebuild)[0]


def _manifest_snapshot(rebuild=False):
    """(rows, stored stamp record) from ONE scan of the sources: callers that need the rows,
    their targets and the stamp to agree (map_query) take them all from here, so a cache file
    landing between two scans cannot split them."""
    P = _paths()
    scans, odd = {}, {}
    for name, d in SOURCES:
        scans[name], odd[name] = _scan(d)
    stamp = {"sources": {name: _dir_stamp(scans[name], d) for name, d in SOURCES},
             "config": _config_stamp()}
    old_rec = None
    if os.path.exists(P["stamp"]):
        try:
            old_rec = C.read_json(P["stamp"])
        except (ValueError, OSError):
            old_rec = None
    if not rebuild and old_rec is not None and os.path.exists(P["manifest"]) \
            and old_rec.get("stamp") == stamp:
        rows, why = _checked_manifest(P["manifest"], old_rec)
        if not why:
            return rows, old_rec
        C.log(f"{P['manifest']} {why} (cut short by a crash?): building it again", "refdb")
    C.log("building the REFDB manifest" + (" (full rebuild)" if rebuild else ""), "refdb")
    fcache = {} if rebuild else _load_filestats(P["filestats"])
    panel, panel_mtime = _panel_counts()
    # filestats rows whose bp came from contig_counts.tsv are reused only while that table is
    # the one the stored manifest was built with (unknown: not reused; re-reading is cheap)
    table_changed = (((old_rec or {}).get("stamp") or {}).get("config") or {}).get(
        "panel_counts", "unknown") != stamp["config"]["panel_counts"]
    counters = {"reused": 0, "table": 0, "counted": 0}
    copies = {}                                    # gid -> [(source, path, size, mtime)]
    for name, _ in SOURCES:
        for gid, path, size, mt in scans[name]:
            copies.setdefault(gid, []).append((name, path, size, mt))
    rows, excluded, n_dup = [], [], 0
    for gid in sorted(copies):
        chosen = None
        for name, path, size, mt in copies[gid]:
            if chosen is not None:
                chosen["also_in"].append(name)
                n_dup += 1
                continue
            why = EXCLUDED.get((name, gid))
            n, bp, bsrc = (None, None, None)
            if why is None:
                n, bp, bsrc = _stats(name, path, size, mt, fcache, panel, panel_mtime, counters,
                                     table_changed)
                if n == 0 or bp == 0:
                    why = "empty FASTA"
                elif n == TRUNCATION_N_CONTIGS:
                    why = (f"exactly {TRUNCATION_N_CONTIGS} records: suspected truncation at the "
                           "BV-BRC page cap")
            if why:
                excluded.append(dict(gid=gid, source=name, path=path, reason=why,
                                     n_contigs=n, bp=bp))
                continue
            chosen = dict(gid=gid, source=name, path=path, bp=bp, n_contigs=n, bp_source=bsrc,
                          size=size, mtime_ns=mt, also_in=[])
        if chosen is not None:
            rows.append(chosen)
    os.makedirs(REFDB_DIR, exist_ok=True)
    # each file fsynced before the next, the stamp record last: after a crash the stamp is
    # either the old one (rebuild) or matches a whole manifest (C.write_* rename unfsynced)
    C.write_tsv(P["filestats"], ({"path": p, **v} for p, v in sorted(fcache.items())),
                FILESTATS_COLUMNS)
    _fsync(P["filestats"])
    C.write_tsv(P["manifest"], rows, MANIFEST_COLUMNS)
    _fsync(P["manifest"])
    by_src = {}
    for r in rows:
        b = by_src.setdefault(r["source"], {"n": 0, "bp": 0})
        b["n"] += 1
        b["bp"] += r["bp"]
    rec = {"stamp": stamp, "created": C.now_ct(), "n_genomes": len(rows),
           "total_bp": sum(r["bp"] for r in rows), "by_source": by_src,
           "n_duplicate_copies": n_dup, "excluded": excluded,
           "skipped_non_numeric": {k: v for k, v in odd.items() if v},
           "stats": counters,
           "precedence_note": "dedup by gid: panel > cache > sludge (first non-excluded copy)"}
    C.write_json(P["stamp"], rec)
    _fsync(P["stamp"])
    C.log(f"REFDB: {len(rows)} genomes, {sum(r['bp'] for r in rows) / 1e9:.2f} Gbp, "
          f"{len(excluded)} excluded, {n_dup} duplicate copies; stats {counters}", "refdb")
    return rows, json.loads(json.dumps(rec))


def _with_stamp_digest(rec):
    d = dict(rec)
    d["stamp_sha256"] = hashlib.sha256(
        json.dumps(d["stamp"], sort_keys=True).encode()).hexdigest()
    return d


def manifest_info():
    """The stored manifest stamp record (counts, exclusions) plus a digest of the stamp."""
    return _with_stamp_digest(_manifest_snapshot()[1])


def describe():
    """Short dict for summaries: n genomes and Gbp by source, exclusions, stamp digest."""
    d = manifest_info()
    return {"n_genomes": d["n_genomes"], "total_gbp": round(d["total_bp"] / 1e9, 3),
            "by_source": d["by_source"], "n_excluded": len(d["excluded"]),
            "excluded": [f"{e['source']}:{e['gid']} ({e['reason']})" for e in d["excluded"]],
            "n_duplicate_copies": d["n_duplicate_copies"], "stamp_sha256": d["stamp_sha256"],
            "precedence": d["stamp"]["config"]["precedence"]}


def _select_rows(rows, gids=None, exclude=None, strict=True):
    """The manifest rows of the targets (sorted by gid): gids restricts (unknown gid ->
    KeyError when strict), exclude removes."""
    ex = {str(g) for g in (exclude or ())}
    if gids is None:
        sel = sorted(rows, key=lambda r: r["gid"])
    else:
        want = sorted({str(g) for g in gids})
        by = {r["gid"]: r for r in rows}
        missing = [g for g in want if g not in by]
        if missing and strict:
            raise KeyError(f"{len(missing)} gids are not in REFDB (e.g. {missing[:5]})")
        sel = [by[g] for g in want if g in by]
    return [r for r in sel if r["gid"] not in ex]


def target_rows(gids=None, exclude=None, *, strict=True):
    """The manifest rows of targets(gids, exclude) (one manifest scan)."""
    return _select_rows(manifest(), gids, exclude, strict)


def targets(gids=None, exclude=None, *, strict=True):
    """Paths of the REFDB genomes (sorted by gid) for fragsearch.map_fragments."""
    return [r["path"] for r in target_rows(gids, exclude, strict=strict)]


def targets_digest(rows):
    """sha256 over the (gid, path, size, mtime_ns) of target rows in gid order: what a PAF was
    mapped against. map_query records it from the list it maps (before mapping), so comparing
    it with the digest of the current manifest tells whether REFDB changed since."""
    h = hashlib.sha256()
    for r in sorted(rows, key=lambda r: r["gid"]):
        h.update(f"{r['gid']}\t{r.get('path')}\t{r.get('size')}\t{r.get('mtime_ns')}\n"
                 .encode())
    return h.hexdigest()


LISTING_COLUMNS = ("gid", "path", "size", "mtime_ns", "bp", "source")


def write_target_listing(path, rows):
    """The exact target list of a mapping as TSV (LISTING_COLUMNS), written durably."""
    C.write_tsv(path, ({k: r.get(k) for k in LISTING_COLUMNS} for r in rows), LISTING_COLUMNS)
    _fsync(path)
    return path


def _fsync(path):
    """fsync a written file and its directory (a power cut leaves the whole file or none)."""
    fd = os.open(path, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)
    dfd = os.open(os.path.dirname(os.path.abspath(path)) or ".", os.O_RDONLY)
    try:
        os.fsync(dfd)
    finally:
        os.close(dfd)


# ------------------------------------------------------------------------------ lineage
def _ncbi_lineages_inproc(taxa):
    """{taxon_id: NCBI lineage} with region_validation's _common.lineage_for (taxopy, prFBA
    taxdump): the function that built the panel truth and the length study's lineages."""
    if GENECAP_SCRIPTS not in sys.path:
        sys.path.insert(0, GENECAP_SCRIPTS)
    import _common                                  # noqa: E402 (prFBA module, read-only)
    return {int(t): dict(_common.lineage_for(int(t))) for t in taxa}


_RESOLVER_CHILD = ("import json, sys\n"
                   "from mag_pipeline import refdb as RD\n"
                   "taxa = json.load(open(sys.argv[1]))\n"
                   "out = {str(k): v for k, v in RD._ncbi_lineages_inproc(taxa).items()}\n"
                   "json.dump(out, open(sys.argv[2], 'w'))\n")


def _ncbi_lineages_subprocess(taxa):
    """_ncbi_lineages_inproc in a child interpreter (C.PYTHON -c, run from prFBA/), so taxopy's
    ~2.7 GB TaxDb is released. A subprocess, not a multiprocessing pool: a spawned pool
    re-imports __main__, and from a stdin script its dying workers are respawned forever."""
    import subprocess
    import tempfile
    if not taxa:
        return {}
    C.log(f"resolving {len(taxa)} NCBI taxon ids with taxopy in a child process "
          "(~2.7 GB, ~30 s)", "refdb")
    with tempfile.TemporaryDirectory(prefix="refdb_taxa.") as d:
        qin, qout = os.path.join(d, "taxa.json"), os.path.join(d, "lineages.json")
        with open(qin, "w") as fh:
            json.dump(sorted({int(t) for t in taxa}), fh)
        r = subprocess.run([C.PYTHON, "-c", _RESOLVER_CHILD, qin, qout], cwd=C.PRFBA,
                           capture_output=True, text=True)
        if r.returncode != 0 or not os.path.isfile(qout):
            raise RuntimeError(f"taxopy child failed (rc {r.returncode}): {r.stderr[-2000:]}")
        with open(qout) as fh:
            return {int(k): v for k, v in json.load(fh).items()}


#: taxon ids -> {taxon_id: {'Kingdom'..'Species'}}; tests replace it (no taxopy in tests)
NCBI_RESOLVER = _ncbi_lineages_subprocess


def _truth_lineages(gids):
    """{gid: truth_lineage} for gids in the panel truth (keeps only the asked gids)."""
    if not os.path.exists(PANEL_TRUTH):
        return {}
    with open(PANEL_TRUTH) as fh:
        d = json.load(fh)
    out = {}
    for v in d.values():
        g = str(v.get("src_genome_id"))
        if g in gids and g not in out:
            out[g] = v.get("truth_lineage") or {}
    return out


def _gtdb_lineages(gids):
    """{gid: (accession, {'Family','Genus','Species'}, source)} from the r226 acc map (reverse,
    1:1) and the r226 taxonomy, else the pre-r226 sludge taxonomy file."""
    out = {}
    amap = R.acc_map()
    rev = {}
    for acc, row in amap.items():
        g = (row.get("bvbrc_genome_id") or "").strip()
        if g in gids:
            rev[g] = acc
    for g, acc in rev.items():
        lin = R.gtdb_lineage(acc)
        if lin:
            out[g] = (acc, {"Family": lin.get("family") or None, "Genus": lin.get("genus") or None,
                            "Species": lin.get("species") or None}, "gtdb_r226_acc_map")
    if os.path.exists(SLUDGE_GTDB_TAXONOMY):
        with open(SLUDGE_GTDB_TAXONOMY) as fh:
            sj = json.load(fh)
        for key, lin in sj.items():
            g = key.split("__", 1)[0]
            if g in gids and g not in out:
                out[g] = (None, {r: (lin.get(r) or None) for r in GTDB_RANKS},
                          "sludge_gtdb_pre_r226")
    return out


def _lineage_inputs():
    return {"version": LINEAGE_VERSION, "panel_truth": _file_sig(PANEL_TRUTH),
            "sludge_gtdb": _file_sig(SLUDGE_GTDB_TAXONOMY), "acc_map": _file_sig(C.ACC_MAP),
            "gtdb_taxonomy": [_file_sig(p) for p in C.GTDB_TAXONOMY],
            "taxdump": [_file_sig(p) for p in TAXDUMP]}


def _organism(lin, gid):
    return lin.get("Species") or lin.get("Genus") or lin.get("Family") or str(gid)


def build_lineages(gids=None, *, rebuild=False, resolver=None):
    """Fill cache/refdb/lineages.tsv for gids (default: every REFDB genome). Rows already in
    the table are kept unless rebuild or the lookup inputs changed. Returns {gid: row}."""
    P = _paths()
    want = sorted({str(g) for g in gids} if gids is not None
                  else {r["gid"] for r in manifest()})
    inputs = _lineage_inputs()
    table = {}
    if not rebuild and os.path.exists(P["lineages"]) and os.path.exists(P["lineages_stamp"]):
        try:
            same = C.read_json(P["lineages_stamp"]).get("inputs") == inputs
        except ValueError:                     # stamp cut short by a crash: rebuild
            same = False
        rows_now = _whole_rows(C.read_tsv(P["lineages"]))
        if same:
            table = {r["gid"]: r for r in rows_now}
        else:
            C.log("lineage inputs changed: rebuilding the whole table", "refdb")
            want = sorted(set(want) | {r["gid"] for r in rows_now})
    missing = [g for g in want if g not in table]
    if not missing:
        return table
    C.log(f"lineages: resolving {len(missing)} genomes", "refdb")
    ncbi = (resolver or NCBI_RESOLVER)(sorted({_taxon(g) for g in missing}))
    truth = _truth_lineages(set(missing))
    gtdb = _gtdb_lineages(set(missing))
    n_truth_diff = 0
    for g in missing:
        tx = ncbi.get(_taxon(g)) or {}
        if g in truth:
            lin, src = truth[g], "panel_truth"
            if any((lin.get(r) or None) != (tx.get(r) or None) for r in NCBI_RANKS) and tx:
                n_truth_diff += 1
        else:
            lin = tx
            src = "taxopy" if any(tx.get(r) for r in NCBI_RANKS) else "unresolved"
        acc, glin, gsrc = gtdb.get(g, (None, {}, None))
        row = {"gid": g, "taxon_id": _taxon(g), "source": src, "gtdb_accession": acc,
               "gtdb_source": gsrc, "organism": _organism(lin, g)}
        for r in NCBI_RANKS:
            row[r] = lin.get(r) or None
        for r in GTDB_RANKS:
            row[f"gtdb_{r}"] = glin.get(r)
        table[g] = row
    rows = [table[g] for g in sorted(table)]
    os.makedirs(REFDB_DIR, exist_ok=True)
    C.write_tsv(P["lineages"], rows, LINEAGE_COLUMNS)
    _fsync(P["lineages"])
    counts = {}
    for r in rows:
        counts[r["source"]] = counts.get(r["source"], 0) + 1
    gcounts = {}
    for r in rows:
        k = r.get("gtdb_source") or "none"
        gcounts[k] = gcounts.get(k, 0) + 1
    C.write_json(P["lineages_stamp"], {
        "inputs": inputs, "created": C.now_ct(), "n": len(rows), "ncbi_sources": counts,
        "gtdb_sources": gcounts, "truth_vs_taxopy_differences_last_build": n_truth_diff,
        "system": "ncbi (Family/Genus/Species); gtdb_* columns for reports only"})
    _fsync(P["lineages_stamp"])
    _lineage_table_cached.cache_clear()
    C.log(f"lineages: {len(rows)} rows ({counts}; GTDB {gcounts}); panel truth vs taxopy "
          f"differences {n_truth_diff}", "refdb")
    return table


@functools.lru_cache(maxsize=4)
def _lineage_table_cached(path, mtime_ns, size):
    # a row cut short by a crash is left out: ensure_lineages resolves that genome again
    # (kept, its missing ranks would read as None and change the selection silently)
    return {r["gid"]: r for r in _whole_rows(C.read_tsv(path))}


def _lineage_table():
    path = _paths()["lineages"]
    if not os.path.exists(path):
        return {}
    st = os.stat(path)
    return _lineage_table_cached(path, st.st_mtime_ns, st.st_size)


_WARNED_MISSING = set()


def lineage(gid):
    """NCBI lineage record of a REFDB genome for select_references (module docstring)."""
    g = str(gid)
    row = _lineage_table().get(g)
    tid = _taxon(g) if NUMERIC_GID.match(g) else None
    if row is None:
        if g not in _WARNED_MISSING and len(_WARNED_MISSING) < 20:
            C.log(f"lineage: {g} is not in {_paths()['lineages']} (run `refdb lineages`)",
                  "refdb")
        _WARNED_MISSING.add(g)
        out = {r: None for r in NCBI_RANKS}
        out.update(taxon_id=tid, organism=g, system="ncbi", source="missing",
                   gtdb_accession=None, gtdb_source=None,
                   **{f"gtdb_{r}": None for r in GTDB_RANKS})
        return out
    out = {r: (row.get(r) or None) for r in NCBI_RANKS}
    out.update(taxon_id=tid, organism=row.get("organism") or g, system="ncbi",
               source=row.get("source") or None,
               gtdb_accession=row.get("gtdb_accession") or None,
               gtdb_source=row.get("gtdb_source") or None,
               **{f"gtdb_{r}": (row.get(f"gtdb_{r}") or None) for r in GTDB_RANKS})
    return out


def ensure_lineages(gids, *, resolver=None):
    """Make sure the lineage table holds every gid (resolving only the missing ones).
    Returns the number resolved now."""
    table = _lineage_table()
    missing = sorted({str(g) for g in gids} - set(table))
    if missing:
        build_lineages(missing, resolver=resolver)
    return len(missing)


# ------------------------------------------------------------------------------- subset
def subset(seeds, *, rank="Family", max_bp=400_000_000):
    """REFDB gids for a small target set: the seeds (REFDB genomes) first, then every other
    REFDB genome whose NCBI `rank` equals a seed's, in gid order, until max_bp. Seeds without
    that rank contribute only themselves. Returns (gids, bp)."""
    rows = {r["gid"]: r for r in manifest()}
    seeds = [str(s) for s in seeds if str(s) in rows]
    ensure_lineages(rows)
    names = {lineage(s).get(rank) for s in seeds} - {None}
    seed_set = set(seeds)
    out, bp = [], 0
    for g in sorted(seed_set) + sorted(g for g in rows if g not in seed_set
                                       and lineage(g).get(rank) in names):
        if bp + rows[g]["bp"] > max_bp:
            continue
        out.append(g)
        bp += rows[g]["bp"]
    return out, bp


# -------------------------------------------------------------------------------- map
#: extra minimap2 flags per preset (map_query and poplar_script). sr (read pairs, used only for step 8) takes
#: step 8's read flags, cluster.READ_MM_EXTRA: -c -N 1000 -p 0.2 (-N raised from 50 on 2026-12-10,
#: cluster.STEP8_N_CAP; -p lowered from 0.5 on 2026-12-11, cluster.STEP8_P) plus --secondary=yes (2.28's sr preset sets --secondary=no, so a read would keep only its
#: primary hit) and --frag=no (mates mapped independently); tests/test_refdb.py checks the two stay equal. Other
#: presets (map-ont) take PRODUCTION_MM_EXTRA (-N 50) alone by default; step 7's E1 passes extra=
#: fragments.E1_MM_EXTRA and a step-8 contig job extra=cluster.CONTIG_MM_EXTRA (both -N 1000 since 2026-12-10 and
#: -p 0.2 since 2026-12-11).
PRESET_EXTRA = {"sr": ("-c", "-N", "1000", "-p", "0.2", "--secondary=yes", "--frag=no")}
POPLAR_EXTRA = PRESET_EXTRA                 # the earlier name (tests and callers)


def preset_extra(preset):
    return tuple(PRESET_EXTRA.get(preset, F.PRODUCTION_MM_EXTRA))


def map_query(query_fa, out_paf_gz, *, preset, threads, split_index="4G", exclude=None,
              gids=None, tmp_dir=None, log_path=None, strict=True, extra=None,
              targets_listing=None):
    """minimap2 query_fa against REFDB (fragsearch.map_fragments, split index); exported as
    refdb.map. extra: minimap2 flags after -x (default preset_extra(preset): the frozen
    PRODUCTION_MM_EXTRA, plus --secondary=yes --frag=no for sr). The targets, their bp, their
    digest (targets_digest) and the manifest stamp all come from one manifest scan taken
    before mapping, so genomes that join REFDB while minimap2 runs are not counted as mapped;
    targets_listing: write that exact list there (LISTING_COLUMNS) before mapping. Returns
    map_fragments' summary plus a 'refdb' record."""
    rows, rec = _manifest_snapshot()
    info = _with_stamp_digest(rec)
    sel = _select_rows(rows, gids, exclude, strict)
    if not sel:
        raise ValueError("no REFDB targets selected")
    tl = [r["path"] for r in sel]
    digest = targets_digest(sel)
    if targets_listing:
        write_target_listing(targets_listing, sel)
    ext = tuple(extra) if extra is not None else preset_extra(preset)
    s = F.map_fragments(query_fa, tl, out_paf_gz, preset=preset, threads=threads,
                        split_index=split_index, extra=ext, tmp_dir=tmp_dir,
                        log_path=log_path)
    s["refdb"] = {"n_targets": len(tl), "target_bp": sum(r["bp"] for r in sel),
                  "subset": gids is not None, "n_excluded_gids": len(set(exclude or ())),
                  "targets_digest": digest,
                  "targets_listing": os.path.abspath(targets_listing) if targets_listing
                  else None,
                  "manifest_n_genomes": info["n_genomes"],
                  "manifest_total_bp": info["total_bp"],
                  "manifest_created": info.get("created"),
                  "manifest_stamp_sha256": info["stamp_sha256"],
                  "precedence": info["stamp"]["config"]["precedence"]}
    return s


# --------------------------------------------------------------------- poplar (reads)
POPLAR_ROOT = "/scratch1/afreiburger/magp_refdb"
#: --split-prefix temp model for poplar_script's disk gate (unmeasured for sr; the order of
#: magnitude of the W6a estimate): per index part, every alignment of every read is kept until
#: the merge, ~5 alignments per read (-N 50 --secondary=yes) x ~150 B per record (with the -c
#: CIGAR) for ~150 B of FASTA per read -> ~5 bytes of temp per byte of (uncompressed) query
#: per part; the gzipped PAF ~1/4 of that. NEED_SCRATCH_GB=<n> overrides the gate's total.
TEMP_BYTES_PER_QUERY_BYTE_PER_PART = 5
SCRATCH_MARGIN_GB = 20


def poplar_script(query, name, script_path, *, preset="sr", threads=32, index_size="4G",
                  gids=None, exclude=None, remote_root=POPLAR_ROOT, local_out=None,
                  min_avail_gb=None, extra=None):
    """Write a local launcher (bash) that maps a read-scale query against REFDB on poplar.
    Before it touches poplar's files it checks, in order: the query exists and is not empty
    (it may be written after the launcher); `ssh -O check poplar`; poplar's
    available memory; fewer than 5 of our magp_* tmux sessions; no running session of this job
    (magp_<name>, exact name: a relaunch never rewrites the run.sh or query a live job reads);
    and /scratch free space against the REFDB copy still to transfer + the query + the
    --split-prefix temp model (TEMP_BYTES_PER_QUERY_BYTE_PER_PART x the query's uncompressed
    bytes, measured at launch, x the index parts) + the PAF + a margin (NEED_SCRATCH_GB=<n>
    overrides). Then it removes the job's stale outputs (done.json, hits.paf.gz, logs, tmp/),
    rsyncs REFDB's FASTAs (first time ~41 GB; later only changed files), the query, the local
    minimap2 2.28 binary and targets.json (the target list's digests, for import checks) to
    /scratch1, writes the remote job script and starts it in tmux under nice. The job removes
    stale outputs again, streams the targets (plain or gzipped: gzip -cdf) in the same order
    (sorted by gid) with the same '<gid>|<contig>' renaming and dedup/exclusions as
    map_fragments, with the same -I 4G partition and --split-prefix as FM by default (E1 output
    depends weakly on the partition: fragsearch docstring), strips cg/cs/MD tags, gzips the
    PAF, tests it (gzip -t) and only then writes done.json (with the query's sha256, which
    cluster.paf_import_record compares with the pool's query; targets.json is what
    cluster.bind_import_targets checks the target set with). extra: minimap2 flags after -x
    (default preset_extra(preset)). Returns the script path."""
    if threads > 32:
        raise ValueError("poplar jobs use at most 32 threads (CLAUDE.md)")
    extra = tuple(extra) if extra is not None else preset_extra(preset)
    rows, rec = _manifest_snapshot()
    sel = _select_rows(rows, gids, exclude, True)
    if not sel:
        raise ValueError("no REFDB targets selected")
    tbp = sum(r["bp"] for r in sel)
    need_gb = int(round(part_rss_gb(tbp, index_size))) + 10
    n_parts = max(1, -(-int(tbp) // int(_size_bp(index_size))))
    min_avail = min_avail_gb if min_avail_gb is not None else need_gb + 200
    refdb_bytes = sum(r["size"] for r in sel)
    refdb_gb = -(-refdb_bytes // 1_000_000_000)
    jid = re.sub(r"[^A-Za-z0-9_.-]", "_", name)
    session = f"magp_{jid}"
    local_out = os.path.abspath(local_out or os.path.join(os.path.dirname(
        os.path.abspath(script_path)), f"poplar_{jid}"))
    listing = os.path.abspath(script_path) + ".targets.tsv"
    C.write_tsv(listing, ({"gid": r["gid"], "path": r["path"]} for r in sel), ("gid", "path"))
    paths = sorted(os.path.abspath(r["path"]) for r in sel)
    tjson = os.path.abspath(script_path) + ".targets.json"
    C.write_json(tjson, {
        "generated": C.now_ct(), "n_targets": len(sel), "target_bp": tbp,
        "refdb_targets_digest": targets_digest(sel),
        "gids_sha256": hashlib.sha256("\n".join(r["gid"] for r in sel).encode()).hexdigest(),
        # the formula of cluster.targets_digest over the local target paths
        "cluster_targets_digest": {"n": len(paths),
                                   "bytes": sum(os.path.getsize(p) for p in paths),
                                   "sha256": hashlib.sha256("\n".join(paths).encode())
                                   .hexdigest()},
        "manifest_stamp_sha256": _with_stamp_digest(rec)["stamp_sha256"],
        "preset": preset, "extra": list(extra), "index_size": index_size})
    q = os.path.abspath(query)
    qname = "query" + (".gz" if q.endswith(".gz") else "")
    rj = f"{remote_root}/jobs/{jid}"
    mm = C.MINIMAP2
    stale = ("done.json done.json.tmp hits.paf.gz hits.paf.gz.tmp minimap2.log "
             "minimap2.version tmp")
    text = f"""#!/bin/bash
# mag_pipeline refdb: read-scale minimap2 against REFDB on poplar (generated {C.now_ct()}).
# job {jid} (tmux session {session}): query {q}
# targets: {len(sel)} REFDB genomes, {tbp / 1e9:.2f} Gbp (manifest dedup + exclusions); listing
#   {listing}, digests {tjson}
# minimap2 -x {preset} {' '.join(extra)} -t {threads} -I {index_size} --split-prefix
# RAM estimate: ~{need_gb} GB peak ({n_parts} index part(s) of <= {index_size}, one at a time:
#   {MAP_RESOURCES['base_gb']} + {MAP_RESOURCES['rss_gb_per_gbp']} GB per Gbp of part, + 10 GB for the
#   query batch); refuses to start unless poplar shows >= {min_avail} GB available.
# Disk (the filesystem of {remote_root}): REFDB copy ~{refdb_gb} GB once (only what is not there
#   yet is counted); --split-prefix keeps one temp file per index part with every alignment of
#   every read against that part until the merge: modelled (unmeasured for sr) as
#   {TEMP_BYTES_PER_QUERY_BYTE_PER_PART} B per byte of uncompressed query per part x {n_parts} parts, measured at launch;
#   the gzipped PAF ~1/4 of it; + {SCRATCH_MARGIN_GB} GB margin. Refuses when free space is below that
#   (NEED_SCRATCH_GB=<GB> overrides the total).
# Run from FM: bash {os.path.abspath(script_path)}
set -euo pipefail
REMOTE={shlex.quote(remote_root)}
JOB={shlex.quote(rj)}
SESSION={shlex.quote(session)}
LISTING={shlex.quote(listing)}
QUERY={shlex.quote(q)}
LOCAL_OUT={shlex.quote(local_out)}
[ -s "$QUERY" ] || {{ echo "no query at $QUERY (or it is empty): not launching" >&2; exit 1; }}
ssh -O check poplar || {{ echo "no ssh master to poplar (ssh -O check poplar failed)" >&2; exit 1; }}
ssh poplar "uptime; free -g | head -2; df -h \\$(dirname $REMOTE) 2>/dev/null | tail -1 || true"
AVAIL=$(ssh poplar "free -g | awk '/^Mem:/{{print \\$7}}'")
if [ "$AVAIL" -lt {min_avail} ]; then echo "poplar has $AVAIL GB available < {min_avail}" >&2; exit 1; fi
NJOBS=$(ssh poplar "tmux ls -F '#{{session_name}}' 2>/dev/null | grep -c '^magp_' || true")
if [ "${{NJOBS:-0}}" -ge 5 ]; then echo "already $NJOBS magp_* jobs on poplar (max 5)" >&2; exit 1; fi
if ssh poplar "tmux ls -F '#{{session_name}}' 2>/dev/null | grep -qx '$SESSION'"; then
  echo "tmux session $SESSION is running on poplar: not touching its job (wait for it or kill it)" >&2; exit 1
fi
ssh poplar "mkdir -p $REMOTE/refdb $REMOTE/bin $JOB"
# /scratch space: REFDB copy still missing + query + --split-prefix temp model + PAF + margin
QUERY_BYTES=$(gzip -cdf "$QUERY" | wc -c)
QUERY_GB=$(( $(stat -c %s "$QUERY") / 1000000000 + 1 ))
TEMP_GB=$(( QUERY_BYTES * {n_parts} * {TEMP_BYTES_PER_QUERY_BYTE_PER_PART} / 1000000000 + 1 ))
PAF_GB=$(( TEMP_GB / 4 + 1 ))
HAVE_GB=$(ssh poplar "du -s -B1G $REMOTE/refdb 2>/dev/null | cut -f1" || true)
HAVE_GB=${{HAVE_GB:-0}}
COPY_GB=$(( {refdb_gb} > HAVE_GB ? {refdb_gb} - HAVE_GB : 0 ))
NEED_GB=${{NEED_SCRATCH_GB:-$(( COPY_GB + QUERY_GB + TEMP_GB + PAF_GB + {SCRATCH_MARGIN_GB} ))}}
FREE_GB=$(ssh poplar "df -P -B1G $REMOTE | awk 'NR==2 {{print \\$4}}'")
echo "scratch: $FREE_GB GB free; need ~$NEED_GB GB (REFDB copy $COPY_GB, query $QUERY_GB, split temp ~$TEMP_GB, PAF ~$PAF_GB, margin {SCRATCH_MARGIN_GB})"
if [ "$FREE_GB" -lt "$NEED_GB" ]; then echo "only $FREE_GB GB free under $REMOTE (< $NEED_GB): not launching" >&2; exit 1; fi
# stale outputs of an earlier run of this job (no session is running: checked above)
ssh poplar "cd $JOB && rm -rf {stale} run.log"
# REFDB FASTAs, kept under their local absolute paths below $REMOTE/refdb
tail -n +2 "$LISTING" | cut -f2 | sed 's#^/##' > "$LISTING.files"
rsync -aL --files-from="$LISTING.files" / "poplar:$REMOTE/refdb/"
rsync -aL {shlex.quote(mm)} "poplar:$REMOTE/bin/minimap2"
rsync -aL "$QUERY" "poplar:$JOB/{qname}"
tail -n +2 "$LISTING" | awk -F'\\t' -v R="$REMOTE/refdb" '{{print $1 "\\t" R $2}}' > "$LISTING.remote"
rsync -a "$LISTING.remote" "poplar:$JOB/targets.tsv"
rsync -a {shlex.quote(tjson)} "poplar:$JOB/targets.json"
ssh poplar "cat > $JOB/run.sh" <<'REMOTE_JOB'
#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
rm -rf {stale}
mkdir -p tmp
MM="{remote_root}/bin/minimap2"
"$MM" --version > minimap2.version
QSHA=$(sha256sum {qname} | cut -d' ' -f1)
emit_targets() {{
  while IFS=$'\\t' read -r gid path; do
    gzip -cdf "$path" | awk -v g="$gid" '/^>/ {{ h = substr($1, 2); if (index(h, g "|") != 1) h = g "|" h; print ">" h; next }} {{ print }}'
  done < targets.tsv
}}
start=$(date +%s)
emit_targets | "$MM" -x {preset} {' '.join(extra)} -t {threads} -I {index_size} --split-prefix tmp/part - {qname} 2> minimap2.log \\
  | awk 'BEGIN {{ FS = OFS = "\\t" }} {{ o = $1; for (i = 2; i <= NF; i++) if ($i !~ /^(cg|cs|MD):Z:/) o = o OFS $i; print o }}' \\
  | gzip -3 > hits.paf.gz.tmp
gzip -t hits.paf.gz.tmp
mv hits.paf.gz.tmp hits.paf.gz
rm -rf tmp
echo "{{\\"seconds\\": $(( $(date +%s) - start )), \\"finished\\": \\"$(date '+%Y-%m-%d %H:%M:%S %Z')\\", \\"query_sha256\\": \\"$QSHA\\"}}" > done.json.tmp
mv done.json.tmp done.json
REMOTE_JOB
ssh poplar "tmux new-session -d -s $SESSION 'nice -n 10 bash $JOB/run.sh > $JOB/run.log 2>&1'"
echo "started tmux session $SESSION on poplar; monitor: ssh poplar tail -f $JOB/run.log"
echo "when $JOB/done.json exists: mkdir -p $LOCAL_OUT && rsync -a poplar:$JOB/{{hits.paf.gz,done.json,minimap2.log,minimap2.version,targets.json}} $LOCAL_OUT/"
"""
    with C.atomic_open(script_path) as fh:
        fh.write(text)
    os.chmod(script_path, 0o755)
    return script_path


# --------------------------------------------------------------------------------- CLI
def _read_ids(path):
    if not path:
        return None
    with open(path) as fh:
        return [x.split()[0] for x in fh if x.strip() and not x.startswith("#")]


def add_cli(sub):
    """`refdb` subcommands (registered from fragments.add_cli; refdb is not a stage module)."""
    if "refdb" in sub.choices:
        return
    p = sub.add_parser("refdb", help="REFDB: local BV-BRC reference FASTAs for steps 7-9")
    ss = p.add_subparsers(dest="refdb_cmd", required=True)
    m = ss.add_parser("manifest", help="build or refresh cache/refdb/manifest.tsv")
    m.add_argument("--rebuild", action="store_true")
    m.set_defaults(fn=_cli_manifest)
    lg = ss.add_parser("lineages", help="build cache/refdb/lineages.tsv (taxopy in a child)")
    lg.add_argument("--rebuild", action="store_true")
    lg.set_defaults(fn=lambda a: build_lineages(rebuild=a.rebuild))
    s = ss.add_parser("subset", help="seed genomes + REFDB genomes sharing their rank")
    s.add_argument("--seeds", required=True, help="file of gids, or 'cache' for the cache genomes")
    s.add_argument("--rank", default="Family")
    s.add_argument("--max-gbp", type=float, default=0.4)
    s.add_argument("--out", required=True)
    s.set_defaults(fn=_cli_subset)
    mp_ = ss.add_parser("map", help="minimap2 a FASTA against REFDB (split index)")
    mp_.add_argument("--query", required=True)
    mp_.add_argument("--out", required=True, help="output .paf.gz")
    mp_.add_argument("--preset", default="map-ont")
    mp_.add_argument("--threads", type=int, default=4)
    mp_.add_argument("--split-index", default="4G")
    mp_.add_argument("--gids", help="file of gids (restrict targets)")
    mp_.add_argument("--exclude", help="file of gids to leave out")
    mp_.set_defaults(fn=lambda a: C.write_json(a.out + ".json", map_query(
        a.query, a.out, preset=a.preset, threads=a.threads, split_index=a.split_index,
        gids=_read_ids(a.gids), exclude=_read_ids(a.exclude))))
    pp = ss.add_parser("poplar-script", help="write a launcher for read-scale mapping on poplar")
    pp.add_argument("--query", required=True)
    pp.add_argument("--name", required=True)
    pp.add_argument("--script", required=True, help="where to write the launcher")
    pp.add_argument("--preset", default="sr")
    pp.add_argument("--threads", type=int, default=32)
    pp.add_argument("--index-size", default="4G")
    pp.add_argument("--gids")
    pp.add_argument("--exclude")
    pp.add_argument("--local-out")
    pp.add_argument("--extra", help="minimap2 flags after -x, quoted (default: preset_extra)")
    pp.set_defaults(fn=lambda a: print(poplar_script(
        a.query, a.name, a.script, preset=a.preset, threads=a.threads,
        index_size=a.index_size, gids=_read_ids(a.gids), exclude=_read_ids(a.exclude),
        local_out=a.local_out, extra=shlex.split(a.extra) if a.extra else None)))


def _cli_manifest(a):
    manifest(rebuild=a.rebuild)
    print(json.dumps(describe(), indent=1))


def _cli_subset(a):
    if a.seeds == "cache":
        seeds = [r["gid"] for r in manifest() if r["source"] == "cache"
                 or "cache" in r["also_in"]]
    else:
        seeds = _read_ids(a.seeds)
    gids, bp = subset(seeds, rank=a.rank, max_bp=int(a.max_gbp * 1e9))
    with C.atomic_open(a.out) as fh:
        fh.write("\n".join(gids) + "\n")
    print(json.dumps({"n": len(gids), "gbp": round(bp / 1e9, 3), "out": a.out}))


map = map_query          # noqa: A001 - the API name; builtin map is not used in this module
