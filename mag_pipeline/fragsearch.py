"""mag_pipeline.fragsearch: the fragment search engine of steps 7-8 (DESIGN.md section 8).

A fragment (a leftover contig, a window cut from a genome, a read) is searched against reference
genomes, its hits are folded into one hit per (fragment, genome), and the hit list is turned
into a `select_references`-compatible record that `select_representatives` reduces to the
fragment's reference set. Two engines, each a single-engine curve in the length study:

  E1  minimap2 (`map_fragments` -> `iter_paf` / `parse_paf`): any length, the primary curve.
  E2  skani search against a sketch DB (`search_skani` -> `parse_skani`): fragments >= 1 kb.
      skani skips sequences < 500 bp and has a hard floor near 520-550 bp (no output at
      <= 520 bp even against the fragment's own source at 100% identity; `SKANI_FLOOR_BP`).
      Against the panel sketch (default sketch settings, --qi) detection stays sparse well
      above it: in the pilot no self row for any of 30 source windows at 400-600 bp, 4/30 at
      700 bp, 3/30 at 800 bp, and 3% / 13% / 23% of 1 / 2 / 3-kb windows resolved
      (2026-12-03).

Both engines produce the same per-(fragment, genome) hit shape:

    {genome_id: {"aligned_len": int,   # aligned query bp, gaps excluded (E2: AF_query/100 * L)
                 "identity": float,    # sum matches / sum aligned columns, gaps excluded, i.e.
                                       # a local ANI (E2: ANI/100); see aggregate_blocks
                 "score": int|float,   # E1: summed AS of the kept blocks; E2: identity*aligned_len
                 "matches": int|float, "n_blocks": int|None, ...}}

Selection runs from stored hits (`to_record` + `select_fragment` with FRAGMENT_KNOBS: coverage
gate, exact-score tie union), never by remapping, so knob sweeps are cheap.

One query name is one sequence. Read pairs are mapped with distinct mate names ('/1', '/2';
with -x sr also --frag=no), aggregated per mate and summed per (pair, genome) by the caller, as
cluster.py does (merge_mates); mates sharing a name would be collapsed by the overlap rule of
`aggregate_blocks` (one mate's hit per genome), so `iter_paf` refuses a query with two primary
alignments to one genome over the same bases. At read scale, stream `iter_paf`
(check_contiguous=False) + `aggregate_blocks`; `parse_paf` holds every fragment in memory.

Self-hit shadow (why the study maps with permissive flags). minimap2 applies `-p` (secondary
to primary score ratio) and `-N` (max secondaries) relative to the best chain of the query.
When a fragment's own source genome is among the targets, its perfect self chain is the primary
and every relative scoring below p x self is never written: with the frozen flags
(`-N 50 -p 0.5`) only 4 of 40 5-kb windows kept a row for an 85-92% ANI neighbour when the
source was a target, against 39 of 40 without it (2026-12-03 probe: 4 panel sources, 4
neighbours, --split-prefix runs). Removing the source after mapping cannot bring those rows back.
The length study therefore maps once with `STUDY_MM_EXTRA` (-N 1000 -p 0.01), drops the excluded
genomes, and re-applies minimap2's own selection (`emulate_mm_filter`, -p 0.5 / -N 50 against
the best surviving chain); on the probe this reproduced the neighbour-only hits exactly (40 of 40
windows), and on toy genomes for three exclusion sets (tests/test_fragsearch.py).
Production (no self-exclusion) maps with `PRODUCTION_MM_EXTRA` and needs no emulation.

Rank filter (why every run uses --split-prefix). minimap2 2.28 has a third selection step
besides -p / -N: for queries >= 500 bp (rank_min_len) whose best alignment covers >= 90% of the
query and whose second-best DP peak is >= 90% of the best (rank_frac), mm_update_dp_max re-scores
every alignment with a mismatch penalty of 0.5 / divergence-of-the-best (25 for a near-exact best)
and mm_filter_regs drops those that fall below -s (min_dp_max). It runs only when --split-prefix
is NOT set (align.c, mm_align_skeleton), and the split-merge step does not run it. So a whole
index and a split index disagree: on toy genomes, 1- and 5-kb windows with a self hit and a 98%
copy lost their 92% and 85% relatives with one index and kept them with --split-prefix (any
number of parts). It also cannot be re-applied after exclusion (it needs the base-level alignment).
`map_fragments` therefore always passes --split-prefix (also for a one-part index), and
`emulate_mm_filter` (-p / -N) is then the complete selection model.

Index partition. Even so, E1 output depends weakly on how the targets fall into -I parts:
minimap2 sets its repetitive-minimizer cutoff (mid_occ, -f 0.0002) once, on the FIRST part (27
for all three parts of the pilot's split index, 43 for its one-part index), and counts
minimizer occurrences per part. In the length-study pilot (295 windows, 87 targets),
a one-part and a three-part index gave block-identical output for 283 windows and identical
selections for all 295; mapping without the excluded genomes vs excluding them afterwards gave
identical hits for 268 and identical selections for 293 of 295 (the two others, a 10-kb and a
50-kb window of one source, have two references close in alignment score that minimap2 chained
into different blocks against the smaller index, 1 vs 2 and 4 vs 6 blocks, which swapped the
best score). Keep production's partition (-I 4G, the same target order) when results must
transfer exactly.

Interpreter: ~/Documents/py_venv/bin/python. Times in logs are US Central.
"""
from __future__ import annotations

import bisect
import collections
import gzip
import os
import re
import resource
import shutil
import subprocess
import threading
import time
import zlib

from . import common as C
import select_references as SR          # prFBA module (read-only); common puts prFBA on sys.path

# ----------------------------------------------------------------------------- constants
PANEL_CONTIGS = os.path.join(C.PRFBA, "mag_validation", "contigs")          # <gid>.fna
PANEL_SKANI_DB = os.path.join(C.PRFBA, "mag_validation", "skani_db_panel")

#: minimap2 flags frozen in DESIGN.md 8.2 / 9 for production (`-x map-ont` is the preset).
PRODUCTION_MM_EXTRA = ("-c", "-N", "50", "-p", "0.5")
#: what minimap2's own selection does with PRODUCTION_MM_EXTRA (see emulate_mm_filter):
#: secondary/primary chain-score ratio, max secondaries, -M mask level, and min_diff = 2k
#: (k = 15 for map-ont; a secondary within min_diff of its parent is kept whatever the ratio).
PRODUCTION_FILTER = {"pri_ratio": 0.5, "best_n": 50, "mask_level": 0.5, "min_diff": 30}
#: length-study flags: keep everything a self-excluded production run could have written
#: (relatives down to ~1% of the self chain score, up to 1,000 secondaries), then
#: emulate_mm_filter(PRODUCTION_FILTER) after exclusion. -N must exceed the excluded
#: alignments of a fragment plus 50; fragments that reach it are counted as capped.
STUDY_MM_EXTRA = ("-c", "-N", "1000", "-p", "0.01")

E2_MIN_LEN = 1000            # DESIGN 8.2: skani engine only for fragments >= 1 kb
SKANI_FLOOR_BP = 550         # no skani output at <= 520 bp; 550-580 bp detected (dist probe);
                             # search vs the panel sketch: no self row at <= 600 bp (pilot)

#: Selection knobs for single fragments (select_representatives overrides DEFAULT_KNOBS):
#:   cov_min 0.5     a reference must align over at least half of the fragment; below that its
#:                   identity describes a sub-region (a conserved gene, an IS element, an rRNA
#:                   operon), not the fragment. Coverage = union aligned bp / fragment length.
#:   t_species 0.95, t_genus 0.85
#:                   the genome-ANI boundaries of ANI_KNOBS: a fragment's alignment identity is
#:                   a local ANI. Tiers are fragment-local labels (a 10-kb window of a 90%-ANI
#:                   genus-mate can align at 99%), so they are not used as taxonomy here.
#:   t_family = family_floor 0.80
#:                   minimap2 alignments stay reliable to ~80% identity (skani's 0.83 floor is
#:                   a sketching limit, not an alignment one); below 0.80 the fragment abstains.
#:   tie_on "score"  DESIGN 8.2's exact-score ties: the tie set is the references whose
#:                   alignment score equals the best score among the references covering
#:                   >= cov_min of the fragment (E1: summed AS, an integer; E2: identity x
#:                   aligned length, compared at 6 decimals), and all of them are unioned
#:                   whatever their identity (select_all_window is not used); the tier comes
#:                   from the best identity in the tie set (`select_fragment`). On a fragment,
#:                   unlike a fully aligned 16S amplicon, coverage varies between hits, so an
#:                   identity tie would let a partial hit (a conserved 76 of 150 bp at 100%)
#:                   join, or displace, the full-length best hit; the score weighs length and
#:                   identity as the aligner does. tie_on "identity" is select_references'
#:                   exact-identity-tie union (window select_all_window on the identity rounded
#:                   to 4 decimals), kept as the length study's identity_ties variant.
#:   select_all True, select_all_species_dedup True
#:                   union mode: tied references cannot be told apart by this evidence, so
#:                   picking one would be arbitrary and order-dependent; the union carries the
#:                   ambiguity into the gene set (as for 16S, where the identity-tie union raised
#:                   self-recovery from 83% to 95-99% at unchanged precision); species dedup
#:                   keeps one representative per BV-BRC species. select_all_window 0.0 matters
#:                   only with tie_on "identity" (exact ties, no near-ties).
FRAGMENT_KNOBS = dict(
    cov_min=0.5,
    t_species=0.95, t_genus=0.85, t_family=0.80, family_floor=0.80,
    select_all=True, select_all_window=0.0, select_all_species_dedup=True,
    tie_on="score",
)
TIE_RULES = ("score", "identity")

LINEAGE_KEYS = ("Family", "Genus", "Species")
_GID_RE = re.compile(r"^\d+\.\d+$")


def genome_of(target_name):
    """'<gid>|<contig>' -> gid (the genome id is everything before the first '|')."""
    return target_name.split(C.SEP, 1)[0]


def taxon_of(gid):
    """int taxon id of a numeric BV-BRC genome id ('562.1234' -> 562), else None."""
    return int(gid.split(".", 1)[0]) if _GID_RE.match(str(gid)) else None


# ------------------------------------------------------------------------------- windows
def window_u(seed_key, i):
    """Deterministic uniform number in [0, 1) for window i: CRC32('<seed_key>|<i>') / 2^32.
    It does not depend on L, so a genome's windows sit at the same relative position of its
    eligible sequence at every ladder length."""
    return zlib.crc32(f"{seed_key}|{i}".encode()) / 4294967296.0


def load_contigs(genome_fasta):
    """[(name, sequence)] of a FASTA, in file order (sequence upper-cased)."""
    return [(name, seq) for name, _, seq in C.read_fasta(genome_fasta)]


def sample_windows(genome_fasta, L, n, seed_key, *, contigs=None):
    """Cut up to n windows of exactly L bp from contigs at least L long.

    Placement: the eligible start positions of all contigs >= L (in file order) form one
    coordinate space of S = sum(len - L + 1) starts; window i starts at floor(u_i * S) with
    u_i = (i + window_u(seed_key, i)) / n, i.e. one window per n-th of the space (stratified,
    so windows of one genome rarely overlap) at a CRC32-seeded offset. The same seed_key gives
    the same windows on every call, and the same u_i at every L.

    Never silent about shortfalls: a genome without a contig >= L returns no windows and
    reason 'no_contig_ge_L'; windows that coincide (a tiny eligible space) are kept once and
    reason is 'duplicate_windows'.

    Returns {genome, L, n_requested, n_contigs, n_eligible_contigs, eligible_starts,
    windows: [{window, contig, start, end, bp, acgt_bp, seq}], reason}. `bp` is the realized
    length (= L); `acgt_bp` counts non-N bases. `contigs` may pass a preloaded
    [(name, seq)] list (then genome_fasta only names the genome).
    """
    if L <= 0 or n <= 0:
        raise ValueError(f"need L > 0 and n > 0 (got L={L}, n={n})")
    gid = C.fasta_stem(genome_fasta)
    if contigs is None:
        contigs = load_contigs(genome_fasta)
    elig = [(name, seq) for name, seq in contigs if len(seq) >= L]
    spans = [len(seq) - L + 1 for _, seq in elig]
    cum, tot = [], 0
    for s in spans:
        tot += s
        cum.append(tot)
    out = dict(genome=gid, L=L, n_requested=n, n_contigs=len(contigs),
               n_eligible_contigs=len(elig), eligible_starts=tot, windows=[], reason=None)
    if not elig:
        out["reason"] = "no_contig_ge_L"
        return out
    seen = set()
    for i in range(n):
        u = (i + window_u(seed_key, i)) / n
        pos = min(int(u * tot), tot - 1)
        k = bisect.bisect_right(cum, pos)
        start = pos - (cum[k - 1] if k else 0)
        name, seq = elig[k]
        if (name, start) in seen:
            continue
        seen.add((name, start))
        w = seq[start:start + L]
        out["windows"].append(dict(
            window=i, contig=name, start=start, end=start + L, bp=len(w),
            acgt_bp=w.count("A") + w.count("C") + w.count("G") + w.count("T"), seq=w))
    if len(out["windows"]) < n:
        out["reason"] = "duplicate_windows"
    return out


# ------------------------------------------------------------------------ E1: minimap2
_HDR_RE = re.compile(rb"^>([^\s]*)[^\n]*", re.M)


def _fix_headers(data, gid):
    """Return (bytes, n_records, n_renamed): records not already named '<gid>|...' become
    '<gid>|<first word>' (descriptions dropped). Never touches the source file."""
    pre = gid.encode() + b"|"
    names = _HDR_RE.findall(data)
    bad = [x for x in names if not x.startswith(pre)]
    if not bad:
        return data, len(names), 0

    def repl(m):
        x = m.group(1)
        return b">" + (x if x.startswith(pre) else pre + x)
    return _HDR_RE.sub(repl, data), len(names), len(bad)


def _strip_tags(line, drop=(b"cg:Z:", b"cs:Z:", b"MD:Z:")):
    if b"\tcg:Z:" not in line and b"\tcs:Z:" not in line and b"\tMD:Z:" not in line:
        return line
    f = line.rstrip(b"\n").split(b"\t")
    return b"\t".join(x for x in f if not x.startswith(drop)) + b"\n"


def _target_bytes(targets):
    return sum(os.path.getsize(p) for p in targets)


_SIZE_RE = re.compile(r"^(\d+(?:\.\d+)?)([KMG]?)$")


def size_bp(size):
    """A minimap2 -I size in bases, parsed as minimap2's mm_parse_num does: a number with an
    optional K / M / G suffix (1e3 / 1e6 / 1e9, any case): '4G' -> 4e9, '100k' -> 1e5."""
    m = _SIZE_RE.match(str(size).strip().upper())
    if not m:
        raise ValueError(f"not a minimap2 -I size: {size!r}")
    return float(m.group(1)) * {"": 1, "K": 1e3, "M": 1e6, "G": 1e9}[m.group(2)]


def map_fragments(query_fa, targets, out_paf_gz, *, preset="map-ont", threads=4,
                  split_index="4G", extra=PRODUCTION_MM_EXTRA, tmp_dir=None, log_path=None,
                  max_single_index_bp=4_000_000_000, minimap2=None):
    """minimap2 the fragments in `query_fa` against target genomes; write a gzipped PAF.

    targets      a list of per-genome FASTAs '<gid>.fna' (records must be '<gid>|<contig>';
                 the panel's mag_validation/contigs files already are, and any record that is
                 not is renamed on the fly), streamed to minimap2 on stdin, so no concatenation
                 is written and no panel file is modified; or a single FASTA / .mmi path used
                 as is (its records must already be '<gid>|<contig>').
    split_index  e.g. '4G': minimap2 -I <split_index> --split-prefix <tmp>, so the index is
                 built in parts of that many bases (`size_bp`: K / M / G suffixes, any case)
                 and the parts' hits are merged at the end (correct -N / -p and MAPQ across
                 parts). None: one part (-I above the target size). Either way the largest part
                 (min(part size, target bytes)) must not exceed max_single_index_bp, so neither
                 split_index=None nor a part size above it can build the 33 Gbp panel index
                 whole on FM (DESIGN 11). --split-prefix is passed in both cases, so the output
                 does not depend on the partition (module docstring).
    extra        PRODUCTION_MM_EXTRA (frozen: -c -N 50 -p 0.5) or STUDY_MM_EXTRA (permissive,
                 for self-exclusion studies; see the module docstring).

    The PAF keeps every column and tag except the CIGAR/cs/MD strings (cg:Z, cs:Z, MD:Z), which
    nothing downstream reads and which dominate the file size. It is written to a temporary
    file and renamed when minimap2 exits 0. If reading minimap2's output or writing the PAF
    fails (ENOSPC, EIO, an interrupt), minimap2 is killed (it would otherwise block forever on
    the full pipe), the temporary file and split directory are removed and the error is
    re-raised. Returns a summary dict (command, seconds, PAF lines, target records renamed,
    peak child RSS).
    """
    minimap2 = minimap2 or C.MINIMAP2
    C.check_writable(out_paf_gz)
    out_dir = os.path.dirname(os.path.abspath(out_paf_gz))
    os.makedirs(out_dir, exist_ok=True)
    streamed = not isinstance(targets, (str, os.PathLike))
    tlist = list(targets) if streamed else [os.fspath(targets)]
    if not tlist:
        raise ValueError("no targets")
    tbytes = _target_bytes(tlist)
    cmd = [minimap2, "-x", preset, *extra, "-t", str(threads)]
    part_bp = min(size_bp(split_index), tbytes) if split_index else tbytes
    if part_bp > max_single_index_bp:
        raise ValueError(
            f"an index part would hold up to {part_bp / 1e9:.3g} Gbp (split_index={split_index!r},"
            f" targets {tbytes / 1e9:.3g} Gbp) > max_single_index_bp {max_single_index_bp / 1e9:.3g}"
            " Gbp: use a smaller split_index (DESIGN 11) or raise max_single_index_bp")
    # --split-prefix always, also for a one-part index: minimap2 2.28 runs its rank filter
    # (mm_update_dp_max + mm_filter_regs) only WITHOUT --split-prefix, so a whole-index run and a
    # split run would disagree (see the module docstring); with it, results do not depend on -I.
    work = tmp_dir or os.path.join(out_dir, f".mm2split.{os.getpid()}")
    C.check_writable(os.path.join(work, "x"))
    os.makedirs(work, exist_ok=True)
    cmd += ["-I", str(split_index) if split_index else str(max(tbytes, 1_000_000)),
            "--split-prefix", os.path.join(work, "part")]
    cmd += ["-" if streamed else tlist[0], query_fa]
    C.log("run: " + " ".join(map(str, cmd)) + (f"  [stdin: {len(tlist)} target files]"
                                                if streamed else ""), "fragsearch")
    log_path = log_path or out_paf_gz + ".log"
    C.check_writable(log_path)
    tmp = f"{out_paf_gz}.tmp.{os.getpid()}"
    t0 = time.time()
    feed = {"files": 0, "records": 0, "renamed": 0, "bytes": 0, "error": None}
    n_lines = 0
    done = False
    try:
        with open(log_path, "a") as lh, gzip.open(tmp, "wb", compresslevel=3) as out:
            lh.write(f"[{C.now_ct()}] {' '.join(map(str, cmd))}\n")
            lh.flush()
            p = subprocess.Popen([str(c) for c in cmd], stdout=subprocess.PIPE, stderr=lh,
                                 stdin=subprocess.PIPE if streamed else subprocess.DEVNULL)

            def feeder():
                try:
                    for path in tlist:
                        gid = C.fasta_stem(path)
                        with (gzip.open(path, "rb") if path.endswith(".gz")
                              else open(path, "rb")) as fh:
                            data = fh.read()
                        data, nrec, nren = _fix_headers(data, gid)
                        if data and not data.endswith(b"\n"):
                            data += b"\n"
                        p.stdin.write(data)
                        feed["files"] += 1
                        feed["records"] += nrec
                        feed["renamed"] += nren
                        feed["bytes"] += len(data)
                except BrokenPipeError:
                    feed["error"] = "minimap2 closed its input early"
                except Exception as exc:               # noqa: BLE001 - reported after wait()
                    feed["error"] = f"{type(exc).__name__}: {exc}"
                    p.kill()
                finally:
                    try:
                        p.stdin.close()
                    except Exception:                  # noqa: BLE001
                        pass

            th = None
            if streamed:
                th = threading.Thread(target=feeder, daemon=True)
                th.start()
            try:
                for line in p.stdout:
                    out.write(_strip_tags(line))
                    n_lines += 1
            except BaseException:
                p.kill()                 # else minimap2 blocks forever writing to a full pipe
                raise
            finally:
                p.stdout.close()
                rc = p.wait()
                if th is not None:
                    th.join()
        if rc != 0 or feed["error"]:
            raise RuntimeError(f"minimap2 failed (exit {rc}; feeder: {feed['error']}); "
                               f"see {log_path}")
        os.replace(tmp, out_paf_gz)
        done = True
    finally:
        if not tmp_dir:
            shutil.rmtree(work, ignore_errors=True)
        if not done and os.path.exists(tmp):
            os.remove(tmp)
    summary = dict(cmd=[str(c) for c in cmd], preset=preset, extra=list(extra),
                   threads=threads, split_index=split_index, n_target_files=len(tlist),
                   target_bytes=tbytes, target_records=feed["records"] if streamed else None,
                   target_records_renamed=feed["renamed"] if streamed else None,
                   paf_lines=n_lines, seconds=round(time.time() - t0, 1),
                   peak_child_rss_gb=round(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
                                           / 1048576, 2),
                   minimap2=C.tool_version(minimap2, "--version"), out=out_paf_gz,
                   finished=C.now_ct())
    C.log(f"minimap2 done: {n_lines} PAF lines in {summary['seconds']} s "
          f"(peak child RSS {summary['peak_child_rss_gb']} GB)", "fragsearch")
    return summary


Block = collections.namedtuple(
    "Block", "target genome qs qe strand ts te matches blen mapq tp AS ms s1")


def _block(f, genome_fn):
    tags = {}
    for t in f[12:]:
        if t[2:5] in (":i:", ":A:"):
            tags[t[:2]] = t[5:]
    return Block(f[5], genome_fn(f[5]), int(f[2]), int(f[3]), f[4], int(f[7]), int(f[8]),
                 int(f[9]), int(f[10]), int(f[11]), tags.get("tp", "P"),
                 int(tags.get("AS", 0)), int(tags.get("ms", tags.get("AS", 0))),
                 int(tags.get("s1", 0)))


#: two primary alignments of one query to one genome overlapping by more than this share of the
#: longer one's query interval are impossible for one sequence (minimap2's mm_set_parent, -M 0.5,
#: makes the later one a secondary whenever the overlap exceeds 75% of the longer interval).
DUP_PRIMARY_OVERLAP = 0.9


def check_one_sequence(q, blocks, *, path="PAF"):
    """Raise ValueError when query q's blocks hold two primary (tp:A:P) alignments to the same
    genome over the same query bases (overlap > DUP_PRIMARY_OVERLAP of the longer interval).
    One sequence cannot have them (minimap2 makes the second a secondary), so either two
    sequences share the name, e.g. read mates named alike (SRA style), whose hits to a genome
    aggregate_blocks would collapse to one mate's, or the PAF joins the per-part outputs of a
    multi-part index mapped without --split-prefix (map_fragments always merges the parts).
    Two primaries to DIFFERENT genomes over the same bases are left alone: aggregation is per
    genome, so they lose nothing, and hand-made test PAFs mark every line primary. Pass only
    blocks whose PAF line carries an explicit tp tag (iter_paf does): _block reads a line
    without one as primary."""
    by_genome = collections.defaultdict(list)
    for b in blocks:
        if b.tp == "P":
            by_genome[b.genome].append((b.qs, b.qe))
    for g, prim in by_genome.items():
        prim.sort()
        for i in range(len(prim)):
            for j in range(i + 1, len(prim)):
                (s1, e1), (s2, e2) = prim[i], prim[j]
                if s2 >= e1:
                    break
                if min(e1, e2) - s2 > DUP_PRIMARY_OVERLAP * max(e1 - s1, e2 - s2, 1):
                    raise ValueError(
                        f"{path}: query {q} has two primary alignments to genome {g} over the "
                        f"same bases ({s1}-{e1}, {s2}-{e2}), which one sequence cannot have: two "
                        "sequences share this name (read mates?), or the PAF joins the outputs "
                        "of index parts mapped without --split-prefix. Give mates distinct names "
                        "('/1', '/2'), aggregate each mate and sum per pair (cluster.merge_mates "
                        "does)")


def iter_paf(path, *, genome_of=genome_of, check_contiguous=True):
    """Yield (query, qlen, [Block]) per query, in file order. minimap2 writes a query's
    alignments contiguously (also after a --split-prefix merge); with check_contiguous a query
    that reappears later raises ValueError (sort the PAF by query first).

    That check keeps every query name in memory (~100 bytes each, i.e. ~10 GB per 100M reads):
    read-scale callers pass check_contiguous=False, check the order against their own query
    index (cluster.py does), and stream this iterator + aggregate_blocks rather than call
    parse_paf, which also holds every fragment's hits.

    One query name must be one sequence: a query with two primary alignments to one genome over
    the same bases (lines with an explicit tp:A:P) raises ValueError (`check_one_sequence`; read
    mates sharing a name). Read pairs are mapped with distinct mate names ('/1', '/2'; for
    -x sr also --frag=no), aggregated per mate and summed per (pair, genome) by the caller
    (cluster.merge_mates)."""
    seen = set() if check_contiguous else None
    cur, qlen, blocks, prims = None, None, [], []
    with C.open_text(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            q = f[0]
            if q != cur:
                if cur is not None:
                    check_one_sequence(cur, prims, path=path)
                    yield cur, qlen, blocks
                if seen is not None:
                    if q in seen:
                        raise ValueError(f"{path}: query {q} is not contiguous; sort the PAF")
                    seen.add(q)
                cur, qlen, blocks, prims = q, int(f[1]), [], []
            b = _block(f, genome_of)
            blocks.append(b)
            if b.tp == "P" and "tp:A:P" in f[12:]:
                prims.append(b)
    if cur is not None:
        check_one_sequence(cur, prims, path=path)
        yield cur, qlen, blocks


def _set_parent(bl, mask_level):
    """minimap2 mm_set_parent on a list sorted best first: a hit is secondary to the first
    better primary it overlaps by more than mask_level of the shorter hit (minus the share of
    it no primary covers); otherwise it is a new primary. Returns parent indices."""
    prim, par = [], [0] * len(bl)
    for i, ri in enumerate(bl):
        si, ei = ri.qs, ri.qe
        cov = [(max(bl[j].qs, si), min(bl[j].qe, ei)) for j in prim
               if not (bl[j].qe <= si or bl[j].qs >= ei)]
        uncov = 0
        if cov:
            x = si
            for a, b in sorted(cov):
                if a > x:
                    uncov += a - x
                x = max(x, b)
            if ei > x:
                uncov += ei - x
        parent = None
        for j in prim:
            sj, ej = bl[j].qs, bl[j].qe
            if ej <= si or sj >= ei:
                continue
            mn = min(ej - sj, ei - si)
            mx = max(ej - sj, ei - si)
            ol = min(ei, ej) - max(si, sj)
            if mn > 0 and ol / mn - uncov / mx > mask_level:
                parent = j
                break
        if parent is None:
            prim.append(i)
            par[i] = i
        else:
            par[i] = parent
    return par


def _select_sub(bl, par, key, pri_ratio, best_n, min_diff):
    """minimap2 mm_select_sub: keep primaries; keep a secondary when its score >= pri_ratio x
    its parent's (or within min_diff of it), at most best_n secondaries in score order."""
    out, n2 = [], 0
    for i, r in enumerate(bl):
        p = par[i]
        if p == i:
            out.append(r)
            continue
        s, sp = getattr(r, key), getattr(bl[p], key)
        if (s >= sp * pri_ratio or s + min_diff >= sp) and n2 < best_n:
            out.append(r)
            n2 += 1
    return out


def emulate_mm_filter(blocks, *, pri_ratio=0.5, best_n=50, mask_level=0.5, min_diff=30):
    """Re-apply minimap2's primary/secondary selection to a fragment's surviving blocks, as if
    the removed (excluded) genomes had never been targets: pass 1 on chain scores (s1), the
    chaining-stage mm_set_parent + mm_select_sub; pass 2 ordered by DP score (ms), as after
    base-level alignment. With PRODUCTION_FILTER this turns a permissive (STUDY_MM_EXTRA) run
    minus the excluded genomes into the frozen-flag output against the panel minus those
    genomes (probe: 39/39 fragments identical). Strand-retained secondaries and MAPQ are not
    modelled (neither is used downstream)."""
    bl = sorted(blocks, key=lambda b: (-b.s1, -b.ms, b.qs, b.target, b.ts))
    bl = _select_sub(bl, _set_parent(bl, mask_level), "s1", pri_ratio, best_n, min_diff)
    bl.sort(key=lambda b: (-b.ms, -b.s1, b.qs, b.target, b.ts))
    return _select_sub(bl, _set_parent(bl, mask_level), "s1", pri_ratio, best_n, min_diff)


def _union_len(ivs):
    tot, cs, ce = 0, None, None
    for s, e in sorted(ivs):
        if ce is None or s > ce:
            if ce is not None:
                tot += ce - cs
            cs, ce = s, e
        else:
            ce = max(ce, e)
    return tot + (ce - cs if ce is not None else 0)


def aligned_columns(b):
    """Aligned base pairs of a block (the CIGAR's M/=/X columns, gaps excluded): PAF column 11
    (the block length) counts M + I + D columns, the query span M + I and the target span M + D,
    so M = qspan + tspan - blen (exact with -c; clamped to [0, the shorter span])."""
    qsp, tsp = b.qe - b.qs, b.te - b.ts
    return max(0, min(qsp, tsp, qsp + tsp - b.blen))


def aggregate_blocks(blocks, *, max_overlap=0.10):
    """{genome: hit} from one fragment's alignment blocks (one query = one sequence: see
    iter_paf for read mates).

    What the code does, per genome (the blocks whose target maps to that genome):
      order        blocks sorted by (-AS, -matches, qs, qe, target, ts): best first, with a
                   deterministic order among ties.
      keep/drop    a block is dropped when the SUM of its overlaps with each kept block's query
                   interval (pairwise, one term per kept block) exceeds max_overlap x its own
                   query span (span = max(1, qe - qs)); otherwise it is kept and its interval
                   joins the kept list. A dropped block is another copy of the same fragment
                   region (a paralog, a repeat, a second operon); the tolerance keeps the few
                   overlapping bases of split alignments. Kept blocks can therefore overlap
                   each other by up to max_overlap of their span, and a base covered by two
                   kept blocks counts twice in a later block's sum, so a block can be dropped at
                   a smaller union overlap than max_overlap.
      matches      sum of PAF column 10 over the kept blocks, unclipped (the overlapping bases
                   of kept blocks are counted once per block).
      identity     sum matches / sum aligned columns over the kept blocks (`aligned_columns`:
                   M columns = qspan + tspan - blen, gaps excluded as in ANI, so it compares
                   with the ANI tiers of FRAGMENT_KNOBS and with E2); 0.0 without aligned
                   columns. Neither sum is clipped, so the <= max_overlap overlaps of kept
                   blocks are counted in both and identity stays a ratio of like quantities.
                   PAF column 10 / column 11 would count every inserted or deleted base as a
                   difference: a 50-kb pilot window whose alignment to a 94.8%-ANI relative
                   bridges 13 kb of indels scored 0.69 that way and 0.94 this way (2026-12-03).
      aligned_len  min(union of the kept blocks' query intervals, sum of their aligned
                   columns): the union caps the double-counted overlaps, and query bases
                   inside an alignment but inserted relative to the reference are not aligned
                   (coverage = aligned_len / fragment length, <= 1).
      score        sum of AS over the kept blocks (unclipped, like matches); n_blocks = the
                   number of kept blocks. Chain scores (s1) are not carried.
    contig_audit.parse_paf (steps 2-3) aggregates differently: it orders blocks by matches only
    (PAF order among ties); it measures a block's overlap against the merged union of the kept
    blocks (each base once); a kept block contributes to 'matches' only its matches on the part
    not yet covered (mt * uncovered // span), so its matches never exceed the query length,
    while its identity is sum of unclipped matches / sum of block lengths (PAF columns 10/11:
    gaps count as differences); aln_bp is the union of the query intervals of ALL blocks,
    dropped ones included; it carries no score. The two are not interchangeable: identities
    here are gap-excluded and aligned lengths count kept blocks only."""
    by_g = collections.defaultdict(list)
    for b in blocks:
        by_g[b.genome].append(b)
    hits = {}
    for g, bl in by_g.items():
        kept, ivs = [], []
        for b in sorted(bl, key=lambda b: (-b.AS, -b.matches, b.qs, b.qe, b.target, b.ts)):
            span = max(1, b.qe - b.qs)
            ov = sum(max(0, min(b.qe, e) - max(b.qs, s)) for s, e in ivs)
            if ov > max_overlap * span:
                continue
            kept.append(b)
            ivs.append((b.qs, b.qe))
        m = sum(b.matches for b in kept)
        cols = sum(aligned_columns(b) for b in kept)
        # (chain scores s1 are not carried: they shift by a few points with the index's
        # minimizer statistics, while the alignments themselves do not)
        hits[g] = dict(aligned_len=min(_union_len(ivs), cols), identity=(m / cols) if cols else 0.0,
                       score=sum(b.AS for b in kept), matches=m, n_blocks=len(kept))
    return hits


def parse_paf(path, *, genome_of=genome_of, exclude=None, emulate=None, max_overlap=0.10):
    """{fragment: {'length', 'hits': {genome: hit}, 'n_blocks', 'n_secondary',
    'n_excluded_blocks'}} from a minimap2 PAF.

    exclude   None, a set of genome ids, or a callable fragment -> set of genome ids; their
              blocks are dropped before anything else (self-exclusion).
    emulate   None or a dict of emulate_mm_filter arguments (e.g. PRODUCTION_FILTER), applied
              after exclusion (needed when the PAF came from STUDY_MM_EXTRA).
    A fragment with no PAF row is absent: callers must treat a missing fragment as no hit.
    Holds every fragment in memory: for contigs and windows, not reads (see iter_paf)."""
    out = {}
    for q, qlen, blocks in iter_paf(path, genome_of=genome_of):
        ex = exclude(q) if callable(exclude) else exclude
        survivors = [b for b in blocks if b.genome not in ex] if ex else list(blocks)
        kept = emulate_mm_filter(survivors, **emulate) if emulate else survivors
        out[q] = dict(length=qlen, hits=aggregate_blocks(kept, max_overlap=max_overlap),
                      n_blocks=len(blocks), n_secondary=sum(1 for b in blocks if b.tp == "S"),
                      n_excluded_blocks=len(blocks) - len(survivors))
    return out


# ----------------------------------------------------------------------------- E2: skani
def search_skani(query_fa, out_tsv_gz, *, db=PANEL_SKANI_DB, threads=4, min_af=0, extra=(),
                 log_path=None, skani=None):
    """skani search of every record of `query_fa` (one query per record: --qi, keyed by
    Query_name with --short-header) against a sketch DB; writes the raw TSV gzipped. Use it
    for fragments >= E2_MIN_LEN: below SKANI_FLOOR_BP skani reports nothing at all. Searched
    with -n unlimited and --min-af min_af (0: every pair passing skani's ~80% ANI screen).
    Returns a summary dict."""
    skani = skani or C.SKANI
    C.check_writable(out_tsv_gz)
    os.makedirs(os.path.dirname(os.path.abspath(out_tsv_gz)), exist_ok=True)
    raw = f"{out_tsv_gz}.raw.{os.getpid()}"
    log_path = log_path or out_tsv_gz + ".log"
    cmd = [skani, "search", "-d", db, "--qi", "--short-header", "-q", query_fa, "-o", raw,
           "-t", str(threads), "--min-af", str(min_af), *extra]
    t0 = time.time()
    C.run(cmd, log_path=log_path)
    n = 0
    tmp = f"{out_tsv_gz}.tmp.{os.getpid()}"
    with open(raw, "rb") as r, gzip.open(tmp, "wb", compresslevel=3) as w:
        for line in r:
            w.write(line)
            n += 1
    os.remove(raw)
    os.replace(tmp, out_tsv_gz)
    summary = dict(cmd=[str(c) for c in cmd], seconds=round(time.time() - t0, 1),
                   rows=max(0, n - 1), skani=C.tool_version(skani, "--version"),
                   peak_child_rss_gb=round(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
                                           / 1048576, 2), finished=C.now_ct())
    C.log(f"skani search done: {summary['rows']} rows in {summary['seconds']} s", "fragsearch")
    return summary


def ref_genome_of(ref_file):
    """Ref_file of a BV-BRC sketch DB (…/<gid>.fna) -> gid (the file stem)."""
    return C.fasta_stem(ref_file)


def parse_skani(path, lengths, *, genome_of=ref_genome_of, exclude=None):
    """{fragment: {'length', 'hits': {genome: hit}}} from a skani search TSV (--qi): one hit
    per (Query_name, reference), identity = ANI/100, aligned_len = round(AF_query/100 * L),
    score = matches = identity * aligned_len (skani gives no alignment score), n_blocks None.
    `lengths` maps fragment -> L (skani does not report query length). `exclude` as in
    parse_paf. Fragments without a row are absent (no hit)."""
    import csv
    out = {}
    with C.open_text(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            q = row["Query_name"].split()[0]
            g = genome_of(row["Ref_file"])
            ex = exclude(q) if callable(exclude) else exclude
            if ex and g in ex:
                continue
            L = lengths[q]
            ani = float(row["ANI"])
            afq = float(row["Align_fraction_query"])
            ident = ani / 100.0
            aln = int(round(afq / 100.0 * L))
            rec = out.setdefault(q, dict(length=L, hits={}))
            prev = rec["hits"].get(g)
            if prev is None or (ident * aln) > prev["score"]:
                rec["hits"][g] = dict(aligned_len=aln, identity=ident, score=ident * aln,
                                      matches=ident * aln, n_blocks=None, ani=ani,
                                      af_query=afq, af_ref=float(row["Align_fraction_ref"]))
    return out


# --------------------------------------------------------------------------- selection
def best_identity(hits_or_record, cov_min, length=None):
    """Highest identity among hits with coverage (aligned_len / length) >= cov_min, else None
    (the AF-aware best hit of score_mag.build_record, with coverage as the gate)."""
    if isinstance(hits_or_record, dict) and "top20" in hits_or_record:
        L = hits_or_record["asv_len"]
        it = [(h["identity"], h["aligned_len"]) for h in hits_or_record["top20"]]
    else:
        L = length
        it = [(h["identity"], h["aligned_len"]) for h in hits_or_record.values()]
    ok = [i for i, a in it if round(min(a / L, 1.0), 4) >= cov_min] if L else []
    return max(ok) if ok else None


def to_record(fragment_id, length, genome_hits, lineage_fn, *, cov_min=FRAGMENT_KNOBS["cov_min"]):
    """A select_references-compatible record for one fragment.

    genome_hits  {genome: hit} (aggregate_blocks / parse_paf / parse_skani shape), already
                 self-excluded when the caller needs that.
    lineage_fn   genome id -> {'Family', 'Genus', 'Species', ...} (None values allowed) or None.

    top20 holds every hit (not just 20), sorted by score then identity, with rank 1..n,
    identity rounded to 4 decimals, align_score = score, aligned_len, edlib_identity None (the
    SW/edlib agreement gate passes), taxon_id from the genome id, organism = species, genus or
    genome id. best_identity = highest identity among hits with coverage >= cov_min (None if
    none: the selector then abstains); select_fragment recomputes it for other cov_min."""
    rows = sorted(genome_hits.items(),
                  key=lambda kv: (-kv[1]["score"], -kv[1]["identity"], str(kv[0])))
    top = []
    for i, (g, h) in enumerate(rows, 1):
        lin = (lineage_fn(g) if lineage_fn else None) or {}
        top.append(dict(
            rank=i, genome_id=g, taxon_id=taxon_of(g),
            organism=lin.get("Species") or lin.get("Genus") or g,
            identity=round(float(h["identity"]), 4), align_score=h["score"],
            aligned_len=int(h["aligned_len"]), edlib_identity=None, edlib_distance=None,
            n_matches=h.get("matches"), n_blocks=h.get("n_blocks"),
            lineage={k: lin.get(k) for k in LINEAGE_KEYS}))
    rec = dict(asv_len=int(length), best_identity=None, midas_taxonomy=None, rel_ab=None,
               fragment=fragment_id, n_hits=len(top), top20=top)
    rec["best_identity"] = best_identity(rec, cov_min)
    return rec


def score_tie_set(record, cov_min):
    """The hits of a to_record record that tie on the best alignment score among the hits
    covering >= cov_min of the fragment (coverage rounded to 4 decimals as select_references
    does; scores compared at 6 decimals), in record order; [] when no hit covers cov_min."""
    L = record["asv_len"]
    cover = [h for h in record["top20"]
             if L and round(min(h["aligned_len"] / L, 1.0), 4) >= cov_min]
    if not cover:
        return []
    best = max(round(float(h["align_score"]), 6) for h in cover)
    return [h for h in cover if round(float(h["align_score"]), 6) == best]


def select_fragment(record, knobs=FRAGMENT_KNOBS):
    """select_representatives on a to_record record with fragment knobs (they override
    select_references.DEFAULT_KNOBS; pass FRAGMENT_KNOBS or a dict built from it).

    knobs['tie_on'] (default 'identity' when absent, i.e. plain select_references):
      'score'     the record is first reduced to `score_tie_set` (the best-score hits covering
                  >= cov_min), all of which are unioned (select_all_window is set to 1.0 so
                  that no identity band drops a tied hit; the family floor and species dedup
                  still apply);
      'identity'  select_references' identity-tie union over the whole record.
    best_identity (which sets the tier) is recomputed over the hits that remain, with the
    coverage gate of knobs['cov_min'], so a cov_min or tie-rule sweep over stored records is
    exact. The stored record is not modified. The result carries 'tie_on' and 'n_tied' (the
    size of the score tie set; None for 'identity')."""
    k = dict(knobs)
    tie = k.pop("tie_on", "identity")
    if tie not in TIE_RULES:
        raise ValueError(f"tie_on must be one of {TIE_RULES}, not {tie!r}")
    cov_min = k.get("cov_min", SR.DEFAULT_KNOBS["cov_min"])
    rec = dict(record)
    n_tied = None
    if tie == "score":
        rec["top20"] = score_tie_set(record, cov_min)
        n_tied = len(rec["top20"])
        k["select_all_window"] = 1.0
    rec["best_identity"] = best_identity(rec, cov_min)
    sel = SR.select_representatives(rec, knobs=k)
    sel["tie_on"], sel["n_tied"] = tie, n_tied
    return sel


def selected_gids(selection):
    """Ordered, de-duplicated genome ids of a selection record (anchor first)."""
    seen, out = set(), []
    for s in selection.get("selected") or []:
        g = str(s.get("genome_id"))
        if g not in seen:
            seen.add(g)
            out.append(g)
    return out
