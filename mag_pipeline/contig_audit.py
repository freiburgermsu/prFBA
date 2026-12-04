"""mag_pipeline.contig_audit: steps 2-3, per-contig evidence and contamination decisions
(DESIGN.md section 4).

For the MAGs audited in iteration k:
  * panel   : own references (every built MAG's selection) + competitors (each audited MAG's
              best hit per other GTDB genus and the best same-genus other-species hit, from all
              its skani hits, AF_query >= 1%) + every other MAG's own references;
  * align   : each MAG's contigs against its own references alone (own evidence, so a better
              competitor never suppresses the own alignment), and all audited contigs against
              the whole panel (competitor evidence), minimap2 -c -x asm20;
  * evidence: own / competitor placement, composition (GC, tetranucleotide CLR), coverage
              (per-library depth tables), GUNC per-contig taxonomy when present;
  * decide  : a rule (RULES) over the evidence rows, then the per-MAG cap and guards.

Rules are pure functions of the evidence table plus a parameter JSON, so validation can replay
any rule on a stored contig_evidence.tsv without realigning (replay(); CLI `replay --param /
--params-json`, decision parameters only: EVIDENCE_ONLY_PARAMS shape the evidence itself).
audit.json records the effective parameters, code provenance and stamps of the inputs the audit
read, including whether each PAF it parsed was reused from an earlier run.
"""
from __future__ import annotations

import collections
import gzip
import json
import math
import os
import shlex
import statistics

import numpy as np

from . import common as C
from . import refs as R
from . import runs as RU

import mag_skani_hits as MSH            # noqa: E402

EVIDENCE_COLUMNS = (
    "iteration", "mag", "contig", "length", "mag_status", "anchor_gid", "anchor_genus",
    "own_gid", "own_aln_frac", "own_identity", "own_matches",
    "comp_gid", "comp_role", "comp_owner", "comp_shared_rank", "comp_aln_frac",
    "comp_identity", "comp_matches",
    "delta_identity", "delta_matches_frac",
    "gc", "gc_z", "tnf_dist", "tnf_z",
    "cov_own", "cov_logratio", "cov_z", "cov_profile_z",
    "gunc_level", "gunc_mag_pass", "gunc_n_genes", "gunc_contig_clade", "gunc_mag_clade",
    "gunc_clade_source", "gunc_frac_mag_clade", "gunc_frac_contig_clade",
    "evidence", "decision", "rule", "reason",
)
MAG_SUMMARY_COLUMNS = (
    "iteration", "mag", "mag_status", "n_contigs", "bp", "own_explained_frac",
    "median_own_identity", "n_flagged", "bp_flagged", "n_removed", "bp_removed",
    "frac_bp_removed", "guard", "status",
)
PANEL_COLUMNS = ("gid", "role", "owner_mags", "gtdb_accession", "gtdb_lineage", "bp",
                 "n_contigs")

DEFAULT_PARAMS = {
    # panel
    "comp_genera": 8, "comp_af_min": 1.0,
    # alignment
    "preset": "asm20", "mm_args": ["--secondary=yes", "-N", "50", "-p", "0.5"],
    # evidence thresholds (DESIGN 4.4; starting values until the planted benchmark freezes them)
    "min_len": 1000,                 # below: KEEP_SHORT
    "min_len_comp_cov": 2500,        # composition/coverage evidence only at or above this
    "own_aligned": 0.10,             # own_aln_frac at or above = the contig aligns to its own ref
    "keep_own_frac": 0.50, "keep_own_id_slack": 0.01,
    "comp_frac": 0.30, "delta_id": 0.03, "delta_matches": 0.10,
    "noown_median_slack": 0.02,      # no-own branch: comp_identity >= median own identity - this
    "abstained_comp_id": 0.95, "abstained_comp_frac": 0.50,
    "tax_min_genes": 3, "tax_alt_min_frac": 0.5, "tax_max_frac": 1.0 / 3.0,
    "tnf_z": 3.0, "cov_z": 3.0, "cov_profile_z": 3.0, "informative_depth": 1.0,
    "literal_own_frac": 0.10,
    # caps and guards (DESIGN 4.5)
    "cap_frac": 0.25, "guard_frac": 0.50, "floor_bp": 100_000,
    "minority_explained": 0.50,
}
DEFAULT_RULE = "competitive"       # provisional until the planted benchmark (DESIGN section 6)
# evidence/decision code version: bump when the same inputs give other evidence or decisions;
# refine reuses a stored audit only when it matches (2026-12-03: rank 'none', parse_paf block
# rule, prefix cap, 6-decimal decisions, tax/comp_cov channels, one-sided tnf_z)
AUDIT_VERSION = "2026-12-03"
NOT_OUTSIDE_FAMILY = ("species", "genus", "family")
NO_SHARED_RANK = "none"            # comp_shared_rank when both lineages are known but share no rank
CAP_EXEMPT = "cap exemption"       # reason prefix: the first removal of a MAG, larger than the cap
DEPTH_SUFFIX = ".d1000.txt"        # per-library depth tables <lib>.d1000.txt (contigs >= 1 kb)
STAMP_SHA_MAX = 256 * 1024 * 1024  # audit inputs above this many bytes are stamped by size + mtime
# Parameters that shape the evidence itself (the panel: comp_genera, comp_af_min; the alignment:
# preset, mm_args; the coverage profile: informative_depth). No rule reads them, so a replay of a
# stored table cannot apply them. min_len_comp_cov, own_aligned and tax_min_genes act on both
# sides: a replay applies only their decision side.
EVIDENCE_ONLY_PARAMS = ("comp_af_min", "comp_genera", "informative_depth", "mm_args", "preset")


# ------------------------------------------------------------------------- lineages
def _lineage_index(mapped):
    """{gid: {'accession', 'ranks', 'lineage'}} over every hit of every MAG."""
    idx = {}
    for rec in mapped.values():
        for h in rec.get("top20") or []:
            g = str(h["genome_id"])
            if g not in idx and h.get("lineage_gtdb"):
                idx[g] = {"accession": h.get("gtdb_accession"),
                          "lineage": h["lineage_gtdb"],
                          "ranks": dict(MSH.split_lineage(h["lineage_gtdb"]))}
    return idx


def _rank(lin_idx, gid, rank):
    return ((lin_idx.get(str(gid)) or {}).get("ranks") or {}).get(rank) or None


def comp_shared_rank(lin_comp, lin_anchor):
    """The deepest GTDB rank two lineages share ('species' ... 'domain'); NO_SHARED_RANK when
    both lineages are known (domain given) but share no rank, e.g. an archaeal competitor of a
    bacterial anchor; None when either lineage is unknown."""
    if not ((lin_comp or {}).get("domain") and (lin_anchor or {}).get("domain")):
        return None
    return R.shared_rank(lin_comp, lin_anchor) or NO_SHARED_RANK


# ----------------------------------------------------------------------------- panel
def build_panel(mags, selection, mapped, lin_idx, params):
    """-> (panel {gid: {'roles': {mag: role}}}, own {mag: [gid]}, comp_sets {mag: [gid]}).
    Roles: 'own' for the MAG that selected it; for an audited MAG, 'hitlist' (chosen from its
    own skani hits) or 'other_mag_ref' (another MAG's own reference). A panel genome with no
    role for a MAG is 'panel' in that MAG's evidence (it entered through another MAG)."""
    own = {m: [str(s["genome_id"]) for s in rec.get("selected", [])]
           for m, rec in selection.items()}
    panel = collections.defaultdict(lambda: {"roles": {}})
    for m, gids in own.items():
        for g in gids:
            panel[g]["roles"][m] = "own"
    comp_sets = {}
    for m in mags:
        anchor = own[m][0] if own.get(m) else None
        a_genus, a_species = _rank(lin_idx, anchor, "genus"), _rank(lin_idx, anchor, "species")
        chosen, genera, same_genus_done = [], set(), False
        hits = sorted(mapped[m].get("top20") or [], key=lambda h: -h["identity"])
        for h in hits:
            g = str(h["genome_id"])
            if g in own.get(m, []) or (h.get("af_query") or 0) < params["comp_af_min"]:
                continue
            genus, species = _rank(lin_idx, g, "genus"), _rank(lin_idx, g, "species")
            if anchor and genus and genus == a_genus:
                if not same_genus_done and species and species != a_species:
                    chosen.append(g)
                    same_genus_done = True
                continue
            key = genus or f"gid:{g}"
            if key in genera or len(genera) >= params["comp_genera"]:
                continue
            genera.add(key)
            chosen.append(g)
        others = sorted({g for o, gids in own.items() if o != m for g in gids} - set(own.get(m, [])))
        comp_sets[m] = sorted(set(chosen) | set(others))
        for g in chosen:
            panel[g]["roles"].setdefault(m, "hitlist")
        for g in others:
            panel[g]["roles"].setdefault(m, "other_mag_ref")
    return dict(panel), own, comp_sets


# ------------------------------------------------------------------------------ PAF
def _open_paf(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def _union_bp(ivs):
    """Total length of the union of half-open intervals."""
    tot, cs, ce = 0, None, None
    for s, e in sorted(ivs):
        if ce is None or s > ce:
            if ce is not None:
                tot += ce - cs
            cs, ce = s, e
        else:
            ce = max(ce, e)
    return tot + (ce - cs if ce is not None else 0)


def _overlap_bp(merged, qs, qe):
    """Overlap of [qs, qe) with a list of disjoint intervals."""
    return sum(max(0, min(qe, e) - max(qs, s)) for s, e in merged)


def _insert_merged(merged, qs, qe):
    """Disjoint, sorted intervals of merged plus [qs, qe)."""
    out = []
    for s, e in sorted(merged + [(qs, qe)]):
        if out and s <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def parse_paf(path, *, genome_of=lambda t: t.split(C.SEP, 1)[0], max_overlap=0.10):
    """{query: {genome: {'aln_bp', 'aln_frac', 'identity', 'matches', 'n_blocks'}}} per
    (query, genome) (DESIGN 4.2):
      aln_bp    the union of the query intervals of all blocks (aln_frac = aln_bp / query length);
      matches   blocks taken best first (by matches); a block overlapping the union of the blocks
                already kept by more than max_overlap of its length is dropped, and a kept block
                counts only its matches on the part not yet covered (mt * uncovered // span),
                so matches never exceed the query length;
      identity  sum matches / sum block lengths (PAF columns 10/11) of the kept blocks;
      n_blocks  the number of kept blocks.
    2026-12-03: aln_bp was the union of the kept blocks only, overlap was a sum of pairwise
    overlaps (double-counting where kept blocks overlap) and kept blocks counted all their
    matches."""
    blocks = collections.defaultdict(list)
    qlen = {}
    with _open_paf(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            q, ql, qs, qe = f[0], int(f[1]), int(f[2]), int(f[3])
            g = genome_of(f[5])
            blocks[(q, g)].append((int(f[9]), int(f[10]), qs, qe))
            qlen[q] = ql
    out = collections.defaultdict(dict)
    for (q, g), bl in blocks.items():
        merged, mts, bls, mclip, n = [], 0, 0, 0, 0
        for mt, bl_len, qs, qe in sorted(bl, key=lambda b: -b[0]):
            span = max(1, qe - qs)
            ov = _overlap_bp(merged, qs, qe)
            if ov > max_overlap * span:
                continue
            mts, bls, n = mts + mt, bls + bl_len, n + 1
            mclip += mt * (span - ov) // span
            merged = _insert_merged(merged, qs, qe)
        union = _union_bp([(b[2], b[3]) for b in bl])
        out[q][g] = {"aln_bp": union, "aln_frac": union / qlen[q] if qlen[q] else 0.0,
                     "identity": mts / bls if bls else 0.0, "matches": mclip, "n_blocks": n}
    return out


def _reusable_paf(out_paf_gz, key):
    """True when _minimap2 reuses out_paf_gz instead of realigning: the PAF exists with a
    '<paf>.key.json' equal to `key`. The key names the targets by gid, the query by sha256 and
    the minimap2 settings, not the reference DNA, so audit_iteration records every reuse
    (audit.json input_stamps.alignments)."""
    kpath = f"{out_paf_gz}.key.json"
    return (key is not None and os.path.exists(out_paf_gz) and os.path.exists(kpath)
            and C.read_json(kpath) == key)


def _minimap2(target, query, out_paf_gz, params, threads, key=None):
    """minimap2 -> gzipped PAF. With `key` (a JSON-able description of the inputs), an
    existing PAF whose '<paf>.key.json' equals it is reused instead of realigning."""
    C.check_writable(out_paf_gz)
    kpath = f"{out_paf_gz}.key.json"
    if _reusable_paf(out_paf_gz, key):
        C.log(f"reusing {out_paf_gz}", "audit")
        return out_paf_gz
    tmp = f"{out_paf_gz}.tmp.{os.getpid()}"
    cmd = [C.MINIMAP2, "-c", "-x", params["preset"], *params["mm_args"], "-t", str(threads),
           target, query]
    C.log("run: " + " ".join(cmd), "audit")
    import subprocess
    with gzip.open(tmp, "wb", compresslevel=3) as out:
        p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        for chunk in iter(lambda: p.stdout.read(1 << 20), b""):
            out.write(chunk)
        if p.wait() != 0:
            raise RuntimeError(f"minimap2 failed ({p.returncode}) on {query} vs {target}")
    os.replace(tmp, out_paf_gz)
    if key is not None:
        C.write_json(kpath, key)
    return out_paf_gz


def _concat(paths, out):
    C.check_writable(out)
    tmp = f"{out}.tmp.{os.getpid()}"
    with open(tmp, "wb") as w:
        for p in paths:
            with open(p, "rb") as r:
                for chunk in iter(lambda: r.read(1 << 20), b""):
                    w.write(chunk)
    os.replace(tmp, out)
    return out


# ------------------------------------------------------------------------ composition
_LUT = np.full(256, 4, dtype=np.int64)
for _i, _b in enumerate(b"ACGT"):
    _LUT[_b] = _i


def _canon_map():
    rc = {0: 3, 1: 2, 2: 1, 3: 0}
    idx, canon = {}, np.zeros(256, dtype=np.int64)
    for k in range(256):
        d = [(k >> s) & 3 for s in (6, 4, 2, 0)]
        r = [rc[x] for x in reversed(d)]
        kr = r[0] * 64 + r[1] * 16 + r[2] * 4 + r[3]
        c = min(k, kr)
        canon[k] = idx.setdefault(c, len(idx))
    return canon, len(idx)


_CANON, _NCANON = _canon_map()      # 136 canonical tetranucleotides


def tnf_clr(seq):
    """Centered log-ratio of canonical tetranucleotide frequencies (pseudocount 1)."""
    a = _LUT[np.frombuffer(seq.encode(), dtype=np.uint8)]
    if len(a) < 4:
        return np.zeros(_NCANON)
    k = a[:-3] * 64 + a[1:-2] * 16 + a[2:-1] * 4 + a[3:]
    ok = (a[:-3] < 4) & (a[1:-2] < 4) & (a[2:-1] < 4) & (a[3:] < 4)
    cnt = np.bincount(_CANON[k[ok]], minlength=_NCANON).astype(float) + 1.0
    lf = np.log(cnt / cnt.sum())
    return lf - lf.mean()


def gc_frac(seq):
    a = np.frombuffer(seq.encode(), dtype=np.uint8)
    at = np.count_nonzero((a == 65) | (a == 84))
    gc = np.count_nonzero((a == 67) | (a == 71))
    return gc / (at + gc) if at + gc else float("nan")


def robust_z(values, x):
    vals = [v for v in values if v == v]
    if len(vals) < 3:
        return None
    med = statistics.median(vals)
    mad = statistics.median(abs(v - med) for v in vals) * 1.4826
    if mad <= 1e-12:
        return 0.0 if abs(x - med) <= 1e-12 else math.copysign(99.0, x - med)
    return (x - med) / mad


# --------------------------------------------------------------------------- coverage
def depth_files(depth_dir):
    """The per-library depth tables load_depth reads, sorted: <depth_dir>/<lib>.d1000.txt."""
    if not depth_dir or not os.path.isdir(depth_dir):
        return []
    return [os.path.join(depth_dir, f) for f in sorted(os.listdir(depth_dir))
            if f.endswith(DEPTH_SUFFIX)]


def load_depth(depth_dir):
    """({original contig: {library: mean depth}}, [library]) from the <lib>.d1000.txt files
    (contigs >= 1 kb); ({}, []) without tables."""
    out = collections.defaultdict(dict)
    libs = []
    for path in depth_files(depth_dir):
        lib = os.path.basename(path)[:-len(DEPTH_SUFFIX)]
        libs.append(lib)
        col = f"{lib}.bam"
        for row in C.read_tsv(path):
            if col in row:
                out[row["contigName"]][lib] = float(row[col])
    return dict(out), libs


# ------------------------------------------------------------------------------ GUNC
def load_gunc_contigs(gunc_dir):
    """{original contig: {'level', 'n_genes', 'clade', 'mag_clade', 'frac_mag_clade'}} from
    GUNC's --contig_taxonomy_output, when present. Returns {} if the output is absent."""
    try:
        from . import qc as Q      # the parser lives with the QC wrappers (one owner of GUNC I/O)
    except ImportError:
        return {}
    return Q.gunc_contig_taxonomy(gunc_dir) if hasattr(Q, "gunc_contig_taxonomy") else {}


def load_gunc_mags(gunc_dir):
    """{mag: {pass, css, contamination_portion, rrs, level}} from GUNC's maxCSS table."""
    try:
        from . import qc as Q
    except ImportError:
        return {}
    return Q.parse_gunc(gunc_dir) if hasattr(Q, "parse_gunc") else {}


def gunc_files(gunc_dir):
    """The GUNC files the two loaders above read through qc (the maxCSS table and the per-contig
    assignment files), sorted; [] when qc or the output is absent. For audit.json's stamps."""
    try:
        from . import qc as Q
    except ImportError:
        return []
    files = []
    if hasattr(Q, "_gunc_table"):
        files += [f for f in [Q._gunc_table(gunc_dir)] if f]
    if hasattr(Q, "_contig_files"):
        files += Q._contig_files(gunc_dir)
    return sorted(set(files))


# ------------------------------------------------------------------------ provenance
def input_stamp(path):
    """Stamp of one input the audit reads (DESIGN 2): common.file_stamp (path, sha256, size,
    mtime_ns) up to STAMP_SHA_MAX bytes, only path, size and mtime_ns above it (a large
    reference genome is never hashed); None when the file is missing."""
    if not path or not os.path.isfile(path):
        return None
    st = os.stat(path)
    if st.st_size > STAMP_SHA_MAX:
        return {"path": os.path.abspath(path), "size": st.st_size, "mtime_ns": st.st_mtime_ns}
    return C.file_stamp(path)


def _bool(v):
    if v in (True, 1, "1", "True", "true"):
        return True
    if v in (False, 0, "0", "False", "false"):
        return False
    return None


# ------------------------------------------------------------------------------ rules
def _f(r, k):
    """A numeric field as a float rounded to the 6 decimals contig_evidence.tsv stores
    (common._cell), so a decision made on in-memory rows equals the one replay() makes on the
    stored table."""
    v = r.get(k)
    if v in (None, ""):
        return None
    return round(float(v), 6)


def _tax_signal(r, p):
    """GUNC taxonomy channel (contig level): enough genes, few in the MAG's clade, and a
    coherent alternative clade holding >= tax_alt_min_frac of them."""
    n_genes, frac = _f(r, "gunc_n_genes"), _f(r, "gunc_frac_mag_clade")
    alt = _f(r, "gunc_frac_contig_clade")
    return (n_genes is not None and frac is not None and alt is not None
            and n_genes >= p["tax_min_genes"] and frac <= p["tax_max_frac"]
            and alt >= p["tax_alt_min_frac"]
            and r.get("gunc_contig_clade") != r.get("gunc_mag_clade"))


def _comp_cov_signal(r, p):
    """Composition + coverage channel: a tetranucleotide outlier that is also a coverage (or
    coverage-profile) outlier, on contigs long enough for composition. tnf_z is the robust z of
    the contig's distance to the MAG's TNF centroid, so only a large positive z (far from the
    centroid) is evidence (one-sided since 2026-12-03; no pilot row had tnf_z <= -3)."""
    L = _f(r, "length")
    tz, cz, pz = _f(r, "tnf_z"), _f(r, "cov_z"), _f(r, "cov_profile_z")
    return (L is not None and L >= p["min_len_comp_cov"] and tz is not None
            and tz >= p["tnf_z"]
            and ((cz is not None and abs(cz) >= p["cov_z"])
                 or (pz is not None and pz >= p["cov_profile_z"])))


def evidence_channels(r, p):
    """DESIGN 4.3 'evidence': the channels whose contig-level signal fired (the rules add
    their MAG-level conditions)."""
    ch = []
    if (_f(r, "own_aln_frac") or 0.0) >= p["own_aligned"]:
        ch.append("own")
    if (_f(r, "comp_aln_frac") or 0.0) >= p["comp_frac"]:
        ch.append("comp")
    if _tax_signal(r, p):
        ch.append("tax")
    if _comp_cov_signal(r, p):
        ch.append("comp_cov")
    return ch


def _decide_competitive(r, p, ctx):
    L = _f(r, "length")
    if L < p["min_len"]:
        return "KEEP_SHORT", f"length {L:.0f} < {p['min_len']}"
    comp_frac, comp_id = _f(r, "comp_aln_frac") or 0.0, _f(r, "comp_identity") or 0.0
    if r["mag_status"] != "built":
        if comp_id >= p["abstained_comp_id"] and comp_frac >= p["abstained_comp_frac"]:
            return "REMOVE_COMPETITOR", (f"no own reference; {r['comp_gid']} at "
                                         f"{comp_id:.3f} over {comp_frac:.2f}")
        return "KEEP_NO_EVIDENCE", "no own reference and no species-level placement elsewhere"
    own_frac, own_id = _f(r, "own_aln_frac") or 0.0, _f(r, "own_identity") or 0.0
    if own_frac >= p["keep_own_frac"] and own_id >= comp_id - p["keep_own_id_slack"]:
        return "KEEP_OWN", f"own {own_frac:.2f} at {own_id:.3f} >= competitor {comp_id:.3f}"
    if comp_frac < p["comp_frac"]:
        return ("KEEP_OWN" if own_frac >= p["own_aligned"] else "KEEP_NO_EVIDENCE",
                f"competitor covers {comp_frac:.2f} < {p['comp_frac']}")
    rank = r.get("comp_shared_rank") or ""
    if rank == "species":
        return "KEEP_AMBIGUOUS", (f"competitor {r['comp_gid']} is the anchor's species "
                                  f"(strain-level difference, not contamination)")
    if own_frac >= p["own_aligned"]:
        di, dm = _f(r, "delta_identity"), _f(r, "delta_matches_frac")
        if di >= p["delta_id"] and dm >= p["delta_matches"]:
            return "REMOVE_COMPETITOR", (f"{r['comp_gid']} beats own by {di:.3f} identity, "
                                         f"{dm:.2f} matches/bp")
        return "KEEP_AMBIGUOUS", f"competitor within margins (d_id {di:.3f}, d_m {dm:.2f})"
    # outside the family: a shared rank above family, or NO_SHARED_RANK (both lineages known,
    # nothing shared). An unknown lineage ('' / None) is not outside: only the identity test applies
    outside = bool(rank) and rank not in NOT_OUTSIDE_FAMILY
    med = ctx.get("median_own_identity")
    close = med is not None and comp_id >= med - p["noown_median_slack"]
    if outside or close:
        if outside:
            why = ("shares no rank with the anchor" if rank == NO_SHARED_RANK
                   else f"outside the anchor's family (shares {rank})")
        else:
            why = f"at >= MAG median {med:.3f} - slack"
        return "REMOVE_COMPETITOR", (f"no own alignment; {r['comp_gid']} at {comp_id:.3f} over "
                                     f"{comp_frac:.2f}, {why}")
    what = ("same-family competitor" if rank in NOT_OUTSIDE_FAMILY
            else "competitor of unknown lineage")
    bar = (f"below the MAG median bar {med - p['noown_median_slack']:.3f}" if med is not None
           else "no MAG median own identity")
    return "KEEP_NO_EVIDENCE", (f"no own alignment; {what} at {comp_id:.3f}, {bar}: "
                                f"not evidence")


def _decide_combined(r, p, ctx):
    d, why = _decide_competitive(r, p, ctx)
    if d.startswith("REMOVE") or d in ("KEEP_OWN", "KEEP_SHORT"):
        return d, why
    own_frac = _f(r, "own_aln_frac") or 0.0
    if own_frac >= p["own_aligned"]:
        return d, why
    # only in MAGs that GUNC itself calls chimeric: in a passing MAG, a discordant contig is
    # more likely a novel gene or a mis-annotation than a contaminant
    if _bool(r.get("gunc_mag_pass")) is False and _tax_signal(r, p):
        n_genes, frac = _f(r, "gunc_n_genes"), _f(r, "gunc_frac_mag_clade")
        return "REMOVE_TAXONOMY", (f"GUNC: {frac:.2f} of {n_genes:.0f} genes in the MAG's clade "
                                   f"{r.get('gunc_mag_clade')}")
    if _comp_cov_signal(r, p):
        tz, cz, pz = _f(r, "tnf_z"), _f(r, "cov_z"), _f(r, "cov_profile_z")
        return "REMOVE_COMP_COV", f"tnf_z {tz:.1f}, cov_z {cz}, profile z {pz}"
    return d, why


def _decide_literal(r, p, ctx):
    if r["mag_status"] != "built":
        return "KEEP_NO_EVIDENCE", "no own reference"
    own_frac = _f(r, "own_aln_frac") or 0.0
    if own_frac < p["literal_own_frac"]:
        return "REMOVE_UNALIGNED", f"own aligned fraction {own_frac:.2f} < {p['literal_own_frac']}"
    return "KEEP_OWN", f"own aligned fraction {own_frac:.2f}"


RULES = {"competitive": _decide_competitive, "combined": _decide_combined,
         "literal": _decide_literal}


def _strength(r):
    return (_f(r, "delta_matches_frac") or 0.0, _f(r, "length") or 0.0)


def decide(rows, rule=DEFAULT_RULE, params=None):
    """Apply `rule` and the per-MAG cap/guards to evidence rows (dicts; values may be strings
    as read back from TSV). Fills decision/rule/reason in place; returns {mag: summary}."""
    p = {**DEFAULT_PARAMS, **(params or {})}
    fn = RULES[rule]
    by_mag = collections.defaultdict(list)
    for r in rows:
        by_mag[r["mag"]].append(r)
    summaries = {}
    for mag, rs in by_mag.items():
        bp = sum(_f(r, "length") for r in rs)
        own_rows = [r for r in rs if (_f(r, "own_aln_frac") or 0) >= p["own_aligned"]]
        med = statistics.median(_f(r, "own_identity") for r in own_rows) if own_rows else None
        own_bp = sum(_f(r, "length") for r in own_rows)
        comp_bp, unexplained = collections.Counter(), 0.0
        for r in rs:
            if (_f(r, "own_aln_frac") or 0) >= p["own_aligned"]:
                continue
            if r.get("comp_gid") and (_f(r, "comp_aln_frac") or 0) >= p["comp_frac"]:
                comp_bp[r["comp_gid"]] += _f(r, "length")
            else:
                unexplained += _f(r, "length")
        ctx = {"median_own_identity": med}
        for r in rs:
            r["decision"], r["reason"] = fn(r, p, ctx)
            r["rule"] = rule
        flagged = sorted((r for r in rs if r["decision"].startswith("REMOVE")),
                         key=_strength, reverse=True)
        bp_flag = sum(_f(r, "length") for r in flagged)
        status, guard = "AUDITED", ""
        mag_status = rs[0]["mag_status"]
        best_comp = max(comp_bp.values()) if comp_bp else 0.0
        if mag_status == "built" and bp and own_bp / bp < p["minority_explained"] \
                and own_bp < max(best_comp, unexplained):
            status = guard = "MINORITY_ANCHOR"
        elif flagged and bp and bp_flag / bp >= p["guard_frac"]:
            status = guard = "IDENTITY_CONFLICT"
        if guard:
            for r in flagged:
                r["reason"] = f"{guard}: {r['decision']} not applied ({r['reason']})"
                r["decision"] = "KEEP_GUARD"
            removed = []
        else:
            # cap (DESIGN 4.5): strongest evidence first; at the first flagged contig that would
            # take the removed bp past cap_frac, it and every weaker one become KEEP_CAPPED.
            # Until something is removed the cap does not apply, so a single flagged contig
            # above the cap (but under the majority guard) is still removed and each audit makes
            # progress; the QC gate then judges the result. The floor is per removal.
            removed, used, capped = [], 0.0, False
            for r in flagged:
                L = _f(r, "length")
                over = used + L > p["cap_frac"] * bp
                if capped or (over and removed):
                    capped = True
                    r["reason"] = f"cap {p['cap_frac']:.0%} reached: {r['reason']}"
                    r["decision"] = "KEEP_CAPPED"
                elif bp - used - L < p["floor_bp"]:
                    r["reason"] = f"floor {p['floor_bp']} bp: {r['reason']}"
                    r["decision"] = "KEEP_GUARD"
                    guard = guard or "FLOOR"
                else:
                    if over:
                        r["reason"] = (f"{CAP_EXEMPT}: {L / bp:.0%} of the MAG, above the "
                                       f"{p['cap_frac']:.0%} cap: {r['reason']}")
                    removed.append(r)
                    used += L
            if not removed and guard == "FLOOR":
                status = "FLOOR"
        bp_rm = sum(_f(r, "length") for r in removed)
        summaries[mag] = {
            "iteration": rs[0]["iteration"], "mag": mag, "mag_status": mag_status,
            "n_contigs": len(rs), "bp": int(bp),
            "own_explained_frac": round(own_bp / bp, 4) if bp else None,
            "median_own_identity": round(med, 4) if med is not None else None,
            "n_flagged": len(flagged), "bp_flagged": int(bp_flag),
            "n_removed": len(removed), "bp_removed": int(bp_rm),
            "frac_bp_removed": round(bp_rm / bp, 4) if bp else 0.0,
            "guard": guard, "status": status if not removed else "PRUNED",
        }
    return summaries


def replay(evidence_tsv, rule, params=None):
    """Re-decide a stored contig_evidence.tsv under another rule/parameters (no realignment).
    'evidence' (the channels that fire, DESIGN 4.3) is recomputed under the same parameters, so
    each row's channels agree with its decision; every other evidence column is kept as stored.
    Returns (rows, summaries)."""
    rows = C.read_tsv(evidence_tsv)
    p = {**DEFAULT_PARAMS, **(params or {})}
    for r in rows:
        r["evidence"] = evidence_channels(r, p)
    return rows, decide(rows, rule, params)


# ------------------------------------------------------------------------- evidence
def gather_evidence(k, mag, contigs, mag_status, anchor, own_hits, comp_hits, own_gids,
                    owners, lin_idx, depth, libs, own_lib, gunc, params, gunc_mag=None):
    """Evidence rows (EVIDENCE_COLUMNS) for one MAG. contigs: [(name, seq)]; owners:
    {gid: {mag: role}} over the panel."""
    p = params
    a_genus = _rank(lin_idx, anchor, "genus") if anchor else None
    rows, tnf, gcs, logcov, prof = [], {}, {}, {}, {}
    for name, seq in contigs:
        if len(seq) >= p["min_len_comp_cov"]:
            tnf[name] = tnf_clr(seq)
        gcs[name] = gc_frac(seq)
        orig = C.split_contig_name(name)[1]
        d = depth.get(orig)
        if d and own_lib in d:
            logcov[name] = math.log2(d[own_lib] + 0.01)
        if d and libs:
            prof[name] = np.array([math.log(d.get(lib, 0.0) + 0.01) for lib in libs])
    centroid = np.median(np.array(list(tnf.values())), axis=0) if len(tnf) >= 3 else None
    tdist = {n: float(np.linalg.norm(v - centroid)) for n, v in tnf.items()} \
        if centroid is not None else {}
    lc_vals = list(logcov.values())
    lc_med = statistics.median(lc_vals) if lc_vals else None
    # coverage profile: RMS log2 ratio to the MAG's median depth over the libraries where the
    # MAG itself is covered (median >= informative_depth); a site-wide water/sediment contrast
    # would otherwise make every profile look alike
    pdist = {}
    if len(prof) >= 3:
        mat = np.array(list(prof.values()))
        med_lin = np.exp(np.median(mat, axis=0)) - 0.01
        inf = med_lin >= p["informative_depth"]
        if inf.any():
            ref = np.log2(med_lin[inf] + 0.1)
            for n, v in prof.items():
                x = np.log2(np.exp(v[inf]) - 0.01 + 0.1)
                pdist[n] = float(np.sqrt(np.mean((x - ref) ** 2)))
    pd_vals = list(pdist.values())
    gc_vals = [v for v in gcs.values() if v == v]
    # the MAG's GUNC clade: the plurality clade of the genes on contigs placed on the MAG's own
    # reference (anchor-consistent), else the plurality over all the MAG's genes
    mag_clade, clade_src = None, None
    if gunc:
        cl_own, cl_all = collections.Counter(), collections.Counter()
        for name, _ in contigs:
            gi = gunc.get(C.split_contig_name(name)[1])
            if not (gi and gi.get("clade_counts")):
                continue
            cl_all.update(gi["clade_counts"])
            oh = [h for g, h in (own_hits.get(name) or {}).items() if g in own_gids]
            if oh and max(h.get("aln_frac", 0) for h in oh) >= p["own_aligned"]:
                cl_own.update(gi["clade_counts"])
        if sum(cl_own.values()) >= p["tax_min_genes"]:
            mag_clade, clade_src = cl_own.most_common(1)[0][0], "own_contigs"
        elif cl_all:
            mag_clade, clade_src = cl_all.most_common(1)[0][0], "gene_majority"
    gpass = (gunc_mag or {}).get("pass")
    glevel = (gunc_mag or {}).get("level")
    for name, seq in contigs:
        L = len(seq)
        oh = {g: h for g, h in (own_hits.get(name) or {}).items() if g in own_gids}
        og = max(oh, key=lambda g: oh[g]["matches"]) if oh else None
        ch = {g: h for g, h in (comp_hits.get(name) or {}).items() if g not in own_gids}
        cg = max(ch, key=lambda g: ch[g]["matches"]) if ch else None
        o = oh.get(og) or {}
        c = ch.get(cg) or {}
        own_id, comp_id = o.get("identity", 0.0), c.get("identity", 0.0)
        role = ((owners.get(cg) or {}).get(mag) or "panel") if cg else None
        owner = ";".join(sorted(m2 for m2, rl in (owners.get(cg) or {}).items()
                                if rl == "own")) if cg else ""
        shared = comp_shared_rank((lin_idx.get(cg) or {}).get("ranks"),
                                  (lin_idx.get(anchor) or {}).get("ranks")) if (cg and anchor) else None
        gi = (gunc or {}).get(C.split_contig_name(name)[1]) or {}
        frac_mag = None
        if gi and mag_clade is not None and gi.get("clade_counts"):
            tot = sum(gi["clade_counts"].values())
            frac_mag = gi["clade_counts"].get(mag_clade, 0) / tot if tot else None
        rows.append({
            "iteration": k, "mag": mag, "contig": name, "length": L, "mag_status": mag_status,
            "anchor_gid": anchor, "anchor_genus": a_genus,
            "own_gid": og, "own_aln_frac": o.get("aln_frac"), "own_identity": o.get("identity"),
            "own_matches": o.get("matches"),
            "comp_gid": cg, "comp_role": role, "comp_owner": owner, "comp_shared_rank": shared,
            "comp_aln_frac": c.get("aln_frac"), "comp_identity": c.get("identity"),
            "comp_matches": c.get("matches"),
            "delta_identity": (comp_id - own_id) if cg else None,
            "delta_matches_frac": ((c.get("matches", 0) - o.get("matches", 0)) / L) if cg else None,
            "gc": gcs.get(name),
            "gc_z": robust_z(gc_vals, gcs[name]) if gcs.get(name) == gcs.get(name) else None,
            "tnf_dist": tdist.get(name),
            "tnf_z": robust_z(list(tdist.values()), tdist[name]) if name in tdist else None,
            "cov_own": (2 ** logcov[name] - 0.01) if name in logcov else None,
            "cov_logratio": (logcov[name] - lc_med) if name in logcov and lc_med is not None
            else None,
            "cov_z": robust_z(lc_vals, logcov[name]) if name in logcov else None,
            "cov_profile_z": robust_z(pd_vals, pdist[name]) if name in pdist else None,
            "gunc_level": glevel,
            "gunc_mag_pass": gpass,
            "gunc_n_genes": gi.get("n_genes") if gi else None,
            "gunc_contig_clade": gi.get("clade") if gi else None,
            "gunc_mag_clade": mag_clade if gi else None,
            "gunc_clade_source": clade_src if gi else None,
            "gunc_frac_mag_clade": frac_mag,
            "gunc_frac_contig_clade": ((gi["clade_counts"].get(gi["clade"], 0)
                                        / sum(gi["clade_counts"].values()))
                                       if gi and gi.get("clade_counts") else None),
            "evidence": None, "decision": None, "rule": None, "reason": None,
        })
        rows[-1]["evidence"] = evidence_channels(rows[-1], p)
    return rows


# ------------------------------------------------------------------------ iteration
def check_own_dna(own, mags, missing):
    """Refuse to audit a MAG step 1 built on references whose DNA could not be fetched: without
    them its own evidence is missing or partial, and its anchor and status would change
    (2026-12-03; until then such a MAG fell back to the abstained rule)."""
    miss = set(missing)
    lost = {m: [g for g in own.get(m, []) if g in miss] for m in mags}
    lost = {m: gs for m, gs in lost.items() if gs}
    if lost:
        raise RuntimeError("own reference DNA missing (BV-BRC contig fetch failed?) for "
                           + "; ".join(f"{m}: {', '.join(gs)}" for m, gs in sorted(lost.items()))
                           + ". Fetch it again (refs.ensure_ref_contigs) and resume the audit.")


def audit_iteration(run_dir, k, *, mags=None, rule=DEFAULT_RULE, params=None, threads=16):
    """Steps 2-3 for iteration k. Writes iter<k>/audit/{panel.tsv, panel.fna,
    own/<mag>.paf.gz, contigs_vs_panel.paf.gz, contig_evidence.tsv, mag_summary.tsv,
    audit.json}; audit.json records the effective parameters, code provenance and stamps of the
    files read (input_stamps: run.json, selection.json, hits_mapped.json, the audited MAGs'
    FASTAs, the depth tables, the GUNC files, the panel's reference DNA, and for each PAF
    parsed whether it was reused from an earlier run, with stamps of the PAF and its key).
    `params` are overrides of DEFAULT_PARAMS, merged as given (the CLI validates them with
    check_params). Returns the per-MAG summaries."""
    p = {**DEFAULT_PARAMS, **(params or {})}
    it = RU.iter_dir(run_dir, k)
    out = os.path.join(it, "audit")
    os.makedirs(os.path.join(out, "own"), exist_ok=True)
    run = RU.load_run(run_dir)
    sel_json, map_json = os.path.join(it, "selection.json"), os.path.join(it, "hits_mapped.json")
    selection = C.read_json(sel_json)
    mapped = C.read_json(map_json)
    bins = RU.bins_dir(run_dir, k)
    all_mags = RU.list_mags(bins)
    mags = sorted(all_mags if mags is None else mags)
    lin_idx = _lineage_index(mapped)
    panel, own, comp_sets = build_panel(mags, selection, mapped, lin_idx, p)
    dna = R.ensure_ref_contigs(panel)
    missing = sorted(g for g, path in dna.items() if not path)
    check_own_dna(own, mags, missing)
    for g in missing:              # competitors only: a missing one can only weaken the evidence
        C.log(f"panel genome {g} has no DNA; dropped", "audit")
        panel.pop(g, None)
    depth_dir, gunc_dir = run["inputs"].get("depth_dir"), os.path.join(it, "qc", "gunc")
    alignments = {}                # {PAF relative to audit/: reused?, PAF and key stamps}
    stamps = {    # DESIGN 2 input stamps: every file the audit reads (not its own intermediates)
        "run": input_stamp(os.path.join(run_dir, "run.json")),
        "selection": input_stamp(sel_json), "hits_mapped": input_stamp(map_json),
        "bins": {m: input_stamp(os.path.join(bins, f"{m}.fa")) for m in mags},
        "depth": {os.path.basename(f)[:-len(DEPTH_SUFFIX)]: input_stamp(f)
                  for f in depth_files(depth_dir)},
        "gunc": {os.path.relpath(f, gunc_dir): input_stamp(f) for f in gunc_files(gunc_dir)},
        "ref_contigs": {g: input_stamp(dna[g]) for g in sorted(panel)},
        "alignments": alignments,  # filled by align()
    }

    def align(target, query, paf, n_threads, key):
        """_minimap2, recording whether it reused an earlier PAF (whose key does not cover the
        reference DNA, so ref_contigs may postdate it) and stamping the PAF and key parsed."""
        reused = _reusable_paf(paf, key)
        got = _minimap2(target, query, paf, p, n_threads, key=key)
        alignments[os.path.relpath(paf, out)] = {"reused": reused, "paf": input_stamp(got),
                                                 "key": input_stamp(f"{paf}.key.json")}
        return got

    owners = {g: v["roles"] for g, v in panel.items()}
    prow = []
    for g in sorted(panel):
        side = C.read_json(os.path.join(C.REF_CONTIGS, f"{g}.json"))
        roles = panel[g]["roles"]
        prow.append({"gid": g, "role": ";".join(sorted(set(roles.values()))),
                     "owner_mags": ";".join(f"{m}:{rl}" for m, rl in sorted(roles.items())),
                     "gtdb_accession": (lin_idx.get(g) or {}).get("accession"),
                     "gtdb_lineage": (lin_idx.get(g) or {}).get("lineage"),
                     "bp": side.get("bp"), "n_contigs": side.get("n_contigs")})
    C.write_tsv(os.path.join(out, "panel.tsv"), prow, PANEL_COLUMNS)
    panel_fna = _concat([dna[g] for g in sorted(panel)], os.path.join(out, "panel.fna"))

    # competitor evidence: all audited contigs vs the whole panel
    q_all = os.path.join(out, "audited_contigs.fa")
    C.write_fasta(q_all, ((n, s) for m in mags
                          for n, _, s in C.read_fasta(os.path.join(bins, f"{m}.fa"))))
    key = {"targets": sorted(panel), "query_sha256": C.sha256_file(q_all),
           "preset": p["preset"], "mm_args": p["mm_args"]}
    comp_paf = align(panel_fna, q_all, os.path.join(out, "contigs_vs_panel.paf.gz"), threads,
                     key)
    comp_hits = parse_paf(comp_paf)
    os.remove(q_all)

    depth, libs = load_depth(depth_dir)
    own_lib = run["inputs"].get("own_library") or run["sample"]
    gunc = load_gunc_contigs(gunc_dir)
    gunc_mags = load_gunc_mags(gunc_dir)

    rows = []
    for m in mags:
        fa = os.path.join(bins, f"{m}.fa")
        contigs = [(n, s) for n, _, s in C.read_fasta(fa)]
        ogs = [g for g in own.get(m, []) if g in panel]
        own_hits = {}
        if ogs:
            tgt = _concat([dna[g] for g in ogs], os.path.join(out, "own", f"{m}.refs.fna"))
            paf = align(tgt, fa, os.path.join(out, "own", f"{m}.paf.gz"), min(threads, 8),
                        {"targets": ogs, "query_sha256": C.sha256_file(fa),
                         "preset": p["preset"], "mm_args": p["mm_args"]})
            own_hits = parse_paf(paf)
            os.remove(tgt)
        status = "built" if ogs else "abstained"
        rows += gather_evidence(k, m, contigs, status, ogs[0] if ogs else None, own_hits,
                                comp_hits, set(ogs), owners, lin_idx, depth, libs, own_lib,
                                gunc, p, gunc_mag=gunc_mags.get(m))
    summaries = decide(rows, rule, p)
    C.write_tsv(os.path.join(out, "contig_evidence.tsv"), rows, EVIDENCE_COLUMNS)
    C.write_tsv(os.path.join(out, "mag_summary.tsv"),
                [summaries[m] for m in sorted(summaries)], MAG_SUMMARY_COLUMNS)
    os.remove(panel_fna)
    C.write_json(os.path.join(out, "audit.json"), {
        "iteration": k, "created": C.now_ct(), "audit_version": AUDIT_VERSION, "rule": rule,
        "params": p, "audited": mags, "panel_size": len(panel), "panel_missing_dna": missing,
        "libraries": libs, "own_library": own_lib, "gunc_contigs": len(gunc),
        "tools": {"minimap2": C.tool_version(C.MINIMAP2, "--version")},
        "decisions": dict(collections.Counter(r["decision"] for r in rows)),
        "input_stamps": stamps,
        "code": C.code_provenance(),
    })
    n_rm = sum(s["n_removed"] for s in summaries.values())
    C.log(f"iter{k}: audited {len(mags)} MAGs, {len(rows)} contigs, {n_rm} to remove", "audit")
    return summaries


# ------------------------------------------------------------------------ parameters
def _coerce_param(key, value):
    """One override -> the type of DEFAULT_PARAMS[key]; ValueError when it does not fit. Text
    (the CLI) is parsed: numbers as numbers, a list as a shell-quoted string (shlex.split) or,
    when it starts with '[', a JSON list. Numbers must be finite (bools are refused), int
    parameters integral and >= 0 (they are counts and lengths), lists hold strings, strings are
    one non-empty word. No other ranges: e.g. guard_frac 2.0 switches the majority guard off."""
    default = DEFAULT_PARAMS[key]
    bad = ValueError(f"contig_audit parameter {key}: {value!r} is not a valid "
                     f"{type(default).__name__} (default {default!r})")
    if isinstance(default, list):
        if isinstance(value, str):
            text = value.strip()
            try:
                value = json.loads(text) if text.startswith("[") else shlex.split(text)
            except ValueError as exc:
                raise ValueError(f"contig_audit parameter {key}: cannot parse {text!r} "
                                 f"({exc})") from None
        if not isinstance(value, list) or not all(isinstance(x, str) for x in value):
            raise ValueError(f"contig_audit parameter {key} takes a list of strings, "
                             f"not {value!r}")
        return list(value)
    if isinstance(default, str):
        if not isinstance(value, str) or len(value.split()) != 1:
            raise bad
        return value.strip()
    if isinstance(value, str):
        text = value.strip()
        try:
            value = int(text)
        except ValueError:
            try:
                value = float(text)
            except ValueError:
                raise bad from None
    if isinstance(value, bool) or not isinstance(value, (int, float)) \
            or not math.isfinite(value):
        raise bad
    if isinstance(default, int):
        if value != int(value) or value < 0:
            raise bad
        return int(value)
    return float(value)


def check_params(params):
    """Validate contig_audit parameter overrides (DESIGN 4.4's parameter JSON) against
    DEFAULT_PARAMS: an unknown key is refused and every value is coerced to its default's type
    (_coerce_param). Returns the validated overrides as a new dict; ValueError on any problem.
    audit_iteration, decide and replay merge whatever dict they are given: the CLI validates
    with this, and so should other callers that take parameters from users."""
    if params is None:
        return {}
    if not isinstance(params, dict):
        raise ValueError(f"contig_audit parameters must be a JSON object {{key: value}}, "
                         f"not a {type(params).__name__}")
    unknown = sorted(set(params) - set(DEFAULT_PARAMS))
    if unknown:
        raise ValueError(f"unknown contig_audit parameter(s) {unknown}; "
                         f"known: {sorted(DEFAULT_PARAMS)}")
    return {k: _coerce_param(k, v) for k, v in params.items()}


def parse_params(tokens):
    """['KEY=VALUE', ...] (CLI --param; split at the first '=', so a value may hold '=') ->
    validated overrides (check_params); a later KEY wins."""
    raw = {}
    for t in tokens or []:
        key, sep, val = t.partition("=")
        if not sep or not key.strip():
            raise ValueError(f"--param expects KEY=VALUE, got {t!r}")
        raw[key.strip()] = val
    return check_params(raw)


def load_params_json(path):
    """--params-json FILE: a JSON object of overrides, or a JSON holding one under 'params': a
    stored audit.json, or a replay's <out>.json, whose evidence-side values sit apart under
    'evidence_params' and are merged back unless null. So a table can be replayed, or
    re-audited, under the parameters it was made with. Validated (check_params)."""
    try:
        obj = C.read_json(path)
    except ValueError as exc:
        raise ValueError(f"--params-json {path}: not JSON ({exc})") from None
    if isinstance(obj, dict) and isinstance(obj.get("params"), dict):
        ev = obj.get("evidence_params")
        obj = dict(obj["params"])
        if isinstance(ev, dict):
            obj.update({k: v for k, v in ev.items() if v is not None and k not in obj})
    return check_params(obj)


# ------------------------------------------------------------------------------ CLI
def _add_param_args(p, replay=False):
    p.add_argument("--params-json", metavar="FILE",
                   help="parameter overrides: a JSON object of DEFAULT_PARAMS keys, or a stored "
                        "audit.json / replay <out>.json (its parameters only: the rule still "
                        "comes from --rule)"
                        + ("; its evidence-only parameters (" + ", ".join(EVIDENCE_ONLY_PARAMS)
                           + ") are recorded in <out>.json, not applied" if replay else ""))
    p.add_argument("--param", action="append", default=[], metavar="KEY=VALUE",
                   help="override one DEFAULT_PARAMS entry (repeatable, applied after "
                        "--params-json; a list such as mm_args as a quoted string or a JSON "
                        "list)"
                        + ("; decision parameters only: the evidence-only ones cannot change a "
                           "stored table and are refused" if replay else ""))


def _cli_params(a, replay=False):
    """The validated overrides of a CLI call: --params-json, then each --param (the last of a key
    wins), then the audit shortcuts --comp-genera / --comp-af-min. A replay refuses the
    EVIDENCE_ONLY_PARAMS on --param, since they cannot change a stored table; --params-json may
    hold them, as every stored audit.json does, and _cli_replay records them apart. SystemExit
    on a bad one."""
    try:
        p = load_params_json(a.params_json) if a.params_json else {}
        given = parse_params(a.param)
        refused = sorted(set(given) & set(EVIDENCE_ONLY_PARAMS)) if replay else []
        if refused:
            raise ValueError(f"replay --param {', '.join(refused)}: these parameters shape the "
                             f"evidence (panel, alignment, coverage profile), which a replay of "
                             f"a stored table cannot change. To record the values the table was "
                             f"gathered with, give them in --params-json (e.g. its audit.json).")
        p.update(given)
        for key in ("comp_genera", "comp_af_min"):
            if getattr(a, key, None) is not None:
                p[key] = getattr(a, key)
        return check_params(p)
    except ValueError as exc:
        raise SystemExit(str(exc)) from None
    except OSError as exc:
        raise SystemExit(f"contig_audit --params-json: {exc}") from None


def add_cli(sub):
    p = sub.add_parser("audit", help="steps 2-3: contig evidence and contamination decisions")
    p.add_argument("--run-dir", required=True)
    p.add_argument("--iter", type=int, default=0)
    p.add_argument("--mags", nargs="*")
    p.add_argument("--rule", choices=sorted(RULES), default=DEFAULT_RULE)
    p.add_argument("--threads", type=int, default=16)
    _add_param_args(p)
    p.add_argument("--comp-genera", type=int, metavar="N",
                   help="competitor genera per MAG, comp_genera (DESIGN 4.1; default "
                        f"{DEFAULT_PARAMS['comp_genera']}); overrides --param and --params-json")
    p.add_argument("--comp-af-min", type=float, metavar="PCT",
                   help="minimum AF_query (%%) of a competitor hit, comp_af_min (DESIGN 4.1; "
                        f"default {DEFAULT_PARAMS['comp_af_min']}); overrides --param and "
                        "--params-json")
    p.set_defaults(fn=_cli_audit)

    p = sub.add_parser("replay", help="re-decide a stored contig_evidence.tsv under a rule and "
                                      "decision parameters (no realignment)")
    p.add_argument("--evidence", required=True)
    p.add_argument("--rule", choices=sorted(RULES), default=DEFAULT_RULE)
    p.add_argument("--out", required=True,
                   help="output TSV: the stored evidence with its channels ('evidence') and "
                        "decisions redone; <out>.json records the rule, the parameters applied, "
                        "the evidence-only ones given, a stamp of --evidence, the decision "
                        "counts and the per-MAG summaries")
    _add_param_args(p, replay=True)
    p.set_defaults(fn=_cli_replay)


def _cli_audit(a):
    params = _cli_params(a)
    return audit_iteration(a.run_dir, a.iter, mags=a.mags or None, rule=a.rule,
                           params=params or None, threads=a.threads)


def _cli_replay(a):
    """replay() plus <out>.json. 'params' holds the parameters applied (DEFAULT_PARAMS but the
    EVIDENCE_ONLY_PARAMS, with the overrides). The evidence-only ones cannot change a stored
    table: 'evidence_params' holds them as --params-json gives them, null when not given (the
    values the table was gathered with are then unknown, not the defaults). The stamp of
    --evidence and the code provenance are taken before anything is written, so an in-place
    replay (--out = --evidence) stamps the table it read."""
    params = _cli_params(a, replay=True)
    applied = {k: v for k, v in params.items() if k not in EVIDENCE_ONLY_PARAMS}
    given = {k: params.get(k) for k in EVIDENCE_ONLY_PARAMS}
    if any(v is not None for v in given.values()):
        C.log("recorded, not applied (they shaped the stored evidence): "
              + ", ".join(f"{k}={v}" for k, v in given.items() if v is not None), "replay")
    ev_stamp, code = input_stamp(a.evidence), C.code_provenance()
    rows, summ = replay(a.evidence, a.rule, applied or None)
    C.write_tsv(a.out, rows, EVIDENCE_COLUMNS)
    C.write_json(f"{a.out}.json", {
        "created": C.now_ct(), "audit_version": AUDIT_VERSION, "rule": a.rule,
        "params": {k: v for k, v in {**DEFAULT_PARAMS, **applied}.items()
                   if k not in EVIDENCE_ONLY_PARAMS},
        "evidence_params": given,
        "note": ("params: applied by this replay. evidence_params: shaped the stored evidence "
                 "(panel, alignment, coverage profile), not applied; as --params-json gave "
                 "them, null when not given. min_len_comp_cov, own_aligned and tax_min_genes "
                 "are applied on the decision side only: which contigs have TNF values and "
                 "each MAG's GUNC clade are as stored."),
        "evidence": ev_stamp,
        "decisions": dict(collections.Counter(r["decision"] for r in rows)),
        "summaries": {m: summ[m] for m in sorted(summ)}, "code": code,
    })
    for m in sorted(summ):
        s = summ[m]
        C.log(f"{m}: {s['status']} removed {s['n_removed']} ({s['frac_bp_removed']:.1%})",
              "replay")
