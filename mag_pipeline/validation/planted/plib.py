"""Shared helpers of the planted-contaminant benchmark (mag_pipeline DESIGN.md section 6).

Naming
  chimera id   '<recipient MAG id>__pl_<class>_d<NN>' (e.g.
               'R2A_B_H2O__metabat2.bin.004__pl_diff_phylum_d10'); it starts with
               '<sample>__', has no '|', '/' or '.fa', so runs.init_run, GUNC's basename rule
               and qc._genome_key all reproduce it. Dose 0 of a pair is '..._d00' (the recipient
               alone, audited with that pair's donor absent).
  contig       '<chimera id>|<original contig id>' (common.contig_name), so contig_audit's
               naming and the QC staging (original ids) work unchanged.

Relation classes (DESIGN 6): same_genus, same_family, same_phylum (different family, same
phylum), diff_phylum; 'unknown' when either lineage lacks the rank the decision needs.
Lineage source (README "Relation source"): GTDB-Tk R232 classifications of these exact bins
(rollout_final bins_all.tsv; the bins are byte-identical to the local DAS Tool bins, checked by
sha256 against rollout_mags_kept), both members of a pair from the same release; the step-1
r226 anchor lineage (truncated at the anchor's tier) is kept as a cross-check column.

Layout of the work directory (gitignored):
  work/<S>/chimeras/<cid>.fa   chimera FASTAs (pipeline names), kept
  work/<S>/chimeras.json       manifest; work/<S>/truth.tsv per-contig truth; pairs.tsv
  work/<S>/sample_step1.json   where the per-sample step 1 of ALL DAS Tool bins lives
  work/<S>/step1/<cid>.json    the chimera's own step 1 (raw skani record, mapped, selection,
                               and the FASTA sha256 it was searched with)
  work/<S>/gunc_source/        GUNC (gene calls + DIAMOND) on the sample's HQ bins (full run)
  work/<S>/gunc/<cid>/         per-chimera GUNC outputs (maxCSS table, contig assignments,
                               rescore.json with the FASTA sha256)
  work/<S>/aln/                PAF cache keyed by the exact target set
  work/<S>/evidence/<cid>.tsv  contig_evidence rows (EVIDENCE_COLUMNS) + <cid>.json, panel
                               scope `chimera`; work/<S>/evidence_sample/ the same for scope
                               `sample` (README "Panel scope")
  work/<S>/fidelity/           mini run dirs and the batched-vs-direct comparison
                               (fidelity_sample/ for scope `sample`)
  work/search/<batch>/c<NNN>/  skani searches, at most 100 chimeras per call; work/score/ scores

Writes: every delete, link, rename, copy and directory creation of this package goes through
`checked` (common.check_writable, which refuses the forbidden roots, plus a refusal of anything
under the pipeline's runs/ directory, where the orchestrator's live runs and the pilot live,
and of any ancestor of runs/ or of a forbidden root). Files are written with common's atomic
writers (write_fasta/json/tsv, atomic_open), which call common.check_writable but not the runs/
refusal: that one reaches them through `guard_work`, which every CLI calls on its work/output
directory before writing anything (every output lies below that directory). gunc_rescore.py
(run in the GUNC env, without common) is no entry point of its own: run_planted writes its job
file and makes and checks each directory it writes into first. External tools (skani,
minimap2, GUNC, CheckM2) and the frozen modules run on directories made or checked by these
helpers.
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import re
import shutil
import zlib

from mag_pipeline import common as C
from mag_pipeline import runs as RU

HERE = os.path.dirname(os.path.abspath(__file__))
WORK_DEFAULT = os.path.join(HERE, "work")
SAMPLES = ("R2A_A_D1", "R2A_A_D2", "R2A_B_D1", "R2A_B_D2", "R2A_B_H2O", "R2A_C_D1",
           "R2A_C_D2", "R2_A_H2O", "R2_B_D1", "R2_B_H2O", "R2_C_D1", "R2_C_D2", "R2_C_H2O",
           "R2_restored_C_black", "R2_restored_H2O")
CLASSES = ("same_genus", "same_family", "same_phylum", "diff_phylum")
UNKNOWN = "unknown"
ALL_CLASSES = CLASSES + (UNKNOWN,)
DOSES = (0.05, 0.10, 0.20, 0.30)          # share of recipient bp (DESIGN 6)
MIN_DONOR_CONTIG = 1000                   # whole donor contigs >= 1 kb
# Realized dose within +-10% of the target (make_chimeras.take_doses walks whole contigs to the
# target, never past the band's top: at or above the target unless no unused contig fits). At
# 30% the band's top, 0.33, is a donor share of 0.33 / 1.33 = 24.8% of the chimera: under
# contig_audit's 25% per-iteration removal cap, so one audit can remove every planted contig.
# The bands of the four design doses are disjoint, so two doses of a pair never share a set.
DOSE_TOL = 0.10
DOSE_RULE = "nested_band_to_target"       # recorded in the manifest (make_chimeras)
SCOPES = ("chimera", "sample")            # panel scope of the audit (README "Panel scope")
EVIDENCE_SCHEMA = 3                       # evidence/<cid>.json layout (keys and meta fields)
# Frozen modules whose functions make the evidence rows (build_panel, _minimap2, parse_paf,
# gather_evidence, load_depth; parse_gunc, gunc_contig_taxonomy): their sha256 is part of the
# evidence key, so evidence gathered by another version is redone (`evidence`, alignments come
# from the PAF cache) and refused by `fidelity` and score_planted.
AUDIT_CODE = ("contig_audit.py", "qc.py")
RANKS = ("domain", "phylum", "class", "order", "family", "genus", "species")
RANK_CODE = {"d": "domain", "p": "phylum", "c": "class", "o": "order", "f": "family",
             "g": "genus", "s": "species"}
TIER_RANK = {"species": "species", "genus": "genus", "family": "family"}
BINS_ALL_TSV = os.path.join(C.DOCS, "salterns/reassembly_2026/rollout_final/results/bins_all.tsv")
ROLLOUT_KEPT = os.path.join(C.DOCS, "salterns/reassembly_2026/work/rollout_mags_kept")
PILOT_RUN = os.path.join(C.RUNS_ROOT, "R2A_B_H2O")      # the orchestrator's pilot (read-only)
TAG = "__pl_"
_CID = re.compile(r"^(?P<rec>.+)__pl_(?P<cls>[a-z_]+)_d(?P<dose>\d\d)$")
SAFE_STEM = re.compile(r"^[A-Za-z0-9_.\-]+$")


# ------------------------------------------------------------------------------ ids
def crc32(text):
    return zlib.crc32(text.encode()) & 0xFFFFFFFF


def dose_code(dose):
    return f"d{int(round(dose * 100)):02d}"


def chimera_id(recipient, cls, dose):
    if cls not in ALL_CLASSES:
        raise ValueError(f"unknown relation class {cls!r}")
    cid = f"{recipient}{TAG}{cls}_{dose_code(dose)}"
    check_id(cid)
    return cid


def check_id(cid):
    """A chimera id must survive init_run, GUNC's basename split on '.fa' and qc._genome_key."""
    if C.SEP in cid or "/" in cid or ".fa" in cid or C.MAG_SEP not in cid \
            or not SAFE_STEM.match(cid):
        raise ValueError(f"unsafe chimera id {cid!r}")
    return cid


def parse_chimera_id(cid):
    """-> (recipient MAG id, class, dose as a fraction)."""
    m = _CID.match(cid)
    if not m:
        raise ValueError(f"not a chimera id: {cid!r}")
    return m.group("rec"), m.group("cls"), int(m.group("dose")) / 100.0


def sample_of(mag):
    return mag.split(C.MAG_SEP, 1)[0]


# ------------------------------------------------------------------------- lineages
def parse_gtdb(text):
    """'d__Bacteria;p__...;s__' -> {rank: name} with empty ranks omitted."""
    out = {}
    for part in (text or "").split(";"):
        part = part.strip()
        if len(part) > 3 and part[1:3] == "__" and part[0] in RANK_CODE:
            out[RANK_CODE[part[0]]] = part[3:]
    return out


def relation(lin_a, lin_b):
    """DESIGN 6 relation class of two lineages (dicts rank -> name); 'unknown' when a rank the
    decision needs is missing in either. Walks phylum -> family -> genus."""
    a, b = lin_a or {}, lin_b or {}
    if not a.get("phylum") or not b.get("phylum"):
        return UNKNOWN
    if a["phylum"] != b["phylum"]:
        return "diff_phylum"
    if not a.get("family") or not b.get("family"):
        return UNKNOWN
    if a["family"] != b["family"]:
        return "same_phylum"
    if not a.get("genus") or not b.get("genus"):
        return UNKNOWN
    if a["genus"] != b["genus"]:
        return "same_family"
    return "same_genus"


def anchor_hit(sel_rec, mapped_rec):
    """The translated skani hit of the MAG's selected anchor (AF_query in percent), or None."""
    sel = (sel_rec or {}).get("selected") or []
    if not sel:
        return None
    gid = str(sel[0]["genome_id"])
    for h in (mapped_rec or {}).get("top20") or []:
        if str(h["genome_id"]) == gid:
            return h
    return None


def r226_lineage(sel_rec, mapped_rec):
    """The step-1 anchor's GTDB r226 lineage truncated at the anchor's tier (species tier:
    all ranks; genus tier: down to genus; family tier: down to family); {} when abstained."""
    tier = (sel_rec or {}).get("tier")
    h = anchor_hit(sel_rec, mapped_rec)
    if tier not in TIER_RANK or not h:
        return {}
    full = parse_gtdb(h.get("lineage_gtdb") or "")
    keep = RANKS[:RANKS.index(TIER_RANK[tier]) + 1]
    return {r: full[r] for r in keep if r in full}


def af_stratum(af_query):
    """Anchor AF_query stratum (percent): '<30', '30-60', '>=60', or 'abstained'."""
    if af_query is None:
        return "abstained"
    if af_query < 30:
        return "<30"
    if af_query < 60:
        return "30-60"
    return ">=60"


def anchor_info(sel_rec, mapped_rec):
    """{tier, anchor_gid, af_query, ani, lineage, stratum} of one step-1 record (a MAG's or a
    chimera's): the selected anchor and its translated hit; stratum 'abstained' without one."""
    sel = sel_rec or {}
    h = anchor_hit(sel, mapped_rec)
    af = h.get("af_query") if h else None
    return {"tier": sel.get("tier"),
            "anchor_gid": str(sel["selected"][0]["genome_id"]) if sel.get("selected") else None,
            "af_query": af, "ani": h.get("ani") if h else None,
            "lineage": h.get("lineage_gtdb") if h else None, "stratum": af_stratum(af)}


# ------------------------------------------------------------------------- samples
def sample_inputs(sample):
    return RU.salterns_inputs(sample)


def bins_table(sample):
    return C.read_tsv(sample_inputs(sample)["baseline_bins_tsv"])


def _num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def hq_bins(sample):
    """{mag: keep/bins.tsv row} of the sample's HQ bins (quality == 'HQ'), re-checked against
    the DESIGN 6 definition (CheckM2 >= 90 / < 5, GUNC pass)."""
    out = {}
    for r in bins_table(sample):
        if r.get("quality") != "HQ":
            continue
        comp, cont = _num(r.get("checkm2_completeness")), _num(r.get("checkm2_contamination"))
        if not (comp is not None and cont is not None and comp >= 90 and cont < 5
                and str(r.get("gunc_pass")) == "True"):
            raise ValueError(f"{r['mag_id']}: quality HQ but fails CheckM2>=90/<5 + GUNC pass")
        out[r["mag_id"]] = r
    return out


def bin_fasta(sample, mag):
    b = mag.split(C.MAG_SEP, 1)[1]
    return os.path.join(sample_inputs(sample)["bins_src"], f"{b}.fa")


def read_bin(sample, mag):
    """[(original contig id, sequence)] of a DAS Tool bin, in file order."""
    return [(n, s) for n, _, s in C.read_fasta(bin_fasta(sample, mag))]


def gtdbtk_r232(mags, check_identity=True):
    """{mag: {'classification', 'lineage', 'identical'}} from rollout_final bins_all.tsv
    (GTDB-Tk R232). With check_identity, the local bin's sha256 is compared with the
    classified FASTA in rollout_mags_kept (a mismatch drops the classification)."""
    want = set(mags)
    out = {}
    with open(BINS_ALL_TSV) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            m = r["mag_id"]
            if m not in want:
                continue
            ident = None
            if check_identity:
                kept = os.path.join(ROLLOUT_KEPT, f"{m}.fa")
                ident = (os.path.exists(kept) and C.sha256_file(kept)
                         == C.sha256_file(bin_fasta(sample_of(m), m)))
            cls = r.get("gtdb_classification") or ""
            out[m] = {"classification": cls,
                      "lineage": parse_gtdb(cls) if (ident is not False) else {},
                      "identical": ident,
                      "closest_reference": r.get("gtdb_closest_reference"),
                      "closest_ani": r.get("gtdb_closest_ani")}
    return out


# ---------------------------------------------------------------------- write guards
def _inside(path, root):
    return path == root or path.startswith(root + os.sep)


def checked(path):
    """common.check_writable(path), plus: nothing under the pipeline's runs/ (C.RUNS_ROOT: the
    orchestrator's live runs, the pilot included) and no ancestor of runs/ or of a forbidden
    root (a recursive delete there would reach them). The path is judged where it lives (its
    parent resolved, its own name kept), as common.check_writable judges it."""
    C.check_writable(path)
    a = os.path.abspath(path)
    target = os.path.join(os.path.realpath(os.path.dirname(a)), os.path.basename(a))
    runs = os.path.realpath(C.RUNS_ROOT)
    if _inside(target, runs):
        raise PermissionError(f"the planted benchmark never writes under {C.RUNS_ROOT}: {path}")
    for root in (runs,) + tuple(C.FORBIDDEN_WRITE_ROOTS):
        if os.path.commonpath([root, target]) == target:      # target is root or an ancestor
            raise PermissionError(f"{path} contains the protected {root}")
    return path


def guard_work(work):
    """CLI entry check of an output directory: refuses one under runs/ or a forbidden root
    before anything is written. -> its absolute path."""
    checked(os.path.join(os.path.abspath(work), ".write_probe"))
    return os.path.abspath(work)


def rmtree(path):
    checked(path)
    shutil.rmtree(path)


def makedirs(path):
    checked(path)
    os.makedirs(path, exist_ok=True)
    return path


def symlink(src, dst):
    checked(dst)
    os.symlink(src, dst)


def replace(src, dst):
    checked(src)
    checked(dst)
    os.replace(src, dst)


def copy2(src, dst):
    checked(dst)
    return shutil.copy2(src, dst)


def copytree(src, dst):
    checked(dst)
    return shutil.copytree(src, dst)


def remove(path):
    checked(path)
    os.remove(path)


# ------------------------------------------------------------------------- work dirs
def sdir(work, sample, *parts):
    return os.path.join(os.path.abspath(work), sample, *parts)


def evidence_dir(work, sample, scope="chimera"):
    if scope not in SCOPES:
        raise ValueError(f"unknown panel scope {scope!r} (one of {SCOPES})")
    return sdir(work, sample, "evidence" if scope == "chimera" else f"evidence_{scope}")


def chimera_fasta(work, sample, cid):
    return sdir(work, sample, "chimeras", f"{cid}.fa")


def load_manifest(work, sample):
    p = sdir(work, sample, "chimeras.json")
    return C.read_json(p) if os.path.exists(p) else None


def load_sample_step1(work, sample):
    """{'selection', 'hits_mapped', 'raw_hits', 'source'}: the per-sample step 1 of every
    DAS Tool bin (paths are read, never written)."""
    p = sdir(work, sample, "sample_step1.json")
    if not os.path.exists(p):
        raise FileNotFoundError(f"{p}: run `run_planted sample-step1 --sample {sample}` first")
    ptr = C.read_json(p)
    return {"source": ptr, "selection": C.read_json(ptr["selection"]),
            "hits_mapped": C.read_json(ptr["hits_mapped"]),
            "raw_hits": ptr.get("raw_hits")}


def audit_code():
    """{file: sha256} of AUDIT_CODE (the evidence-making code as it is now)."""
    return {f: C.sha256_file(os.path.join(C.PKG, f)) for f in AUDIT_CODE}


def json_key(obj):
    """Stable sha256 of a JSON-able object (cache keys)."""
    return hashlib.sha256(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()
