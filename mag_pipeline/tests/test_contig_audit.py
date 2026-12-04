"""Contract tests for mag_pipeline.contig_audit, steps 2-3 (DESIGN.md sections 4.1-4.5).

Expectations come from DESIGN.md (contracts v1, frozen 2026-12-03) and the module's docstrings,
not from what the code happens to do. Where the code disagrees with the contract the test is kept
and marked xfail(strict=True, reason='suspected bug: ...'): it fails today, and a fix turns it
into an XPASS that fails the run until the marker is removed.

No tool runs (minimap2, skani, CheckM, GUNC) and nothing touches the network; every file is
written under pytest's tmp_path. The pilot run (mag_pipeline/runs/R2A_B_H2O) and the rollout's
depth tables are only read, and the tests that read them skip when they are absent (the pilot
tests also skip when its audit was written by another version of contig_audit.py).

Run from prFBA/:
    ~/Documents/py_venv/bin/python -m pytest -q mag_pipeline/tests/test_contig_audit.py
"""
from __future__ import annotations

import argparse
import collections
import copy
import gzip
import itertools
import json
import math
import os
import random
import shutil
import statistics

import numpy as np
import pytest

from mag_pipeline import common as C
from mag_pipeline import contig_audit as A

P = dict(A.DEFAULT_PARAMS)
PILOT_ITER0 = os.path.join(C.PKG, "runs", "R2A_B_H2O", "iter0")
ROLLOUT_DEPTH = os.path.join(C.ROLLOUT, "R2A_B_H2O", "depth")
FROZEN_DECISIONS = {"KEEP_OWN", "KEEP_NO_EVIDENCE", "KEEP_AMBIGUOUS", "KEEP_SHORT", "KEEP_CAPPED",
                    "KEEP_GUARD", "REMOVE_COMPETITOR", "REMOVE_TAXONOMY", "REMOVE_COMP_COV",
                    "REMOVE_UNALIGNED"}
# per-MAG cap, floor and guards switched off, to look at a rule's own decisions
NO_GUARDS = {"cap_frac": 1.0, "guard_frac": 2.0, "floor_bp": 0, "minority_explained": 0.0}

# ------------------------------------------------------------------------ helpers
def rand_seq(n, gc=0.45, seed=0):
    rng = random.Random(seed)
    return "".join(rng.choice("GC") if rng.random() < gc else rng.choice("AT") for _ in range(n))


_RC = str.maketrans("ACGTN", "TGCAN")


def revcomp(s):
    return s.translate(_RC)[::-1]


OUTLIER_SEQ = ("AACGTTAGGCTTA" * 400)[:5000]     # periodic: a tetranucleotide outlier


def rz(vals, x):
    """DESIGN 4.3 robust z, written out: (x - median) / (1.4826 * MAD)."""
    vals = [v for v in vals if v == v]
    med = statistics.median(vals)
    return (x - med) / (1.4826 * statistics.median(abs(v - med) for v in vals))


def lineage(domain="Bacteria", phylum="Phy1", cls="Cls1", order="Ord1", family="Fam1",
            genus="G1", species=None):
    species = species or f"{genus} sp1"
    return (f"d__{domain};p__{phylum};c__{cls};o__{order};f__{family};g__{genus};"
            f"s__{species}")


def hit(gid, identity, af_query, lin):
    """One translated skani hit as hits_mapped.json holds it."""
    return {"genome_id": gid, "identity": identity, "af_query": af_query, "lineage_gtdb": lin,
            "gtdb_accession": f"GCA_{gid.replace('.', '')}.1"}


def lin_index(lins):
    return A._lineage_index({"_": {"top20": [hit(g, 0.9, 50.0, ln) for g, ln in lins.items()]}})


LINS = {
    "1.1": lineage(genus="G1", species="G1 sp1"),              # the anchor
    "1.5": lineage(genus="G1", species="G1 sp1"),              # another genome of its species
    "1.3": lineage(genus="G1", species="G1 sp2"),              # same genus
    "2.1": lineage(genus="G2"),                                # same family (Fam1)
    "5.1": lineage(phylum="Phy2", cls="Cls2", order="Ord2", family="Fam2", genus="G5"),
    "9.9": lineage(domain="Archaea", phylum="PhyA", cls="ClsA", order="OrdA", family="FamA",
                   genus="GA"),
}
LIN_IDX = lin_index(LINS)


def aln(frac, identity, length):
    """A parse_paf-style per-genome record for a contig of `length` bp."""
    bp = int(round(frac * length))
    return {"aln_bp": bp, "aln_frac": frac, "identity": identity,
            "matches": int(round(bp * identity)), "n_blocks": 1}


def gunc_info(counts, clade=None, level="genus"):
    """One contig as load_gunc_contigs returns it."""
    return {"genome": "x", "level": level, "n_genes": sum(counts.values()),
            "clade": clade or max(counts, key=counts.get), "clade_counts": dict(counts)}


def by_contig(rows):
    return {C.split_contig_name(r["contig"])[1]: r for r in rows}


def channels(r):
    ev = r.get("evidence") or []
    return set(ev.split(";")) - {""} if isinstance(ev, str) else set(ev)


def gather(mag, contigs, *, status="built", anchor="1.1", own_hits=None, comp_hits=None,
           own_gids=None, owners=None, lin_idx=LIN_IDX, depth=None, libs=None, own_lib="S",
           gunc=None, gunc_mag=None, k=0):
    """gather_evidence with defaults for the inputs a test does not care about."""
    if own_gids is None:
        own_gids = {anchor} if anchor else set()
    return A.gather_evidence(k, mag, contigs, status, anchor, own_hits or {}, comp_hits or {},
                             own_gids, owners or {}, lin_idx, depth or {}, libs or [], own_lib,
                             gunc or {}, dict(P), gunc_mag=gunc_mag)


_ids = itertools.count()


def contig_row(mag="S__m", length=5000, mag_status="built", own=None, comp=None, rank=None, **kw):
    """One contig_evidence row (exactly EVIDENCE_COLUMNS), typed like gather_evidence's rows.
    own / comp: (aln_frac, identity) or None; matches and the delta fields follow DESIGN 4.3
    (own_identity 0 when unaligned). Keyword arguments override any field afterwards."""
    r = dict.fromkeys(A.EVIDENCE_COLUMNS)
    built = mag_status == "built"
    r.update(iteration=0, mag=mag, contig=f"{mag}|c{next(_ids)}", length=length,
             mag_status=mag_status, anchor_gid="1.1" if built else None,
             anchor_genus="G1" if built else None, comp_owner="", evidence=[])
    om, oi = 0, 0.0
    if own:
        f, oi = own
        om = int(round(f * length * oi))
        r.update(own_gid="1.1", own_aln_frac=f, own_identity=oi, own_matches=om)
        if f >= P["own_aligned"]:
            r["evidence"].append("own")
    if comp:
        f, ci = comp
        cm = int(round(f * length * ci))
        r.update(comp_gid="2.1", comp_role="hitlist", comp_shared_rank=rank, comp_aln_frac=f,
                 comp_identity=ci, comp_matches=cm, delta_identity=ci - oi,
                 delta_matches_frac=(cm - om) / length)
        if f >= P["comp_frac"]:
            r["evidence"].append("comp")
    r.update(kw)
    return r


def own_background(mag, identity=0.97, mag_status="built", n=20, length=50_000):
    """1 Mb of clean contigs, so the cap, floor and guards stay out of a rule test's way; for a
    built MAG they also set its median own identity."""
    if mag_status == "built":
        return [contig_row(mag, length, own=(0.95, identity)) for _ in range(n)]
    return [contig_row(mag, length, mag_status=mag_status) for _ in range(n)]


def decide_one(r, rule="competitive", median=0.97, params=None):
    """Decision for one row decided inside a large clean MAG whose median own identity is
    `median`."""
    A.decide(own_background(r["mag"], median, r["mag_status"]) + [r], rule, params)
    return r["decision"]


# =========================================================================== contracts
DESIGN_EVIDENCE_COLUMNS = """
iteration mag contig length mag_status anchor_gid anchor_genus
own_gid own_aln_frac own_identity own_matches
comp_gid comp_role comp_owner comp_shared_rank comp_aln_frac comp_identity comp_matches
delta_identity delta_matches_frac
gc gc_z tnf_dist tnf_z
cov_own cov_logratio cov_z cov_profile_z
gunc_level gunc_mag_pass gunc_n_genes gunc_contig_clade gunc_mag_clade gunc_clade_source
gunc_frac_mag_clade gunc_frac_contig_clade
evidence decision rule reason
""".split()


def test_frozen_column_orders():
    assert list(A.EVIDENCE_COLUMNS) == DESIGN_EVIDENCE_COLUMNS
    assert list(A.MAG_SUMMARY_COLUMNS) == (
        "iteration mag mag_status n_contigs bp own_explained_frac median_own_identity n_flagged "
        "bp_flagged n_removed bp_removed frac_bp_removed guard status").split()
    assert list(A.PANEL_COLUMNS) == ["gid", "role", "owner_mags", "gtdb_accession",
                                     "gtdb_lineage", "bp", "n_contigs"]


def test_default_parameters_are_the_design_starting_values():
    want = {"comp_genera": 8, "comp_af_min": 1.0, "preset": "asm20",
            "mm_args": ["--secondary=yes", "-N", "50", "-p", "0.5"],
            "own_aligned": 0.10, "keep_own_frac": 0.50, "keep_own_id_slack": 0.01,
            "comp_frac": 0.30, "delta_id": 0.03, "delta_matches": 0.10,
            "noown_median_slack": 0.02, "abstained_comp_id": 0.95, "abstained_comp_frac": 0.50,
            "tax_min_genes": 3, "tax_max_frac": 1 / 3, "tax_alt_min_frac": 0.5,
            "tnf_z": 3.0, "cov_z": 3.0, "cov_profile_z": 3.0, "min_len_comp_cov": 2500,
            "informative_depth": 1.0, "literal_own_frac": 0.10, "cap_frac": 0.25,
            "guard_frac": 0.50, "floor_bp": 100_000, "minority_explained": 0.50}
    for k, v in want.items():
        assert A.DEFAULT_PARAMS[k] == (v if isinstance(v, (str, list)) else pytest.approx(v)), k
    json.dumps(A.DEFAULT_PARAMS)                       # rules take a parameter JSON (DESIGN 4.4)
    assert set(A.RULES) == {"literal", "competitive", "combined"}
    assert A.DEFAULT_RULE in A.RULES and A.DEFAULT_RULE != "literal"   # literal: never the default


# ============================================================================ parse_paf
Q = "S__m|NODE_1"


def paf_line(q, qlen, qs, qe, target, matches, block_len):
    return "\t".join(map(str, (q, qlen, qs, qe, "+", target, 1_000_000, 1000, 1000 + qe - qs,
                               matches, block_len, 60, "tp:A:P", "cm:i:100"))) + "\n"


def parse(tmp_path, lines, name="x.paf", gz=False):
    path = tmp_path / name
    with (gzip.open(path, "wt") if gz else open(path, "w")) as fh:
        fh.writelines(lines)
    return A.parse_paf(str(path))


def test_parse_paf_single_block(tmp_path):
    out = parse(tmp_path, [paf_line(Q, 1000, 100, 600, "11.1|ACC1", 450, 500)])
    g = out[Q]["11.1"]
    assert g["aln_bp"] == 500 and g["aln_frac"] == pytest.approx(0.5)
    assert g["identity"] == pytest.approx(0.9) and g["matches"] == 450 and g["n_blocks"] == 1
    assert set(out[Q]) == {"11.1"}


def test_parse_paf_groups_reference_contigs_by_genome(tmp_path):
    q2 = "S__m|NODE_2"
    out = parse(tmp_path, [
        paf_line(Q, 2000, 0, 800, "11.1|ACC1", 790, 800),
        paf_line(Q, 2000, 1000, 1600, "11.1|ACC2", 570, 600),       # same genome, other contig
        paf_line(Q, 2000, 0, 300, "22.2|ACC|with|bars", 270, 300),  # gid = text before the 1st '|'
        paf_line(q2, 500, 0, 500, "11.1|ACC1", 490, 500)])
    g = out[Q]["11.1"]
    assert (g["aln_bp"], g["matches"], g["n_blocks"]) == (1400, 1360, 2)
    assert g["aln_frac"] == pytest.approx(0.7) and g["identity"] == pytest.approx(1360 / 1400)
    assert set(out[Q]) == {"11.1", "22.2"}
    assert out[Q]["22.2"]["identity"] == pytest.approx(0.9)
    assert out[q2]["11.1"]["matches"] == 490 and out[q2]["11.1"]["aln_frac"] == pytest.approx(1.0)
    assert out[q2]["11.1"]["identity"] == pytest.approx(0.98)


def test_parse_paf_union_counts_overlapping_bases_once(tmp_path):
    # two blocks overlapping by 50 bp (<= 10% of either): both kept, the overlap counted once;
    # the second block counts only its matches on its 950 uncovered bp (990 * 950 // 1000)
    out = parse(tmp_path, [paf_line(Q, 2000, 0, 1000, "11.1|A", 990, 1000),
                           paf_line(Q, 2000, 950, 2000, "11.1|A", 1000, 1050)])
    g = out[Q]["11.1"]
    assert g["n_blocks"] == 2 and g["aln_bp"] == 2000 and g["aln_frac"] == pytest.approx(1.0)
    assert g["matches"] == 1000 + 940 and g["identity"] == pytest.approx(1990 / 2050)


def test_parse_paf_greedy_best_block_first(tmp_path):
    out = parse(tmp_path, [
        paf_line(Q, 3000, 0, 1000, "11.1|A", 900, 1000),      # listed first, fewer matches
        paf_line(Q, 3000, 100, 1100, "11.1|B", 950, 1000),    # best block; overlaps the first by 90%
        paf_line(Q, 3000, 200, 400, "11.1|A", 150, 200),      # inside the best block
        paf_line(Q, 3000, 1500, 2000, "11.1|A", 480, 500)])   # disjoint
    g = out[Q]["11.1"]
    assert g["n_blocks"] == 2 and g["matches"] == 950 + 480
    assert g["aln_bp"] == 1100 + 500                    # union over all blocks, dropped ones too
    # identity over the kept blocks (parse_paf docstring; DESIGN 4.2 does not say which blocks)
    assert g["identity"] == pytest.approx((950 + 480) / 1500)


@pytest.mark.parametrize("q_start,kept", [(900, True), (899, False)])
def test_parse_paf_overlap_threshold_is_ten_percent(tmp_path, q_start, kept):
    # the second block overlaps the first by 100 bp (= 10%: kept) or 101 bp (> 10%: dropped);
    # the 10% tolerance and identity over the kept blocks are in parse_paf's docstring
    out = parse(tmp_path, [paf_line(Q, 3000, 0, 1000, "11.1|A", 1000, 1000),
                           paf_line(Q, 3000, q_start, q_start + 1000, "11.1|A", 990, 1000)])
    g = out[Q]["11.1"]
    assert g["n_blocks"] == (2 if kept else 1)
    assert g["matches"] == (1000 + 990 * 900 // 1000 if kept else 1000)   # clipped to 900 new bp
    assert g["identity"] == pytest.approx(1990 / 2000 if kept else 1.0)


def test_parse_paf_aln_frac_is_the_union_over_all_blocks(tmp_path):
    out = parse(tmp_path, [paf_line(Q, 2000, 0, 1000, "11.1|A", 990, 1000),
                           paf_line(Q, 2000, 500, 2000, "11.1|A", 1400, 1500)])
    g = out[Q]["11.1"]
    assert g["matches"] == 1400                          # the 990-match block overlaps by 50%
    assert g["aln_frac"] == pytest.approx(1.0)           # union over all blocks: [0, 2000)


def test_parse_paf_overlap_is_measured_against_the_kept_union(tmp_path):
    out = parse(tmp_path, [
        paf_line(Q, 12000, 1090, 11090, "11.1|A", 9900, 10000),  # best block: kept
        paf_line(Q, 12000, 1000, 1100, "11.1|A", 99, 100),       # overlaps it by 10 bp = 10%: kept
        paf_line(Q, 12000, 100, 1100, "11.1|A", 90, 1000)])      # kept union covers 100 bp = 10% of it
    g = out[Q]["11.1"]
    # all three kept; the two later blocks count matches on their uncovered parts only
    assert g["n_blocks"] == 3 and g["matches"] == 9900 + 99 * 90 // 100 + 90 * 900 // 1000
    assert g["matches"] <= 12000 and g["aln_bp"] == 11090 - 100


def test_parse_paf_reads_gzip_and_skips_short_lines(tmp_path):
    out = parse(tmp_path, ["not\ta\tpaf\tline\n", "\n", paf_line(Q, 1000, 0, 500, "11.1|A", 480, 500)],
                name="x.paf.gz", gz=True)
    assert list(out) == [Q] and out[Q]["11.1"]["matches"] == 480


# ============================================================================= robust_z
def test_robust_z_is_median_and_scaled_mad():
    vals = [1.0, 2.0, 3.0, 4.0, 5.0]                     # median 3, MAD 1
    assert A.robust_z(vals, 5.0) == pytest.approx(2 / 1.4826)
    assert A.robust_z(vals, 1.0) == pytest.approx(-2 / 1.4826)
    assert A.robust_z(vals, 3.0) == pytest.approx(0.0)
    assert A.robust_z(vals, 10.0) == pytest.approx(7 / 1.4826)   # x need not be in the list
    assert A.robust_z([3.0, 1.0, 5.0, 2.0, 4.0], 5.0) == pytest.approx(2 / 1.4826)


def test_robust_z_ignores_nan():
    vals = [1.0, float("nan"), 2.0, 3.0, 4.0, float("nan"), 5.0]
    assert A.robust_z(vals, 5.0) == pytest.approx(2 / 1.4826)


@pytest.mark.parametrize("vals,x", [([], 5.0), ([1.0], 1.0), ([1.0, 7.0], 7.0),
                                    ([1.0, float("nan"), 7.0], 1.0), ([2.0, 2.0], 2.0)])
def test_robust_z_on_fewer_than_three_values_is_no_outlier_signal(vals, x):
    # in every call x is one of the MAG's own values; two contigs cannot make one an outlier
    # (the formula gives |z| = 0.674 for two distinct values)
    z = A.robust_z(vals, x)
    assert z is None or abs(z) < P["tnf_z"]


def test_robust_z_with_zero_mad():
    # most contigs identical (MAD 0): a contig at the median is not outlying, one off it is
    vals = [0.2, 0.4, 0.4, 0.4, 0.4, 0.6]
    z0 = A.robust_z(vals, 0.4)
    assert z0 is None or abs(z0) < 3
    hi, lo = A.robust_z(vals, 0.6), A.robust_z(vals, 0.2)
    assert hi >= 3 and lo <= -3                       # the formula's limit is +/- infinity
    assert not (math.isnan(hi) or math.isnan(lo))


# ============================================================================== tnf_clr
def test_tnf_clr_is_a_centered_136_vector():
    v = A.tnf_clr(rand_seq(5000, seed=1))
    assert v.shape == (136,)
    assert abs(float(v.sum())) < 1e-9


@pytest.mark.parametrize("seed,gc", [(1, 0.3), (2, 0.5), (3, 0.7)])
def test_tnf_clr_is_reverse_complement_invariant(seed, gc):
    s = rand_seq(3000, gc=gc, seed=seed)
    np.testing.assert_allclose(A.tnf_clr(s), A.tnf_clr(revcomp(s)), atol=1e-12)
    s = "ACGTNNACGTTTGCAGGA" * 40 + OUTLIER_SEQ[:333]
    np.testing.assert_allclose(A.tnf_clr(s), A.tnf_clr(revcomp(s)), atol=1e-12)


@pytest.mark.parametrize("seq", ["", "A", "AC", "ACG", "NNNNNNNN", "ACGNACGNACG"])
def test_tnf_clr_without_any_tetranucleotide_is_zero(seq):
    v = A.tnf_clr(seq)
    assert v.shape == (136,) and not np.any(v)


def test_tnf_clr_counts_with_a_pseudocount_of_one():
    # 'AAAAAAAA' holds five AAAA 4-mers (AAAA and TTTT share one canonical bin): counts 6, 1 x 135
    v = A.tnf_clr("AAAAAAAA")
    assert sorted(v)[-1] == pytest.approx(math.log(6) * 135 / 136)
    assert np.sum(np.isclose(v, -math.log(6) / 136)) == 135
    np.testing.assert_allclose(A.tnf_clr("TTTTTTTT"), v)
    # 4-mers spanning a non-ACGT base are not counted: two AAAA 4-mers either way
    np.testing.assert_allclose(A.tnf_clr("AAAANAAAA"), A.tnf_clr("AAAAA"))


# ============================================================================== gc_frac
@pytest.mark.parametrize("seq,gc", [("GGCC", 1.0), ("AATT", 0.0), ("ACGT", 0.5),
                                    ("ACGTNN", 0.5), ("GGGA", 0.75)])
def test_gc_frac(seq, gc):
    assert A.gc_frac(seq) == pytest.approx(gc)


@pytest.mark.parametrize("seq", ["", "NNNN"])
def test_gc_frac_without_bases_is_nan(seq):
    assert math.isnan(A.gc_frac(seq))


# =========================================================================== load_depth
def write_depth(d, lib, rows, suffix=".d1000.txt"):
    """A jgi_summarize_bam_contig_depths table as the rollout writes it (one BAM per file)."""
    with open(os.path.join(d, f"{lib}{suffix}"), "w") as fh:
        fh.write(f"contigName\tcontigLen\ttotalAvgDepth\t{lib}.bam\t{lib}.bam-var\n")
        for contig, length, depth, var in rows:
            fh.write(f"{contig}\t{length}\t{depth}\t{depth}\t{var}\n")


def test_load_depth_reads_every_lib_d1000_table(tmp_path):
    d = tmp_path / "depth"
    d.mkdir()
    write_depth(d, "LibB", [("NODE_1", 5000, 12.5, 99.0), ("NODE_2", 1500, 0.25, 7.0)])
    write_depth(d, "LibA", [("NODE_1", 5000, 3.0, 50.0), ("NODE_3", 1200, 8.0, 1.0)])
    write_depth(d, "LibA", [("NODE_1", 5000, 777.0, 1.0)], suffix=".d2500.txt")   # not d1000
    (d / "LibA.d1000.log").write_text("log\n")
    (d / "abund_LibA.txt").write_text("NODE_1\t3.0\n")
    (d / "metabat_depth.txt").write_text("contigName\tcontigLen\ttotalAvgDepth\n")
    depth, libs = A.load_depth(str(d))
    assert sorted(libs) == ["LibA", "LibB"]
    assert depth == {"NODE_1": {"LibA": 3.0, "LibB": 12.5}, "NODE_2": {"LibB": 0.25},
                     "NODE_3": {"LibA": 8.0}}


def test_load_depth_without_tables(tmp_path):
    assert A.load_depth(None) == ({}, [])
    assert A.load_depth(str(tmp_path / "absent")) == ({}, [])
    (tmp_path / "empty").mkdir()
    assert A.load_depth(str(tmp_path / "empty")) == ({}, [])


def test_load_depth_on_a_copy_of_the_rollout_format(tmp_path):
    src = os.path.join(ROLLOUT_DEPTH, "R2A_B_H2O.d1000.txt")
    if not os.path.exists(src):
        pytest.skip("rollout depth table not present")
    with open(src) as fh:                                   # read-only: copy the head to tmp
        head = [next(fh) for _ in range(6)]
    d = tmp_path / "depth"
    d.mkdir()
    (d / "R2A_B_H2O.d1000.txt").write_text("".join(head))
    cols = head[0].rstrip("\n").split("\t")
    want = {}
    for line in head[1:]:
        row = dict(zip(cols, line.rstrip("\n").split("\t")))
        want[row["contigName"]] = {"R2A_B_H2O": float(row["R2A_B_H2O.bam"])}
    assert A.load_depth(str(d)) == (want, ["R2A_B_H2O"])


# ============================================================================ GUNC input
MAXCSS_HEADER = ["genome", "n_genes_called", "n_genes_mapped", "n_contigs", "taxonomic_level",
                 "proportion_genes_retained_in_major_clades", "genes_retained_index",
                 "clade_separation_score", "contamination_portion", "n_effective_surplus_clades",
                 "mean_hit_identity", "reference_representation_score", "pass.GUNC"]


def write_gunc_dir(root, genomes):
    """genomes {mag: (maxCSS level, pass, [(contig, tax_level, assignment, n_genes)])} in
    GUNC 1.1.1's --contig_taxonomy_output layout (plus files the reader must ignore)."""
    gd = root / "gunc"
    (gd / "gunc_output").mkdir(parents=True)
    (gd / "diamond_output").mkdir()
    with open(gd / "GUNC.progenomes_2.1.maxCSS_level.tsv", "w") as fh:
        fh.write("\t".join(MAXCSS_HEADER) + "\n")
        for m, (level, passed, _) in genomes.items():
            fh.write("\t".join([m, "100", "90", "10", level, "0.9", "0.8", "0.7", "0.4", "1.5",
                                "0.6", "0.6", str(passed)]) + "\n")
    for m, (_, _, rows) in genomes.items():
        with open(gd / "gunc_output" / f"{m}.contig_assignments.tsv", "w") as fh:
            fh.write("contig\ttax_level\tassignment\tcount_of_genes_assigned\n")
            for r in rows:
                fh.write("\t".join(map(str, r)) + "\n")
        (gd / "gunc_output" / f"{m}.progenomes_2.1.all_levels.tsv").write_text(
            f"genome\ttaxonomic_level\n{m}\tkingdom\n")
        (gd / "diamond_output" / f"{m}.diamond.progenomes_2.1.out").write_text("x\n")
    return str(gd)


def test_load_gunc_counts_genes_at_the_maxcss_level(tmp_path):
    gd = write_gunc_dir(tmp_path, {"S__m": ("genus", False, [
        ("NODE_1", "kingdom", "2 Bacteria", 6),
        ("NODE_1", "phylum", "976 Bacteroidetes", 5), ("NODE_1", "phylum", "1224 Proteobacteria", 1),
        ("NODE_1", "genus", "g1", 1), ("NODE_1", "genus", "g2", 4),
        ("NODE_2", "kingdom", "2 Bacteria", 3), ("NODE_2", "genus", "g1", 3)])})
    got = A.load_gunc_contigs(gd)
    assert set(got) == {"NODE_1", "NODE_2"}
    assert got["NODE_1"]["level"] == "genus" and got["NODE_1"]["n_genes"] == 5
    assert got["NODE_1"]["clade"] == "g2" and got["NODE_1"]["clade_counts"] == {"g1": 1, "g2": 4}
    assert got["NODE_2"]["n_genes"] == 3 and got["NODE_2"]["clade"] == "g1"
    mags = A.load_gunc_mags(gd)
    assert mags["S__m"]["pass"] is False and mags["S__m"]["level"] == "genus"
    assert A.load_gunc_contigs(str(tmp_path / "absent")) == {}
    assert A.load_gunc_mags(str(tmp_path / "absent")) == {}


def test_load_gunc_on_a_copy_of_pilot_output(tmp_path):
    src = os.path.join(PILOT_ITER0, "qc", "gunc")
    mag = "R2A_B_H2O__concoct.bin.031_sub"
    table = os.path.join(src, "GUNC.progenomes_2.1.maxCSS_level.tsv")
    ca = os.path.join(src, "gunc_output", f"{mag}.contig_assignments.tsv")
    if not (os.path.exists(table) and os.path.exists(ca)):
        pytest.skip("pilot GUNC output not present")
    gd = tmp_path / "gunc"
    (gd / "gunc_output").mkdir(parents=True)
    shutil.copyfile(table, gd / os.path.basename(table))
    shutil.copyfile(ca, gd / "gunc_output" / os.path.basename(ca))
    level = next(r["taxonomic_level"] for r in C.read_tsv(table) if r["genome"] == mag)
    want = collections.defaultdict(collections.Counter)
    for r in C.read_tsv(ca):
        if r["tax_level"] == level:
            want[r["contig"]][r["assignment"]] += float(r["count_of_genes_assigned"])
    got = A.load_gunc_contigs(str(gd))
    assert want and set(got) == set(want)
    for c, cnt in want.items():
        assert got[c]["level"] == level
        assert got[c]["n_genes"] == pytest.approx(sum(cnt.values()))
        assert cnt[got[c]["clade"]] == max(cnt.values())
        assert got[c]["clade_counts"] == pytest.approx(dict(cnt))


# ========================================================================== build_panel
def panel_fixture():
    L = lineage
    sel = {"S__A": {"selected": [{"genome_id": "1.1"}], "tier": "species"},
           "S__B": {"selected": [{"genome_id": "6.1"}], "tier": "species"},
           "S__C": {"selected": [], "tier": "below"},                     # abstained
           "S__D": {"selected": [{"genome_id": "9.1"}], "tier": "species"}}  # built, not audited
    mapped = {
        "S__A": {"top20": list(reversed([         # best-first must not rely on the list order
            hit("1.1", 0.98, 60.0, L(genus="G1", species="G1 sp1")),     # A's own reference
            hit("1.2", 0.975, 55.0, L(genus="G1", species="G1 sp1")),    # anchor's species
            hit("1.3", 0.90, 30.0, L(genus="G1", species="G1 sp2")),     # the same-genus slot
            hit("1.4", 0.89, 40.0, L(genus="G1", species="G1 sp3")),     # slot already taken
            hit("2.0", 0.88, 0.5, L(genus="G2", species="G2 sp0")),      # AF_query < 1%
            hit("2.1", 0.86, 20.0, L(genus="G2")),                       # best G2 hit with AF >= 1%
            hit("2.2", 0.85, 25.0, L(genus="G2", species="G2 sp2")),
            hit("3.1", 0.84, 1.0, L(genus="G3")),                        # AF_query exactly 1%
            hit("4.1", 0.83, 5.0, L(phylum="Phy2", genus="G4")),
        ]))},
        "S__B": {"top20": [hit("6.1", 0.97, 70.0, L(genus="G6")),
                           hit("7.1", 0.85, 10.0, L(genus="G7"))]},
        "S__C": {"top20": [hit("8.1", 0.80, 10.0, L(genus="G1", species="G1 sp9")),
                           hit("8.2", 0.79, 12.0, L(genus="G1", species="G1 sp8")),
                           hit("7.2", 0.78, 10.0, L(genus="G7", species="G7 sp2"))]},
        "S__D": {"top20": [hit("9.1", 0.99, 80.0, L(genus="G9"))]},
    }
    return sel, mapped


def test_build_panel_roles():
    sel, mapped = panel_fixture()
    panel, own, comp = A.build_panel(["S__A", "S__B", "S__C"], sel, mapped,
                                     A._lineage_index(mapped), dict(P))
    assert {m: list(v) for m, v in own.items() if v} == \
        {"S__A": ["1.1"], "S__B": ["6.1"], "S__D": ["9.1"]}      # every built MAG's selection
    assert not own.get("S__C")
    roles = {g: v["roles"] for g, v in panel.items()}
    # own for the MAG that selected it; every audited MAG sees other MAGs' own refs as competitors
    assert roles["1.1"] == {"S__A": "own", "S__B": "other_mag_ref", "S__C": "other_mag_ref"}
    assert roles["6.1"] == {"S__B": "own", "S__A": "other_mag_ref", "S__C": "other_mag_ref"}
    assert roles["9.1"] == {"S__D": "own", "S__A": "other_mag_ref", "S__B": "other_mag_ref",
                            "S__C": "other_mag_ref"}
    hitlist = {m: sorted(g for g, r in roles.items() if r.get(m) == "hitlist")
               for m in ("S__A", "S__B", "S__C")}
    # A: best other-species hit of the anchor genus + best hit (AF >= 1%) of each other genus;
    # C (abstained, no anchor genus): best hit of every genus
    assert hitlist == {"S__A": ["1.3", "2.1", "3.1", "4.1"], "S__B": ["7.1"],
                       "S__C": ["7.2", "8.1"]}
    assert not {"1.2", "1.4", "2.0", "2.2", "8.2"} & set(panel)
    assert set(comp["S__A"]) == {"1.3", "2.1", "3.1", "4.1", "6.1", "9.1"}
    assert set(comp["S__B"]) == {"1.1", "7.1", "9.1"}
    assert set(comp["S__C"]) == {"1.1", "6.1", "7.2", "8.1", "9.1"}


def test_build_panel_comp_genera_cap_keeps_the_best_genera():
    L = lineage
    sel = {"S__A": {"selected": [{"genome_id": "1.1"}]}}
    mapped = {"S__A": {"top20": [hit("1.1", 0.98, 60.0, L(genus="G1")),
                                 hit("5.1", 0.80, 20.0, L(genus="G5")),
                                 hit("2.2", 0.85, 20.0, L(genus="G2", species="G2 sp2")),
                                 hit("2.1", 0.86, 20.0, L(genus="G2")),
                                 hit("4.1", 0.83, 20.0, L(genus="G4")),
                                 hit("3.1", 0.84, 20.0, L(genus="G3"))]}}
    _, _, comp = A.build_panel(["S__A"], sel, mapped, A._lineage_index(mapped),
                               {**P, "comp_genera": 2})
    assert set(comp["S__A"]) == {"2.1", "3.1"}       # G2 counted once; G4, G5 beyond the cap


def test_build_panel_shared_own_reference_is_never_a_competitor():
    sel = {"S__E": {"selected": [{"genome_id": "10.1"}]},
           "S__F": {"selected": [{"genome_id": "10.1"}]}}         # conspecific MAGs
    mapped = {m: {"top20": [hit("10.1", 0.99, 90.0, lineage(genus="G10"))]} for m in sel}
    panel, _, comp = A.build_panel(["S__E", "S__F"], sel, mapped, A._lineage_index(mapped),
                                   dict(P))
    assert panel["10.1"]["roles"] == {"S__E": "own", "S__F": "own"}
    assert comp == {"S__E": [], "S__F": []}


def test_build_panel_other_mags_reference_found_in_the_hit_list():
    L = lineage
    sel = {"S__A": {"selected": [{"genome_id": "1.1"}]},
           "S__B": {"selected": [{"genome_id": "6.1"}]}}
    mapped = {"S__A": {"top20": [hit("1.1", 0.98, 60.0, L(genus="G1")),
                                 hit("6.1", 0.85, 30.0, L(genus="G6"))]},
              "S__B": {"top20": [hit("6.1", 0.97, 70.0, L(genus="G6"))]}}
    panel, _, comp = A.build_panel(["S__A", "S__B"], sel, mapped, A._lineage_index(mapped),
                                   dict(P))
    assert "6.1" in comp["S__A"] and panel["6.1"]["roles"]["S__B"] == "own"
    assert panel["6.1"]["roles"]["S__A"] in ("hitlist", "other_mag_ref")   # precedence unspecified


# ======================================================================= gather_evidence
OWNERS = {"1.1": {"S__m1": "own"}, "1.3": {"S__m1": "hitlist"}, "1.5": {"S__m1": "hitlist"},
          "9.9": {"S__m1": "hitlist"},
          "2.1": {"S__m1": "other_mag_ref", "S__m3": "own", "S__m2": "own"},
          "5.1": {"S__m4": "hitlist"}}                 # in the panel through S__m4's hit list


def test_gather_evidence_placement_fields():
    mag = "S__m1"
    lens = {"c1": 3000, "c2": 2600, "c3": 1200, "c4": 5000, "c5": 2000, "c6": 1500}
    contigs = [(C.contig_name(mag, c), rand_seq(n, seed=i)) for i, (c, n) in enumerate(lens.items())]
    nm = {c: C.contig_name(mag, c) for c in lens}
    own_hits = {nm["c1"]: {"1.1": aln(0.9, 0.98, 3000),
                           "1.3": aln(1.0, 0.999, 3000)},   # not an own reference: ignored
                nm["c3"]: {"1.1": aln(0.05, 0.90, 1200)}}
    comp_hits = {nm["c1"]: {"1.1": aln(1.0, 0.99, 3000),    # own reference: never the competitor
                            "1.3": aln(0.7, 0.99, 3000),    # higher identity, fewer matches
                            "2.1": aln(0.9, 0.93, 3000)},   # most matches among non-own genomes
                 nm["c2"]: {"5.1": aln(0.8, 0.90, 2600)},
                 nm["c3"]: {"1.5": aln(0.6, 0.995, 1200)},
                 nm["c5"]: {"9.9": aln(0.9, 0.85, 2000)},
                 nm["c6"]: {"7.7": aln(0.5, 0.80, 1500)}}   # lineage unknown
    rows = gather(mag, contigs, own_hits=own_hits, comp_hits=comp_hits, owners=OWNERS, k=3)
    assert all(set(r) == set(A.EVIDENCE_COLUMNS) for r in rows)
    r = by_contig(rows)
    assert set(r) == set(lens)
    for c, n in lens.items():
        assert (r[c]["iteration"], r[c]["mag"], r[c]["length"], r[c]["mag_status"]) == \
            (3, mag, n, "built")
        assert (r[c]["anchor_gid"], r[c]["anchor_genus"]) == ("1.1", "G1")
    c1 = r["c1"]
    assert (c1["own_gid"], c1["own_aln_frac"], c1["own_identity"], c1["own_matches"]) == \
        ("1.1", 0.9, 0.98, 2646)
    assert (c1["comp_gid"], c1["comp_role"], c1["comp_shared_rank"]) == \
        ("2.1", "other_mag_ref", "family")
    assert set(c1["comp_owner"].split(";")) == {"S__m2", "S__m3"}     # every owning MAG
    assert (c1["comp_aln_frac"], c1["comp_identity"], c1["comp_matches"]) == (0.9, 0.93, 2511)
    assert c1["delta_identity"] == pytest.approx(0.93 - 0.98)
    assert c1["delta_matches_frac"] == pytest.approx((2511 - 2646) / 3000)
    assert "own" in channels(c1) and channels(c1) <= {"own", "comp"}
    c2 = r["c2"]                                    # unaligned: own_identity counts as 0
    assert c2["own_gid"] is None and c2["own_aln_frac"] is None and c2["own_matches"] is None
    assert (c2["comp_gid"], c2["comp_role"], c2["comp_shared_rank"]) == ("5.1", "panel", "domain")
    assert not c2["comp_owner"]
    assert c2["delta_identity"] == pytest.approx(0.90)
    assert c2["delta_matches_frac"] == pytest.approx(1872 / 2600)
    assert channels(c2) == {"comp"}
    c3 = r["c3"]                                    # weak own alignment: below the own channel
    assert (c3["own_gid"], c3["own_aln_frac"], c3["own_matches"]) == ("1.1", 0.05, 54)
    assert (c3["comp_gid"], c3["comp_role"], c3["comp_shared_rank"]) == ("1.5", "hitlist", "species")
    assert c3["delta_identity"] == pytest.approx(0.995 - 0.90)
    assert c3["delta_matches_frac"] == pytest.approx((716 - 54) / 1200)
    assert "own" not in channels(c3)                 # own_aln_frac 0.05 < 0.10
    c4 = r["c4"]                                    # no alignment at all
    for f in ("own_gid", "own_aln_frac", "own_identity", "comp_gid", "comp_aln_frac",
              "comp_identity", "comp_shared_rank", "delta_identity", "delta_matches_frac"):
        assert c4[f] is None, f
    assert not c4["comp_role"] and not c4["comp_owner"] and not channels(c4)
    assert r["c5"]["comp_gid"] == "9.9" and r["c5"]["comp_shared_rank"] == A.NO_SHARED_RANK
    assert r["c6"]["comp_gid"] == "7.7" and not r["c6"]["comp_shared_rank"]   # lineage unknown
    assert r["c6"]["comp_role"] == "panel"


def test_gather_evidence_abstained_mag():
    mag = "S__ab"
    contigs = [(C.contig_name(mag, "c1"), rand_seq(3000, seed=31)),
               (C.contig_name(mag, "c2"), rand_seq(2000, seed=32))]
    comp_hits = {contigs[0][0]: {"1.1": aln(1.0, 0.99, 3000), "2.1": aln(0.5, 0.90, 3000)}}
    owners = {"1.1": {"S__m1": "own", mag: "other_mag_ref"}, "2.1": {mag: "hitlist"}}
    r = by_contig(gather(mag, contigs, status="abstained", anchor=None, comp_hits=comp_hits,
                         owners=owners))
    for c in ("c1", "c2"):
        assert r[c]["mag_status"] == "abstained"
        assert r[c]["anchor_gid"] is None and r[c]["anchor_genus"] is None
        assert r[c]["own_gid"] is None and r[c]["own_aln_frac"] is None
        assert not r[c]["comp_shared_rank"]
    c1 = r["c1"]
    assert (c1["comp_gid"], c1["comp_role"], c1["comp_owner"]) == ("1.1", "other_mag_ref", "S__m1")
    assert c1["delta_identity"] == pytest.approx(0.99)
    assert c1["delta_matches_frac"] == pytest.approx(2970 / 3000)
    assert r["c2"]["comp_gid"] is None


def test_gather_evidence_composition_fields():
    mag = "S__cmp"
    seqs = {"a": rand_seq(4000, seed=11), "b": rand_seq(3000, seed=12),
            "c": rand_seq(2500, seed=13),            # exactly the TNF minimum
            "d": rand_seq(6000, seed=14),
            "e": rand_seq(2499, seed=15),            # one base short of it
            "f": OUTLIER_SEQ,                        # composition outlier
            "n": "N" * 1500}                         # no bases: GC undefined
    r = by_contig(gather(mag, [(C.contig_name(mag, c), s) for c, s in seqs.items()]))
    gcs = {c: A.gc_frac(s) for c, s in seqs.items()}
    finite = [v for v in gcs.values() if v == v]
    for c in seqs:
        if c == "n":
            assert r[c]["gc"] is None or math.isnan(r[c]["gc"])
            assert r[c]["gc_z"] is None or math.isnan(r[c]["gc_z"])
        else:
            assert r[c]["gc"] == pytest.approx(gcs[c])
            assert r[c]["gc_z"] == pytest.approx(rz(finite, gcs[c]))
    prof = {c: A.tnf_clr(s) for c, s in seqs.items() if len(s) >= 2500}
    assert sorted(prof) == ["a", "b", "c", "d", "f"]
    centroid = np.median(np.array(list(prof.values())), axis=0)   # coordinate-wise median
    dist = {c: float(np.linalg.norm(v - centroid)) for c, v in prof.items()}
    for c in prof:
        assert r[c]["tnf_dist"] == pytest.approx(dist[c])
        assert r[c]["tnf_z"] == pytest.approx(rz(list(dist.values()), dist[c]))
    for c in ("e", "n"):
        assert r[c]["tnf_dist"] is None and r[c]["tnf_z"] is None
    assert r["f"]["tnf_z"] >= 3
    for c in seqs:                                   # no depth tables: no coverage fields
        assert all(r[c][f] is None for f in ("cov_own", "cov_logratio", "cov_z", "cov_profile_z"))


def test_gather_evidence_coverage_in_the_own_library():
    mag = "S__cov"
    own_depth = {"x1": 10.0, "x2": 20.0, "x3": 40.0, "x4": 80.0, "x5": 1280.0}
    depth = {c: {"S": d, "T": 5.0} for c, d in own_depth.items()}
    depth["x6"] = {"T": 5.0}                         # no entry in the own library
    names = list(own_depth) + ["x6", "sh"]           # 'sh' is not in the depth tables
    contigs = [(C.contig_name(mag, c), rand_seq(800 if c == "sh" else 3000, seed=40 + i))
               for i, c in enumerate(names)]
    r = by_contig(gather(mag, contigs, depth=depth, libs=["S", "T"], own_lib="S"))
    logs = {c: math.log2(d) for c, d in own_depth.items()}
    med = statistics.median(logs.values())           # log2 of the MAG median (40x)
    for c, d in own_depth.items():
        assert r[c]["cov_own"] == pytest.approx(d, rel=1e-6)
        assert r[c]["cov_logratio"] == pytest.approx(logs[c] - med, abs=2e-3)
        assert r[c]["cov_z"] == pytest.approx(rz(list(logs.values()), logs[c]), abs=1e-2)
    assert r["x5"]["cov_logratio"] == pytest.approx(5.0, abs=2e-3) and r["x5"]["cov_z"] >= 3
    for c in ("x6", "sh"):
        assert r[c]["cov_own"] is None and r[c]["cov_logratio"] is None and r[c]["cov_z"] is None
    assert r["sh"]["cov_profile_z"] is None


def test_gather_evidence_cov_profile_uses_only_informative_libraries():
    # S, T: covered (median 20x, 50x); U: median 0.2x, not informative; V: median exactly 1x
    mag = "S__prof"
    depth = {"p1": {"S": 20, "T": 50, "U": 0.2, "V": 1},
             "p2": {"S": 22, "T": 45, "U": 0.2, "V": 1},
             "p3": {"S": 18, "T": 55, "U": 0.2, "V": 1},
             "p4": {"S": 20, "T": 50, "U": 0.2, "V": 1},     # = p1
             "p5": {"S": 20, "T": 50, "U": 25.0, "V": 1},    # = p1 except in U
             "p6": {"S": 20, "T": 50, "U": 0.2, "V": 16},    # off only in V
             "p7": {"S": 200, "T": 5, "U": 0.2, "V": 1}}     # off in S and T
    libs = ["S", "T", "U", "V"]
    contigs = [(C.contig_name(mag, c), rand_seq(3000, seed=60 + i)) for i, c in enumerate(depth)]
    r = by_contig(gather(mag, contigs, depth=depth, libs=libs, own_lib="S"))
    z = {c: r[c]["cov_profile_z"] for c in depth}
    assert z["p5"] == pytest.approx(z["p1"], abs=1e-9) and z["p4"] == pytest.approx(z["p1"], abs=1e-9)
    assert z["p6"] >= 3 and z["p7"] >= 3
    assert abs(z["p2"]) < 3 and abs(z["p3"]) < 3
    # the contract value: RMS log2 ratio to the per-library MAG median over S, T and V
    med = {lib: statistics.median(d[lib] for d in depth.values()) for lib in libs}
    inf = [lib for lib in libs if med[lib] >= 1.0]
    assert inf == ["S", "T", "V"]
    dist = {c: math.sqrt(sum(math.log2(d[lib] / med[lib]) ** 2 for lib in inf) / len(inf))
            for c, d in depth.items()}
    for c in depth:
        assert z[c] == pytest.approx(rz(list(dist.values()), dist[c]), rel=0.05, abs=0.05)


def test_gather_evidence_cov_profile_needs_an_informative_library():
    mag = "S__low"
    depth = {f"q{i}": {"S": 0.5 + 0.01 * i, "T": 0.2} for i in range(5)}
    contigs = [(C.contig_name(mag, c), rand_seq(3000, seed=70 + i)) for i, c in enumerate(depth)]
    rows = gather(mag, contigs, depth=depth, libs=["S", "T"], own_lib="S")
    assert all(r["cov_profile_z"] is None for r in rows)


def _gunc_mag(o2_frac):
    """Own-placed o1 (2 genes in Y) and o2 (1 gene in Y, own_aln_frac o2_frac); o3 is aligned
    below 0.10; x1, x2 are contaminant contigs; n1 has no genes. All genes: X 7, Y 4, Z 1."""
    mag = "S__gu"
    names = ["o1", "o2", "o3", "x1", "x2", "n1"]
    contigs = [(C.contig_name(mag, c), rand_seq(3000, seed=50 + i)) for i, c in enumerate(names)]
    own_hits = {C.contig_name(mag, "o1"): {"1.1": aln(0.9, 0.98, 3000)},
                C.contig_name(mag, "o2"): {"1.1": aln(o2_frac, 0.97, 3000)},
                C.contig_name(mag, "o3"): {"1.1": aln(0.09, 0.97, 3000)}}
    gunc = {"o1": gunc_info({"Y": 2}), "o2": gunc_info({"Y": 1}), "o3": gunc_info({"Y": 1}),
            "x1": gunc_info({"X": 4}), "x2": gunc_info({"X": 3, "Z": 1})}
    return by_contig(gather(mag, contigs, own_hits=own_hits, gunc=gunc,
                            gunc_mag={"pass": False, "level": "genus", "css": 0.8}))


def test_gather_evidence_gunc_mag_clade_is_anchor_consistent():
    # o1 + o2 (own_aln_frac exactly 0.10) carry exactly 3 genes, all Y: the MAG's clade is Y
    # although X holds the plurality of all its genes
    r = _gunc_mag(0.10)
    for c in r:
        assert r[c]["gunc_level"] == "genus" and r[c]["gunc_mag_pass"] is False
    for c in ("o1", "o2", "o3", "x1", "x2"):
        assert r[c]["gunc_mag_clade"] == "Y" and r[c]["gunc_clade_source"] == "own_contigs"
    x1, x2, o1 = r["x1"], r["x2"], r["o1"]
    assert (x1["gunc_n_genes"], x1["gunc_contig_clade"]) == (4, "X")
    assert x1["gunc_frac_mag_clade"] == pytest.approx(0.0)
    assert x1["gunc_frac_contig_clade"] == pytest.approx(1.0)
    assert (x2["gunc_n_genes"], x2["gunc_contig_clade"]) == (4, "X")
    assert x2["gunc_frac_contig_clade"] == pytest.approx(0.75)
    assert o1["gunc_frac_mag_clade"] == pytest.approx(1.0)
    n1 = r["n1"]
    assert n1["gunc_n_genes"] is None and n1["gunc_contig_clade"] is None
    assert n1["gunc_frac_mag_clade"] is None and n1["gunc_frac_contig_clade"] is None


def test_gather_evidence_gunc_clade_falls_back_to_the_gene_majority():
    # o2 now aligns over 0.09 only: 2 genes on own-placed contigs (< 3), so the gene majority (X)
    r = _gunc_mag(0.09)
    for c in ("o1", "x1"):
        assert r[c]["gunc_mag_clade"] == "X" and r[c]["gunc_clade_source"] == "gene_majority"
    assert r["x1"]["gunc_frac_mag_clade"] == pytest.approx(1.0)
    assert r["o1"]["gunc_frac_mag_clade"] == pytest.approx(0.0)


def test_gather_evidence_without_gunc():
    mag = "S__ng"
    contigs = [(C.contig_name(mag, f"c{i}"), rand_seq(3000, seed=80 + i)) for i in range(3)]
    for r in gather(mag, contigs):
        assert all(r[f] is None for f in A.EVIDENCE_COLUMNS if f.startswith("gunc_"))


def _channel_mag():
    """A GUNC-chimeric MAG with six clean own-placed contigs, a contaminant contig 'tx' (GUNC
    clade X, no own alignment) and a composition + coverage outlier 'cc'."""
    mag = "S__ch"
    seqs = {f"n{i}": rand_seq(4000, seed=200 + i) for i in range(6)}
    seqs.update(tx=rand_seq(4000, seed=210), cc=OUTLIER_SEQ)
    contigs = [(C.contig_name(mag, c), s) for c, s in seqs.items()]
    own_hits = {C.contig_name(mag, f"n{i}"): {"1.1": aln(0.9, 0.98, 4000)} for i in range(6)}
    depth = {f"n{i}": {"S": 18.0 + i} for i in range(6)}
    depth.update(tx={"S": 20.0}, cc={"S": 500.0})
    gunc = {f"n{i}": gunc_info({"Y": 2}) for i in range(6)}
    gunc["tx"] = gunc_info({"X": 5})
    rows = gather(mag, contigs, own_hits=own_hits, owners={"1.1": {mag: "own"}}, depth=depth,
                  libs=["S"], own_lib="S", gunc=gunc, gunc_mag={"pass": False, "level": "genus"})
    A.decide(rows, "combined", NO_GUARDS)
    return by_contig(rows)


def test_cross_domain_competitor_end_to_end():
    # a bacterial MAG (anchor 1.1) with an unaligned contig placed on an archaeon (9.9) over 96%
    # of its length at 0.947, below the MAG's median own identity (0.968) - 0.02: as pilot
    # Bin.020 NODE_40607 (Pontimonas MAG, Poseidonia competitor)
    mag = "S__xd"
    names = [f"o{i}" for i in range(6)] + ["xa"]
    contigs = [(C.contig_name(mag, c), rand_seq(3000, seed=300 + i)) for i, c in enumerate(names)]
    own_hits = {C.contig_name(mag, f"o{i}"): {"1.1": aln(0.95, 0.968, 3000)} for i in range(6)}
    comp_hits = {C.contig_name(mag, "xa"): {"9.9": aln(0.96, 0.947, 3000)}}
    rows = gather(mag, contigs, own_hits=own_hits, comp_hits=comp_hits,
                  owners={"1.1": {mag: "own"}, "9.9": {mag: "hitlist"}})
    r = by_contig(rows)
    assert r["xa"]["comp_gid"] == "9.9" and r["xa"]["comp_shared_rank"] == A.NO_SHARED_RANK
    A.decide(rows, "competitive", NO_GUARDS)
    assert r["xa"]["decision"] == "REMOVE_COMPETITOR"
    assert "shares no rank" in r["xa"]["reason"]


def test_evidence_lists_the_tax_and_comp_cov_channels():
    r = _channel_mag()
    assert r["tx"]["decision"] == "REMOVE_TAXONOMY" and r["cc"]["decision"] == "REMOVE_COMP_COV"
    assert "tax" in channels(r["tx"])
    assert "comp_cov" in channels(r["cc"])


def test_combined_rule_on_gathered_evidence():
    # the same MAG without the channel check: the gathered fields drive both combined channels
    r = _channel_mag()
    assert r["tx"]["decision"] == "REMOVE_TAXONOMY"
    assert r["cc"]["decision"] == "REMOVE_COMP_COV"
    assert r["cc"]["tnf_z"] >= 3 and r["cc"]["cov_z"] >= 3
    assert all(r[f"n{i}"]["decision"] == "KEEP_OWN" for i in range(6))


# ================================================================================ rules
class TestLiteral:
    @pytest.mark.parametrize("own,expected", [
        (None, "REMOVE_UNALIGNED"), ((0.05, 0.99), "REMOVE_UNALIGNED"),
        ((0.0999, 0.99), "REMOVE_UNALIGNED"), ((0.10, 0.99), "KEEP_OWN"), ((0.9, 0.99), "KEEP_OWN")])
    def test_own_aligned_fraction_threshold(self, own, expected):
        assert decide_one(contig_row(own=own), "literal") == expected

    def test_ignores_competitors(self):
        r = contig_row(own=(0.6, 0.90), comp=(1.0, 0.99), rank="phylum")
        assert not decide_one(r, "literal").startswith("REMOVE")

    def test_has_no_length_minimum(self):
        # DESIGN 4.4 defines literal by own_aln_frac alone (KEEP_SHORT: "below the rule's
        # minimum length"; literal has none)
        assert decide_one(contig_row(length=500), "literal") == "REMOVE_UNALIGNED"


class TestCompetitive:
    def test_own_aligned_contig_removed_past_all_three_margins(self):
        # delta_identity 0.05, delta_matches_frac 0.49
        r = contig_row(own=(0.3, 0.90), comp=(0.8, 0.95), rank="genus")
        assert decide_one(r) == "REMOVE_COMPETITOR"

    @pytest.mark.parametrize("kw,expected", [
        (dict(delta_identity=0.03, delta_matches_frac=0.10, comp_aln_frac=0.30), "REMOVE_COMPETITOR"),
        (dict(delta_identity=0.0299), "KEEP_AMBIGUOUS"),
        (dict(delta_matches_frac=0.0999), "KEEP_AMBIGUOUS"),
    ])
    def test_own_aligned_margins_are_inclusive(self, kw, expected):
        # the rule reads the stored delta fields (a pure function of the evidence table)
        r = contig_row(own=(0.3, 0.90), comp=(0.8, 0.96), rank="genus", **kw)
        assert decide_one(r) == expected

    def test_own_aligned_contig_needs_competitor_coverage(self):
        r = contig_row(own=(0.3, 0.90), comp=(0.29, 0.99), rank="genus")
        assert decide_one(r).startswith("KEEP_")

    def test_keep_own_override(self):
        # own covers half the contig at the competitor's identity (within 0.01): KEEP_OWN, even
        # though the competitor covers all of it
        r = contig_row(own=(0.5, 0.95), comp=(1.0, 0.955), rank="genus")
        assert decide_one(r) == "KEEP_OWN"

    @pytest.mark.parametrize("own", [(0.49, 0.95), (0.6, 0.94)])
    def test_keep_own_needs_half_the_contig_and_identity_within_slack(self, own):
        r = contig_row(own=own, comp=(1.0, 0.955), rank="genus")
        assert decide_one(r) == "KEEP_AMBIGUOUS"      # own-aligned, delta_identity < 0.03

    @pytest.mark.parametrize("rank", ["order", "class", "phylum", "domain"])
    def test_no_own_outside_the_family_removed_at_any_identity(self, rank):
        assert decide_one(contig_row(comp=(0.8, 0.80), rank=rank), median=0.97) == \
            "REMOVE_COMPETITOR"

    @pytest.mark.parametrize("rank", ["genus", "family"])
    def test_no_own_same_family_far_below_the_mag_median_is_not_evidence(self, rank):
        assert decide_one(contig_row(comp=(0.9, 0.90), rank=rank), median=0.97) == \
            "KEEP_NO_EVIDENCE"

    @pytest.mark.parametrize("comp_id,expected", [(0.95, "REMOVE_COMPETITOR"),
                                                  (0.96, "REMOVE_COMPETITOR"),
                                                  (0.9499, "KEEP_NO_EVIDENCE")])
    def test_no_own_same_family_near_the_mag_median(self, comp_id, expected):
        # median own identity 0.97: the bar is 0.97 - 0.02 = 0.95, inclusive
        assert decide_one(contig_row(comp=(0.9, comp_id), rank="genus"), median=0.97) == expected

    def test_no_own_needs_competitor_coverage(self):
        assert decide_one(contig_row(comp=(0.29, 0.99), rank="phylum")) == "KEEP_NO_EVIDENCE"
        assert decide_one(contig_row(comp=(0.30, 0.80), rank="phylum")) == "REMOVE_COMPETITOR"

    def test_no_own_competitor_sharing_no_rank_is_outside_the_family(self):
        # pilot Bin.020 NODE_40607: Poseidonia (Archaea) at 0.947 over 0.96; MAG median 0.968
        assert decide_one(contig_row(comp=(0.96, 0.947), rank=A.NO_SHARED_RANK),
                          median=0.968) == "REMOVE_COMPETITOR"

    @pytest.mark.parametrize("rank", ["", None])
    def test_no_own_competitor_of_unknown_lineage_needs_the_identity_bar(self, rank):
        # an unknown lineage is not evidence of distance: only the MAG-median identity test applies
        r = contig_row(comp=(0.96, 0.947), rank=rank)
        assert decide_one(r, median=0.968) == "KEEP_NO_EVIDENCE"
        assert "unknown lineage" in r["reason"]
        assert decide_one(contig_row(comp=(0.96, 0.95), rank=rank), median=0.968) == \
            "REMOVE_COMPETITOR"

    def test_unaligned_contig_without_hits_stays(self):
        assert decide_one(contig_row()) == "KEEP_NO_EVIDENCE"

    def test_anchor_species_competitor_is_never_evidence(self):
        assert decide_one(contig_row(comp=(0.9, 0.99), rank="species")) == "KEEP_AMBIGUOUS"
        aligned = contig_row(own=(0.3, 0.90), comp=(0.9, 0.99), rank="species")
        assert decide_one(aligned) == "KEEP_AMBIGUOUS"

    @pytest.mark.parametrize("comp,expected", [((0.50, 0.95), "REMOVE_COMPETITOR"),
                                               ((0.9, 0.99), "REMOVE_COMPETITOR"),
                                               ((0.49, 0.99), "KEEP_NO_EVIDENCE"),
                                               ((0.9, 0.9499), "KEEP_NO_EVIDENCE")])
    def test_abstained_mag_needs_a_species_level_placement(self, comp, expected):
        r = contig_row(mag="S__ab", mag_status="abstained", comp=comp)
        assert decide_one(r) == expected

    @pytest.mark.parametrize("status", ["built", "abstained"])
    def test_short_contig_with_foreign_evidence_is_keep_short(self, status):
        n = P["min_len"]
        short = contig_row(mag="S__sh", mag_status=status, length=n - 1, comp=(0.9, 0.99),
                           rank="phylum" if status == "built" else None)
        long_ = contig_row(mag="S__sh", mag_status=status, length=n, comp=(0.9, 0.99),
                           rank="phylum" if status == "built" else None)
        assert decide_one(short) == "KEEP_SHORT"
        assert decide_one(long_) == "REMOVE_COMPETITOR"

    def test_composition_and_taxonomy_do_not_count_under_competitive(self):
        assert decide_one(contig_row(**TAX)) == "KEEP_NO_EVIDENCE"
        assert decide_one(contig_row(**COMP_COV)) == "KEEP_NO_EVIDENCE"


TAX = dict(gunc_level="genus", gunc_mag_pass=False, gunc_n_genes=4, gunc_frac_mag_clade=0.25,
           gunc_contig_clade="X", gunc_mag_clade="Y", gunc_frac_contig_clade=0.75,
           gunc_clade_source="own_contigs")
COMP_COV = dict(length=3000, tnf_z=3.5, cov_z=-3.2, cov_profile_z=0.4)


class TestCombined:
    def test_remove_taxonomy(self):
        assert decide_one(contig_row(**TAX), "combined") == "REMOVE_TAXONOMY"

    @pytest.mark.parametrize("change", [
        dict(gunc_n_genes=3), dict(gunc_frac_mag_clade=1 / 3), dict(gunc_frac_contig_clade=0.5),
        dict(gunc_mag_pass="0"), dict(gunc_mag_pass="False"), dict(gunc_mag_pass=0)])
    def test_remove_taxonomy_boundaries_and_stored_booleans(self, change):
        assert decide_one(contig_row(**{**TAX, **change}), "combined") == "REMOVE_TAXONOMY"

    @pytest.mark.parametrize("change", [
        dict(gunc_mag_pass=True), dict(gunc_mag_pass="1"),   # a MAG that passes GUNC
        dict(gunc_mag_pass=None),                            # no GUNC verdict
        dict(gunc_n_genes=2), dict(gunc_n_genes=None),
        dict(gunc_frac_mag_clade=0.34),
        dict(gunc_frac_contig_clade=0.49),                   # scatter, not a coherent alternative
        dict(gunc_frac_contig_clade=None),
        dict(gunc_contig_clade="Y"),                         # the MAG's own clade
        dict(own_gid="1.1", own_aln_frac=0.10, own_identity=0.9, own_matches=450),   # own support
    ])
    def test_remove_taxonomy_conditions(self, change):
        d = decide_one(contig_row(**{**TAX, **change}), "combined")
        assert d != "REMOVE_TAXONOMY" and d.startswith("KEEP_")

    def test_remove_comp_cov(self):
        assert decide_one(contig_row(**COMP_COV), "combined") == "REMOVE_COMP_COV"

    @pytest.mark.parametrize("change,removed", [
        (dict(tnf_z=3.0), True),                        # tnf_z >= 3, inclusive
        (dict(tnf_z=-4.0), False),                      # one-sided: a distance z below the
                                                        # median is not an outlier
        (dict(cov_z=3.0), True),
        (dict(cov_z=0.5, cov_profile_z=3.0), True),     # the profile channel instead
        (dict(cov_z=None, cov_profile_z=3.0), True),
        (dict(length=2500), True),
        (dict(tnf_z=2.99), False), (dict(tnf_z=None), False),
        (dict(cov_z=2.9, cov_profile_z=2.9), False),
        (dict(cov_z=None, cov_profile_z=-4.0), False),  # cov_profile_z >= 3 is one-sided
        (dict(length=2499), False),
        (dict(own_gid="1.1", own_aln_frac=0.10, own_identity=0.9, own_matches=270), False),
    ])
    def test_remove_comp_cov_conditions(self, change, removed):
        d = decide_one(contig_row(**{**COMP_COV, **change}), "combined")
        if removed:
            assert d == "REMOVE_COMP_COV"
        else:
            assert d != "REMOVE_COMP_COV" and d.startswith("KEEP_")

    def test_keeps_the_competitive_removals(self):
        assert decide_one(contig_row(comp=(0.9, 0.85), rank="phylum"), "combined") == \
            "REMOVE_COMPETITOR"

    def test_keep_own_overrides_gunc_and_composition(self):
        r = contig_row(own=(0.6, 0.97), comp=(0.9, 0.97), rank="genus",
                       **{**TAX, **COMP_COV, "length": 5000})
        assert decide_one(r, "combined") == "KEEP_OWN"


# =============================================================================== decide
def test_decide_uses_the_median_own_identity_of_own_aligned_contigs():
    mag = "S__med"
    rows = [contig_row(mag, 100_000, own=(0.9, i)) for i in (0.90, 0.92, 0.99)]
    rows.append(contig_row(mag, 5000, own=(0.05, 0.50)))       # not own-aligned: not in the median
    t1 = contig_row(mag, 5000, comp=(0.9, 0.91), rank="genus")   # 0.91 >= 0.92 - 0.02
    t2 = contig_row(mag, 5000, comp=(0.9, 0.89), rank="genus")   # 0.89 <  0.90
    s = A.decide(rows + [t1, t2], "competitive")[mag]
    assert s["median_own_identity"] == pytest.approx(0.92)
    assert (t1["decision"], t2["decision"]) == ("REMOVE_COMPETITOR", "KEEP_NO_EVIDENCE")


def test_decide_minority_anchor_pilot_case():
    # metabat2.bin.023_sub: the anchor explains 40% of the MAG and 58% matches nothing
    mag = "S__min"
    rows = [contig_row(mag, 100_000, own=(0.9, 0.98)) for _ in range(4)]
    rows += [contig_row(mag, 10_000) for _ in range(58)]
    flagged = [contig_row(mag, 10_000, comp=(0.9, 0.85), rank="phylum") for _ in range(2)]
    s = A.decide(rows + flagged, "competitive")[mag]
    assert s["status"] == "MINORITY_ANCHOR"
    assert s["own_explained_frac"] == pytest.approx(0.4)
    assert s["n_flagged"] == 2 and s["n_removed"] == 0 and s["bp_removed"] == 0
    assert [r["decision"] for r in flagged] == ["KEEP_GUARD"] * 2     # reported, not pruned
    assert not any(r["decision"].startswith("REMOVE") for r in rows + flagged)


@pytest.mark.parametrize("own_kb,comp_kb,unexplained_kb,minority", [
    (400, {"2.1": 450}, 150, True),               # one competitor out-weighs the anchor
    (400, {}, 600, True),                         # the unexplained remainder does
    (400, {"2.1": 350, "2.2": 250}, 0, False),    # competitors count one at a time, not summed
    (450, {"2.1": 300}, 250, False),              # under half, but the plurality
    (500, {}, 500, False),                        # exactly half is not < 50%
])
def test_decide_minority_anchor_rule(own_kb, comp_kb, unexplained_kb, minority):
    mag = "S__mr"
    rows = [contig_row(mag, 50_000, own=(0.9, 0.98)) for _ in range(own_kb // 50)]
    for gid, kb in comp_kb.items():   # placed (comp_aln_frac 0.9) but not flagged (same family)
        rows += [contig_row(mag, 50_000, comp=(0.9, 0.80), rank="family", comp_gid=gid)
                 for _ in range(kb // 50)]
    rows += [contig_row(mag, 50_000) for _ in range(unexplained_kb // 50)]
    s = A.decide(rows, "competitive")[mag]
    total = own_kb + sum(comp_kb.values()) + unexplained_kb
    assert s["own_explained_frac"] == pytest.approx(own_kb / total)
    assert s["status"] == ("MINORITY_ANCHOR" if minority else "AUDITED")


def test_decide_minority_anchor_needs_a_built_mag():
    rows = [contig_row("S__abm", 50_000, mag_status="abstained") for _ in range(10)]
    assert A.decide(rows, "competitive")["S__abm"]["status"] == "AUDITED"


def _conflict_rows(mag, clean_bp, flagged_bp):
    clean = [contig_row(mag, b, own=(0.95, 0.97)) for b in clean_bp]
    flagged = [contig_row(mag, b, own=(0.3, 0.90), comp=(0.9, 0.96), rank="genus")
               for b in flagged_bp]
    return clean, flagged


def test_decide_identity_conflict_at_half_the_bp_flagged():
    clean, flagged = _conflict_rows("S__ic", [100_000, 100_000], [100_000, 100_000])
    s = A.decide(clean + flagged, "competitive")["S__ic"]
    assert s["status"] == "IDENTITY_CONFLICT"
    assert (s["n_flagged"], s["bp_flagged"], s["n_removed"]) == (2, 200_000, 0)
    assert [r["decision"] for r in flagged] == ["KEEP_GUARD"] * 2
    assert [r["decision"] for r in clean] == ["KEEP_OWN"] * 2


def test_decide_just_under_half_flagged_is_capped_instead():
    clean, flagged = _conflict_rows("S__ic2", [100_001, 100_001], [99_999, 99_999])
    s = A.decide(clean + flagged, "competitive")["S__ic2"]
    assert s["status"] == "PRUNED"
    assert sorted(r["decision"] for r in flagged) == ["KEEP_CAPPED", "REMOVE_COMPETITOR"]
    assert s["bp_removed"] == 99_999


def _cap_mag(extra=()):
    """1 Mb MAG (+ extras): 580 kb clean and four flagged contigs; cap 25%."""
    mag = "S__cap"
    clean = [contig_row(mag, 116_000, own=(0.95, 0.97)) for _ in range(5)]

    def fl(dm, n):
        return contig_row(mag, n, own=(0.3, 0.90), comp=(0.9, 0.96), rank="genus",
                          delta_matches_frac=dm)
    f = {"a": fl(0.50, 60_000), "b": fl(0.40, 110_000), "c": fl(0.40, 100_000),
         "d": fl(0.30, 150_000)}
    for name, dm, n in extra:
        f[name] = fl(dm, n)
    s = A.decide(clean + list(reversed(list(f.values()))), "competitive")[mag]   # weakest first
    return s, f


def test_decide_cap_removes_the_strongest_evidence_first():
    # by delta_matches_frac, then length: a (0.50) and b (0.40, the longer of the tie) fit
    # (170 kb); c would reach 270 kb > 250 kb, d 320 kb
    s, f = _cap_mag()
    assert s["bp"] == 1_000_000
    assert (f["a"]["decision"], f["b"]["decision"]) == ("REMOVE_COMPETITOR",) * 2
    assert (f["c"]["decision"], f["d"]["decision"]) == ("KEEP_CAPPED",) * 2
    assert (s["n_flagged"], s["n_removed"], s["bp_removed"], s["status"]) == \
        (4, 2, 170_000, "PRUNED")
    assert s["frac_bp_removed"] <= 0.25


def test_decide_cap_never_removes_weaker_evidence_than_a_capped_contig():
    s, f = _cap_mag(extra=[("e", 0.12, 10_000)])    # weakest flagged contig, small enough to fit
    order = sorted(f.values(), key=lambda r: (r["delta_matches_frac"], r["length"]), reverse=True)
    removed = [r["decision"].startswith("REMOVE") for r in order]
    assert removed == sorted(removed, reverse=True)  # the removed contigs form a prefix
    assert f["e"]["decision"] == "KEEP_CAPPED"


def test_decide_cap_allows_exactly_a_quarter():
    mag = "S__q"
    clean = [contig_row(mag, 100_000, own=(0.95, 0.97)) for _ in range(3)]
    f = contig_row(mag, 100_000, comp=(0.9, 0.85), rank="phylum")
    s = A.decide(clean + [f], "competitive")[mag]
    assert f["decision"] == "REMOVE_COMPETITOR"
    assert s["frac_bp_removed"] == pytest.approx(0.25) and s["status"] == "PRUNED"


def _floor_mag(clean_bp):
    mag = "S__fl"
    clean = contig_row(mag, clean_bp, own=(0.95, 0.97))
    f = contig_row(mag, 25_000, comp=(0.9, 0.85), rank="phylum")   # within the 25% cap
    return A.decide([clean, f], "competitive")[mag], f


def test_decide_floor_blocks_a_removal_leaving_under_100kb():
    s, f = _floor_mag(95_000)                        # 120 kb; removal would leave 95 kb
    assert f["decision"] == "KEEP_GUARD"
    assert (s["n_flagged"], s["n_removed"], s["bp_removed"]) == (1, 0, 0)


def test_decide_floor_status():
    s, _ = _floor_mag(95_000)
    assert s["status"] == "FLOOR" and s["guard"] == "FLOOR"


def test_decide_cap_does_not_hold_back_the_first_removal():
    # one flagged contig of 40% (above the 25% cap, under the 50% majority guard): removed, tagged
    # as a cap exemption, so the audit makes progress and the QC gate judges the result
    mag = "S__ex"
    clean = [contig_row(mag, 100_000, own=(0.95, 0.97)) for _ in range(3)]
    f = contig_row(mag, 200_000, comp=(0.9, 0.85), rank="phylum")
    s = A.decide(clean + [f], "competitive")[mag]
    assert f["decision"] == "REMOVE_COMPETITOR" and f["reason"].startswith(A.CAP_EXEMPT)
    assert s["status"] == "PRUNED" and s["frac_bp_removed"] == pytest.approx(0.4)


def test_decide_cap_exemption_is_only_for_the_first_removal():
    # the strongest flagged contig fits; the next one would pass the cap: capped, not exempt
    mag = "S__ex2"
    clean = [contig_row(mag, 100_000, own=(0.95, 0.97)) for _ in range(6)]
    a = contig_row(mag, 100_000, comp=(0.9, 0.85), rank="phylum", delta_matches_frac=0.8)
    b = contig_row(mag, 150_000, comp=(0.9, 0.85), rank="phylum", delta_matches_frac=0.7)
    s = A.decide(clean + [b, a], "competitive")[mag]
    assert (a["decision"], b["decision"]) == ("REMOVE_COMPETITOR", "KEEP_CAPPED")
    assert not a["reason"].startswith(A.CAP_EXEMPT) and s["bp_removed"] == 100_000


def test_decide_majority_guard_still_wins_over_the_cap_exemption():
    mag = "S__ex3"
    clean = [contig_row(mag, 100_000, own=(0.95, 0.97)) for _ in range(2)]
    f = contig_row(mag, 200_000, comp=(0.9, 0.85), rank="phylum")     # 50% of the bp
    s = A.decide(clean + [f], "competitive")[mag]
    assert f["decision"] == "KEEP_GUARD" and s["status"] == "IDENTITY_CONFLICT"


def test_decide_floor_blocks_a_cap_exempt_removal():
    # 150 kb MAG, one 60 kb flagged contig (40%: exempt from the cap) would leave 90 kb
    mag = "S__ex4"
    clean = contig_row(mag, 90_000, own=(0.95, 0.97))
    f = contig_row(mag, 60_000, comp=(0.9, 0.85), rank="phylum")
    s = A.decide([clean, f], "competitive")[mag]
    assert f["decision"] == "KEEP_GUARD" and f["reason"].startswith("floor")
    assert (s["status"], s["guard"], s["n_removed"]) == ("FLOOR", "FLOOR", 0)


def test_decide_floor_allows_leaving_exactly_100kb():
    s, f = _floor_mag(100_000)
    assert f["decision"] == "REMOVE_COMPETITOR" and s["status"] == "PRUNED"


def test_decide_summary_of_a_pruned_mag():
    mag = "S__sum"
    clean = [contig_row(mag, 100_000, own=(0.95, 0.97)) for _ in range(3)]
    f = contig_row(mag, 20_000, comp=(0.9, 0.85), rank="phylum")
    n = contig_row(mag, 10_000)
    s = A.decide(clean + [f, n], "competitive")[mag]
    assert set(s) == set(A.MAG_SUMMARY_COLUMNS)
    assert (s["iteration"], s["mag"], s["mag_status"], s["n_contigs"], s["bp"]) == \
        (0, mag, "built", 5, 330_000)
    assert s["own_explained_frac"] == pytest.approx(300 / 330, abs=1e-4)
    assert s["median_own_identity"] == pytest.approx(0.97)
    assert (s["n_flagged"], s["bp_flagged"], s["n_removed"], s["bp_removed"]) == \
        (1, 20_000, 1, 20_000)
    assert s["frac_bp_removed"] == pytest.approx(20 / 330, abs=1e-4)
    assert not s["guard"] and s["status"] == "PRUNED"
    assert (f["decision"], n["decision"]) == ("REMOVE_COMPETITOR", "KEEP_NO_EVIDENCE")
    assert all(r["decision"] == "KEEP_OWN" for r in clean)


def test_decide_caps_are_per_mag():
    x = [contig_row("S__x", 100_000, own=(0.95, 0.97)) for _ in range(3)]
    fx = contig_row("S__x", 100_000, comp=(0.9, 0.85), rank="phylum")    # 25% of S__x
    y = [contig_row("S__y", 100_000, own=(0.95, 0.97)) for _ in range(3)]
    fy1 = contig_row("S__y", 100_000, comp=(0.9, 0.85), rank="phylum")   # 22% of S__y
    fy2 = contig_row("S__y", 50_000, comp=(0.9, 0.85), rank="phylum")    # 22% + 11% > 25%
    s = A.decide(x + y + [fx, fy2, fy1], "competitive")
    assert fx["decision"] == "REMOVE_COMPETITOR" and s["S__x"]["status"] == "PRUNED"
    assert (fy1["decision"], fy2["decision"]) == ("REMOVE_COMPETITOR", "KEEP_CAPPED")
    assert s["S__y"]["n_removed"] == 1 and s["S__y"]["status"] == "PRUNED"


# ======================================================================== replay rows
def mixed_rows():
    """Rows of four MAGs typed like gather_evidence's output (bools, None, lists, long floats),
    covering every rule branch and guard away from the thresholds."""
    b = "S__r1"
    rows = [contig_row(b, 100_000, own=(0.951234567, 0.971234567)) for _ in range(5)]
    rows += [
        contig_row(b, 20_000, comp=(0.812345678, 0.851234567), rank="phylum"),
        contig_row(b, 15_000, own=(0.312345678, 0.901234567), comp=(0.912345678, 0.961234567),
                   rank="genus"),
        contig_row(b, 8_000, comp=(0.912345678, 0.991234567), rank="species"),
        contig_row(b, 6_000, own=(0.312345678, 0.951234567), comp=(0.912345678, 0.961234567),
                   rank="genus"),
        contig_row(b, 7_000, **TAX),
        contig_row(b, 9_000, tnf_z=4.123456789, cov_z=-3.512345678, cov_profile_z=1.2),
        contig_row(b, 12_000, gc=0.512345678, gc_z=0.1),
        contig_row(b, 900, comp=(0.9, 0.99), rank="phylum"),
    ]
    ab = "S__r2"
    rows += [contig_row(ab, 60_000, mag_status="abstained") for _ in range(4)]
    rows += [contig_row(ab, 10_000, mag_status="abstained", comp=(0.712345678, 0.971234567))]
    clean, flagged = _conflict_rows("S__r3", [100_000, 100_000], [100_000, 120_000])
    rows += clean + flagged
    mn = "S__r4"
    rows += [contig_row(mn, 50_000, own=(0.9, 0.98)) for _ in range(4)]
    rows += [contig_row(mn, 50_000) for _ in range(6)]
    rows += [contig_row(mn, 10_000, comp=(0.9, 0.85), rank="class")]
    return rows


EXERCISED = {
    "competitive": {"KEEP_OWN", "KEEP_NO_EVIDENCE", "KEEP_AMBIGUOUS", "KEEP_SHORT", "KEEP_GUARD",
                    "REMOVE_COMPETITOR"},
    "combined": {"KEEP_OWN", "KEEP_NO_EVIDENCE", "KEEP_AMBIGUOUS", "KEEP_SHORT", "KEEP_GUARD",
                 "REMOVE_COMPETITOR", "REMOVE_TAXONOMY", "REMOVE_COMP_COV"},
    "literal": {"KEEP_OWN", "KEEP_GUARD", "REMOVE_UNALIGNED"},   # abstained MAGs: unspecified
}


@pytest.mark.parametrize("rule", sorted(A.RULES))
def test_decide_codes_rule_and_reason(rule):
    rows = mixed_rows()
    summ = A.decide(rows, rule)
    got = {r["decision"] for r in rows}
    assert got <= FROZEN_DECISIONS
    assert EXERCISED[rule] <= got
    assert all(r["rule"] == rule and r["reason"] for r in rows)
    st = {m: s["status"] for m, s in summ.items()}
    assert st["S__r4"] == "MINORITY_ANCHOR"
    if rule != "literal":
        assert st == {"S__r1": "PRUNED", "S__r2": "PRUNED", "S__r3": "IDENTITY_CONFLICT",
                      "S__r4": "MINORITY_ANCHOR"}


def test_decide_changes_only_decision_rule_and_reason():
    rows = mixed_rows()
    before = copy.deepcopy(rows)
    A.decide(rows, "combined")
    strip = ("decision", "rule", "reason")
    for a, b in zip(rows, before):
        assert {k: v for k, v in a.items() if k not in strip} == \
            {k: v for k, v in b.items() if k not in strip}
    again = copy.deepcopy(before)
    A.decide(again, "combined")
    assert [r["decision"] for r in again] == [r["decision"] for r in rows]


def test_evidence_tsv_cells_follow_the_design_conventions(tmp_path):
    r = contig_row("S__t", 5000, own=(0.3, 0.912345678), comp=(0.9, 0.96), rank=None,
                   gunc_mag_pass=False, gunc_n_genes=4.0)
    path = str(tmp_path / "ev.tsv")
    C.write_tsv(path, [r], A.EVIDENCE_COLUMNS)
    with open(path) as fh:
        header, line = fh.read().splitlines()
    assert header.split("\t") == list(A.EVIDENCE_COLUMNS)
    cells = dict(zip(header.split("\t"), line.split("\t")))
    assert cells["gunc_mag_pass"] == "0" and cells["comp_shared_rank"] == ""
    assert cells["evidence"] == "own;comp" and cells["own_identity"] == "0.912346"


def _summaries_match(a, b):
    for k in ("mag", "mag_status", "n_contigs", "bp", "n_flagged", "bp_flagged", "n_removed",
              "bp_removed", "status"):
        assert str(a[k]) == str(b[k]), k
    assert str(a["guard"] or "") == str(b["guard"] or "")
    assert str(a["iteration"]) == str(b["iteration"])
    for k in ("own_explained_frac", "median_own_identity", "frac_bp_removed"):
        if a[k] is None or b[k] is None:
            assert a[k] is None and b[k] is None, k
        else:
            assert float(a[k]) == pytest.approx(float(b[k]), abs=1e-4), k


@pytest.mark.parametrize("rule", sorted(A.RULES))
def test_replay_of_the_written_table_matches_in_memory_decisions(tmp_path, rule):
    rows = mixed_rows()
    mem = A.decide(rows, rule)
    path = str(tmp_path / "contig_evidence.tsv")
    C.write_tsv(path, rows, A.EVIDENCE_COLUMNS)
    back, summ = A.replay(path, rule)
    assert all(isinstance(r["length"], str) for r in back)       # replay really saw strings
    assert {r["contig"]: r["decision"] for r in back} == {r["contig"]: r["decision"] for r in rows}
    assert {r["contig"]: r["rule"] for r in back} == {r["contig"]: rule for r in rows}
    assert set(summ) == set(mem)
    for m in mem:
        _summaries_match(mem[m], summ[m])


def test_replay_under_another_rule_and_parameters(tmp_path):
    rows = mixed_rows()
    A.decide(rows, "competitive")
    path = str(tmp_path / "contig_evidence.tsv")
    C.write_tsv(path, rows, A.EVIDENCE_COLUMNS)
    params = {"comp_frac": 0.85}
    fresh = copy.deepcopy(rows)
    A.decide(fresh, "combined", params)
    back, _ = A.replay(path, "combined", params)
    want = {r["contig"]: r["decision"] for r in fresh}
    assert {r["contig"]: r["decision"] for r in back} == want
    # the parameter took effect: the outside-family competitor covering 0.81 no longer counts
    weak = next(r for r in rows if r["comp_aln_frac"] == 0.812345678)
    assert weak["decision"] == "REMOVE_COMPETITOR" and want[weak["contig"]] != "REMOVE_COMPETITOR"


def test_replay_matches_in_memory_decisions_at_a_rounding_boundary(tmp_path):
    # a 300,001 bp contig whose (same-family) competitor has 30,000 more matching bases than its
    # own reference: delta_matches_frac = 0.0999997 in memory, written to the TSV as 0.1.
    # Whatever the fix (round before deciding, round when gathering, or store more digits),
    # the replayed decision must equal the one made in memory.
    mag, n = "S__rb", 300_001
    unit = rand_seq(5000, seed=400)
    lens = {"big": n, "o1": 5000, "o2": 5000, "o3": 5000}
    contigs = [(C.contig_name(mag, c), (unit * (L // 5000 + 1))[:L]) for c, L in lens.items()]
    big = C.contig_name(mag, "big")
    own_hits = {C.contig_name(mag, c): {"1.1": aln(0.95, 0.97, 5000)} for c in ("o1", "o2", "o3")}
    own_hits[big] = {"1.1": {"aln_bp": 93_334, "aln_frac": 93_334 / n, "identity": 0.90,
                             "matches": 84_000, "n_blocks": 1}}
    comp_hits = {big: {"2.1": {"aln_bp": 120_000, "aln_frac": 120_000 / n, "identity": 0.95,
                               "matches": 114_000, "n_blocks": 1}}}
    rows = gather(mag, contigs, own_hits=own_hits, comp_hits=comp_hits,
                  owners={"1.1": {mag: "own"}, "2.1": {mag: "hitlist"}})
    r = by_contig(rows)["big"]
    assert r["comp_gid"] == "2.1" and r["comp_shared_rank"] == "family"
    assert r["delta_matches_frac"] == pytest.approx(0.1, abs=1e-6)     # at the 0.10 threshold
    A.decide(rows, "competitive", NO_GUARDS)
    mem = {x["contig"]: x["decision"] for x in rows}
    path = str(tmp_path / "contig_evidence.tsv")
    C.write_tsv(path, rows, A.EVIDENCE_COLUMNS)
    back, _ = A.replay(path, "competitive", NO_GUARDS)
    assert {x["contig"]: x["decision"] for x in back} == mem



def test_check_own_dna_refuses_a_built_mag_without_its_reference_dna():
    own = {"S__a": ["1.1", "1.2"], "S__b": ["2.1"], "S__c": []}
    A.check_own_dna(own, ["S__a", "S__b", "S__c"], ["9.9"])        # a competitor: fine
    A.check_own_dna(own, ["S__b"], ["1.2"])                         # S__a not audited now
    with pytest.raises(RuntimeError, match=r"S__a: 1\.2"):
        A.check_own_dna(own, ["S__a", "S__b"], ["1.2", "9.9"])


# ================================================= CLI parameters (DESIGN 4.1 and 4.4)
def run_cli(argv):
    """Parse argv with contig_audit's own subcommands (audit, replay) and run it."""
    ap = argparse.ArgumentParser(prog="python -m mag_pipeline")
    A.add_cli(ap.add_subparsers(dest="cmd", required=True))
    a = ap.parse_args(argv)
    return a.fn(a)


@pytest.fixture
def audit_calls(monkeypatch):
    """audit_iteration replaced by a recorder (the CLI is tested, not the audit)."""
    calls = []

    def fake(run_dir, k, *, mags=None, rule=A.DEFAULT_RULE, params=None, threads=16):
        calls.append({"run_dir": run_dir, "k": k, "mags": mags, "rule": rule, "params": params,
                      "threads": threads})
        return {}
    monkeypatch.setattr(A, "audit_iteration", fake)
    return calls


def test_audit_cli_without_parameters_keeps_the_defaults(tmp_path, audit_calls):
    run_cli(["audit", "--run-dir", str(tmp_path), "--iter", "2", "--rule", "combined"])
    (call,) = audit_calls
    assert (call["k"], call["rule"], call["mags"]) == (2, "combined", None)
    assert not call["params"]                    # audit_iteration merges onto DEFAULT_PARAMS


def test_audit_cli_has_the_design_panel_flags(tmp_path, audit_calls):
    # DESIGN 4.1: "up to 8 genera per MAG (`--comp-genera`, `--comp-af-min`)"
    run_cli(["audit", "--run-dir", str(tmp_path), "--comp-genera", "3", "--comp-af-min", "2"])
    p = audit_calls[0]["params"]
    assert p == {"comp_genera": 3, "comp_af_min": 2.0}
    assert type(p["comp_genera"]) is int and type(p["comp_af_min"]) is float


def test_audit_cli_takes_parameter_overrides(tmp_path, audit_calls):
    # precedence: --params-json, then each --param (the last of a key wins), then the shortcuts
    pj = tmp_path / "params.json"
    pj.write_text(json.dumps({"cap_frac": 0.2, "min_len": 1500, "comp_genera": 5,
                              "comp_af_min": 3.0, "comp_frac": 0.35}))
    run_cli(["audit", "--run-dir", str(tmp_path), "--params-json", str(pj),
             "--param", "comp_frac=0.5", "--param", "comp_frac=0.4",
             "--param", "mm_args=--secondary=no -N 5 -p 0.8",
             "--param", "comp_genera=6", "--comp-genera", "7", "--comp-af-min", "2.5"])
    p = audit_calls[0]["params"]
    assert p == {"cap_frac": 0.2, "min_len": 1500, "comp_genera": 7, "comp_af_min": 2.5,
                 "comp_frac": 0.4, "mm_args": ["--secondary=no", "-N", "5", "-p", "0.8"]}


def test_cli_parameter_values_take_the_type_of_their_default(tmp_path, audit_calls):
    run_cli(["audit", "--run-dir", str(tmp_path), "--param", "floor_bp=1e5",
             "--param", "cap_frac=1", "--param", "guard_frac=2.0",
             "--param", "tax_max_frac=0.3333333333333333", "--param", "preset=asm10",
             "--param", 'mm_args=["--secondary=yes", "-N", "50"]'])
    p = audit_calls[0]["params"]
    assert p == {"floor_bp": 100_000, "cap_frac": 1.0, "guard_frac": 2.0,   # no range caps:
                 "tax_max_frac": 1 / 3, "preset": "asm10",                  # 2.0 = guard off
                 "mm_args": ["--secondary=yes", "-N", "50"]}
    assert type(p["floor_bp"]) is int and type(p["cap_frac"]) is float


@pytest.mark.parametrize("arg, msg", [
    ("bogus=1", "bogus"),                       # not a DEFAULT_PARAMS key
    ("comp_frac", "KEY=VALUE"),                 # no '='
    ("comp_genera=2.5", "comp_genera"),         # an int parameter takes an integral value
    ("comp_genera=two", "comp_genera"),
    ("min_len=-1", "min_len"),                  # int parameters are counts and lengths
    ("comp_frac=abc", "comp_frac"),
    ("comp_frac=nan", "comp_frac"),
    ("cov_z=inf", "cov_z"),
    ("mm_args=[1, 2]", "mm_args"),              # a JSON list must hold strings
    ("mm_args=[-N", "mm_args"),                 # broken JSON
    ("preset=", "preset"),
    ("preset=asm 20", "preset"),
])
def test_cli_parameters_are_validated_against_the_defaults(tmp_path, audit_calls, arg, msg):
    with pytest.raises(SystemExit, match=msg):
        run_cli(["audit", "--run-dir", str(tmp_path), "--param", arg])
    assert not audit_calls


@pytest.mark.parametrize("obj, msg", [
    ({"comp_frac": True}, "comp_frac"),         # a JSON bool is not a number
    ({"min_len": 1500.5}, "min_len"),
    ({"preset": 20}, "preset"),
    ({"mm_args": ["-N", 50]}, "mm_args"),
    ({"bogus": 1}, "bogus"),
    ([["comp_frac", 0.4]], "object"),
])
def test_cli_params_json_is_validated(tmp_path, audit_calls, obj, msg):
    pj = tmp_path / "params.json"
    pj.write_text(json.dumps(obj))
    with pytest.raises(SystemExit, match=msg):
        run_cli(["audit", "--run-dir", str(tmp_path), "--params-json", str(pj)])
    assert not audit_calls


def test_cli_params_json_file_errors_exit_with_a_message(tmp_path, audit_calls):
    bad = tmp_path / "bad.json"
    bad.write_text("{comp_frac: 0.4")
    for path, msg in ((bad, "not JSON"), (tmp_path / "absent.json", "No such file")):
        with pytest.raises(SystemExit, match=msg):
            run_cli(["audit", "--run-dir", str(tmp_path), "--params-json", str(path)])
    assert not audit_calls


@pytest.fixture
def no_git(monkeypatch):
    """The replay sidecar's code provenance without one git call per module."""
    monkeypatch.setattr(C, "code_provenance", lambda *a, **k: {"stub": True})


# The parameters that shape the evidence itself (the panel: comp_genera, comp_af_min; the
# alignment: preset, mm_args; the coverage profile: informative_depth). No rule reads them, so a
# replay of a stored table cannot apply them.
EVIDENCE_SIDE = {"comp_genera", "comp_af_min", "preset", "mm_args", "informative_depth"}
DECISION_DEFAULTS = {k: v for k, v in A.DEFAULT_PARAMS.items() if k not in EVIDENCE_SIDE}


def _replay_input(tmp_path, rule="competitive"):
    """mixed_rows() decided under `rule` and written as audit_iteration writes them: 'evidence'
    holds the channels that fire under the default parameters (as gather_evidence sets it)."""
    rows = mixed_rows()
    for r in rows:
        r["evidence"] = A.evidence_channels(r, P)
    A.decide(rows, rule)
    path = str(tmp_path / "contig_evidence.tsv")
    C.write_tsv(path, rows, A.EVIDENCE_COLUMNS)
    return rows, path


def test_evidence_only_parameters_are_the_ones_no_rule_reads():
    # decide, the rules and their channels read every parameter except the evidence-side ones
    import inspect
    import re
    src = "".join(inspect.getsource(f) for f in (A.decide, A.evidence_channels, A._tax_signal,
                                                 A._comp_cov_signal, *A.RULES.values()))
    assert set(re.findall(r"""\bp\[["'](\w+)["']\]""", src)) == set(DECISION_DEFAULTS)
    assert set(A.EVIDENCE_ONLY_PARAMS) == EVIDENCE_SIDE


def test_replay_cli_default_parameters_reproduce_the_stored_table(tmp_path, no_git):
    rows, ev = _replay_input(tmp_path, A.DEFAULT_RULE)
    out = str(tmp_path / "replay" / "replayed.tsv")
    run_cli(["replay", "--evidence", ev, "--out", out])
    with open(out) as fa, open(ev) as fb:          # every column, 'evidence' included
        assert fa.read() == fb.read()
    side = C.read_json(out + ".json")             # the TSV's columns are frozen: a sidecar
    assert side["rule"] == A.DEFAULT_RULE and side["audit_version"] == A.AUDIT_VERSION
    assert side["params"] == DECISION_DEFAULTS     # the parameters the replay applied
    # without --params-json the stored table's evidence-side values are unknown: null, never
    # the defaults
    assert side["evidence_params"] == dict.fromkeys(EVIDENCE_SIDE)
    assert side["evidence"] == C.file_stamp(ev)


def test_replay_recomputes_the_evidence_channels_under_its_parameters(tmp_path):
    # DESIGN 4.3: 'evidence' lists the channels that fired. A replay under other thresholds
    # re-decides the rows, so their channels must follow the same thresholds (review: a row kept
    # 'comp' while its own decision said the competitor no longer counts)
    rows, ev = _replay_input(tmp_path)
    stored = {r["contig"]: channels(r) for r in C.read_tsv(ev)}
    back, _ = A.replay(ev, "combined", {"comp_frac": 0.85})
    weak = {r["contig"] for r in back if 0.30 <= float(r["comp_aln_frac"] or 0) < 0.85}
    assert weak and all("comp" in stored[c] for c in weak)
    assert {r["contig"]: channels(r) for r in back} == \
        {c: (ch - {"comp"} if c in weak else ch) for c, ch in stored.items()}
    same, _ = A.replay(ev, "combined")                   # default thresholds: as stored
    assert {r["contig"]: channels(r) for r in same} == stored


def test_replay_cli_takes_and_records_parameters(tmp_path, no_git):
    rows, ev = _replay_input(tmp_path)
    out = str(tmp_path / "replayed.tsv")
    run_cli(["replay", "--evidence", ev, "--rule", "combined", "--param", "comp_frac=0.85",
             "--out", out])
    want, want_summ = A.replay(ev, "combined", {"comp_frac": 0.85})
    got = C.read_tsv(out)
    assert [(r["contig"], r["decision"], channels(r)) for r in got] == \
        [(r["contig"], r["decision"], channels(r)) for r in want]
    # the parameter took effect: the outside-family competitor covering 0.81 no longer counts,
    # neither in the decision nor in the row's channels
    weak = next(r["contig"] for r in rows if r["comp_aln_frac"] == 0.812345678)
    dec = {r["contig"]: r["decision"] for r in got}
    assert dec[weak] != "REMOVE_COMPETITOR"
    assert "comp" not in channels(next(r for r in got if r["contig"] == weak))
    side = C.read_json(out + ".json")
    assert side["rule"] == "combined"
    assert side["params"] == {**DECISION_DEFAULTS, "comp_frac": 0.85}     # the applied set
    assert side["decisions"] == dict(collections.Counter(dec.values()))
    assert set(side["summaries"]) == set(want_summ)
    for m in want_summ:
        _summaries_match(side["summaries"][m], want_summ[m])


@pytest.mark.parametrize("arg", ["comp_genera=3", "comp_af_min=2", "preset=asm5",
                                 "mm_args=-N 1", "informative_depth=50"])
def test_replay_cli_refuses_evidence_only_parameters(tmp_path, no_git, arg):
    # review: replay took them, changed nothing, and recorded them as effective parameters
    rows, ev = _replay_input(tmp_path)
    out = str(tmp_path / "replayed.tsv")
    with pytest.raises(SystemExit, match=arg.partition("=")[0]):
        run_cli(["replay", "--evidence", ev, "--param", arg, "--out", out])
    assert not os.path.exists(out) and not os.path.exists(out + ".json")


def test_replay_cli_params_json_may_be_a_stored_audit_json(tmp_path, no_git):
    # DESIGN 4.4: rules are pure functions of the table "plus a parameter JSON"; the audit's own
    # audit.json carries the parameters a stored table was gathered and decided with. Its
    # evidence-side values are recorded apart from the parameters the replay applies.
    rows, ev = _replay_input(tmp_path)
    stored = {**A.DEFAULT_PARAMS, "comp_frac": 0.85, "comp_genera": 3, "preset": "asm10",
              "mm_args": ["-N", "20"], "informative_depth": 2.0}
    aj = tmp_path / "audit.json"
    aj.write_text(json.dumps({"iteration": 0, "rule": "competitive", "audited": ["S__r1"],
                              "params": stored}))
    out = str(tmp_path / "replayed.tsv")
    run_cli(["replay", "--evidence", ev, "--params-json", str(aj), "--out", out])
    want, _ = A.replay(ev, "competitive", {"comp_frac": 0.85})
    assert [r["decision"] for r in C.read_tsv(out)] == [r["decision"] for r in want]
    side = C.read_json(out + ".json")
    assert side["params"] == {**DECISION_DEFAULTS, "comp_frac": 0.85}
    assert side["evidence_params"] == {k: stored[k] for k in EVIDENCE_SIDE}


def test_replay_sidecar_round_trips_through_params_json(tmp_path, no_git, audit_calls):
    # a replay's <out>.json is a --params-json source too: its evidence-side values come back
    # with its parameters, so neither a replay of it nor an audit with it reverts to defaults
    rows, ev = _replay_input(tmp_path)
    stored = {**A.DEFAULT_PARAMS, "comp_frac": 0.4, "comp_genera": 3, "informative_depth": 2.0}
    aj = tmp_path / "audit.json"
    aj.write_text(json.dumps({"params": stored}))
    first, second = str(tmp_path / "r1.tsv"), str(tmp_path / "r2.tsv")
    run_cli(["replay", "--evidence", ev, "--params-json", str(aj), "--out", first])
    run_cli(["replay", "--evidence", ev, "--params-json", first + ".json", "--out", second])
    s1, s2 = C.read_json(first + ".json"), C.read_json(second + ".json")
    assert (s2["params"], s2["evidence_params"]) == (s1["params"], s1["evidence_params"])
    assert A.load_params_json(first + ".json") == stored
    run_cli(["audit", "--run-dir", str(tmp_path), "--params-json", first + ".json"])
    assert audit_calls[0]["params"] == stored


def test_replay_cli_stamps_the_table_it_read_even_in_place(tmp_path, no_git):
    # review: the stamp was taken after the output was written, so an in-place replay
    # (--out = --evidence) stamped its own output instead of the table it read
    rows, ev = _replay_input(tmp_path)
    before = C.file_stamp(ev)
    run_cli(["replay", "--evidence", ev, "--rule", "combined", "--param", "comp_frac=0.85",
             "--out", ev])
    assert C.sha256_file(ev) != before["sha256"]           # the table was replaced
    assert C.read_json(ev + ".json")["evidence"] == before


# ============================ audit_iteration end to end (stubbed): audit.json input stamps
def _write_fa(path, recs):
    with open(path, "w") as fh:
        for name, seq in recs:
            fh.write(f">{name}\n{seq}\n")


@pytest.fixture
def mini_run(tmp_path, monkeypatch):
    """A run directory under tmp_path that audit_iteration can audit with no tool and no network:
    minimap2 writes an empty PAF, the reference DNA store is tmp_path/refs (never the shared
    cache), tool versions and git are not run. The depth and GUNC directories hold files the
    audit must not read (other suffixes, logs, all_levels tables, DIAMOND output)."""
    run, refs, depth = tmp_path / "run", tmp_path / "refs", tmp_path / "depth"
    it = run / "iter0"
    (it / "bins").mkdir(parents=True)
    refs.mkdir()
    depth.mkdir()
    anchors = {"S__a": "1.1", "S__b": "6.1", "S__c": None}            # S__c: abstained
    orig = {}
    for i, m in enumerate(anchors):
        orig[m] = [f"{m[-1]}_NODE_{j}" for j in range(4)]
        _write_fa(it / "bins" / f"{m}.fa", [(C.contig_name(m, c), rand_seq(3000, seed=10 * i + j))
                                            for j, c in enumerate(orig[m])])
    C.write_json(str(it / "selection.json"),
                 {m: {"selected": [{"genome_id": g}] if g else [],
                      "tier": "species" if g else "below"} for m, g in anchors.items()})
    C.write_json(str(it / "hits_mapped.json"), {
        "S__a": {"top20": [hit("1.1", 0.98, 60.0, LINS["1.1"]), hit("2.1", 0.86, 20.0, LINS["2.1"])]},
        "S__b": {"top20": [hit("6.1", 0.97, 70.0, lineage(genus="G6"))]},
        "S__c": {"top20": [hit("5.1", 0.80, 10.0, LINS["5.1"])]}})
    for i, g in enumerate(("1.1", "2.1", "5.1", "6.1")):
        _write_fa(refs / f"{g}.fna", [(f"{g}|ACC{i}", rand_seq(5000, seed=100 + i))])
        C.write_json(str(refs / f"{g}.json"), {"genome_id": g, "n_contigs": 1, "bp": 5000})
    every = [c for cs in orig.values() for c in cs]
    for lib, dp in (("LibA", 10.0), ("LibB", 2.0)):
        write_depth(depth, lib, [(c, 3000, dp, 1.0) for c in every])
    write_depth(depth, "LibA", [(c, 3000, 99.0, 1.0) for c in every], suffix=".d2500.txt")
    (depth / "LibA.d1000.log").write_text("log\n")
    (depth / "metabat_depth.txt").write_text("contigName\tcontigLen\ttotalAvgDepth\n")
    gunc_dir = write_gunc_dir(it / "qc", {
        "S__a": ("genus", True, [(c, "genus", "g1", 4) for c in orig["S__a"]]),
        "S__b": ("genus", False, [(c, "genus", "g2", 3) for c in orig["S__b"]])})
    C.write_json(str(run / "run.json"), {"run_id": "run", "sample": "S",
                                         "inputs": {"sample": "S", "depth_dir": str(depth),
                                                    "own_library": "LibA"}})

    def fake_minimap2(target, query, out_paf_gz, params, threads, key=None):
        with gzip.open(out_paf_gz, "wt"):
            pass
        return out_paf_gz
    monkeypatch.setattr(A, "_minimap2", fake_minimap2)
    monkeypatch.setattr(A.R, "ensure_ref_contigs",
                        lambda gids, **kw: {str(g): str(refs / f"{g}.fna") for g in gids})
    monkeypatch.setattr(C, "REF_CONTIGS", str(refs))
    monkeypatch.setattr(C, "tool_version", lambda *a, **k: "stub")
    monkeypatch.setattr(C, "code_provenance", lambda *a, **k: {"stub": True})
    return {"run": str(run), "it": str(it), "refs": str(refs), "depth": str(depth),
            "gunc": gunc_dir, "audit": str(it / "audit")}


def test_stubbed_audit_iteration_runs_end_to_end(mini_run):
    summ = A.audit_iteration(mini_run["run"], 0, mags=["S__a", "S__c"], threads=1)
    assert set(summ) == {"S__a", "S__c"}
    rows = C.read_tsv(os.path.join(mini_run["audit"], "contig_evidence.tsv"))
    assert len(rows) == 8 and {r["mag"] for r in rows} == {"S__a", "S__c"}
    aj = C.read_json(os.path.join(mini_run["audit"], "audit.json"))
    assert aj["libraries"] == ["LibA", "LibB"] and aj["gunc_contigs"] == 8
    assert aj["params"] == A.DEFAULT_PARAMS and aj["audit_version"] == A.AUDIT_VERSION
    assert not os.path.exists(os.path.join(mini_run["audit"], "panel.fna"))


def test_audit_cli_parameters_reach_the_panel_and_audit_json(mini_run):
    # --comp-genera 0: no hit-list competitors, only the MAGs' own references form the panel
    run_cli(["audit", "--run-dir", mini_run["run"], "--mags", "S__a", "S__c", "--threads", "1",
             "--comp-genera", "0", "--param", "comp_frac=0.4"])
    aj = C.read_json(os.path.join(mini_run["audit"], "audit.json"))
    assert aj["params"] == {**A.DEFAULT_PARAMS, "comp_genera": 0, "comp_frac": 0.4}
    panel = {r["gid"] for r in C.read_tsv(os.path.join(mini_run["audit"], "panel.tsv"))}
    assert panel == {"1.1", "6.1"}


def test_audit_json_stamps_the_inputs_the_audit_reads(mini_run):
    # DESIGN 2: every stage summary JSON carries code provenance "and input stamps"
    A.audit_iteration(mini_run["run"], 0, mags=["S__a", "S__c"], threads=1)
    st = C.read_json(os.path.join(mini_run["audit"], "audit.json"))["input_stamps"]
    it = mini_run["it"]
    assert st["run"] == C.file_stamp(os.path.join(mini_run["run"], "run.json"))
    assert st["selection"] == C.file_stamp(os.path.join(it, "selection.json"))
    assert st["hits_mapped"] == C.file_stamp(os.path.join(it, "hits_mapped.json"))
    # the audited MAGs' FASTAs only (S__b is not audited)
    assert st["bins"] == {m: C.file_stamp(os.path.join(it, "bins", f"{m}.fa"))
                          for m in ("S__a", "S__c")}
    # the GUNC files qc reads: the maxCSS table and the per-contig assignments
    want = ["GUNC.progenomes_2.1.maxCSS_level.tsv",
            os.path.join("gunc_output", "S__a.contig_assignments.tsv"),
            os.path.join("gunc_output", "S__b.contig_assignments.tsv")]
    assert st["gunc"] == {f: C.file_stamp(os.path.join(mini_run["gunc"], f)) for f in want}
    # every panel genome's reference DNA (own and competitors), sha256 below the size limit
    panel = {r["gid"] for r in C.read_tsv(os.path.join(mini_run["audit"], "panel.tsv"))}
    assert panel == {"1.1", "2.1", "5.1", "6.1"}
    assert st["ref_contigs"] == {g: C.file_stamp(os.path.join(mini_run["refs"], f"{g}.fna"))
                                 for g in sorted(panel)}


def test_audit_json_stamps_exactly_the_depth_tables_load_depth_reads(mini_run):
    # item 54: the coverage evidence (cov_z, cov_profile_z) comes from <lib>.d1000.txt
    A.audit_iteration(mini_run["run"], 0, threads=1)
    aj = C.read_json(os.path.join(mini_run["audit"], "audit.json"))
    assert aj["input_stamps"]["depth"] == {
        lib: C.file_stamp(os.path.join(mini_run["depth"], f"{lib}.d1000.txt"))
        for lib in aj["libraries"]}
    assert sorted(aj["input_stamps"]["depth"]) == ["LibA", "LibB"]


def test_audit_input_stamps_skip_sha256_above_the_size_limit(mini_run, monkeypatch):
    # large inputs are stamped by size and mtime only: sha256 up to STAMP_SHA_MAX bytes
    monkeypatch.setattr(A, "STAMP_SHA_MAX", 4000, raising=False)
    A.audit_iteration(mini_run["run"], 0, mags=["S__a"], threads=1)
    st = C.read_json(os.path.join(mini_run["audit"], "audit.json"))["input_stamps"]
    for g, s in st["ref_contigs"].items():            # 5,000 bp FASTAs: above the limit
        full = C.file_stamp(os.path.join(mini_run["refs"], f"{g}.fna"))
        assert s == {k: full[k] for k in ("path", "size", "mtime_ns")}
    assert st["selection"]["sha256"] == C.sha256_file(os.path.join(mini_run["it"],
                                                                   "selection.json"))


REAL_MINIMAP2 = A._minimap2          # the module's own, captured before mini_run swaps in a fake


def test_audit_json_records_which_alignments_were_reused(mini_run, monkeypatch):
    # review: _minimap2 reuses a PAF whose key.json matches, and the key holds no reference
    # content, so the reference stamps can describe an alignment that was never made. audit.json
    # says which PAFs were reused and stamps each PAF and key. The real _minimap2 runs here, with
    # `true` as minimap2 (an empty PAF): the first audit aligns, the second reuses.
    true = shutil.which("true")
    if not true:
        pytest.skip("no `true` executable")
    monkeypatch.setattr(A, "_minimap2", REAL_MINIMAP2)
    monkeypatch.setattr(C, "MINIMAP2", true)
    aud = mini_run["audit"]
    pafs = ("contigs_vs_panel.paf.gz", os.path.join("own", "S__a.paf.gz"))   # S__c: abstained
    for reused in (False, True):
        A.audit_iteration(mini_run["run"], 0, mags=["S__a", "S__c"], threads=1)
        st = C.read_json(os.path.join(aud, "audit.json"))["input_stamps"]["alignments"]
        assert st == {f: {"reused": reused, "paf": C.file_stamp(os.path.join(aud, f)),
                          "key": C.file_stamp(os.path.join(aud, f + ".key.json"))}
                      for f in pafs}


# ======================================================================= pilot (read-only)
# a pilot audit that records audit_version (R2A_B_H2O's iteration 0 predates it): the gate is the
# evidence/decision code version, not the bytes of contig_audit.py
PILOT_AUDIT_ITER0 = os.path.join(C.PKG, "runs", "R2A_B_H2O.v2", "iter0")


def _pilot_audit():
    aud = os.path.join(PILOT_AUDIT_ITER0, "audit")
    paths = {k: os.path.join(aud, f) for k, f in (("ev", "contig_evidence.tsv"),
                                                   ("summary", "mag_summary.tsv"),
                                                   ("panel", "panel.tsv"),
                                                   ("json", "audit.json"))}
    if not all(os.path.exists(p) for p in paths.values()):
        pytest.skip("pilot audit outputs not present")
    aj = C.read_json(paths["json"])
    if aj.get("audit_version") != A.AUDIT_VERSION:
        pytest.skip(f"the pilot audit has audit_version {aj.get('audit_version')!r}, "
                    f"not {A.AUDIT_VERSION!r}")
    return paths, aj


def test_replay_reproduces_the_pilot_audit():
    paths, aj = _pilot_audit()
    stored = C.read_tsv(paths["ev"])
    rows, summ = A.replay(paths["ev"], aj["rule"], aj["params"])
    assert len(rows) == len(stored) > 0
    diff = [(s["contig"], s["decision"], r["decision"]) for s, r in zip(stored, rows)
            if (s["contig"], s["decision"]) != (r["contig"], r["decision"])]
    assert not diff, diff[:5]
    want = {r["mag"]: r for r in C.read_tsv(paths["summary"])}
    assert set(summ) == set(want)
    for m in want:
        _summaries_match(summ[m], {k: (v if v != "" else None) for k, v in want[m].items()})


def test_build_panel_on_the_pilot_records():
    paths, aj = _pilot_audit()
    sel = C.read_json(os.path.join(PILOT_AUDIT_ITER0, "selection.json"))
    mapped = C.read_json(os.path.join(PILOT_AUDIT_ITER0, "hits_mapped.json"))
    mags = sorted(aj["audited"])
    lin = A._lineage_index(mapped)
    p = {**A.DEFAULT_PARAMS, **aj["params"]}
    panel, own, comp = A.build_panel(mags, sel, mapped, lin, p)
    stored = {r["gid"]: r for r in C.read_tsv(paths["panel"])}
    assert set(panel) - set(aj.get("panel_missing_dna") or []) == set(stored)
    for g, r in stored.items():
        assert dict(x.rsplit(":", 1) for x in r["owner_mags"].split(";")) == panel[g]["roles"]

    def rank(g, rk):
        return A._rank(lin, g, rk)
    for m in mags:
        hits = collections.defaultdict(list)
        for h in mapped[m].get("top20") or []:
            hits[str(h["genome_id"])].append(h)
        anchor = own[m][0] if own[m] else None
        a_genus, a_species = (rank(anchor, "genus"), rank(anchor, "species")) if anchor else (None, None)
        picks = [g for g, v in panel.items() if v["roles"].get(m) == "hitlist"]
        slot = [g for g in picks if a_genus and rank(g, "genus") == a_genus]
        assert len(slot) <= 1 and all(rank(g, "species") != a_species for g in slot)
        others = [g for g in picks if g not in slot]
        keys = [rank(g, "genus") or f"gid:{g}" for g in others]
        assert len(set(keys)) == len(keys) <= p["comp_genera"]
        for g in picks:
            assert g not in own[m]
            assert any((h.get("af_query") or 0) >= p["comp_af_min"] for h in hits[g])
            if g in slot:
                rivals = [x for x in hits if rank(x, "genus") == a_genus and rank(x, "species")
                          and rank(x, "species") != a_species]
            else:
                key = rank(g, "genus") or f"gid:{g}"
                rivals = [x for x in hits if (rank(x, "genus") or f"gid:{x}") == key]
            best = max(h["identity"] for x in rivals if x not in own[m] for h in hits[x]
                       if (h.get("af_query") or 0) >= p["comp_af_min"])
            assert max(h["identity"] for h in hits[g]) >= best      # the best hit of its genus
        other_refs = {g for o, gs in own.items() if o != m for g in gs} - set(own[m])
        assert other_refs <= set(comp[m])
        assert {g for g, v in panel.items() if v["roles"].get(m) == "other_mag_ref"} <= other_refs
