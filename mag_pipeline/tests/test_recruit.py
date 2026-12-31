"""Step 6 (recruit.py): grouping rule, PAF evidence, decision precedence, read pool, outputs.

The end-to-end tests build a tiny finished refine run (sample S) and a real mag_read_lca DB
(minimap2 -x asm20, 2 threads, a few hundred kb):
  A  CONVERGED, own reference 101.1 (ANI 0.98, AF 80) -> grouped; contig x0 was removed from A
  B  CONVERGED, own reference 202.1 at AF 30 -> decoy
  C, D  CONVERGED, both selected 404.1 at species level -> cluster leaf
  E  MINORITY_ANCHOR, own reference 606.1 -> decoy (E keeps its MAG leaf)
  F  IDENTITY_CONFLICT (not a target; its leaf stays in the DB), own reference 808.1 -> decoy
  505.1, 707.1 audit-panel competitors -> decoys (505.1 is 1.5% from A's region x8)
Run: ~/Documents/py_venv/bin/python -m pytest mag_pipeline/tests/test_recruit.py (from prFBA/)
"""
import argparse
import gzip
import json
import os
import random
import shutil

import numpy as np
import pytest

from mag_pipeline import common as C
from mag_pipeline import qc as Q
from mag_pipeline import recruit as RC
from mag_pipeline import refine as RF

import mag_read_lca as M

SAMPLE = "S"


def _m(b):
    return C.mag_id(SAMPLE, b)


A, B, CC, D, E, F = (_m(x) for x in "ABCDEF")


# ============================================================================ grouping rule
def _sel(*pairs, tier="species"):
    return {"selected": [{"genome_id": g, "identity": i} for g, i in pairs], "tier": tier}


def _hits(*rows):
    return {"top20": [{"genome_id": g, "identity": i, "af_query": af,
                       "lineage_gtdb": f"d__Bacteria;g__G{g};s__G{g} sp", "gtdb_accession": None}
                      for g, i, af in rows]}


def plan_inputs():
    sel = {"A": _sel(("1.1", 0.98)), "B": _sel(("2.1", 0.97)),
           "C": _sel(("3.1", 0.97)), "D": _sel(("3.1", 0.96)),
           "E": _sel(("4.1", 0.99)), "F": _sel(("5.1", 0.99)),
           "G": _sel(("6.1", 0.85), tier="genus"),
           "H": _sel(("7.1", 0.97)), "I": _sel(("7.1", 0.88), tier="genus"),
           "J": _sel(("8.1", 0.98)), "K": _sel(("9.1", 0.99)),
           "L": _sel(("10.1", 0.97)), "N": _sel(("10.1", 0.98)),
           "P": _sel(("11.1", 0.97)), "Z": {"selected": [], "tier": "abstain"}}
    hits = {"A": _hits(("1.1", 0.98, 80.0)), "B": _hits(("2.1", 0.97, 40.0)),
            "C": _hits(("3.1", 0.97, 70.0)), "D": _hits(("3.1", 0.96, 30.0)),
            "E": _hits(("4.1", 0.99, 90.0)), "F": _hits(("5.1", 0.99, 90.0)),
            "G": _hits(("6.1", 0.85, 60.0)), "H": _hits(("7.1", 0.97, 70.0)),
            "I": _hits(("7.1", 0.88, 20.0)),
            "J": _hits(("8.1", 0.98, 70.0)), "K": _hits(("9.1", 0.99, 90.0), ("8.1", 0.97, 60.0)),
            "L": _hits(("10.1", 0.97, 60.0)), "N": _hits(("10.1", 0.98, 60.0)),
            "P": _hits(("11.1", 0.97, 50.0), ("11.1", 0.93, 70.0)), "Z": _hits()}
    status = {m: "CONVERGED" for m in sel}
    status.update(E="MINORITY_ANCHOR", F="IDENTITY_CONFLICT", N="IDENTITY_CONFLICT",
                  Z="ABSTAINED_NO_CHANGE")
    return sel, hits, status


def test_grouping_rule_design_default():
    sel, hits, status = plan_inputs()
    plan = RC.plan_leaves(sel, hits, status, panel_gids=["12.1", "1.1"])
    assert plan["groups"] == {"1.1": "A", "8.1": "J", "9.1": "K", "11.1": "P"}
    # shared species-level references: one cluster leaf, IDENTITY_CONFLICT selectors count
    assert plan["clusters"] == {"3.1": ["C", "D"], "10.1": ["L", "N"]}
    d = plan["decoys"]
    assert "AF_query 40.0 < 50" in d["2.1"]
    assert "MINORITY_ANCHOR" in d["4.1"] and "IDENTITY_CONFLICT" in d["5.1"]
    assert "ANI 0.85" in d["6.1"]
    assert "1 at species level" in d["7.1"]          # shared, only one selector at >= 95
    assert d["12.1"] == "audit-panel competitor" and "1.1" not in d
    assert set(plan["targets"]) == set(sel) - {"F", "N"}
    assert plan["per_mag"]["E"]["target"] and plan["per_mag"]["E"]["ref_class"] == "own_decoy"
    assert plan["per_mag"]["C"]["ref_class"] == "cluster"
    assert plan["per_mag"]["A"]["ref_class"] == "grouped"
    assert plan["per_mag"]["Z"]["ref_class"] == "no_reference"
    # AF is read from the MAG's hit record (the best-identity hit to that genome)
    assert plan["selectors"]["11.1"]["P"]["af_query"] == 50.0
    # K also holds 8.1 at species level and AF >= 50: the stricter rule would refuse it
    assert plan["same_species_changes"] == ["8.1"]


def test_grouping_rule_same_species_variant():
    sel, hits, status = plan_inputs()
    plan = RC.plan_leaves(sel, hits, status, params={"exclusive_rule": "same_species"})
    assert "8.1" not in plan["groups"] and plan["clusters"]["8.1"] == ["J", "K"]
    assert plan["exclusive_rule"] == "same_species"


def test_build_tree_shared_reference_is_a_cluster_leaf():
    """mag_read_lca.build_tree: a grouped reference shares its MAG's leaf; an ungrouped one gets
    a species leaf of its own (the cluster leaf), shared with any same-species reference."""
    lin = {g: {"domain": "Bacteria", "phylum": "P", "class": "Cl", "order": "Or",
               "family": "Fam", "genus": "Gen", "species": sp}
           for g, sp in (("1.1", "Gen a"), ("3.1", "Gen c"), ("13.1", "Gen c"), ("2.1", "Gen b"))}
    for m in ("A", "C", "D"):
        lin[m] = {"domain": "Bacteria", "phylum": "P", "class": "Cl", "order": "Or",
                  "family": "Fam", "genus": "Gen", "species": ""}
    parent, rank, name, g2l = M.build_tree(lin, {"A", "C", "D"}, {"1.1": "A"})
    assert g2l["1.1"] == g2l["A"]
    assert rank[g2l["3.1"]] == "species" and name[g2l["3.1"]] == "s__Gen c"
    assert g2l["3.1"] not in {g2l["C"], g2l["D"], g2l["A"]}
    assert g2l["13.1"] == g2l["3.1"]                    # same GTDB species -> same leaf
    assert g2l["2.1"] != g2l["3.1"]
    # a blank intermediate rank is a per-genome placeholder: no shared leaf through it
    lin["14.1"] = dict(lin["3.1"], order="")
    g2l = M.build_tree(lin, {"A", "C", "D"}, {"1.1": "A"})[3]
    assert g2l["14.1"] != g2l["3.1"]


# ============================================================================ PAF evidence
def _paf(q, qlen, qs, qe, target, nm, bl, de, AS=None, te=None, NM=None):
    """A PAF line; nm = matches (column 10), bl = alignment columns (column 11). The target span
    is te (default bl: no indel); NM adds the NM tag (minimap2: columns - matches + ambiguous)."""
    tags = ["tp:A:P", f"de:f:{de}", f"AS:i:{AS if AS is not None else nm}"]
    if NM is not None:
        tags.append(f"NM:i:{NM}")
    return [q, str(qlen), str(qs), str(qe), "+", target, "100000", "0",
            str(bl if te is None else te), str(nm), str(bl), "60"] + tags


def test_union_aligned_fraction_and_overlap_rule():
    """Union over ALL gated blocks (DESIGN 4.2): a block overlapping a better one contributes only
    its uncovered part (no block is dropped whole); matches / identity_columns follow DESIGN 4.2's
    greedy rule as contig_audit.parse_paf applies it (matches first; a block overlapping the kept
    union by > 10% of its span is left out; kept blocks count matches on their uncovered part)."""
    lines = [
        _paf("q", 10000, 0, 4000, "X::c1", 3960, 4000, 0.01),
        _paf("q", 10000, 3500, 7000, "X::c2", 3400, 3500, 0.02),    # 500 bp covered: 3000 new
        _paf("q", 10000, 7000, 9000, "X::c3", 1960, 2000, 0.02),
        _paf("q", 10000, 9000, 9150, "X::c4", 150, 150, 0.0),       # block < 200: gate
        _paf("q", 10000, 9200, 9900, "X::c5", 520, 700, 0.25),      # 1 - de < 0.80: gate
        _paf("q", 10000, 0, 3000, "Y::d1", 2900, 3000, 0.03),
        _paf("q", 10000, 2850, 6000, "Y::d2", 3100, 3150, 0.03),    # best first; d1 adds 2850
    ]
    qlen, ev = RC.aggregate_blocks(lines)
    assert qlen == 10000
    x, y = ev["X"], ev["Y"]
    assert x["n_blocks"] == 3 and x["aln_bp"] == 9000 and x["aln_frac"] == pytest.approx(0.9)
    assert x["span_bp"] == 9000 and x["ins_bp"] == 0
    assert x["identity"] == pytest.approx((0.99 * 4000 + 0.98 * 3000 + 0.98 * 2000) / 9000)
    # DESIGN 4.2 greedy set: c2 overlaps c1 by 500/3500 = 14% > 10% -> out of matches
    assert x["matches"] == 3960 + 1960
    assert x["identity_columns"] == pytest.approx((3960 + 1960) / 6000)
    # Y by matches: d2 first; d1 overlaps it by 150/3000 = 5% -> kept, counted on 2850 bp only
    assert y["n_blocks"] == 2 and y["aln_bp"] == 6000
    assert y["matches"] == 3100 + 2900 * 2850 // 3000
    assert y["identity_columns"] == pytest.approx(6000 / 6150)
    # a genome whose blocks all fail the gate has no evidence
    _, ev2 = RC.aggregate_blocks([_paf("q", 10000, 0, 150, "Z::z", 150, 150, 0.0)])
    assert ev2 == {}
    # the cov_min gate (reads) drops blocks spanning less than that fraction of the query
    _, ev3 = RC.aggregate_blocks([_paf("r", 150, 0, 100, "X::c", 99, 100, 0.01)],
                                 min_block=50, cov_min=0.8)
    assert ev3 == {}
    # pilot pattern (NODE_2502): a 24% overlap no longer removes the second block's other 76%
    _, ev4 = RC.aggregate_blocks([_paf("p", 10399, 1901, 6902, "G::1", 4900, 5001, 0.02),
                                  _paf("p", 10399, 6573, 7943, "G::2", 1340, 1370, 0.02)])
    assert ev4["G"]["aln_bp"] == 7943 - 1901 and ev4["G"]["matches"] == 4900


def test_aggregate_excludes_inserted_bases_like_a_split_alignment():
    """Finding 1: minimap2 asm20 can bridge a non-homologous segment inside ONE block as an
    insertion/deletion pair (pilot NODE_191: 10.7 kb inserted, 1 - de 0.976). Its inserted query
    bases (columns - target span) count as unaligned, so the bridged block and the split alignment
    of its two flanks give the same aln_frac; span_frac keeps the old (insertion-inclusive) union."""
    bridged = [_paf("b", 12000, 1000, 11000, "G::1", 5940, 10000, 0.0102, te=6000, NM=4060)]
    split = [_paf("b", 12000, 1000, 4000, "G::1", 2970, 3000, 0.01),
             _paf("b", 12000, 8000, 11000, "G::2", 2970, 3000, 0.01)]
    eb, es = RC.aggregate_blocks(bridged)[1]["G"], RC.aggregate_blocks(split)[1]["G"]
    assert eb["aln_frac"] == es["aln_frac"] == pytest.approx(0.5)
    assert eb["identity"] == pytest.approx(es["identity"], abs=1e-3)
    assert eb["ins_bp"] == 4000 and es["ins_bp"] == 0
    assert eb["span_frac"] == pytest.approx(10000 / 12000)
    assert eb["identity_columns"] == pytest.approx(0.594)          # DESIGN 4.2 identity
    # the decision follows: 0.5 passes min_aln_frac, a little less is LOW_COVERAGE either way
    for lines in (bridged, split):
        _, ev = RC.aggregate_blocks([f[:1] + ["12100"] + f[2:] for f in lines])
        assert ev["G"]["aln_frac"] < 0.5
    # ambiguous bases: minimap2 leaves them out of the columns and puts them in NM, so
    # ins = columns - target span + (NM - (columns - matches)); without NM they count as 0
    amb = _paf("a", 1300, 0, 1300, "G::1", 990, 1200, 0.01, te=1100, NM=310)
    assert RC.paf_block(amb)["ins"] == 200 and RC.paf_block(amb)["aligned"] == 1100
    assert RC.paf_block(amb[:-1])["ins"] == 100


def test_aggregate_call_block_counts_first():
    """Finding 3: blocks go best first by AS (the call's order), so the block that won the call
    always counts; a lower-AS block with more matches covering the same bases adds only the rest."""
    lines = [_paf("c", 8000, 0, 5000, "G::1", 4500, 5000, 0.01, AS=4900),
             _paf("c", 8000, 0, 6000, "G::2", 4800, 6000, 0.12, AS=3000)]
    ev = RC.aggregate_blocks(lines)[1]["G"]
    assert ev["n_blocks"] == 2 and ev["aln_bp"] == 6000
    assert ev["identity"] == pytest.approx((0.99 * 5000 + 0.88 * 1000) / 6000)
    # the diagnostic DESIGN 4.2 columns follow contig_audit.parse_paf (matches first): there the
    # higher-matches G::2 is kept and the AS-best block dropped; the call's evidence is unaffected
    assert ev["matches"] == 4800 and ev["identity_columns"] == pytest.approx(0.8)


def test_iter_paf_queries_groups_consecutive_lines(tmp_path):
    p = tmp_path / "x.paf.gz"
    with gzip.open(p, "wt") as fh:
        for f in (_paf("a", 1000, 0, 900, "X::1", 890, 900, 0.01),
                  _paf("a", 1000, 0, 900, "Y::1", 880, 900, 0.02),
                  _paf("b", 2000, 0, 1500, "X::2", 1490, 1500, 0.0)):
            fh.write("\t".join(f) + "\n")
    got = [(q, len(ls)) for q, ls in RC.iter_paf_queries(str(p))]
    assert got == [("a", 2), ("b", 1)]


# ============================================================================ decision
GL = {A: 10, "101.1": 10, B: 20, CC: 30, D: 31, "404.1": 40, F: 50, "505.1": 60, "202.1": 70}
LEAVES = {10: {"kind": "mag", "mag": A, "members": [], "genomes": [A, "101.1"], "name": A},
          20: {"kind": "mag", "mag": B, "members": [], "genomes": [B], "name": B},
          30: {"kind": "mag", "mag": CC, "members": [], "genomes": [CC], "name": CC},
          31: {"kind": "mag", "mag": D, "members": [], "genomes": [D], "name": D},
          40: {"kind": "cluster", "mag": None, "members": [CC, D], "genomes": ["404.1"],
               "name": "s__G4 sp"},
          50: {"kind": "nontarget", "mag": F, "members": [], "genomes": [F], "name": F},
          60: {"kind": "decoy", "mag": None, "members": [], "genomes": ["505.1"],
               "name": "s__G1 sp5"},
          70: {"kind": "decoy", "mag": None, "members": [], "genomes": ["202.1"],
               "name": "s__G2 sp"}}


def _call(best, taxid=None, rank="species", tier="species", tied=None, ident=0.99,
          status="C", reason="leaf"):
    tied = tied if tied is not None else [best]
    return {"status": status, "id": "q", "taxid": taxid if taxid is not None else GL.get(best, 0),
            "best_identity": ident, "n_tied": len(tied), "tied": tied, "tied_truncated": False,
            "tier": tier if status == "C" else "", "reason": reason, "best_genome": best,
            "second_genome": "", "second_identity": None, "node_name": "n", "node_rank": rank}


def _ev(ident, frac):
    return {"identity": ident, "aln_frac": frac, "aln_bp": int(frac * 5000), "matches": 0,
            "n_blocks": 1}


class _Prof:
    def __init__(self, tz, cz):
        self.v = (tz, cz)

    def z(self, seq, orig):
        return self.v


def decide(call, agg, orig="c1", removed=None, prof=None, params=None):
    return RC.decide_contig(call, agg, GL, LEAVES, orig=orig, removed_by=removed or {},
                            profile={A: prof} if prof else None, seq="ACGT" * 1000,
                            params=params)


def test_decision_statuses_and_precedence():
    ok = {"101.1": _ev(0.99, 0.9)}
    assert decide(None, {})["status"] == "UNCLASSIFIED"
    assert decide(_call("", status="U", reason="no_hit", ident=None), {})["status"] == \
        "UNCLASSIFIED"
    r = decide(_call("101.1", taxid=99, rank="family", tier="family", ident=0.93),
               {"101.1": _ev(0.93, 0.9)})
    assert r["status"] == "LOW_IDENTITY" and r["mag"] == A
    # tie across leaves of different species -> AMBIGUOUS; inside one cluster -> CLUSTER_CREDIT
    r = decide(_call("101.1", taxid=99, rank="genus", tied=["101.1", "505.1"]), ok)
    assert r["status"] == "AMBIGUOUS"
    r = decide(_call("404.1", taxid=98, rank="genus", tied=["404.1", CC]),
               {"404.1": _ev(0.99, 0.9)})
    assert r["status"] == "CLUSTER_CREDIT" and r["mag"] == [CC, D]
    assert decide(_call("505.1"), {"505.1": _ev(0.99, 1)})["status"] == "DECOY"
    r = decide(_call(F), {F: _ev(1.0, 1)})
    assert r["status"] == "DECOY" and "non-target" in r["reason"]
    r = decide(_call("404.1"), {"404.1": _ev(0.99, 1)})
    assert r["status"] == "CLUSTER_CREDIT" and r["mag"] == [CC, D]
    # target leaf: the removed-return block comes first (even at perfect evidence)
    r = decide(_call("101.1"), ok, removed={"c1": {A}})
    assert r["status"] == "REMOVED_RETURN_BLOCKED" and r["mag"] == A
    assert decide(_call("101.1"), ok, removed={"c1": {B}})["status"] == "RECRUITED"
    r = decide(_call("101.1"), {"101.1": _ev(0.94, 0.3)}, removed={"c1": {A}})
    assert r["status"] == "REMOVED_RETURN_BLOCKED"
    r = decide(_call("101.1"), ok)
    assert r["status"] == "RECRUITED" and r["mag"] == A and "grouped reference 101.1" in r["reason"]


def test_decision_thresholds():
    t = lambda agg, **kw: decide(_call("101.1"), agg, **kw)["status"]   # noqa: E731
    assert t({"101.1": _ev(0.9499, 0.9)}) == "LOW_IDENTITY"
    assert t({"101.1": _ev(0.95, 0.9)}) == "RECRUITED"
    assert t({"101.1": _ev(0.99, 0.4999)}) == "LOW_COVERAGE"
    assert t({"101.1": _ev(0.99, 0.50)}) == "RECRUITED"
    # runner-up: best other LEAF within 0.01 -> AMBIGUOUS; exactly 0.01 below passes
    assert t({"101.1": _ev(0.99, 0.9), "505.1": _ev(0.981, 0.9)}) == "AMBIGUOUS"
    assert t({"101.1": _ev(0.99, 0.9), "505.1": _ev(0.98, 0.9)}) == "RECRUITED"
    # a runner-up aligned over < 0.25 of the contig does not count
    assert t({"101.1": _ev(0.99, 0.9), "505.1": _ev(0.995, 0.2)}) == "RECRUITED"
    # the MAG's own contigs are on the winning leaf: never a runner-up
    assert t({"101.1": _ev(0.99, 0.9), A: _ev(0.999, 0.9)}) == "RECRUITED"
    # composition / coverage: |z| >= 3 fails, None passes, comp_cov=False only records
    ok = {"101.1": _ev(0.99, 0.9)}
    assert t(ok, prof=_Prof(3.0, 0.1)) == "COMP_COV_OUTLIER"
    assert t(ok, prof=_Prof(0.5, -3.2)) == "COMP_COV_OUTLIER"
    assert t(ok, prof=_Prof(2.99, None)) == "RECRUITED"
    assert t(ok, prof=_Prof(None, None)) == "RECRUITED"
    # tnf_z is the z of a distance to the MAG's TNF centroid: one-sided (a contig closer to the
    # centroid than the MAG's own contigs is consistent); cov_z stays two-sided
    assert t(ok, prof=_Prof(-3.5, 0.1)) == "RECRUITED"
    assert t(ok, prof=_Prof(-3.5, 3.1)) == "COMP_COV_OUTLIER"
    r = decide(_call("101.1"), ok, prof=_Prof(5.0, 0.0), params={"comp_cov": False})
    assert r["status"] == "RECRUITED" and r["tnf_z"] == 5.0
    # runner-up check precedes composition
    r = decide(_call("101.1"), {"101.1": _ev(0.99, 0.9), "505.1": _ev(0.985, 0.9)},
               prof=_Prof(9.0, 9.0))
    assert r["status"] == "AMBIGUOUS" and r["runner_up_identity"] == 0.985


def test_classify_cmd_always_cpu():
    cmd = RC.classify_cmd("db", "q.fa", "out/p", preset="sr", threads=2,
                          knobs={"min_block": 50, "t_species": 0.995}, reads2="r2.fq.gz")
    assert cmd[cmd.index("--backend") + 1] == "cpu"
    assert cmd[cmd.index("--preset") + 1] == "sr" and "--reads2" in cmd
    assert cmd[cmd.index("--min-block") + 1] == "50"
    assert cmd[cmd.index("--t-species") + 1] == "0.995"
    assert cmd.index("--minimap2") < cmd.index("classify")


def test_unbinned_pool_and_length_bands(tmp_path):
    asm = tmp_path / "asm.fa"
    C.write_fasta(str(asm), [("c1", "A" * 1500), ("c2", "C" * 999), ("c3", "G" * 3000)])
    pool = RC.unbinned_pool(str(asm), {"c3"}, SAMPLE)
    assert pool == [(f"{SAMPLE}__unbinned|c1", "A" * 1500)]
    assert [RC.length_band(x) for x in (1000, 2500, 5000, 10000, 50000)] == \
        ["1k-2.5k", "2.5k-5k", "5k-10k", "10k-50k", ">=50k"]


# ============================================================================ reads
def _write_calls(path, rows):
    with gzip.open(path, "wt") as fh:
        fh.write("#status\tread_id\ttaxid\tbest_AS\tbest_identity\tblock\tq_cov\tread_len\t"
                 "exp_identity\tn_tied\ttied_genomes\tlca_taxid\ttier\treason\tbest_genome\t"
                 "second_genome\tsecond_AS\tsecond_identity\tnode_name\tnode_rank\n")
        for st, rid, tax, ident, tied, tier, reason, best, rank in rows:
            fh.write("\t".join([st, rid, str(tax), "", ident, "", "", "150", "", str(len(tied)),
                                ",".join(tied), "", tier, reason, best, "", "", "", "n",
                                rank]) + "\n")


def test_read_assignments_parquet(tmp_path):
    import pyarrow.parquet as pq
    p = tmp_path / "r.reads.tsv.gz"
    _write_calls(p, [
        ("C", "7", 10, "0.9990", ["101.1"], "species", "leaf", "101.1", "species"),
        ("C", "9", 40, "1.0000", ["404.1"], "species", "leaf", "404.1", "species"),
        ("C", "11", 60, "0.9970", ["505.1"], "species", "leaf", "505.1", "species"),
        ("C", "12", 99, "0.9900", ["101.1"], "genus", "tier_cap", "101.1", "genus"),
        ("C", "13", 98, "0.9990", ["101.1", "505.1"], "species", "lca", "101.1", "genus"),
        ("U", "15", 0, "", [], "", "no_hit", "", ""),
    ])
    out = tmp_path / "read_assignments.parquet"
    by_status, by_mag = RC.write_read_assignments(str(p), str(out), GL, LEAVES, chunk=2)
    t = pq.read_table(out)
    assert tuple(t.column_names) == RC.READ_COLUMNS
    d = t.to_pydict()
    assert d["read_ordinal"] == [7, 9, 11, 12, 13, 15]
    assert d["status"] == ["RECRUITED", "CLUSTER_CREDIT", "DECOY", "LOW_IDENTITY", "AMBIGUOUS",
                           "UNCLASSIFIED"]
    assert d["mag"][:2] == [A, f"{CC};{D}"] and d["mag"][5] is None
    assert by_mag == {A: 1} and by_status["RECRUITED"] == 1


def test_read_credit_tiers(tmp_path):
    """Two-tier read credit (analysis/read_credit_tiers/README.md §2 and §11): a pair whose best and tied
    genomes sit on one target-MAG leaf is RECRUITED at best_identity >= t_L, P at >= t_P (the parsed
    call value: 0.98 and 0.96 sit on the grid), L below; every other status is unchanged."""
    import pyarrow.parquet as pq
    p = tmp_path / "r.reads.tsv.gz"
    rows = [
        ("C", "7", 10, "0.9990", ["101.1"], "species", "leaf", "101.1", "species"),     # P (species leaf)
        ("C", "12", 99, "0.9900", ["101.1"], "genus", "tier_cap", "101.1", "genus"),    # P (promoted)
        ("C", "21", 99, "0.9700", [A, "101.1"], "genus", "tier_cap", A, "genus"),       # L: own contig + ref
        ("C", "22", 99, "0.9500", ["101.1"], "genus", "tier_cap", "101.1", "genus"),    # below t_L
        ("C", "23", 99, "0.9800", ["101.1"], "genus", "tier_cap", "101.1", "genus"),    # P on the grid
        ("C", "24", 99, "0.9600", ["101.1"], "genus", "tier_cap", "101.1", "genus"),    # L on the grid
        ("C", "13", 98, "0.9990", ["101.1", "505.1"], "species", "lca", "101.1", "genus"),
        ("C", "25", 99, "0.9900", ["101.1", "..."], "genus", "tier_cap", "101.1", "genus"),  # truncated
        ("C", "26", 99, "0.9900", ["101.1", "505.1"], "genus", "tier_cap", "101.1", "genus"),  # two leaves
        ("C", "27", 99, "0.9900", [F], "genus", "tier_cap", F, "genus"),                # non-target MAG
        ("C", "28", 99, "0.9900", ["505.1"], "genus", "tier_cap", "505.1", "genus"),    # decoy
        ("C", "29", 99, "0.9900", ["404.1"], "genus", "tier_cap", "404.1", "genus"),    # cluster leaf
        ("C", "9", 40, "1.0000", ["404.1"], "species", "leaf", "404.1", "species"),
        ("U", "15", 0, "", [], "", "no_hit", "", ""),
    ]
    _write_calls(p, rows)
    out = tmp_path / "read_assignments.parquet"
    tiers = {}
    by_status, by_mag = RC.write_read_assignments(str(p), str(out), GL, LEAVES, chunk=3,
                                                  read_credit={"t_P": 0.98, "t_L": 0.96}, tiers=tiers)
    d = pq.read_table(out).to_pydict()
    got = {o: (s, m, c) for o, s, m, c in zip(d["read_ordinal"], d["status"], d["mag"], d["credit_tier"])}
    assert got[7] == ("RECRUITED", A, "P") and got[12] == ("RECRUITED", A, "P")
    assert got[21] == ("RECRUITED", A, "L") and got[23] == ("RECRUITED", A, "P")
    assert got[24] == ("RECRUITED", A, "L")
    assert got[22] == ("LOW_IDENTITY", A, None)
    for o, st in ((13, "AMBIGUOUS"), (25, "LOW_IDENTITY"), (26, "LOW_IDENTITY"), (27, "LOW_IDENTITY"),
                  (28, "LOW_IDENTITY"), (29, "LOW_IDENTITY"), (9, "CLUSTER_CREDIT"), (15, "UNCLASSIFIED")):
        assert got[o][0] == st and got[o][2] is None, o
    assert d["tier"][d["read_ordinal"].index(12)] == "genus"            # mag_read_lca's tier is kept
    assert by_mag == {A: 5} and by_status["RECRUITED"] == 5
    assert dict(tiers["P"]) == {A: 3} and dict(tiers["L"]) == {A: 2}
    assert dict(tiers["transitions"]) == {("LOW_IDENTITY", "RECRUITED"): 4}
    cs = RC.credit_summary(tiers, {"per_mag": {A: {"ref_class": "grouped"}}}, {"t_P": 0.98, "t_L": 0.96})
    assert cs["pairs"] == {"P": 3, "L": 2} and cs["by_mag"][A] == {"P": 3, "L": 2, "ref_class": "grouped"}
    assert cs["no_reference_mags"] == {} and cs["transitions"] == {"LOW_IDENTITY->RECRUITED": 4}
    # read_credit None: the species-leaf rule alone, no credit_tier
    out0 = tmp_path / "read_assignments0.parquet"
    by_status0, by_mag0 = RC.write_read_assignments(str(p), str(out0), GL, LEAVES, read_credit=None)
    d0 = pq.read_table(out0).to_pydict()
    assert by_mag0 == {A: 1} and set(d0["credit_tier"]) == {None}
    assert [s for s in d0["status"] if s == "RECRUITED"] == ["RECRUITED"]
    # thresholds: 0.80 <= t_L <= t_P <= t_species
    assert RC.check_params({"read_credit": None}) == {"read_credit": None}
    for bad in ({"t_P": 0.95, "t_L": 0.96}, {"t_P": 0.98}, {"t_P": 0.999, "t_L": 0.96},
                {"t_P": 0.98, "t_L": 0.70}):
        with pytest.raises(ValueError, match="read_credit"):
            RC.check_params({"read_credit": bad})


def _campaign(tmp_path, n=10):
    import pyarrow as pa
    import pyarrow.parquet as pq
    cd = tmp_path / "campaign"
    cd.mkdir()
    un = np.zeros(n, bool)
    un[[0, 3, 7]] = True
    np.save(cd / f"{SAMPLE}.unassembled.mask.npy", np.packbits(un))
    C.write_json(str(cd / f"{SAMPLE}.unassembled.json"), {"pairs": n, "unassembled_pairs": 3})
    C.write_json(str(cd / f"{SAMPLE}.assembly.mappings.meta.json"),
                 {"contigs": ["assembly::k_bin", "assembly::k_free"]})
    # pairs 1,2 on the binned contig; 4 on both; 5,6,8 only on the unbinned one; 9 has no row
    ro = [1, 2, 4, 4, 5, 6, 8]
    ci = [0, 0, 0, 1, 1, 1, 1]
    pq.write_table(pa.table({"read_ordinal": pa.array(ro, pa.int64()),
                             "mate": pa.array([1] * len(ro), pa.int8()),
                             "contig_id": pa.array(ci, pa.int32())}),
                   cd / f"{SAMPLE}.assembly.mappings.parquet", row_group_size=3)
    return str(cd)


def test_unbinned_pair_mask(tmp_path):
    cd = _campaign(tmp_path)
    mask, st = RC.unbinned_pair_mask(cd, SAMPLE, {"k_bin"})
    assert np.flatnonzero(mask).tolist() == [0, 3, 5, 6, 7, 8]
    assert st["assembled_on_unbinned_only"] == 3 and st["assembled_on_binned"] == 3
    assert st["assembled_without_rows"] == 1 and st["unassembled_with_rows"] == 0
    C.write_json(os.path.join(cd, f"{SAMPLE}.unassembled.json"),
                 {"pairs": 10, "unassembled_pairs": 4})
    with pytest.raises(RuntimeError, match="unassembled mask"):
        RC.unbinned_pair_mask(cd, SAMPLE, {"k_bin"})


def test_extract_pairs_uses_raw_ordinals(tmp_path):
    r1, r2 = tmp_path / "r_1.fq.gz", tmp_path / "r_2.fq.gz"
    for path, mate in ((r1, 1), (r2, 2)):
        with gzip.open(path, "wt") as fh:
            for i in range(6):
                fh.write(f"@read{i}/{mate} x\n{'ACGT' * 10}\n+\n{'I' * 40}\n")
    mask = np.array([0, 1, 0, 1, 1, 0], bool)
    o1, o2 = str(tmp_path / "o_1.fq.gz"), str(tmp_path / "o_2.fq.gz")
    assert RC.extract_pairs(str(r1), str(r2), mask, o1, o2) == 3
    heads = [ln for i, ln in enumerate(gzip.open(o1, "rt")) if i % 4 == 0]
    assert heads == ["@1\n", "@3\n", "@4\n"]
    assert RC.extract_pairs(str(r1), str(r2), mask, o1, o2, max_pairs=2) == 2
    assert sum(1 for _ in gzip.open(o2, "rt")) == 8
    with pytest.raises(RuntimeError, match="mask covers"):
        RC.extract_pairs(str(r1), str(r2), np.ones(7, bool), o1, o2)


# ============================================================================ end to end
def _rand(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(rng, s, rate):
    out = list(s)
    for i in range(len(out)):
        if rng.random() < rate:
            out[i] = rng.choice([b for b in "ACGT" if b != out[i]])
    return "".join(out)


def _chunks(seq, start, stop, size, prefix):
    return [(f"{prefix}{i + 1}", seq[a:a + size])
            for i, a in enumerate(range(start, stop, size))]


EXPECTED = {"x0": "REMOVED_RETURN_BLOCKED", "x4": "RECRUITED", "x5": "LOW_COVERAGE",
            "x6": "LOW_IDENTITY", "x7": "COMP_COV_OUTLIER", "x8": "AMBIGUOUS",
            "y4": "DECOY", "w3": "DECOY", "u4": "CLUSTER_CREDIT", "t4": "DECOY",
            "t5": "RECRUITED", "z1": "UNCLASSIFIED"}


def _revcomp(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def _toy_reads(root, rng, X, Y, U):
    """50 read pairs (300 bp fragments) and a campaign dir: pairs 0-9 from A's contigs and 30-39
    random are unassembled; 10-19 from A's contigs map to a1 (binned: excluded); 20-29 from y4 and
    40-49 from u4 map only to unbinned contigs (included)."""
    frags = []
    for i in range(50):
        if i < 20:
            a = 6000 + 1900 * i
            frags.append(X[a:a + 300])
        elif i < 30:
            a = 30000 + 450 * (i - 20)
            frags.append(Y[a:a + 300])
        elif i < 40:
            frags.append(_rand(rng, 300))
        else:
            a = 30000 + 450 * (i - 40)
            frags.append(U[a:a + 300])
    r1, r2 = os.path.join(root, "toy_1.fq.gz"), os.path.join(root, "toy_2.fq.gz")
    with gzip.open(r1, "wt") as f1, gzip.open(r2, "wt") as f2:
        for i, fr in enumerate(frags):
            f1.write(f"@p{i}/1\n{fr[:150]}\n+\n{'I' * 150}\n")
            f2.write(f"@p{i}/2\n{_revcomp(fr[150:])}\n+\n{'I' * 150}\n")
    import pyarrow as pa
    import pyarrow.parquet as pq
    cd = os.path.join(root, "campaign")
    os.makedirs(cd)
    un = np.zeros(50, bool)
    un[list(range(10)) + list(range(30, 40))] = True
    np.save(os.path.join(cd, f"{SAMPLE}.unassembled.mask.npy"), np.packbits(un))
    C.write_json(os.path.join(cd, f"{SAMPLE}.unassembled.json"),
                 {"pairs": 50, "unassembled_pairs": int(un.sum())})
    C.write_json(os.path.join(cd, f"{SAMPLE}.assembly.mappings.meta.json"),
                 {"contigs": ["assembly::a1", "assembly::y4", "assembly::u4"]})
    ro = list(range(10, 20)) + list(range(20, 30)) + list(range(40, 50))
    ci = [0] * 10 + [1] * 10 + [2] * 10
    pq.write_table(pa.table({"read_ordinal": pa.array(ro, pa.int64()),
                             "contig_id": pa.array(ci, pa.int32())}),
                   os.path.join(cd, f"{SAMPLE}.assembly.mappings.parquet"))
    return r1, r2, cd


def build_toy_run(root):
    """A finished refine run (final/, run.json, iter0 hits/panel/QC) plus reference DNA."""
    rng = random.Random(7)
    X, Y, W, U, T = (_rand(rng, n) for n in (70000, 40000, 25000, 40000, 30000))
    ref = {"101.1": _mutate(rng, X, 0.01), "202.1": _mutate(rng, Y, 0.01),
           "404.1": _mutate(rng, U, 0.01), "505.1": _mutate(rng, X[62000:67000], 0.015),
           "606.1": _mutate(rng, T, 0.03), "707.1": _rand(rng, 20000),
           "808.1": _rand(rng, 10000)}
    mags = {A: _chunks(X, 5000, 45000, 5000, "a"), B: _chunks(Y, 0, 30000, 5000, "b"),
            CC: _chunks(U, 0, 15000, 5000, "c"), D: _chunks(U, 15000, 30000, 5000, "d"),
            E: _chunks(T, 0, 15000, 5000, "e"), F: _chunks(W, 0, 20000, 5000, "f")}
    pool = {"x0": X[0:5000], "x4": X[45000:50000], "x5": X[50000:52000] + _rand(rng, 6000),
            "x6": _mutate(rng, X[52000:57000], 0.06), "x7": X[57000:62000],
            "x8": X[62000:67000], "s1": X[67000:67800], "y4": Y[30000:35000],
            "w3": W[2500:7500], "u4": U[30000:35000], "t4": T[20000:25000],
            "t5": T[6000:8400], "z1": _rand(rng, 5000)}
    run = os.path.join(root, "run")
    fin = os.path.join(run, "final")
    os.makedirs(os.path.join(fin, "bins"))
    for m, recs in mags.items():
        C.write_fasta(os.path.join(fin, "bins", f"{m}.fa"),
                      [(C.contig_name(m, n), s) for n, s in recs])
    asm = os.path.join(root, "asm.fa")
    C.write_fasta(asm, [r for recs in mags.values() for r in recs] + list(pool.items()))
    depth = os.path.join(root, "depth")
    os.makedirs(depth)
    dep = {n: 10.0 for recs in mags.values() for n, _ in recs}
    dep.update(zip([n for n, _ in mags[A]], (10, 10.5, 9.5, 11, 9.8, 10.2, 10.1, 9.9)))
    dep.update(e1=9.5, e2=10.0, e3=10.5, x4=10.3, x7=500.0, t5=10.0)
    with open(os.path.join(depth, f"{SAMPLE}.d1000.txt"), "w") as fh:
        fh.write(f"contigName\tcontigLen\ttotalAvgDepth\t{SAMPLE}.bam\t{SAMPLE}.bam-var\n")
        for n in list(dep) + [p for p in pool if p not in dep]:
            fh.write(f"{n}\t5000\t{dep.get(n, 10.0)}\t{dep.get(n, 10.0)}\t1\n")
    reads1, reads2, campaign = _toy_reads(root, rng, X, Y, U)
    C.write_json(os.path.join(run, "run.json"), {
        "run_id": "toy", "sample": SAMPLE,
        "inputs": {"sample": SAMPLE, "assembly": asm, "depth_dir": depth, "own_library": SAMPLE,
                   "reads1": reads1, "reads2": reads2, "campaign_dir": campaign},
        "input_stamps": {}})
    sel = {A: ("101.1", 0.98, 80.0), B: ("202.1", 0.97, 30.0), CC: ("404.1", 0.98, 70.0),
           D: ("404.1", 0.975, 60.0), E: ("606.1", 0.97, 90.0), F: ("808.1", 0.96, 55.0)}
    lin = {"101.1": "G1;s__G1 sp1", "202.1": "G2;s__G2 sp2", "404.1": "G4;s__G4 sp4",
           "505.1": "G1;s__G1 sp5", "606.1": "G6;s__G6 sp6", "707.1": "G7;s__G7 sp7",
           "808.1": "G8;s__G8 sp8"}
    full = {g: f"d__Bacteria;p__P;c__C;o__O;f__F;g__{v}" for g, v in lin.items()}
    C.write_json(os.path.join(fin, "selection.json"), {
        m: {"selected": [{"genome_id": g, "identity": i}], "tier": "species",
            "accepted_iteration": 0} for m, (g, i, _) in sel.items()})
    hits = {m: {"top20": [{"genome_id": g, "identity": i, "af_query": af,
                           "lineage_gtdb": full[g], "gtdb_accession": f"GCA_{g}"}]}
            for m, (g, i, af) in sel.items()}
    it0 = os.path.join(run, "iter0")
    os.makedirs(os.path.join(it0, "audit"))
    os.makedirs(os.path.join(it0, "qc"))
    C.write_json(os.path.join(it0, "hits_mapped.json"), hits)
    C.write_tsv(os.path.join(it0, "audit", "panel.tsv"),
                [{"gid": g, "role": "hitlist", "gtdb_lineage": full[g]} for g in
                 ("505.1", "707.1")],
                ("gid", "role", "owner_mags", "gtdb_accession", "gtdb_lineage", "bp", "n_contigs"))
    C.write_tsv(os.path.join(it0, "qc", "qc.tsv"),
                [{"iteration": 0, "mag": m, "checkm2_model": "general",
                  "checkm2_completeness": 80.0, "checkm2_contamination": 2.0, "gunc_pass": True,
                  "keep": True, "hq": False} for m in mags], Q.QC_COLUMNS)
    status = {A: "CONVERGED", B: "CONVERGED", CC: "CONVERGED", D: "CONVERGED",
              E: "MINORITY_ANCHOR", F: "IDENTITY_CONFLICT"}
    C.write_tsv(os.path.join(fin, "refine_summary.tsv"),
                [{"mag": m, "status": s} for m, s in status.items()], RF.SUMMARY_COLUMNS)
    C.write_tsv(os.path.join(fin, "removed_contigs.tsv"),
                [{"mag": A, "contig": C.contig_name(A, "x0"), "length": 5000, "iteration": 0,
                  "decision": "REMOVE_COMPETITOR", "rule": "competitive", "reason": "toy"}],
                RF.REMOVED_COLUMNS)
    refdir = os.path.join(root, "ref_contigs")
    os.makedirs(refdir)
    for g, s in ref.items():
        C.write_fasta(os.path.join(refdir, f"{g}.fna"), [(f"{g}|acc{g}", s)])
    return run, refdir


@pytest.fixture(scope="module")
def toy(tmp_path_factory):
    root = str(tmp_path_factory.mktemp("recruit"))
    run, refdir = build_toy_run(root)
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(C, "REF_CONTIGS", refdir)
        mp.setattr(C, "code_provenance", lambda extra=(): {"stub": True})
        summ = RC.recruit_contigs(run, threads=2)
        yield {"run": run, "refdir": refdir, "summary": summ, "mp": mp}


def test_end_to_end_statuses(toy):
    rows = C.read_tsv(os.path.join(toy["run"], "recruit", "contig_assignments.tsv"))
    got = {C.split_contig_name(r["contig"])[1]: r for r in rows}
    assert set(got) == set(EXPECTED)                  # s1 (< 1 kb) and binned contigs excluded
    assert {k: r["status"] for k, r in got.items()} == EXPECTED
    assert got["x4"]["mag"] == A and float(got["x4"]["identity"]) > 0.98
    assert float(got["x4"]["aln_frac"]) > 0.99
    assert got["x5"]["mag"] == A and 0.2 < float(got["x5"]["aln_frac"]) < 0.3
    assert got["x0"]["mag"] == A
    assert got["t5"]["mag"] == E and float(got["t5"]["runner_up_identity"]) < 0.99
    assert got["u4"]["mag"] == f"{CC};{D}"
    assert float(got["x8"]["runner_up_identity"]) > float(got["x8"]["identity"]) - 0.01
    assert abs(float(got["x7"]["cov_z"])) >= 3 and abs(float(got["x4"]["cov_z"])) < 3
    assert "non-target" in got["w3"]["reason"]
    assert float(got["w3"]["aln_frac"]) > 0.99          # union over two of F's contigs


def test_end_to_end_outputs(toy):
    out = os.path.join(toy["run"], "recruit")
    with open(os.path.join(out, "contig_assignments.tsv")) as fh:
        assert tuple(fh.readline().rstrip("\n").split("\t")) == RC.CONTIG_COLUMNS
    bins = sorted(os.listdir(os.path.join(out, "bins")))
    assert bins == sorted(f"{m}.fa" for m in (A, B, CC, D, E))          # F is not a target
    recs = C.read_fasta(os.path.join(out, "bins", f"{A}.fa"))
    names = [n for n, _, _ in recs]
    assert names[:8] == [C.contig_name(A, f"a{i}") for i in range(1, 9)]
    assert names[8:] == [C.contig_name(A, "x4")]
    assert [n for n, _, _ in C.read_fasta(os.path.join(out, "bins", f"{E}.fa"))][-1] == \
        C.contig_name(E, "t5")
    fb = os.path.join(toy["run"], "final", "bins", f"{B}.fa")
    assert os.path.samefile(fb, os.path.join(out, "bins", f"{B}.fa"))   # unchanged: linked
    mem = C.read_tsv(os.path.join(out, "membership.tsv"))
    assert tuple(mem[0]) == RC.RECRUIT_MEMBERSHIP_COLUMNS
    assert {(r["mag"], r["original_contig"], r["recruited_via"]) for r in mem
            if r["recruited"] == "1"} == {(A, "x4", "grouped_reference"), (E, "t5", "own_contigs")}
    s = C.read_json(os.path.join(out, "summary.json"))
    assert s["contigs"]["by_status"]["RECRUITED"]["n"] == 2
    assert s["contigs"]["recruited_by_winner"] == {"own_contigs": {"n": 1, "bp": 2400},
                                                   "grouped_reference": {"n": 1, "bp": 5000}}
    assert s["per_mag"][E]["n_recruited_own_contigs"] == 1
    assert s["per_mag"][A]["n_recruited"] == 1 and s["per_mag"][A]["ref_class"] == "grouped"
    assert s["plan"]["n_groups"] == 1 and s["plan"]["n_clusters"] == 1
    plan = C.read_json(os.path.join(out, "plan.json"))
    assert set(plan["decoys"]) == {"202.1", "505.1", "606.1", "707.1", "808.1"}
    with open(os.path.join(out, "call_evidence.tsv")) as fh:
        assert tuple(fh.readline().rstrip("\n").split("\t")) == RC.CALL_EVIDENCE_COLUMNS
    ev = {C.split_contig_name(r["contig"])[1]: r
          for r in C.read_tsv(os.path.join(out, "call_evidence.tsv"))}
    assert ev["x4"]["best_genome"] == "101.1" and ev["x4"]["ins_bp"] == "0"
    assert "z1" not in ev and 0.2 < float(ev["x5"]["aln_frac"]) < 0.3
    db = C.read_tsv(os.path.join(out, "db", "genomes.tsv"))
    assert {r["genome"] for r in db} == {A, B, CC, D, E, F, "101.1", "202.1", "404.1", "505.1",
                                         "606.1", "707.1", "808.1"}


def test_end_to_end_resume_reuses_db_and_calls(toy, capfd):
    first = os.path.getmtime(os.path.join(toy["run"], "recruit", "db", "build_key.json"))
    sp = os.path.join(toy["run"], "recruit", "summary.json")
    s = C.read_json(sp)
    # a read section of the same DB but without its parquet / done file is not carried over
    C.write_json(sp, dict(s, reads={"db_key": s["db_key"], "by_status": {"RECRUITED": 3}}))
    RC.recruit_contigs(toy["run"], threads=2)
    err = capfd.readouterr().err
    assert "reusing DB" in err and "reusing classify output" in err
    assert os.path.getmtime(os.path.join(toy["run"], "recruit", "db", "build_key.json")) == first
    assert "reads" not in C.read_json(sp)


def test_absent_mag_control(toy, tmp_path):
    out = str(tmp_path / "absent")
    RC.recruit_contigs(toy["run"], out_dir=out, threads=2, exclude_mags=[A], write_bins=False)
    rows = {C.split_contig_name(r["contig"])[1]: r
            for r in C.read_tsv(os.path.join(out, "contig_assignments.tsv"))}
    assert all(r["mag"] != A for r in rows.values())
    assert rows["x4"]["status"] in ("UNCLASSIFIED", "DECOY", "AMBIGUOUS")
    plan = C.read_json(os.path.join(out, "plan.json"))
    assert plan["excluded_refs"] == ["101.1"] and "101.1" not in plan["groups"]
    assert not os.path.exists(os.path.join(out, "bins"))


def test_end_to_end_reads_and_resume(toy, capfd):
    import pyarrow.parquet as pq
    out = os.path.join(toy["run"], "recruit")
    r = RC.recruit_reads(toy["run"], threads=2)
    assert r["pool"]["unbinned_pairs"] == 40 and r["pool"]["assembled_on_binned"] == 10
    d = pq.read_table(os.path.join(out, "read_assignments.parquet")).to_pydict()
    assert sorted(d["read_ordinal"]) == list(range(10)) + list(range(20, 50))
    st = dict(zip(d["read_ordinal"], zip(d["status"], d["mag"])))
    assert all(st[i] == ("RECRUITED", A) for i in range(10))          # A's own contigs, 100%
    assert all(st[i][0] == "UNCLASSIFIED" for i in range(30, 40))     # random pairs
    # 1% from a reference: most pairs fall below t_species 0.995; an error-free one is a leaf call
    assert {st[i] for i in range(20, 30)} == {("LOW_IDENTITY", None), ("DECOY", None)}
    assert {st[i] for i in range(40, 50)} == {("LOW_IDENTITY", None),
                                              ("CLUSTER_CREDIT", f"{CC};{D}")}
    assert not os.path.exists(os.path.join(out, "reads", "unbinned_all_1.fq.gz"))
    stamp = os.stat(os.path.join(out, "read_assignments.parquet")).st_mtime_ns
    capfd.readouterr()
    assert RC.recruit_reads(toy["run"], threads=2)["by_status"] == r["by_status"]
    assert "reusing read assignments" in capfd.readouterr().err
    assert os.stat(os.path.join(out, "read_assignments.parquet")).st_mtime_ns == stamp
    assert C.read_json(os.path.join(out, "summary.json"))["reads"]["by_status"] == r["by_status"]
    assert r["pairs_written"] == 40 and r["fastq_reused"] is False
    assert not os.path.exists(os.path.join(out, "reads", "unbinned_all.fq.key.json"))
    meta = json.loads(pq.read_schema(os.path.join(out, "read_assignments.parquet"))
                      .metadata[RC.PARQUET_META_KEY])
    assert meta["subsample_pairs"] is None and meta["unbinned_pairs"] == 40
    # a contig rerun with the same DB keeps the read section and its parquet
    RC.recruit_contigs(toy["run"], threads=2)
    assert C.read_json(os.path.join(out, "summary.json"))["reads"]["by_status"] == r["by_status"]
    assert os.stat(os.path.join(out, "read_assignments.parquet")).st_mtime_ns == stamp


def _fake_tool(calls, name, marker):
    def run(inp, out, threads):
        calls.append((name, sorted(os.listdir(inp))) if name == "checkm2" else (name,))
        os.makedirs(os.path.dirname(os.path.join(out, marker)), exist_ok=True)
        open(os.path.join(out, marker), "w").close()
        if name == "checkm2":                       # the real run_checkm2 records its recipe
            C.write_json(os.path.join(out, Q.CHECKM2_RECIPE_FILE), {"recipe": Q.CHECKM2_RECIPE})
    return run


def _fake_qc(monkeypatch, cont):
    """CheckM2 / GUNC runners that only leave their marker files (calls recorded) and QC rows
    with the given contamination per MAG (completeness 82, GUNC pass)."""
    calls = []
    monkeypatch.setattr(Q, "run_checkm2", _fake_tool(calls, "checkm2",
                                                     os.path.join("out", "quality_report.tsv")))
    monkeypatch.setattr(Q, "run_gunc", _fake_tool(calls, "gunc", "x.maxCSS_level.tsv"))
    monkeypatch.setattr(Q, "qc_rows", lambda k, bins, qd, mags: [
        {"iteration": k, "mag": m, "checkm2_model": "general", "checkm2_completeness": 82.0,
         "checkm2_contamination": cont[m], "gunc_pass": True, "keep": True, "hq": False}
        for m in mags])
    return calls


def _recruit_copy(toy, dst):
    """A real copy of the module toy's recruit/ (db, contigs and plan included, so a contig rerun
    into it reuses the DB and the classify output). recruit_qc rewrites contig_assignments.tsv in
    place, so the gate tests run on copies and the shared toy's table stays ungated."""
    src = os.path.join(toy["run"], "recruit")
    assert not os.path.exists(os.path.join(src, RC.PREGATE_TABLE))     # never gated in place
    shutil.copytree(src, dst, symlinks=True)
    return dst


def _run_copy(toy, dst):
    """A real copy of the module toy's whole run directory (run.json, final/, iter0/ and the
    ungated recruit/), for the tests that need the recruit/ of a run: pipeline.gate_check and
    fragments.pool_inputs read <run>/recruit."""
    assert not os.path.exists(os.path.join(toy["run"], "recruit", RC.PREGATE_TABLE))
    shutil.copytree(toy["run"], dst, symlinks=True)
    return dst


#: recruit-qc's gate state (written literally: the tests do not take recruit.GATE_STATE's word)
GATE_FILES = ("qc/gate.json", "contig_assignments.pregate.tsv", "bins_gated",
              "membership_gated.tsv", "qc/qc.tsv", "qc/before_after.tsv")


def _bytes(path):
    with open(path, "rb") as fh:
        return fh.read()


def _sha(data):
    import hashlib
    return hashlib.sha256(data).hexdigest()


def test_recruit_qc_tables(toy, tmp_path, monkeypatch):
    cont = {A: 2.5, E: 3.5}                     # E: contamination +1.5 > 1.0 -> the gate reverts
    calls = _fake_qc(monkeypatch, cont)
    out = _recruit_copy(toy, str(tmp_path / "rq"))
    rows = RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    assert calls[0] == ("checkm2", sorted([f"{A}.fa", f"{E}.fa"])) and calls[1] == ("gunc",)
    qc = C.read_tsv(os.path.join(out, "qc", "qc.tsv"))
    with open(os.path.join(out, "qc", "qc.tsv")) as fh:
        assert tuple(fh.readline().rstrip("\n").split("\t")) == Q.QC_COLUMNS
    assert {r["mag"]: r["iteration"] for r in qc} == {A: "recruit", E: "recruit", B: "0",
                                                       CC: "0", D: "0"}
    ba = {r["mag"]: r for r in C.read_tsv(os.path.join(out, "qc", "before_after.tsv"))}
    assert float(ba[A]["completeness_after"]) == 82.0 and float(ba[A]["d_q"]) == \
        pytest.approx(2.0 - 5 * 0.5)
    assert ba[A]["gate_pass"] == "1" and ba[E]["gate_pass"] == "0"
    assert "contamination +1.50" in ba[E]["gate_reason"] and ba[B]["gate_pass"] == ""
    assert ba[A]["n_recruited_grouped_reference"] == "1" and ba[E]["n_recruited_own_contigs"] == "1"
    assert len(rows) == 5
    g = os.path.join(out, "bins_gated")
    assert os.path.samefile(os.path.join(g, f"{A}.fa"), os.path.join(out, "bins", f"{A}.fa"))
    assert os.path.samefile(os.path.join(g, f"{E}.fa"),
                            os.path.join(toy["run"], "final", "bins", f"{E}.fa"))
    mem = C.read_tsv(os.path.join(out, "membership_gated.tsv"))
    assert [(r["mag"], r["original_contig"]) for r in mem if r["recruited"] == "1"] == [(A, "x4")]
    gate = C.read_json(os.path.join(out, "qc", "gate.json"))
    assert gate["accepted"] == [A] and gate["reverted"] == [E]
    # same recruited FASTAs: CheckM2 / GUNC outputs are reused
    RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    assert len(calls) == 2
    # a recruited FASTA changed (e.g. a rerun with other parameters): QC is redone
    fa = os.path.join(out, "bins", f"{A}.fa")
    recs = [(n, sq) for n, _, sq in C.read_fasta(fa)]
    C.write_fasta(fa, recs + [(C.contig_name(A, "extra"), "ACGT" * 300)])
    RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    assert [c[0] for c in calls] == ["checkm2", "gunc", "checkm2", "gunc"]
    C.write_fasta(fa, recs)


def _tree(root):
    """{relative path: sha256, or 'link:<target>'} of every file under root."""
    out = {}
    for dp, dns, fns in os.walk(root):
        for n in dns + fns:
            p = os.path.join(dp, n)
            if os.path.islink(p):
                out[os.path.relpath(p, root)] = f"link:{os.readlink(p)}"
            elif os.path.isfile(p):
                out[os.path.relpath(p, root)] = C.sha256_file(p)
    return out


def test_recruit_qc_and_checkm2_made_before_the_recipe(toy, tmp_path, monkeypatch):
    """CheckM2 of the recruited FASTAs without checkm2_recipe.json (made before 1c4c896): refused,
    nothing touched, once qc/gate.json exists; rerun alone (GUNC reused) before the gate ran."""
    calls = _fake_qc(monkeypatch, {A: 2.5, E: 3.5})
    out = _recruit_copy(toy, str(tmp_path / "rq"))
    RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    os.remove(os.path.join(out, "qc", "checkm2", Q.CHECKM2_RECIPE_FILE))
    before = _tree(out)
    with pytest.raises(Q.CheckM2RecipeError, match="the gate decided on it"):
        RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    assert _tree(out) == before and len(calls) == 2
    # a recruit-qc cut short after CheckM2 and GUNC (no gate.json yet): CheckM2 alone again
    out2 = _recruit_copy(toy, str(tmp_path / "rq2"))
    real_qc_rows = Q.qc_rows

    def crash(*a, **kw):
        raise RuntimeError("cut short")
    monkeypatch.setattr(Q, "qc_rows", crash)
    with pytest.raises(RuntimeError, match="cut short"):
        RC.recruit_qc(toy["run"], out_dir=out2, threads=2)
    monkeypatch.setattr(Q, "qc_rows", real_qc_rows)
    assert not os.path.exists(os.path.join(out2, "qc", "gate.json"))
    os.remove(os.path.join(out2, "qc", "checkm2", Q.CHECKM2_RECIPE_FILE))
    RC.recruit_qc(toy["run"], out_dir=out2, threads=2)
    assert [c[0] for c in calls] == ["checkm2", "gunc", "checkm2", "gunc", "checkm2"]
    assert Q.checkm2_recipe_state(os.path.join(out2, "qc", "checkm2"))[0]
    assert os.path.exists(os.path.join(out2, "qc", "gate.json"))


def _gate_outputs(out):
    """Every file a gate run writes (bins_gated FASTAs by content), gate.json without 'created'."""
    P = RC.gate_paths(out)
    snap = {k: _bytes(P[k]) for k in ("table", "pregate", "membership_gated")}
    snap.update({f"qc/{f}": _bytes(os.path.join(out, "qc", f))
                 for f in ("qc.tsv", "before_after.tsv")})
    snap.update({f"bins_gated/{os.path.basename(f)}": _bytes(f)
                 for f in C.list_fastas(P["bins_gated"])})
    g = C.read_json(P["gate_json"])
    snap["gate.json"] = json.dumps({k: v for k, v in g.items() if k != "created"},
                                   sort_keys=True)
    return snap


def test_recruit_qc_gates_the_contig_table_in_place(toy, tmp_path, monkeypatch):
    """Design 1-2: the RECRUITED rows of a reverted MAG (E: t5) become GATE_REVERTED in
    contig_assignments.tsv itself (mag kept, reason naming the gate's verdict) and every other
    line is the pre-gate copy's byte for byte; gate.json records both sha256s and the rows changed
    per MAG; a second gate run writes every output again byte for byte (gate.json apart from
    'created') without rerunning CheckM2 / GUNC. summary.json and the read table are not
    touched: reads are not gated (design 4)."""
    calls = _fake_qc(monkeypatch, {A: 2.5, E: 3.5})
    out = _recruit_copy(toy, str(tmp_path / "rq"))
    P = RC.gate_paths(out)
    pq0 = os.path.join(out, "read_assignments.parquet")
    if not os.path.exists(pq0):         # this test run alone: classify the read pairs in the copy
        RC.recruit_reads(toy["run"], out_dir=out, threads=2)
    table0, summ0 = _bytes(P["table"]), _bytes(os.path.join(out, "summary.json"))
    reads0 = _bytes(pq0)                # the read table exists, so the check below is not vacuous
    assert RC.gate_state(out)["state"] == "absent"
    RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    pre, cur = _bytes(P["pregate"]), _bytes(P["table"])
    assert pre == table0                                   # the copy is the ungated table
    pl, cl = pre.decode().splitlines(True), cur.decode().splitlines(True)
    diff = [(a, b) for a, b in zip(pl, cl) if a != b]
    assert len(pl) == len(cl) and len(diff) == 1           # only t5 (E's one recruit) changed
    old, new = (dict(zip(RC.CONTIG_COLUMNS, x.rstrip("\n").split("\t"))) for x in diff[0])
    assert C.split_contig_name(new["contig"])[1] == "t5"
    assert (old["status"], new["status"], new["mag"]) == ("RECRUITED", RC.GATE_REVERTED, E)
    assert new["reason"] == (f"recruit-qc gate reverted {E}: contamination +1.50 > 1.0 "
                             f"(step 6: RECRUITED {old['reason']})")
    assert all(new[c] == old[c] for c in RC.CONTIG_COLUMNS if c not in ("status", "reason"))
    by = {C.split_contig_name(r["contig"])[1]: r for r in C.read_tsv(P["table"])}
    assert by["x4"]["status"] == "RECRUITED" and by["x4"]["mag"] == A       # A accepted
    g = C.read_json(P["gate_json"])
    ct = g["contig_table"]
    assert (ct["pregate_sha256"], ct["gated_sha256"]) == (_sha(pre), _sha(cur))
    assert ct["changed_by_mag"] == {E: 1} and ct["n_gate_reverted"] == 1
    assert (ct["n_rows"], ct["n_recruited_pregate"], ct["n_recruited_gated"]) == \
        (len(pl) - 1, 2, 1)
    assert g["bins_gated_sha256"] == {m: _sha(_bytes(os.path.join(P["bins_gated"], f"{m}.fa")))
                                      for m in (A, B, CC, D, E)}
    assert g["membership_gated_sha256"] == _sha(_bytes(P["membership_gated"]))
    st = RC.gate_state(out)
    assert st["state"] == "applied" and st["ok"] and st["reverted"] == [E]
    assert st["table_sha256"] == _sha(cur) and st["n_gate_reverted"] == 1
    # the gated table and bins_gated agree: E's recruit is back in no MAG, A's is in A
    gated = {m: {C.split_contig_name(n)[1] for n, _, _ in
                 C.read_fasta(os.path.join(P["bins_gated"], f"{m}.fa"))} for m in (A, E)}
    assert "x4" in gated[A] and "t5" not in gated[E]
    assert _bytes(os.path.join(out, "summary.json")) == summ0
    assert _bytes(pq0) == reads0
    snap = _gate_outputs(out)
    RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    assert _gate_outputs(out) == snap and len(calls) == 2
    assert C.read_json(P["gate_json"])["contig_table"] == ct


def test_a_changed_set_must_cover_every_mag_with_recruits(toy, tmp_path, monkeypatch):
    """Every MAG with a RECRUITED row must be among the changed MAGs that recruit-qc checks, else
    its recruits would stay credited without a QC check under a gate.json that calls the table
    gated: mags= leaving out A or E, and a summary.json that no longer lists E (as a contig stage
    cut short between membership.tsv and summary.json would leave it), are refused before any
    CheckM2 / GUNC and before anything is written; so is a direct apply_gate over A alone."""
    calls = _fake_qc(monkeypatch, {A: 2.5, E: 3.5})
    out = _recruit_copy(toy, str(tmp_path / "rq"))
    P = RC.gate_paths(out)
    table0 = _bytes(P["table"])
    for mags, miss in (([], [A, E]), ([A], [E]), ([E], [A])):
        with pytest.raises(RC.StaleGate, match=r"not among the \d changed MAGs recruit-qc checks "
                                               + rf"\(e\.g\. {miss!r}".replace("[", "\\[")):
            RC.recruit_qc(toy["run"], out_dir=out, threads=2, mags=mags)
    sp = os.path.join(out, "summary.json")
    s = C.read_json(sp)
    C.write_json(sp, dict(s, per_mag={**s["per_mag"], E: dict(s["per_mag"][E], n_recruited=0)}))
    assert RC.changed_mags(C.read_json(sp)) == [A]
    with pytest.raises(RC.StaleGate, match="summary.json .per_mag n_recruited. or mags= does not"):
        RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    with pytest.raises(RC.StaleGate, match="1 MAGs have RECRUITED rows"):
        RC.apply_gate(out, os.path.join(toy["run"], "final", "bins"),
                      {A: {"accepted": True, "reason": "ok"}})
    assert calls == [] and _bytes(P["table"]) == table0
    assert not any(os.path.lexists(os.path.join(out, rel)) for rel in GATE_FILES)
    st = RC.gate_state(out)
    assert st["state"] == "absent"
    # gate_state names the remedy that works: here recruit-qc would refuse (summary.json)
    C.write_json(P["gate_json"], {"created": "2026-12-04 02:52:29 CST", "accepted": [A],
                                  "reverted": [E], "detail": {}})
    st = RC.gate_state(out)
    assert st["state"] == "legacy" and "recruit-qc cannot repair this" in st["reason"]
    assert "not among the 1 changed MAGs" in st["reason"] and st["reason"].endswith(RC._REDO)


def test_recruit_qc_without_recruits_applies_an_empty_gate(toy, tmp_path, monkeypatch):
    """A contig run that recruits nothing (here min_aln_frac above 1: every species-level call on
    a target MAG ends LOW_COVERAGE) lists no changed MAG in summary.json, so recruit-qc runs no
    CheckM2 / GUNC and still applies the gate: gate.json with empty lists, the table equal to its
    pre-gate copy, bins_gated = recruit/bins = the final MAGs, so steps 7-8 find an applied gate
    instead of none."""
    calls = _fake_qc(monkeypatch, {})
    out = _recruit_copy(toy, str(tmp_path / "rq"))
    P = RC.gate_paths(out)
    summ = RC.recruit_contigs(toy["run"], out_dir=out, threads=2, params={"min_aln_frac": 2.0})
    assert "RECRUITED" not in {r["status"] for r in C.read_tsv(P["table"])}
    assert RC.changed_mags(summ) == [] and summ["gate_state_cleared"] == []
    table0 = _bytes(P["table"])
    RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    assert calls == []
    g = C.read_json(P["gate_json"])
    assert (g["accepted"], g["reverted"], g["contig_table"]["changed_by_mag"]) == ([], [], {})
    assert (g["contig_table"]["n_recruited_pregate"], g["contig_table"]["n_gate_reverted"]) == \
        (0, 0)
    assert _bytes(P["table"]) == _bytes(P["pregate"]) == table0
    fb = os.path.join(toy["run"], "final", "bins")
    assert {os.path.basename(f): _bytes(f) for f in C.list_fastas(P["bins_gated"])} == \
        {os.path.basename(f): _bytes(f) for f in C.list_fastas(P["bins"])} == \
        {f"{m}.fa": _bytes(os.path.join(fb, f"{m}.fa")) for m in (A, B, CC, D, E)}
    st = RC.gate_state(out)
    assert st["state"] == "applied" and st["ok"] and st["n_gate_reverted"] == 0


def _status(out):
    return {C.split_contig_name(r["contig"])[1]: r["status"]
            for r in C.read_tsv(os.path.join(out, "contig_assignments.tsv"))}


def test_a_regate_follows_each_new_verdict_from_the_pregate_copy(toy, tmp_path, monkeypatch):
    """Design 2: the gated table is always derived from the pre-gate copy, never from the current
    (gated) table: E reverted, then E accepted (t5 RECRUITED again, the table equal to the copy),
    then A and E reverted, then only E again (the first gate's bytes); gate.json follows each."""
    cont = {A: 2.5, E: 3.5}
    calls = _fake_qc(monkeypatch, cont)
    out = _recruit_copy(toy, str(tmp_path / "rq"))
    P = RC.gate_paths(out)
    RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    first = _bytes(P["table"])
    assert (_status(out)["x4"], _status(out)["t5"]) == ("RECRUITED", RC.GATE_REVERTED)
    cont[E] = 2.5                                   # E: contamination +0.5 <= 1.0 now
    RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    g = C.read_json(P["gate_json"])
    assert (g["accepted"], g["reverted"]) == (sorted([A, E]), []) and len(calls) == 2
    assert _status(out)["t5"] == "RECRUITED" and _bytes(P["table"]) == _bytes(P["pregate"])
    assert (g["contig_table"]["n_gate_reverted"], g["contig_table"]["n_recruited_gated"]) == (0, 2)
    assert RC.gate_state(out)["state"] == "applied"
    cont.update({A: 3.5, E: 3.5})
    RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    assert (_status(out)["x4"], _status(out)["t5"]) == (RC.GATE_REVERTED, RC.GATE_REVERTED)
    ct = C.read_json(P["gate_json"])["contig_table"]
    assert ct["changed_by_mag"] == {A: 1, E: 1} and ct["n_gate_reverted"] == 2
    cont[A] = 2.5
    RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    assert _bytes(P["table"]) == first and RC.gate_state(out)["state"] == "applied"


def test_a_regate_cut_short_in_its_qc_tables_leaves_no_gate_json(toy, tmp_path, monkeypatch):
    """recruit-qc's write phase starts by deleting gate.json: a regate whose new verdict reverts A
    too, cut short while it writes before_after.tsv, leaves no gate.json beside the new qc.tsv
    ('incomplete', refused downstream) rather than the old gate.json calling the old verdict
    applied; recruit-qc run again applies the new verdict."""
    cont = {A: 2.5, E: 3.5}
    _fake_qc(monkeypatch, cont)
    out = _recruit_copy(toy, str(tmp_path / "rq"))
    P = RC.gate_paths(out)
    RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    cont[A] = 3.5
    real = C.write_tsv

    def killed(path, *a, **k):
        if os.path.basename(path) == "before_after.tsv":
            raise RuntimeError("killed while writing before_after.tsv")
        return real(path, *a, **k)
    monkeypatch.setattr(C, "write_tsv", killed)
    with pytest.raises(RuntimeError, match="killed while writing"):
        RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    monkeypatch.setattr(C, "write_tsv", real)
    assert not os.path.exists(P["gate_json"])
    qc = {r["mag"]: r for r in C.read_tsv(os.path.join(out, "qc", "qc.tsv"))}
    assert float(qc[A]["checkm2_contamination"]) == 3.5          # the new verdict's QC table
    st = RC.gate_state(out)
    assert st["state"] == "incomplete" and "rerun recruit-qc (it reuses" in st["reason"]
    RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    assert C.read_json(P["gate_json"])["reverted"] == sorted([A, E])
    assert RC.gate_state(out)["state"] == "applied"


def test_a_first_gate_refuses_a_membership_of_another_contig_run(toy, tmp_path, monkeypatch):
    """No pre-gate copy yet and membership.tsv without A's recruit (another contig run's): refused
    before any QC work, and no pre-gate copy or other gate output is written."""
    calls = _fake_qc(monkeypatch, {A: 2.5, E: 3.5})
    out = _recruit_copy(toy, str(tmp_path / "rq"))
    P = RC.gate_paths(out)
    table0 = _bytes(P["table"])
    mem = C.read_tsv(P["membership"])
    C.write_tsv(P["membership"], [r for r in mem if r["original_contig"] != "x4"],
                RC.RECRUIT_MEMBERSHIP_COLUMNS)
    with pytest.raises(RC.StaleGate, match="not membership.tsv's"):
        RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    assert calls == [] and _bytes(P["table"]) == table0
    assert not any(os.path.lexists(os.path.join(out, rel)) for rel in GATE_FILES)


def test_a_stale_table_is_refused_before_checkm2_runs(toy, tmp_path, monkeypatch):
    """The refusal comes before any QC work: with A's recruited FASTA changed (so CheckM2 would
    run again) and the table rewritten after the gate, recruit_qc raises StaleGate without a
    CheckM2 / GUNC call and without touching qc/ or the gate outputs."""
    calls = _fake_qc(monkeypatch, {A: 2.5, E: 3.5})
    out = _recruit_copy(toy, str(tmp_path / "rq"))
    P = RC.gate_paths(out)
    RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    n = len(calls)
    fa = os.path.join(out, "bins", f"{A}.fa")
    recs = [(nm, sq) for nm, _, sq in C.read_fasta(fa)]
    os.remove(fa)
    C.write_fasta(fa, recs + [(C.contig_name(A, "extra"), "ACGT" * 300)])
    gated = _bytes(P["table"])
    with open(P["table"], "wb") as fh:
        fh.write(gated.replace(b"\tLOW_COVERAGE\t", b"\tUNCLASSIFIED\t", 1))
    qd = os.path.join(out, "qc")
    qc0 = {f: _bytes(os.path.join(qd, f)) for f in sorted(os.listdir(qd))
           if os.path.isfile(os.path.join(qd, f))}        # digest, QC tables, gate.json
    assert {"input_digest.json", "qc.tsv", "before_after.tsv", "gate.json"} <= set(qc0)
    with pytest.raises(RC.StaleGate, match="neither the pre-gate copy"):
        RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    assert len(calls) == n
    assert {f: _bytes(os.path.join(qd, f)) for f in qc0} == qc0


def test_a_recruit_qc_that_fails_in_checkm2_leaves_the_gate_state_as_it_was(toy, tmp_path,
                                                                            monkeypatch):
    """recruit-qc writes no gate output before CheckM2 / GUNC have given their verdict. A first
    recruit-qc whose CheckM2 fails leaves no pre-gate copy or other gate output, so the gate stays
    'absent': --allow-ungated-recruit (pipeline.gate_check) and a hand-run step 7 ('gate absent')
    still work, and the next recruit-qc gates as usual. A regate whose CheckM2 fails (A's
    recruited FASTA changed by hand, so its QC is redone) leaves the applied gate byte for byte."""
    from mag_pipeline import fragments as Fr
    from mag_pipeline import pipeline as PL
    run = _run_copy(toy, str(tmp_path / "run"))
    out = os.path.join(run, "recruit")
    P = RC.gate_paths(out)
    table0 = _bytes(P["table"])
    calls = _fake_qc(monkeypatch, {A: 2.5, E: 3.5})
    works = Q.run_checkm2

    def fails(inp, outd, threads):
        calls.append(("checkm2 failed",))
        raise RuntimeError("CheckM2 failed (simulated)")
    monkeypatch.setattr(Q, "run_checkm2", fails)
    with pytest.raises(RuntimeError, match="simulated"):
        RC.recruit_qc(run, threads=2)
    assert calls == [("checkm2 failed",)] and _bytes(P["table"]) == table0
    assert not any(os.path.lexists(os.path.join(out, rel)) for rel in GATE_FILES)
    assert (RC.gate_state(out)["state"], RC.gate_state(out)["ok"]) == ("absent", True)
    chk = PL.gate_check(run, "fragments", allow_ungated=True)
    assert (chk["ok"], chk["state"], chk["allowed_by"]) == (True, "absent",
                                                            "--allow-ungated-recruit")
    assert not PL.gate_check(run, "fragments")["ok"]               # without the flag: refused
    inp = Fr.pool_inputs(run)
    assert inp["recruit_gate"] == {"state": "absent", "note": Fr.GATE_ABSENT}
    assert inp["pool_basis"] == "final/bins+recruit/bins"
    monkeypatch.setattr(Q, "run_checkm2", works)                   # CheckM2 works again
    RC.recruit_qc(run, threads=2)
    assert RC.gate_state(out)["state"] == "applied"
    snap, gj = _gate_outputs(out), _bytes(P["gate_json"])
    fa = os.path.join(out, "bins", f"{A}.fa")
    recs = [(n, sq) for n, _, sq in C.read_fasta(fa)]
    os.remove(fa)
    C.write_fasta(fa, recs + [(C.contig_name(A, "extra"), "ACGT" * 300)])
    monkeypatch.setattr(Q, "run_checkm2", fails)
    with pytest.raises(RuntimeError, match="simulated"):
        RC.recruit_qc(run, threads=2)
    assert calls[-1] == ("checkm2 failed",)
    assert _gate_outputs(out) == snap and _bytes(P["gate_json"]) == gj
    assert RC.gate_state(out)["state"] == "applied"


def test_apply_gate_reverts_a_changed_mag_without_a_verdict(toy, tmp_path):
    """apply_gate's contract: a changed MAG without a verdict is reverted (recruit_qc gives every
    changed MAG a verdict; this guards direct callers)."""
    out = _recruit_copy(toy, str(tmp_path / "rq"))
    g = RC.apply_gate(out, os.path.join(toy["run"], "final", "bins"), {}, changed=[A, E])
    assert (g["reverted"], g["accepted"]) == (sorted([A, E]), [])
    assert g["detail"][A] == {"accepted": False, "reason": "no QC row for the recruited version"}
    assert (_status(out)["x4"], _status(out)["t5"]) == (RC.GATE_REVERTED, RC.GATE_REVERTED)


def test_a_first_gate_cut_short_before_the_table_rewrite_is_incomplete(toy, tmp_path,
                                                                       monkeypatch):
    """The crash window of a first gate run: bins_gated/, membership_gated.tsv and the pre-gate
    copy written, the table not yet rewritten, no gate.json. gate_state calls it 'incomplete'
    (not 'absent': bins_gated/ already holds E's final FASTA), step 7 refuses it, the remedy is
    recruit-qc, and recruit-qc run again completes the gate."""
    from mag_pipeline import fragments as Fr
    _fake_qc(monkeypatch, {A: 2.5, E: 3.5})
    out = _recruit_copy(toy, str(tmp_path / "rq"))
    P = RC.gate_paths(out)
    table0 = _bytes(P["table"])
    real = C.atomic_open

    def killed(path, *a, **k):
        if os.path.abspath(path) == P["table"]:
            raise RuntimeError("killed before the table rewrite")
        return real(path, *a, **k)
    monkeypatch.setattr(C, "atomic_open", killed)
    with pytest.raises(RuntimeError, match="killed before the table rewrite"):
        RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    monkeypatch.setattr(C, "atomic_open", real)
    assert _bytes(P["table"]) == table0 == _bytes(P["pregate"])
    assert os.path.isdir(P["bins_gated"]) and os.path.isfile(P["membership_gated"])
    assert RC.GATE_REVERTED not in _status(out).values() and not os.path.exists(P["gate_json"])
    st = RC.gate_state(out)
    assert (st["state"], st["ok"]) == ("incomplete", False)
    assert "rerun recruit-qc (it reuses" in st["reason"]
    with pytest.raises(RC.StaleGate, match="'incomplete'"):
        Fr.recruit_gate(out)
    RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    assert RC.gate_state(out)["state"] == "applied" and _status(out)["t5"] == RC.GATE_REVERTED


def _mini(tmp_path, n_rec):
    """A hand-made step-6 output: MAG S__m with n_rec recruited contigs (and one unclassified)."""
    out, fb = str(tmp_path / "recruit"), str(tmp_path / "final_bins")
    os.makedirs(os.path.join(out, "bins"))
    os.makedirs(fb)
    m, ub = "S__m", "S__unbinned"
    own = (C.contig_name(m, "c1"), "ACGT" * 300)
    recs = [(C.contig_name(m, f"r{i}"), "TTGCA" * 300) for i in range(n_rec)]
    C.write_fasta(os.path.join(fb, f"{m}.fa"), [own])
    C.write_fasta(os.path.join(out, "bins", f"{m}.fa"), [own] + recs)
    rows = [{"contig": f"{ub}|r{i}", "length": 1500, "mag": m, "status": "RECRUITED",
             "reason": "via own contigs"} for i in range(n_rec)]
    rows.append({"contig": f"{ub}|u1", "length": 1500, "status": "UNCLASSIFIED", "reason": "x"})
    C.write_tsv(os.path.join(out, "contig_assignments.tsv"), rows, RC.CONTIG_COLUMNS)
    mem = [{"mag": m, "contig": own[0], "original_contig": "c1", "length": 1200, "recruited": "0"}]
    mem += [{"mag": m, "contig": recs[i][0], "original_contig": f"r{i}", "length": 1500,
             "recruited": "1", "recruited_via": "own"} for i in range(n_rec)]
    C.write_tsv(os.path.join(out, "membership.tsv"), mem, RC.RECRUIT_MEMBERSHIP_COLUMNS)
    return out, fb, m


def test_gate_json_counts_rows_not_mags(tmp_path):
    """A reverted MAG with three recruited rows: gate.json counts rows (3 GATE_REVERTED, 0
    RECRUITED left), as the driver's note and the production checks read it."""
    out, fb, m = _mini(tmp_path, 3)
    g = RC.apply_gate(out, fb, {m: {"accepted": False, "reason": "contamination +2.00 > 1.0"}})
    ct = g["contig_table"]
    assert ct["changed_by_mag"] == {m: 3}
    assert (ct["n_rows"], ct["n_recruited_pregate"], ct["n_gate_reverted"],
            ct["n_recruited_gated"]) == (4, 3, 3, 0)
    assert sorted(_status(out).values()) == [RC.GATE_REVERTED] * 3 + ["UNCLASSIFIED"]


def test_gate_table_changes_only_the_recruited_rows_of_reverted_mags():
    """gate_table on hand-made bytes: RECRUITED rows of the reverted MAGs change status and
    reason only, everything else (other statuses of the same MAG, other MAGs, cluster credit) is
    copied byte for byte; _is_gating_of accepts exactly such tables."""
    def ln(c, mag, st, why):
        return "\t".join([f"S__unbinned|{c}", "1500", mag, "0.99", "0.9", "", "", "", st, why])
    head = "\t".join(RC.CONTIG_COLUMNS)
    body = [ln("a", A, "RECRUITED", "via own contigs: identity 0.9900"),
            ln("b", A, "LOW_COVERAGE", "aligned fraction 0.300 < 0.5"),
            ln("c", B, "RECRUITED", "via own contigs: identity 0.9950"),
            ln("d", f"{CC};{D}", "CLUSTER_CREDIT", "species-level call"),
            ln("e", A, "RECRUITED", "via grouped reference 101.1")]
    pre = ("\n".join([head] + body) + "\n").encode()
    out, changed, n = RC.gate_table(pre, {A: "contamination +2.00 > 1.0\tGUNC"})
    assert (changed, n) == ({A: 2}, 5)
    o = out.decode().splitlines()
    assert o[0] == head and [o[i] for i in (2, 3, 4)] == [body[i] for i in (1, 2, 3)]
    for i, c in ((1, "a"), (5, "e")):
        f = o[i].split("\t")
        assert f[:8] == body[i - 1].split("\t")[:8] and f[8] == RC.GATE_REVERTED
        assert f[9].startswith(f"recruit-qc gate reverted {A}: contamination +2.00 > 1.0 GUNC "
                               "(step 6: RECRUITED via ")
    assert RC._is_gating_of(pre, out) and RC._is_gating_of(pre, pre)
    assert RC.gate_table(pre, {})[0] == pre
    half = "\n".join([o[0], o[1]] + body[1:]) + "\n"           # only one of A's two recruits
    assert not RC._is_gating_of(pre, half.encode())
    other = out.replace(b"0.99\t0.9", b"0.98\t0.9", 1)              # another field changed
    assert not RC._is_gating_of(pre, other) and not RC._is_gating_of(out, out)
    assert out.endswith(b"(step 6: RECRUITED via grouped reference 101.1)\n")
    assert not RC._is_gating_of(pre, out[:-1] + b"\r\n")      # a changed row's line ending kept
    with pytest.raises(ValueError, match="not a pre-gate table"):
        RC.gate_table(out, {A: "x"})
    with pytest.raises(ValueError, match="header"):
        RC.gate_table(b"contig\tstatus\nc\tRECRUITED\n", {})
    with pytest.raises(ValueError, match="fields"):
        RC.gate_table((head + "\nc\tRECRUITED\n").encode(), {})


def test_a_contig_stage_rerun_clears_the_gate_state(toy, tmp_path, monkeypatch):
    """Design 3: a rerun of the contig stage writes a fresh, ungated table, and right before it
    writes it deletes the gate state of the previous one (gate.json, the pre-gate copy,
    bins_gated, membership_gated, qc.tsv, before_after.tsv; summary.json 'gate_state_cleared'),
    keeping the digest-keyed CheckM2 / GUNC outputs, so recruit-qc runs again without CheckM2 and
    applies the same gate."""
    calls = _fake_qc(monkeypatch, {A: 2.5, E: 3.5})
    out = _recruit_copy(toy, str(tmp_path / "rq"))
    P = RC.gate_paths(out)
    assert RC.recruit_contigs(toy["run"], out_dir=out, threads=2)["gate_state_cleared"] == []
    RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    assert all(os.path.lexists(os.path.join(out, rel)) for rel in GATE_FILES)
    pre, gated = _bytes(P["pregate"]), _bytes(P["table"])
    assert pre != gated and len(calls) == 2
    summ = RC.recruit_contigs(toy["run"], out_dir=out, threads=2)
    assert summ["gate_state_cleared"] == list(GATE_FILES)
    assert C.read_json(os.path.join(out, "summary.json"))["gate_state_cleared"] == \
        list(GATE_FILES)
    assert not any(os.path.lexists(os.path.join(out, rel)) for rel in GATE_FILES)
    assert all(os.path.exists(os.path.join(out, "qc", x))
               for x in ("input_digest.json", "input", "checkm2", "gunc"))
    assert _bytes(P["table"]) == pre                      # fresh and ungated (same calls)
    assert RC.gate_state(out)["state"] == "absent"
    RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    assert len(calls) == 2 and _bytes(P["table"]) == gated
    assert RC.gate_state(out)["state"] == "applied"


def test_a_contig_rerun_that_changes_the_table_is_gated_afresh(toy, tmp_path, monkeypatch):
    """A contig rerun whose parameters change the table (comp_cov off: x7 RECRUITED to A) leaves
    no pre-gate copy of the old table behind: the gate state is 'absent', and recruit-qc then
    copies and gates the NEW table (QC redone: A's recruited FASTA changed)."""
    calls = _fake_qc(monkeypatch, {A: 2.5, E: 3.5})
    out = _recruit_copy(toy, str(tmp_path / "rq"))
    P = RC.gate_paths(out)
    RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    old_pre = _bytes(P["pregate"])
    summ = RC.recruit_contigs(toy["run"], out_dir=out, threads=2, params={"comp_cov": False})
    assert summ["gate_state_cleared"] == list(GATE_FILES)
    new = _bytes(P["table"])
    assert new != old_pre and _status(out)["x7"] == "RECRUITED"
    assert not any(os.path.lexists(os.path.join(out, rel)) for rel in GATE_FILES)
    assert RC.gate_state(out)["state"] == "absent"
    RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    assert _bytes(P["pregate"]) == new and RC.gate_state(out)["state"] == "applied"
    assert [c[0] for c in calls] == ["checkm2", "gunc", "checkm2", "gunc"]
    assert (_status(out)["x7"], _status(out)["t5"]) == ("RECRUITED", RC.GATE_REVERTED)


def test_gate_state_and_recruit_qc_refuse_a_table_the_gate_does_not_describe(toy, tmp_path,
                                                                           monkeypatch):
    """gate_state's refusals (stale, legacy, incomplete) and recruit_qc's own (a table rewritten
    after the gate, a gated table whose pre-gate copy is lost, a membership.tsv of another contig
    run); recruit-qc repairs a legacy gate.json and a run cut short."""
    _fake_qc(monkeypatch, {A: 2.5, E: 3.5})
    out = _recruit_copy(toy, str(tmp_path / "rq"))
    P = RC.gate_paths(out)
    table0 = _bytes(P["table"])

    def put(path, data):
        with open(path, "wb") as fh:
            fh.write(data)

    def qc():
        return RC.recruit_qc(toy["run"], out_dir=out, threads=2)

    # a legacy gate (R2A_B_H2O.v2 at 2:52 AM CST): gate.json without a contig_table record,
    # bins_gated/ and membership_gated.tsv beside the ungated table
    os.makedirs(os.path.join(out, "qc"), exist_ok=True)
    C.write_json(P["gate_json"], {"created": "2026-12-04 02:52:29 CST", "accepted": [A],
                                  "reverted": [E], "detail": {}, "note": "old"})
    shutil.copytree(P["bins"], P["bins_gated"])
    shutil.copy(P["membership"], P["membership_gated"])
    st = RC.gate_state(out)
    assert st["state"] == "legacy" and not st["ok"] and "no contig_table record" in st["reason"]
    assert st["reason"].endswith("rerun recruit-qc (it reuses the CheckM2/GUNC outputs while "
                                 "qc/input_digest.json matches recruit/bins)")
    qc()                                          # regate: the copy is the ungated table
    assert _bytes(P["pregate"]) == table0 and RC.gate_state(out)["state"] == "applied"
    gated = _bytes(P["table"])
    # the table rewritten after the gate (by hand, or an older recruit): stale, and refused
    edited = gated.replace(b"\tLOW_COVERAGE\t", b"\tUNCLASSIFIED\t", 1)
    assert edited != gated
    put(P["table"], edited)
    st = RC.gate_state(out)
    assert st["state"] == "stale" and "is not the gated table" in st["reason"]
    # recruit-qc would refuse this table too: the remedy named is the contig stage, not recruit-qc
    assert "recruit-qc cannot repair this:" in st["reason"]
    assert "neither the pre-gate copy" in st["reason"]
    assert st["reason"].endswith(RC._REDO) and "rerun recruit-qc (it reuses" not in st["reason"]
    with pytest.raises(RC.StaleGate, match="neither the pre-gate copy"):
        qc()
    put(P["table"], gated)
    # bins_gated or membership_gated changed after the gate: stale
    fa = os.path.join(P["bins_gated"], f"{B}.fa")
    keep = _bytes(fa)
    os.remove(fa)
    put(fa, keep + b">x\nACGT\n")
    st = RC.gate_state(out)
    assert "bins_gated/ does not hold" in st["reason"] and "rerun recruit-qc (it reuses" in \
        st["reason"]
    put(fa, keep)
    assert RC.gate_state(out)["state"] == "applied"
    mg = _bytes(P["membership_gated"])
    shutil.copy(P["membership"], P["membership_gated"])          # E's recruit back in
    st = RC.gate_state(out)
    assert st["state"] == "stale" and "membership_gated.tsv is not the one" in st["reason"]
    assert "rerun recruit-qc (it reuses" in st["reason"]
    put(P["membership_gated"], mg)
    assert RC.gate_state(out)["state"] == "applied"
    # a gate run cut short before gate.json: incomplete, and repaired by recruit-qc
    os.remove(P["gate_json"])
    st = RC.gate_state(out)
    assert st["state"] == "incomplete" and RC.PREGATE_TABLE in st["reason"]
    assert "rerun recruit-qc (it reuses" in st["reason"]
    qc()
    assert RC.gate_state(out)["state"] == "applied" and _bytes(P["table"]) == gated
    # the pre-gate copy lost while the table is gated: the ungated table is gone, refused
    os.remove(P["pregate"])
    st = RC.gate_state(out)
    assert st["state"] == "stale" and "recruit-qc cannot repair this:" in st["reason"]
    assert "pre-gate copy contig_assignments.pregate.tsv is missing" in st["reason"]
    os.remove(P["gate_json"])
    shutil.rmtree(P["bins_gated"])
    os.remove(P["membership_gated"])
    st = RC.gate_state(out)
    assert st["state"] == "incomplete" and "1 GATE_REVERTED rows" in st["reason"]
    assert "recruit-qc cannot repair this:" in st["reason"] and st["reason"].endswith(RC._REDO)
    with pytest.raises(RC.StaleGate, match="pre-gate copy .* is missing"):
        qc()
    put(P["pregate"], table0)
    # membership.tsv of another contig run (A's recruit missing): refused before any QC
    mem = C.read_tsv(P["membership"])
    C.write_tsv(P["membership"], [r for r in mem if r["original_contig"] != "x4"],
                RC.RECRUIT_MEMBERSHIP_COLUMNS)
    with pytest.raises(RC.StaleGate, match="not membership.tsv's"):
        qc()
    C.write_tsv(P["membership"], mem, RC.RECRUIT_MEMBERSHIP_COLUMNS)
    qc()
    assert RC.gate_state(out)["state"] == "applied" and _bytes(P["table"]) == gated
    assert RC.gate_state(str(tmp_path / "none"))["state"] == "no_table"


def test_cli_registers_recruit():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers()
    RC.add_cli(sub)
    a = ap.parse_args(["recruit", "--run-dir", "r", "--reads", "--reads-max-pairs", "100000",
                       "--param", "min_aln_frac=0.6", "--exclusive-rule", "same_species"])
    assert a.fn is RC._cli_recruit and a.reads and a.reads_max_pairs == 100000
    assert RC._params_from(a) == {"min_aln_frac": 0.6, "exclusive_rule": "same_species"}
    q = ap.parse_args(["recruit-qc", "--run-dir", "r", "--no-gunc", "--gate",
                       "max_contamination_rise=0.5"])
    assert q.no_gunc and q.fn is RC._cli_qc and q.gate == ["max_contamination_rise=0.5"]
    with pytest.raises(SystemExit):
        RC._params_from(ap.parse_args(["recruit", "--run-dir", "r", "--param", "bogus=1"]))


# ============================================================================ held-out validation
def test_holdout_selection_and_scoring():
    """validation/recruit_holdout/holdout.py: CRC32-ranked selection (frac * n rounded half up, at
    least one, contigs < min_len never held out, deterministic per seed) and the recall/precision table
    (a wrong RECRUITED lowers precision; CLUSTER_CREDIT with the source is counted apart)."""
    from mag_pipeline.validation.recruit_holdout import holdout as H
    contigs = [(C.contig_name(A, f"c{i}"), "A" * (500 if i < 5 else 1500)) for i in range(30)]
    sel = H.select_holdout(contigs, frac=0.10, seed=0)
    assert len(sel) == 3                                     # 25 eligible: 2.5 rounds half up
    assert H.select_holdout(contigs, frac=0.10, seed=0) == sel     # deterministic
    elig = sorted((n for n, s in contigs if len(s) >= 1000),
                  key=lambda n: (H.crc_rank(0, C.split_contig_name(n)[1]), n))
    assert sel == elig[:3]
    assert H.select_holdout(contigs[:6], frac=0.10, seed=0) == [contigs[5][0]]   # at least one
    assert H.select_holdout(contigs[:5], frac=0.10, seed=0) == []                # none >= 1 kb
    assert any(H.select_holdout(contigs, frac=0.10, seed=s) != sel for s in range(1, 6))
    truth = {"q1": A, "q2": A, "q3": A, "q4": B}
    rows = [{"contig": "q1", "length": "3000", "mag": A, "status": "RECRUITED"},
            {"contig": "q2", "length": "60000", "mag": B, "status": "RECRUITED"},
            {"contig": "q3", "length": "1200", "mag": f"{A};{CC}", "status": "CLUSTER_CREDIT"},
            {"contig": "q4", "length": "2000", "mag": "", "status": "LOW_IDENTITY"}]
    t = {(r["group"], r["key"]): r for r in H.score(rows, truth, {A: "grouped", B: "no_reference"})}
    o = t[("overall", "all")]
    assert (o["n"], o["recruited_correct"], o["recruited_wrong"], o["cluster_with_source"]) == \
        (4, 1, 1, 1)
    assert o["recall"] == 0.25 and o["precision"] == 0.5 and o["precision_bp"] == round(3000 / 63000, 4)
    assert t[("ref_class", "grouped")]["n"] == 3 and t[("mag", B)]["recall"] == 0.0
    assert t[("length_band", ">=50k")]["recruited_wrong"] == 1


# ============================================================================ review fixes
def _iso_toy(tmp_path, monkeypatch, keep_final=()):
    """A private toy run (its own campaign dir, reference cache and outputs) for tests that
    change inputs or need keep_final; keep_final MAGs get keep_final = 1 in refine_summary."""
    run, refdir = build_toy_run(str(tmp_path / "iso"))
    monkeypatch.setattr(C, "REF_CONTIGS", refdir)
    monkeypatch.setattr(C, "code_provenance", lambda extra=(): {"stub": True})
    if keep_final:
        p = os.path.join(run, "final", "refine_summary.tsv")
        rows = C.read_tsv(p)
        for r in rows:
            r["keep_final"] = "1" if r["mag"] in keep_final else "0"
        C.write_tsv(p, rows, RF.SUMMARY_COLUMNS)
    return run


def _set_unassembled(run, pairs):
    cd = C.read_json(os.path.join(run, "run.json"))["inputs"]["campaign_dir"]
    un = np.zeros(50, bool)
    un[list(pairs)] = True
    np.save(os.path.join(cd, f"{SAMPLE}.unassembled.mask.npy"), np.packbits(un))
    C.write_json(os.path.join(cd, f"{SAMPLE}.unassembled.json"),
                 {"pairs": 50, "unassembled_pairs": int(un.sum())})
    return cd


def _ordinals(path):
    import pyarrow.parquet as pq
    return sorted(pq.read_table(path).column("read_ordinal").to_pylist())


def _pool_mask(run, cd):
    fo = {C.split_contig_name(n)[1]
          for recs in RC.mag_contigs(os.path.join(run, "final", "bins")).values() for n, _ in recs}
    return set(np.flatnonzero(RC.unbinned_pair_mask(cd, SAMPLE, fo)[0]).tolist())


def test_reads_stale_fastq_is_reextracted(tmp_path, monkeypatch):
    """Findings 2/4: extracted FASTQs left by --keep-fastq or by a stop during classify are reused
    only when their key file (pool-mask hash, read stamps, max_pairs) matches; a changed pool is
    re-extracted, so the parquet never holds pairs outside the current pool."""
    run = _iso_toy(tmp_path, monkeypatch)
    out = os.path.join(run, "recruit")
    pqp = os.path.join(out, "read_assignments.parquet")
    RC.recruit_contigs(run, threads=2)
    r1 = RC.recruit_reads(run, threads=2, keep_fastq=True)
    assert r1["pairs_written"] == 40 and len(_ordinals(pqp)) == 40
    # (a) kept FASTQs, then the campaign mask changes: pairs 30-39 are no longer unassembled
    cd = _set_unassembled(run, range(10))
    r2 = RC.recruit_reads(run, threads=2)
    pool = _pool_mask(run, cd)
    assert r2["pool"]["unbinned_pairs"] == len(pool) == 30
    assert r2["pairs_written"] == 30 and r2["fastq_reused"] is False
    assert set(_ordinals(pqp)) == pool
    # (b) default run stopped during classify (FASTQs + key left), then the mask changes back
    real = RC.run_classify

    def stop(*a, **k):
        raise KeyboardInterrupt("simulated systemctl stop")
    monkeypatch.setattr(RC, "run_classify", stop)
    cd = _set_unassembled(run, list(range(10)) + list(range(30, 40)))
    with pytest.raises(KeyboardInterrupt):
        RC.recruit_reads(run, threads=2)
    assert os.path.exists(os.path.join(out, "reads", "unbinned_all_1.fq.gz"))
    cd = _set_unassembled(run, range(10))
    monkeypatch.setattr(RC, "run_classify", real)
    r3 = RC.recruit_reads(run, threads=2)
    assert r3["fastq_reused"] is False and set(_ordinals(pqp)) == _pool_mask(run, cd)
    # (c) same stop, unchanged inputs: the extracted pairs are reused (counted, not None)
    monkeypatch.setattr(RC, "run_classify", stop)
    os.remove(os.path.join(out, "reads", "reads_all.done.json"))
    with pytest.raises(KeyboardInterrupt):
        RC.recruit_reads(run, threads=2)
    monkeypatch.setattr(RC, "run_classify", real)
    r4 = RC.recruit_reads(run, threads=2)
    assert r4["fastq_reused"] is True and r4["pairs_written"] == 30
    assert not any(f.endswith(".fq.gz") for f in os.listdir(os.path.join(out, "reads")))


def test_reads_head_subsample_and_db_consistency(tmp_path, monkeypatch):
    """Finding 11: a head subsample never takes the canonical parquet / 'reads' section that step 8
    reads. Finding 7: the read stage uses the contig stage's DB (bins_dir passed through, or a
    clean refusal), and a contig rerun with another DB deletes the read outputs of the old one."""
    run = _iso_toy(tmp_path, monkeypatch)
    out = os.path.join(run, "recruit")
    sp = os.path.join(out, "summary.json")
    canon = os.path.join(out, "read_assignments.parquet")
    head = os.path.join(out, "read_assignments.head5.parquet")
    RC.recruit_contigs(run, threads=2)
    h = RC.recruit_reads(run, threads=2, max_pairs=5)
    assert os.path.exists(head) and not os.path.exists(canon)
    assert len(_ordinals(head)) == 5 and h["parquet"] == os.path.basename(head)
    s = C.read_json(sp)
    assert "reads" not in s and s["reads_head5"]["subsample"].startswith("first 5")
    import pyarrow.parquet as pq
    meta = json.loads(pq.read_schema(head).metadata[RC.PARQUET_META_KEY])
    assert meta["subsample_pairs"] == 5 and meta["unbinned_pairs"] == 40
    RC.recruit_reads(run, threads=2)
    assert len(_ordinals(canon)) == 40 and {"reads", "reads_head5"} <= set(C.read_json(sp))
    # contigs again from another MAG set (A without its first contig): new DB, read outputs go
    X = str(tmp_path / "X" / "bins")
    shutil.copytree(os.path.join(run, "final", "bins"), X)
    recs = [(n, q) for n, _, q in C.read_fasta(os.path.join(X, f"{A}.fa"))]
    C.write_fasta(os.path.join(X, f"{A}.fa"), recs[1:])
    RC.recruit_contigs(run, bins_dir=X, threads=2)
    s = C.read_json(sp)
    assert not os.path.exists(canon) and not os.path.exists(head)
    assert not {"reads", "reads_head5"} & set(s)
    # the read stage on the default bins would rebuild another DB: refused, DB untouched
    key_file = os.path.join(out, "db", "build_key.json")
    before = C.read_json(key_file)["hash"]
    with pytest.raises(RuntimeError, match="contig stage's DB"):
        RC.recruit_reads(run, threads=2)
    assert C.read_json(key_file)["hash"] == before == s["db_key"]
    # with the same bins_dir: one DB key throughout
    r = RC.recruit_reads(run, bins_dir=X, threads=2)
    s = C.read_json(sp)
    assert r["db_key"] == s["db_key"] == C.read_json(key_file)["hash"]
    assert s["bins_dir"] == r["bins_dir"] == os.path.abspath(X)


def test_out_dir_and_db_guards(toy, tmp_path):
    """Finding 6: an out_dir whose rebuilt subdirectories hold the input MAG FASTAs, or that lies
    in the run directory outside recruit/, is refused before anything is written."""
    run = toy["run"]
    W = str(tmp_path / "W")
    shutil.copytree(os.path.join(run, "final", "bins"), os.path.join(W, "bins"))
    with pytest.raises(ValueError, match="deletes and rebuilds"):
        RC.recruit_contigs(run, bins_dir=os.path.join(W, "bins"), out_dir=W, threads=2)
    assert len(os.listdir(os.path.join(W, "bins"))) == 6
    for bad in (os.path.join(run, "final"), run, os.path.join(run, "iter0"),
                os.path.dirname(run)):
        with pytest.raises(ValueError):
            RC.recruit_contigs(run, out_dir=bad, threads=2)
    with pytest.raises(ValueError, match="deletes and rebuilds"):     # bins under recruit/bins
        RC.check_out_dir(os.path.join(run, "recruit"), run, os.path.join(run, "recruit", "bins"))
    assert RC.check_out_dir(str(tmp_path / "ok"), run, os.path.join(run, "final", "bins"))
    # the CLI refuses before any work, with the message only
    ap = argparse.ArgumentParser()
    RC.add_cli(ap.add_subparsers())
    for argv in (["recruit", "--run-dir", run, "--out-dir", os.path.join(run, "final")],
                 ["recruit-qc", "--run-dir", run, "--out-dir", os.path.join(run, "iter0")],
                 ["recruit", "--run-dir", run, "--out-dir", W, "--bins-dir",
                  os.path.join(W, "bins")]):
        a = ap.parse_args(argv)
        with pytest.raises(SystemExit, match="lies inside the run directory|deletes and rebuilds"):
            a.fn(a)
    with pytest.raises(ValueError, match="lies under the DB directory"):
        RC.build_db(os.path.join(W, "db"), {A: os.path.join(W, "db", "inputs", f"{A}.fa")},
                    {}, {}, {}, threads=1)


def test_verify_db_detects_plan_mismatch(toy, tmp_path):
    """verify_db fails loudly when the DB does not hold the leaf plan."""
    out = os.path.join(toy["run"], "recruit")
    plan = C.read_json(os.path.join(out, "plan.json"))
    rows = C.read_tsv(os.path.join(out, "db", "genomes.tsv"))
    cols = tuple(rows[0])
    mags = [A, B, CC, D, E, F]
    refs = sorted(set(plan["groups"]) | set(plan["clusters"]) | set(plan["decoys"]))
    assert RC.verify_db(os.path.join(out, "db"), plan, mags, refs)

    def check(mutate, match):
        d = tmp_path / f"db{len(list(tmp_path.iterdir()))}"
        d.mkdir()
        C.write_tsv(str(d / "genomes.tsv"), mutate([dict(r) for r in rows]), cols)
        with pytest.raises(RuntimeError, match=match):
            RC.verify_db(str(d), plan, mags, refs)

    def drop_group(rs):                       # cmd_build dropped the group key of 101.1
        for r in rs:
            if r["genome"] == "101.1":
                r["group"], r["leaf_taxid"] = "", "99999"
        return rs

    def decoy_on_mag(rs):
        leaf = next(r["leaf_taxid"] for r in rs if r["genome"] == A)
        for r in rs:
            if r["genome"] == "505.1":
                r["leaf_taxid"] = leaf
        return rs
    check(drop_group, "should share")
    check(lambda rs: [r for r in rs if r["genome"] != B], "missing or not kind=mag")
    check(lambda rs: [r for r in rs if r["genome"] != "707.1"], "missing from the DB")
    check(decoy_on_mag, "sits on a MAG leaf")


def test_holdout_end_to_end_no_leak(tmp_path, monkeypatch):
    """Finding 5: the held-out arm through the production path. Held-out contigs are in no DB
    genome; heldout.tsv, the assignment rows and the metrics agree."""
    from mag_pipeline.validation.recruit_holdout import holdout as H
    run = _iso_toy(tmp_path, monkeypatch, keep_final=(A, E, F))
    F_ = RC.load_final(run)
    assert H.eligible_mags(F_) == [A, E]                  # F is IDENTITY_CONFLICT: not a target
    work = str(tmp_path / "work")
    res = H.run_holdout(run, work, threads=2)
    held = C.read_tsv(os.path.join(work, "heldout.tsv"))
    assert [r["mag"] for r in held] == [A, E]           # 10% of 8 and of 3 contigs: 1 each
    orig = {C.split_contig_name(r["contig"])[1] for r in held}
    db = os.path.join(work, "recruit", "db")
    for f in os.listdir(os.path.join(db, "inputs", "mags")):
        names = {C.split_contig_name(n)[1] for n, _, _ in
                 C.read_fasta(os.path.join(db, "inputs", "mags", f))}
        assert not names & orig, f
    db_names = {n.split("::", 1)[1] for n, _, _ in C.read_fasta(os.path.join(db, "db.fna"))}
    assert not {C.split_contig_name(n)[1] for n in db_names if C.SEP in n} & orig
    rows = C.read_tsv(os.path.join(work, "recruit", "contig_assignments.tsv"))
    assert sorted(r["contig"] for r in rows) == sorted(r["contig"] for r in held)
    by = {r["contig"]: r for r in rows}
    a_row = by[next(r["contig"] for r in held if r["mag"] == A)]
    assert a_row["status"] == "RECRUITED" and a_row["mag"] == A     # back through 101.1
    metrics = C.read_tsv(os.path.join(work, "holdout_metrics.tsv"))
    m_all = next(r for r in metrics if r["group"] == "overall")
    o = res["overall"]
    assert (int(m_all["n"]), int(m_all["recruited_correct"])) == (o["n"], o["recruited_correct"])
    assert o["n"] == 2 and o["recruited_wrong"] == 0 and o["precision"] == 1.0
    assert C.read_json(os.path.join(work, "holdout.json"))["n_eligible"] == 2


def test_holdout_without_eligible_mags_and_absent_arm(toy, tmp_path):
    """Finding 8: a run without keep_final MAGs reports n_eligible 0 (no DB, no crash). Finding 5:
    the leave-MAG-out DB holds neither the MAG nor its grouped reference."""
    from mag_pipeline.validation.recruit_holdout import holdout as H
    work = str(tmp_path / "work")
    res = H.run_holdout(toy["run"], work, threads=2)
    assert res["n_eligible"] == 0 and res["overall"] is None
    assert C.read_json(os.path.join(work, "holdout.json"))["n_eligible"] == 0
    assert not os.path.exists(os.path.join(work, "recruit"))
    with pytest.raises(ValueError, match="outside the run directory"):
        H.run_holdout(toy["run"], os.path.join(toy["run"], "hold"), threads=2)
    ab = H.run_absent(toy["run"], work, [A], threads=2)
    genomes = {r["genome"] for r in C.read_tsv(os.path.join(work, "absent", A, "db", "genomes.tsv"))}
    assert A not in genomes and "101.1" not in genomes and B in genomes
    assert ab["mags"][A]["n"] == 8 and ab["total"]["false_recruited"] == 0
    assert not os.path.exists(os.path.join(work, "absent", A, "db", "db.fna"))   # dropped
    with pytest.raises(KeyError, match="not final MAGs"):
        H.run_absent(toy["run"], work, ["S__nope"], threads=2)


def test_recruit_qc_real_staging_and_rows(toy, tmp_path, monkeypatch):
    """Finding 5: recruit_qc with the real qc.stage_input and qc.qc_rows (only the two tool runners
    are fakes, writing CheckM2 / GUNC tables for the staged FASTAs)."""
    src = os.path.join(toy["run"], "recruit")
    out = str(tmp_path / "rq")
    os.makedirs(out)
    assert not os.path.exists(os.path.join(src, RC.PREGATE_TABLE))     # the toy is ungated
    for f in ("summary.json", "membership.tsv", "contig_assignments.tsv"):
        shutil.copy(os.path.join(src, f), out)
    shutil.copytree(os.path.join(src, "bins"), os.path.join(out, "bins"))
    seen = {}

    def checkm2(inp, outd, threads):
        names = sorted(C.fasta_stem(f) for f in C.list_fastas(inp))
        seen["staged"] = {m: [n for n, _, _ in C.read_fasta(os.path.join(inp, f"{m}.fa"))]
                          for m in names}
        os.makedirs(os.path.join(outd, "out"), exist_ok=True)
        C.write_tsv(os.path.join(outd, "out", "quality_report.tsv"),
                    [{"Name": m, "Completeness_General": 81.0, "Completeness_Specific": 70.0,
                      "Completeness_Model_Used": "Neural Network (General Model)",
                      "Contamination": 2.5 if m == A else 3.5} for m in names],
                    ("Name", "Completeness_General", "Completeness_Specific",
                     "Completeness_Model_Used", "Contamination"))

    def gunc(inp, outd, threads):
        os.makedirs(outd, exist_ok=True)
        C.write_tsv(os.path.join(outd, "GUNC.progenomes_2.1.maxCSS_level.tsv"),
                    [{"genome": C.fasta_stem(f), "pass.GUNC": "True",
                      "clade_separation_score": 0.1, "contamination_portion": 0.0,
                      "reference_representation_score": 0.9, "taxonomic_level": "kingdom"}
                     for f in C.list_fastas(inp)],
                    ("genome", "pass.GUNC", "clade_separation_score", "contamination_portion",
                     "reference_representation_score", "taxonomic_level"))
    monkeypatch.setattr(Q, "run_checkm2", checkm2)
    monkeypatch.setattr(Q, "run_gunc", gunc)
    RC.recruit_qc(toy["run"], out_dir=out, threads=2)
    staged = seen["staged"]
    assert sorted(staged) == [A, E]
    want = [C.split_contig_name(n)[1] for n, _, _ in
            C.read_fasta(os.path.join(out, "bins", f"{A}.fa"))]
    assert staged[A] == want and want[-1] == "x4" and all(C.SEP not in n for n in want)
    qc = {r["mag"]: r for r in C.read_tsv(os.path.join(out, "qc", "qc.tsv"))}
    assert qc[A]["iteration"] == "recruit" and int(qc[A]["n_contigs"]) == 9
    assert int(qc[A]["bp"]) == 45000 and qc[A]["keep"] == "1" and qc[A]["gunc_pass"] == "1"
    assert float(qc[A]["checkm2_completeness"]) == 81.0
    gate = C.read_json(os.path.join(out, "qc", "gate.json"))
    assert gate["accepted"] == [A] and gate["reverted"] == [E]      # E: contamination +1.5
    assert os.path.samefile(os.path.join(out, "bins_gated", f"{E}.fa"),
                            os.path.join(toy["run"], "final", "bins", f"{E}.fa"))
    st = {C.split_contig_name(r["contig"])[1]: r["status"]
          for r in C.read_tsv(os.path.join(out, "contig_assignments.tsv"))}
    assert (st["t5"], st["x4"]) == (RC.GATE_REVERTED, "RECRUITED")
    assert gate["contig_table"]["changed_by_mag"] == {E: 1}


def test_parameter_validation():
    """Finding 10: unknown or invalid recruit parameters and gate keys are refused everywhere."""
    from mag_pipeline.validation.recruit_holdout import holdout as H
    assert RC.check_params({"min_identity": 0.97}) == {"min_identity": 0.97}
    for bad, match in (({"min_identit": 0.97}, "unknown recruit parameter"),
                       ({"exclusive_rule": "same-species"}, "exclusive_rule"),
                       ({"read_knobs": "t_species=0.99"}, "must be a dict"),
                       ({"read_knobs": {"t_specis": 0.99}}, "unknown mag_read_lca knob")):
        with pytest.raises(ValueError, match=match):
            RC.check_params(bad)
    assert RC.parse_params(["min_aln_frac=0.6"]) == {"min_aln_frac": 0.6}
    assert RC.parse_gate(["max_contamination_rise=0.5"]) == {"max_contamination_rise": 0.5}
    with pytest.raises(ValueError, match="unknown gate parameter"):
        RC.parse_gate(["max_contam_rise=0.5"])
    with pytest.raises(ValueError, match="unknown gate parameter"):
        RC.recruit_qc("no_such_run", gate_params={"q_wieght": 2})
    with pytest.raises(SystemExit, match="unknown recruit parameter"):
        H.main(["--run-dir", "no_such_run", "--param", "min_identit=0.97"])
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers()
    RC.add_cli(sub)
    with pytest.raises(SystemExit, match="unknown gate parameter"):
        RC._cli_qc(ap.parse_args(["recruit-qc", "--run-dir", "r", "--gate", "bogus=1"]))
    with pytest.raises(SystemExit, match="exclusive_rule"):
        RC._params_from(ap.parse_args(["recruit", "--run-dir", "r", "--param",
                                       "exclusive_rule=bogus"]))
