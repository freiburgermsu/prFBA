"""fragments (step 7) on a toy run: an assembly of 13 contigs, final/bins with two MAGs (one an
IDENTITY_CONFLICT MAG that recruit/bins leaves out), recruit/bins, a step-6 table and tiny
reads. Engines, REFDB, the GTDB map/taxonomy and the genome builder are fakes (no minimap2, no
skani, no network); the selection code is the real fragsearch / select_references path.

Run from prFBA/:
    ~/Documents/py_venv/bin/python -m pytest -q mag_pipeline/tests/test_fragments.py
"""
import collections
import gzip
import json
import os
import random
import shutil
import subprocess
import time

import pytest

from mag_pipeline import common as C
from mag_pipeline import fragments as Fr
from mag_pipeline import fragsearch as F
from mag_pipeline import refdb as RD
from mag_pipeline import refs as R
from mag_pipeline.validation.length_study import report as LSR

S = "S1"
LENS = {"c1": 5000, "c2": 3000, "c3": 800, "c4": 1500, "c5": 2500, "c6": 6000, "c7": 2000,
        "c8": 5000, "c9": 4999, "c10": 3000, "c11": 3000, "c12": 1999, "c13": 4000}
STEP6 = {"c4": "UNCLASSIFIED", "c5": "LOW_IDENTITY", "c6": "UNCLASSIFIED", "c7": "AMBIGUOUS",
         "c8": "DECOY", "c9": "LOW_COVERAGE", "c10": "RECRUITED", "c11": "CLUSTER_CREDIT",
         "c12": "UNCLASSIFIED"}
UB = f"{S}__unbinned"
# planned E1 hits (fragment -> [(gid, identity, aligned bp)]) and E2 skani rows
E1_HITS = {"c5": [("100.1", 0.99, 2500), ("200.1", 0.90, 2500)],
           "c9": [("100.1", 0.97, 4999)],
           "c7": [("200.1", 0.95, 2000)]}
E2_ROWS = {"c6": [("GCA_000000100.1", 99.0, 90.0), ("GCA_000000999.1", 99.8, 95.0)],
           "c8": [("GCA_000000999.1", 98.0, 90.0)]}
ACC_MAP = {"GCA_000000100.1": {"bvbrc_genome_id": "100.1", "match_type": "exact"},
           "GCA_000000300.1": {"bvbrc_genome_id": "300.1", "match_type": "exact"},
           "GCA_000000400.1": {"bvbrc_genome_id": "400.1", "match_type": "exact"}}
GTDB = {"GCA_000000100.1": {"family": "GF1", "genus": "GG1", "species": "GG1 a"},
        "GCA_000000300.1": {"family": "GF2", "genus": "GG2", "species": "GG2 b"},
        "GCA_000000400.1": {"family": "GF2", "genus": "GG2", "species": "GG2 b"}}
NCBI = {"100.1": {"Family": "F1", "Genus": "G1", "Species": "G1 a"},
        "200.1": {"Family": "F1", "Genus": "G2", "Species": "G2 b"}}
SKANI_HEADER = ("Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\t"
                "Ref_name\tQuery_name\n")


def _rand(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _fastq_gz(path, n, L, rng):
    with gzip.open(path, "wt") as fh:
        for i in range(n):
            fh.write(f"@r{i}\n{_rand(rng, L)}\n+\n{'I' * L}\n")


def _write_step6(rd, rows):
    rec = os.path.join(rd, "recruit")
    os.makedirs(rec, exist_ok=True)
    cols = ("contig", "length", "mag", "identity", "aln_frac", "runner_up_identity", "tnf_z",
            "cov_z", "status", "reason")
    C.write_tsv(os.path.join(rec, "contig_assignments.tsv"),
                [{"contig": n, "length": L, "status": st} for n, L, st in rows], cols)


@pytest.fixture
def toy(tmp_path):
    rng = random.Random(20261203)
    rd = str(tmp_path / "run")
    seqs = {c: _rand(rng, L) for c, L in LENS.items()}
    asm = str(tmp_path / "asm.fa")
    C.write_fasta(asm, list(seqs.items()))
    r1, r2 = str(tmp_path / "r1.fq.gz"), str(tmp_path / "r2.fq.gz")
    _fastq_gz(r1, 20, 151, rng)
    _fastq_gz(r2, 20, 151, rng)
    os.makedirs(os.path.join(rd, "iter0"))
    C.write_json(os.path.join(rd, "run.json"), {"run_id": S, "sample": S, "inputs": {
        "sample": S, "assembly": asm, "read_platform": "illumina_pe151", "reads1": r1,
        "reads2": r2}})
    fb = os.path.join(rd, "final", "bins")
    os.makedirs(fb)
    a, b = f"{S}__binA", f"{S}__binB"
    C.write_fasta(os.path.join(fb, f"{a}.fa"), [(f"{a}|c1", seqs["c1"]), (f"{a}|c2", seqs["c2"])])
    C.write_fasta(os.path.join(fb, f"{b}.fa"), [(f"{b}|c13", seqs["c13"])])   # IDENTITY_CONFLICT
    rb = os.path.join(rd, "recruit", "bins")
    os.makedirs(rb)
    C.write_fasta(os.path.join(rb, f"{a}.fa"), [(f"{a}|c1", seqs["c1"]), (f"{a}|c2", seqs["c2"]),
                                               (f"{a}|c10", seqs["c10"])])
    _write_step6(rd, [(f"{UB}|{c}", LENS[c], st) for c, st in STEP6.items()])
    C.write_tsv(os.path.join(rd, "iter0", "membership.tsv"),
                [{"mag": a, "contig": f"{a}|{c}", "original_contig": c, "length": LENS[c]}
                 for c in ("c1", "c2", "c5")], ("mag", "contig", "original_contig", "length"))
    return {"rd": rd, "seqs": seqs, "asm": asm, "tmp": tmp_path}


def _floors(e1=2000, e2=5000):
    return Fr.resolve_floors(e1, e2, study_report="/nonexistent/report.json")


def _report(tmp_path, l1, l2, pilot=False, name="report.json", primary=(150, 1000),
            deciding=True):
    """A length-study report: deciding.<e>.l_star = l1 / l2 (excl_v4, common set, as
    report.py writes it, with the matching engines table) and the literal-exclusion primary L*
    beside it (default 150 / 1000, the full study's values); deciding=False writes a report
    from before the deciding block existed."""
    p = str(tmp_path / name)
    rep = {"meta": {"pilot": pilot, "n_genomes": 1000}, "engines": {}}
    for e, ls, pl in (("e1", l1, primary[0]), ("e2", l2, primary[1])):
        rep["engines"][e] = {"primary": {"l_star": pl, "common": {"l_star": pl}},
                             "excl_v4": {"l_star": ls, "common": {"l_star": ls,
                                                                  "n_genomes": 920}}}
    if deciding:
        rep["deciding"] = {e: {"variant": "excl_v4", "view": "common", "l_star": ls,
                               "n_genomes": 920} for e, ls in (("e1", l1), ("e2", l2))}
    C.write_json(p, rep)
    return p


# ------------------------------------------------------------------------------- pool
def test_pool_excludes_binned_credited_and_short_contigs_and_keeps_step6_names(toy):
    inp = Fr.pool_inputs(toy["rd"])
    assert inp["pool_basis"] == "final/bins+recruit/bins"
    rows, seqs, info = Fr.build_pool(inp, _floors())
    by = {r["original_contig"]: r for r in rows}
    # c1/c2 binned, c13 in an IDENTITY_CONFLICT MAG (final/bins only), c3 < 1 kb,
    # c10 RECRUITED (and in recruit/bins), c11 CLUSTER_CREDIT
    assert sorted(by) == ["c12", "c4", "c5", "c6", "c7", "c8", "c9"]
    assert by["c4"]["fragment"] == f"{UB}|c4" and seqs[f"{UB}|c4"] == toy["seqs"]["c4"]
    assert (by["c5"]["origin"], by["c5"]["origin_mag"]) == ("removed_by_refine", f"{S}__binA")
    assert by["c6"]["origin"] == "unbinned" and by["c6"]["step6_status"] == "UNCLASSIFIED"
    bands = {c: r["band"] for c, r in by.items()}
    assert bands == {"c4": "below", "c12": "below", "c5": "e1", "c7": "e1", "c9": "e1",
                     "c6": "e2", "c8": "e2"}
    # c10 is in recruit/bins already (binned first); its step-6 row is counted as binned
    assert info["n_credited_step6"] == {"CLUSTER_CREDIT": 1} and info["n_step6_rows_binned"] == 1
    assert info["n_pool_not_in_step6"] == 0 and info["n_mags"] == 2
    # no recruit/qc/gate.json: the behaviour before recruit-qc's gate, recorded as 'gate absent'
    assert inp["recruit_gate"] == info["recruit_gate"] == {"state": "absent",
                                                           "note": Fr.GATE_ABSENT}
    assert Fr.GATE_ABSENT.startswith("gate absent") and info["n_gate_reverted_step6"] == 0
    assert "MAG basis" not in Fr.GATE_ABSENT          # the basis is pool_basis's to record


def test_pool_without_recruit_and_with_only_final_bins(toy):
    import shutil
    shutil.rmtree(os.path.join(toy["rd"], "recruit"))
    inp = Fr.pool_inputs(toy["rd"])
    rows, _, info = Fr.build_pool(inp, _floors())
    got = sorted(r["original_contig"] for r in rows)
    assert got == ["c10", "c11", "c12", "c4", "c5", "c6", "c7", "c8", "c9"]
    assert info["step6_present"] is False and info["pool_basis"] == "final/bins"


def test_pool_refuses_bad_step6_tables(toy):
    rd = toy["rd"]
    rows = [(f"{UB}|{c}", LENS[c], st) for c, st in STEP6.items()]
    _write_step6(rd, rows + [(f"{UB}|nosuch", 1000, "UNCLASSIFIED")])
    with pytest.raises(ValueError, match="do not resolve"):
        Fr.build_pool(Fr.pool_inputs(rd), _floors())
    _write_step6(rd, rows[:-1] + [(f"{UB}|c12", 2222, "UNCLASSIFIED")])
    with pytest.raises(ValueError, match="disagree on length"):
        Fr.build_pool(Fr.pool_inputs(rd), _floors())
    _write_step6(rd, rows + [(f"{UB}|c3", 800, "MAYBE")])
    with pytest.raises(ValueError, match="unknown step-6 status"):
        Fr.build_pool(Fr.pool_inputs(rd), _floors())
    # '<mag>|<id>' and bare ids resolve too
    _write_step6(rd, [(f"{S}__binA|c10", 3000, "RECRUITED"), ("c11", 3000, "CLUSTER_CREDIT")])
    rows2, _, _ = Fr.build_pool(Fr.pool_inputs(rd), _floors())
    assert "c10" not in {r["original_contig"] for r in rows2}
    assert "c11" not in {r["original_contig"] for r in rows2}
    os.remove(os.path.join(rd, "recruit", "contig_assignments.tsv"))
    with pytest.raises(FileNotFoundError, match="step 6 is incomplete"):
        Fr.pool_inputs(rd)


# ------------------------------------------------------------------- recruit-qc's gate
def _gateable(toy):
    """The toy's step 6 as recruit writes it: c10 RECRUITED to binA (mag set; its recruit/bins
    FASTA holds it) and membership.tsv with binA's final contigs plus c10 recruited, so
    recruit.apply_gate can gate it. Returns recruit/."""
    from mag_pipeline import recruit as RC
    a = f"{S}__binA"
    rec = os.path.join(toy["rd"], "recruit")
    C.write_tsv(os.path.join(rec, "contig_assignments.tsv"),
                [{"contig": f"{UB}|{c}", "length": LENS[c], "status": st,
                  "mag": a if c == "c10" else "", "reason": f"toy {st}"}
                 for c, st in STEP6.items()], RC.CONTIG_COLUMNS)
    C.write_tsv(os.path.join(rec, "membership.tsv"),
                [{"mag": a, "contig": f"{a}|{c}", "original_contig": c, "length": LENS[c],
                  "recruited": "1" if c == "c10" else "0"} for c in ("c1", "c2", "c10")],
                RC.RECRUIT_MEMBERSHIP_COLUMNS)
    return rec


def _gate(toy, accepted):
    from mag_pipeline import recruit as RC
    a = f"{S}__binA"
    return RC.apply_gate(_gateable(toy), os.path.join(toy["rd"], "final", "bins"),
                         {a: {"accepted": accepted, "reason": "contamination +2.00 > 1.0"}})


@pytest.mark.parametrize("accepted", [False, True])
def test_pool_under_the_recruit_qc_gate(toy, accepted):
    """With the gate applied the MAG basis is final/bins + recruit/bins_gated. binA reverted:
    its recruit c10 is GATE_REVERTED, in no MAG FASTA, not credited, and enters the pool like an
    unbinned contig (step6_status GATE_REVERTED). binA accepted: c10 stays RECRUITED, binned in
    bins_gated/binA.fa and credited, exactly as without the gate."""
    rd = toy["rd"]
    a = f"{S}__binA"
    g = _gate(toy, accepted)
    inp = Fr.pool_inputs(rd)
    assert inp["pool_basis"] == "final/bins+recruit/bins_gated"
    assert [os.path.relpath(b["dir"], rd) for b in inp["bins_stamp"]] == \
        ["final/bins", "recruit/bins_gated"]
    gate = inp["recruit_gate"]
    assert gate["state"] == "applied" and gate["reverted"] == ([] if accepted else [a])
    assert gate["table_sha256"] == g["contig_table"]["gated_sha256"] == \
        inp["step6_stamp"]["sha256"]
    rows, seqs, info = Fr.build_pool(inp, _floors())
    by = {r["original_contig"]: r for r in rows}
    assert info["recruit_gate"] == gate and info["pool_basis"] == inp["pool_basis"]
    base = ["c12", "c4", "c5", "c6", "c7", "c8", "c9"]
    if accepted:
        assert sorted(by) == base and info["n_step6_rows_binned"] == 1
        assert info["n_gate_reverted_step6"] == 0
        assert info["n_credited_step6"] == {"CLUSTER_CREDIT": 1}
    else:
        assert sorted(by) == sorted(base + ["c10"]) and info["n_step6_rows_binned"] == 0
        assert (by["c10"]["step6_status"], by["c10"]["origin"], by["c10"]["band"]) == \
            ("GATE_REVERTED", "unbinned", "e1")
        assert by["c10"]["fragment"] == f"{UB}|c10" and seqs[f"{UB}|c10"] == toy["seqs"]["c10"]
        assert info["n_gate_reverted_step6"] == 1
        assert info["pool_step6_status"]["GATE_REVERTED"] == 1
        assert info["n_credited_step6"] == {"CLUSTER_CREDIT": 1}
    c = Fr.check(rd, min_len_e1=2000, min_len_e2=5000)
    assert c["pool_basis"] == inp["pool_basis"] and c["recruit_gate"] == gate


def test_pool_refuses_a_gate_that_does_not_describe_the_table(toy):
    """recruit.gate_state 'stale' (the table rewritten after the gate), 'incomplete' (gate.json
    gone) and 'legacy' (a gate.json written before recruit-qc gated the table) refuse with
    recruit.StaleGate in pool_inputs and in the pre-flight; a table whose gated rows disagree
    with bins_gated refuses in build_pool."""
    from mag_pipeline import recruit as RC
    rd = toy["rd"]
    _gate(toy, False)
    P = RC.gate_paths(os.path.join(rd, "recruit"))
    with open(P["table"], "rb") as fh:
        gated = fh.read()

    def put(data):
        with open(P["table"], "wb") as fh:
            fh.write(data)

    put(gated.replace(b"\tDECOY\t", b"\tUNCLASSIFIED\t", 1))
    with pytest.raises(RC.StaleGate, match="'stale'.*is not the gated table"):
        Fr.pool_inputs(rd)
    with pytest.raises(RC.StaleGate, match="'stale'"):
        Fr.check(rd, min_len_e1=2000, min_len_e2=5000)
    put(gated)
    rec = C.read_json(P["gate_json"])
    os.remove(P["gate_json"])
    with pytest.raises(RC.StaleGate, match="'incomplete'"):
        Fr.pool_inputs(rd)
    C.write_json(P["gate_json"], {k: v for k, v in rec.items() if k != "contig_table"})
    with pytest.raises(RC.StaleGate, match="'legacy'.*no contig_table record"):
        Fr.pool_inputs(rd)
    C.write_json(P["gate_json"], rec)
    inp = Fr.pool_inputs(rd)
    assert inp["recruit_gate"]["state"] == "applied"
    # pool inputs whose basis disagrees with the gated table (recruit/bins instead of
    # bins_gated, by hand): the GATE_REVERTED contig sits in a MAG FASTA
    bad = dict(inp, bins=[os.path.join(rd, "final", "bins"), P["bins"]])
    with pytest.raises(ValueError, match="1 GATE_REVERTED contigs are in a MAG FASTA"):
        Fr.build_pool(bad, _floors())
    with pytest.raises(RC.StaleGate, match="no applied recruit-qc gate"):
        Fr.build_pool(dict(inp, recruit_gate={"state": "absent"}), _floors())


def test_pool_refuses_a_recruited_contig_missing_from_its_gated_fasta(toy):
    """Under an applied gate every RECRUITED row must sit in its MAG's FASTA: binA accepted (c10
    RECRUITED), pool inputs whose MAG basis lacks binA's recruited FASTA (final/bins only, by
    hand) or put c10 into another MAG's FASTA are refused, instead of crediting c10 (leaving it
    out of the pool) while it sits in no MAG of its own."""
    rd = toy["rd"]
    a, b = f"{S}__binA", f"{S}__binB"
    _gate(toy, True)
    inp = Fr.pool_inputs(rd)
    assert inp["recruit_gate"]["state"] == "applied" and inp["recruit_gate"]["reverted"] == []
    Fr.build_pool(inp, _floors())                                   # the real basis passes
    bad = dict(inp, bins=[os.path.join(rd, "final", "bins")], pool_basis="final/bins")
    with pytest.raises(ValueError, match="0 GATE_REVERTED contigs are in a MAG FASTA .* and 1 "
                                         "RECRUITED contigs are not in their MAG's FASTA"):
        Fr.build_pool(bad, _floors())
    other = os.path.join(toy["tmp"], "other_bins")
    os.makedirs(other)
    seqs = toy["seqs"]
    C.write_fasta(os.path.join(other, f"{a}.fa"), [(f"{a}|c1", seqs["c1"]),
                                                  (f"{a}|c2", seqs["c2"])])
    C.write_fasta(os.path.join(other, f"{b}.fa"), [(f"{b}|c13", seqs["c13"]),
                                                  (f"{b}|c10", seqs["c10"])])
    with pytest.raises(ValueError, match="1 RECRUITED contigs are not in their MAG's FASTA"):
        Fr.build_pool(dict(inp, bins=[other], pool_basis="other_bins"), _floors())


def test_step6_status_sets_agree_with_recruit_and_cluster():
    from mag_pipeline import cluster as CL
    from mag_pipeline import recruit as RC
    assert Fr.STEP6_STATUSES == frozenset(RC.STATUSES)
    assert Fr.CREDITED == CL.CREDITED and Fr.CREDITED < Fr.STEP6_STATUSES
    assert Fr.GATE_REVERTED == RC.GATE_REVERTED
    assert Fr.GATE_REVERTED in Fr.STEP6_STATUSES and Fr.GATE_REVERTED not in Fr.CREDITED


def test_stratified_sample_even_split_redistribution_and_determinism():
    rows = ([{"fragment": f"b{i}", "band": "below"} for i in range(3)]
            + [{"fragment": f"x{i}", "band": "e1"} for i in range(50)]
            + [{"fragment": f"y{i}", "band": "e2"} for i in range(50)])
    strata = Fr.stratified_sample(rows, 30)
    assert strata == {"below": [3, 3], "e1": [50, 14], "e2": [50, 13]}
    first = {r["fragment"] for r in rows if r["sampled"]}
    Fr.stratified_sample(list(reversed(rows)), 30)
    assert {r["fragment"] for r in rows if r["sampled"]} == first
    assert Fr.stratified_sample(rows, 500) == {"below": [3, 3], "e1": [50, 50], "e2": [50, 50]}


# ------------------------------------------------------------------------------ floors
def test_floors_user_study_mixed_and_refusals(tmp_path):
    f = _floors()
    assert f["floor_source"] == "user" and (f["e1"]["min_len"], f["e2"]["min_len"]) == (2000, 5000)
    rep = _report(tmp_path, 300, 2000)
    s = Fr.resolve_floors(study_report=rep)
    assert s["floor_source"] == "panel_length_study"
    assert (s["e1"]["min_len"], s["e2"]["min_len"]) == (300, 2000)
    assert s["study_report"]["used_for"] == ["e1", "e2"] and s["study_report"]["sha256"]
    # the floors are the deciding block's L*; the literal-exclusion primary is recorded beside
    sr = s["study_report"]
    assert sr["deciding"]["e2"] == {"variant": "excl_v4", "view": "common", "l_star": 2000,
                                    "n_genomes": 920}
    assert sr["primary"]["e2"] == {"variant": "primary", "l_star": 1000, "common_l_star": 1000}
    assert sr["l_star"] == {"e1": 300, "e2": 2000}
    assert "deciding.e2.l_star = 2000 (excl_v4 exclusion, common genome set, n 920 genomes)" \
        in s["e2"]["detail"]
    assert "engines.e2.primary.l_star = 1000" in s["e2"]["detail"]
    m = Fr.resolve_floors(min_len_e1=1500, study_report=rep)
    assert m["floor_source"] == "e1:user,e2:panel_length_study"
    assert Fr.floor_tokens(m) == ("floor_source=e1:user,e2:panel_length_study; "
                                  "min_len_e1=1500; min_len_e2=2000")
    pilot = _report(tmp_path, 150, 2000, pilot=True, name="pilot.json")
    with pytest.raises(ValueError, match="pilot report"):
        Fr.resolve_floors(study_report=pilot)
    with pytest.raises(ValueError, match="pilot report"):
        Fr.resolve_floors(min_len_e1=2000, study_report=pilot)
    assert Fr.resolve_floors(2000, 5000, study_report=pilot)["floor_source"] == "user"
    with pytest.raises(ValueError, match="no L. for e2 under its deciding rule"):
        Fr.resolve_floors(study_report=_report(tmp_path, 300, None, name="none.json"))
    # a report without the deciding block is refused unless the user gives the floors, even
    # though its primary L* exists
    old = _report(tmp_path, 300, 2000, name="old.json", deciding=False)
    with pytest.raises(ValueError, match="has no 'deciding' block.*--min-len-e1"):
        Fr.resolve_floors(study_report=old)
    with pytest.raises(ValueError, match="has no 'deciding' block.*--min-len-e2"):
        Fr.resolve_floors(min_len_e1=300, study_report=old)
    u = Fr.resolve_floors(300, 2000, study_report=old)
    assert u["floor_source"] == "user" and u["study_report"]["deciding"] is None
    assert u["study_report"]["primary"]["e2"]["l_star"] == 1000
    # a deciding block that disagrees with the report's own engines table is refused
    bad = _report(tmp_path, 300, 2000, name="bad.json")
    r = C.read_json(bad)
    r["deciding"]["e2"]["l_star"] = 1000
    C.write_json(bad, r)
    with pytest.raises(ValueError, match="disagrees with engines.e2.excl_v4"):
        Fr.resolve_floors(study_report=bad)
    with pytest.raises(ValueError, match="required"):
        Fr.resolve_floors(study_report=str(tmp_path / "missing.json"))
    with pytest.raises(ValueError, match="1000"):
        Fr.resolve_floors(2000, 500, study_report=rep)
    with pytest.raises(ValueError, match="1000"):
        Fr.resolve_floors(study_report=_report(tmp_path, 300, 500, name="short.json"))
    off = Fr.resolve_floors("off", 3000, study_report=rep)
    assert off["e1"]["min_len"] is None and Fr.floor_tokens(off).endswith("min_len_e1=off; "
                                                                           "min_len_e2=3000")
    with pytest.raises(ValueError):
        Fr.resolve_floors(0, 3000)


def _edited(tmp_path, name, edit):
    """_report(300, 2000) after edit(rep), which changes rep in place (its return is ignored)."""
    p = _report(tmp_path, 300, 2000, name=name)
    rep = C.read_json(p)
    edit(rep)
    C.write_json(p, rep)
    return p


def test_floors_come_only_from_the_deciding_rule_and_a_whole_positive_l_star(tmp_path):
    """A deciding entry under another variant or view (here the literal primary's 1000 bp, the
    very floor DESIGN 8.1's decision rejected), a variant the engines table lacks, or an L* that
    is not a positive whole length never becomes a floor; the engine's user floor still works."""
    assert Fr.STUDY_DECIDING_RULE == LSR.DECIDING == {"variant": "excl_v4", "view": "common"}
    cases = {
        "primary.json": (lambda r: r["deciding"]["e2"].update(variant="primary", l_star=1000),
                         r"deciding.e2 is 'primary' exclusion.*excl_v4 exclusion, common"),
        "absent.json": (lambda r: r["deciding"]["e2"].update(variant="excl_v9", l_star=3000),
                        r"deciding.e2 is 'excl_v9'"),
        "all_view.json": (lambda r: r["deciding"]["e2"].update(view="all"),
                          r"'all' genome set"),
        "no_table.json": (lambda r: r["engines"]["e2"].pop("excl_v4"),
                          r"no engines.e2.excl_v4 \(common\) l_star to check deciding.e2"),
        "no_common.json": (lambda r: r["engines"]["e2"]["excl_v4"].pop("common"),
                           r"no engines.e2.excl_v4 \(common\) l_star"),
    }
    for name, (edit, msg) in cases.items():
        p = _edited(tmp_path, name, edit)
        with pytest.raises(ValueError, match=msg + r".*give --min-len-e2"):
            Fr.resolve_floors(study_report=p)
        f = Fr.resolve_floors(min_len_e2=2500, study_report=p)          # E1 still from the study
        assert (f["e1"]["min_len"], f["e2"]["min_len"]) == (300, 2500), name
        assert f["floor_source"] == "e1:panel_length_study,e2:user"
    for bad in (0, -5, True, 150.7, "150"):
        def edit(r, bad=bad):
            r["deciding"]["e1"]["l_star"] = bad
            r["engines"]["e1"]["excl_v4"]["common"]["l_star"] = bad
        p = _edited(tmp_path, "lstar.json", edit)
        with pytest.raises(ValueError, match=r"deciding.e1.l_star .* is not a positive whole "
                                             r"length in bp; give --min-len-e1"):
            Fr.resolve_floors(study_report=p)
        assert Fr.resolve_floors(min_len_e1=200, study_report=p)["e1"]["min_len"] == 200


def test_a_malformed_report_cannot_stop_a_run_with_both_user_floors(tmp_path):
    """With both user floors the report is only recorded (path, sha256, what parses); without
    them a malformed report is refused with the --min-len hint, never an AttributeError."""
    cases = {
        "dec_int.json": lambda r: r["deciding"].__setitem__("e1", 150),
        "eng_list.json": lambda r: r["engines"].__setitem__("e2", [1, 2]),
        "engines_list.json": lambda r: r.__setitem__("engines", [1]),
        "meta_list.json": lambda r: r.__setitem__("meta", [1]),
        "dec_list.json": lambda r: r.__setitem__("deciding", [1]),
    }
    paths = {name: _edited(tmp_path, name, edit) for name, edit in cases.items()}
    paths["top_list.json"] = str(tmp_path / "top_list.json")
    C.write_json(paths["top_list.json"], [C.read_json(_report(tmp_path, 300, 2000))])
    for name, p in paths.items():
        f = Fr.resolve_floors(300, 2000, study_report=p)
        assert f["floor_source"] == "user" and f["study_report"]["sha256"], name
        assert f["study_report"]["used_for"] == []
        with pytest.raises(ValueError, match="--min-len-e"):
            Fr.resolve_floors(study_report=p)
    sr = Fr.resolve_floors(300, 2000, study_report=str(tmp_path / "dec_int.json"))["study_report"]
    assert sr["deciding"]["e1"] is None and sr["deciding"]["e2"]["l_star"] == 2000
    assert sr["l_star"] == {"e1": None, "e2": 2000}
    sr = Fr.resolve_floors(300, 2000, study_report=str(tmp_path / "eng_list.json"))["study_report"]
    assert sr["primary"]["e2"] == {"variant": "primary", "l_star": None, "common_l_star": None}
    assert sr["primary"]["e1"]["l_star"] == 150
    with pytest.raises(ValueError, match=r"not a JSON object\); give --min-len-e1"):
        Fr.resolve_floors(study_report=str(tmp_path / "top_list.json"))
    with pytest.raises(ValueError, match=r"meta block is not a JSON object.*give --min-len-e1"):
        Fr.resolve_floors(study_report=str(tmp_path / "meta_list.json"))
    with pytest.raises(ValueError, match=r"no 'deciding' block.*give --min-len-e1"):
        Fr.resolve_floors(study_report=str(tmp_path / "dec_list.json"))
    garbled = tmp_path / "garbled.json"
    garbled.write_text('{"meta": {"pilot": fal')
    f = Fr.resolve_floors(300, "off", study_report=str(garbled))
    assert f["floor_source"] == "user" and f["study_report"]["sha256"]
    with pytest.raises(ValueError, match=r"does not parse as JSON.*give --min-len-e2"):
        Fr.resolve_floors(min_len_e1=300, study_report=str(garbled))


def test_the_real_pilot_length_study_report_is_never_a_floor_source():
    p = os.path.join(C.PKG, "validation", "length_study", "work", "pilot", "report.json")
    if not os.path.isfile(p):
        pytest.skip("no length-study pilot report")
    with pytest.raises(ValueError, match="pilot report"):
        Fr.resolve_floors(study_report=p)


def test_the_real_full_study_sets_the_deciding_floors_not_the_primary_ones():
    """The full study (2026-12-03): deciding (excl_v4, common set) E1 150, E2 2000; the
    literal-exclusion primary E2 L* is 1000 (excl_v4 n = 8 there, not estimable)."""
    if not os.path.isfile(Fr.STUDY_REPORT):
        pytest.skip("no full length-study report")
    f = Fr.resolve_floors()
    assert (f["e1"]["min_len"], f["e2"]["min_len"]) == (150, 2000)
    assert f["floor_source"] == "panel_length_study"
    sr = f["study_report"]
    assert {e: (d["variant"], d["view"]) for e, d in sr["deciding"].items()} == {
        "e1": ("excl_v4", "common"), "e2": ("excl_v4", "common")}
    assert sr["primary"]["e2"]["l_star"] == 1000 and sr["primary"]["e1"]["l_star"] == 150
    assert "primary.l_star = 1000" in f["e2"]["detail"]


def test_band_thresholds_at_the_boundaries():
    f = _floors(2000, 5000)
    assert [Fr.band_of(L, f) for L in (1999, 2000, 4999, 5000, 10**6)] == [
        "below", "e1", "e1", "e2", "e2"]
    e2only = Fr.resolve_floors("off", 5000)
    assert [Fr.band_of(L, e2only) for L in (4999, 5000)] == ["below", "e2"]
    e1only = Fr.resolve_floors(2000, "off")
    assert [Fr.band_of(L, e1only) for L in (1999, 2000, 10**6)] == ["below", "e1", "e1"]
    inverted = Fr.resolve_floors(5000, 2000)          # E2 floor below E1's: no E1 band
    assert [Fr.band_of(L, inverted) for L in (1999, 2000, 6000)] == ["below", "e2", "e2"]


# ------------------------------------------------------------------------------- reads
def test_reads_gate_short_reads_long_reads_and_skip(toy, tmp_path):
    run = C.read_json(os.path.join(toy["rd"], "run.json"))
    g = Fr.reads_gate(run, _floors())
    assert g["considered"] is False and g["max_fragment_len"] == 302
    assert g["status"] == "too_short" and g["lowest_floor"] == 2000
    assert "302 bp" in g["reason"] and "< the lowest floor 2000" in g["reason"]
    # an E1 floor at the length-study pilot's L* (150 bp): 2x151 bp pairs could reach it, and
    # routing reads is not implemented -> refused unless --skip-reads, recorded apart from
    # 'too_short'
    with pytest.raises(NotImplementedError, match="302 bp >= the lowest floor 150"):
        Fr.reads_gate(run, _floors(150, 2000))
    # the refusal and the recorded reason cite the dated decision (DESIGN.md 8.3)
    with pytest.raises(NotImplementedError,
                       match=r"DESIGN.md 8.3, decisions 2026-12-03 CST: reads stay out of step "
                             r"7.*engine.*read arm.*fallen away.*not implemented.*the user's "
                             r"call"):
        Fr.reads_gate(run, _floors(150, 2000))
    g2 = Fr.reads_gate(run, _floors(150, 2000), skip_reads=True)
    assert g2["status"] == "eligible_skipped" and g2["considered"] is False
    assert "not implemented" in g2["reason"] and "step 8 unrouted" in g2["reason"]
    assert Fr.READS_DECISION in g2["reason"] and "non-inferior to V4" in g2["reason"]
    assert Fr.READS_DECISION not in g["reason"]          # too short: the decision is moot
    rng = random.Random(1)
    lr = str(tmp_path / "ont.fq.gz")
    _fastq_gz(lr, 3, 6000, rng)
    long_run = {"inputs": {"reads1": lr, "read_platform": "ont"}}
    with pytest.raises(NotImplementedError):
        Fr.reads_gate(long_run, _floors())
    g3 = Fr.reads_gate(long_run, _floors(), skip_reads=True)
    assert g3["status"] == "eligible_skipped" and "--skip-reads" in g3["reason"]
    g4 = Fr.reads_gate(run, Fr.resolve_floors("off", "off"))
    assert g4["status"] == "no_floor" and "both engines off" in g4["reason"]
    assert Fr.reads_gate({"inputs": {}}, _floors())["status"] == "no_reads"
    assert {g["status"], g2["status"], g4["status"]} <= set(Fr.READS_STATUS)


def test_check_is_a_write_free_preflight(toy):
    rd = toy["rd"]
    c = Fr.check(rd, min_len_e1=2000, min_len_e2=5000)
    assert c["floor_source"] == "user" and c["floors"] == {"e1": 2000, "e2": 5000}
    assert c["reads"]["status"] == "too_short" and c["step6_present"] is True
    assert c["pool_basis"] == "final/bins+recruit/bins"
    with pytest.raises(NotImplementedError):
        Fr.check(rd, min_len_e1=150, min_len_e2=2000)
    assert Fr.check(rd, min_len_e1=150, min_len_e2=2000,
                    skip_reads=True)["reads"]["status"] == "eligible_skipped"
    with pytest.raises(ValueError, match="no length-study report"):
        Fr.check(rd, study_report="/nonexistent/report.json")
    assert not os.path.exists(Fr.paths(rd)["dir"])           # nothing written


def test_identity_conflict_contigs_stay_in_their_final_mag_across_steps_6_to_8(toy):
    """recruit.py builds step 6's pool from every final MAG (IDENTITY_CONFLICT ones included);
    cluster.py pools step-6 rows plus routing.tsv rows. With the final/bins+recruit/bins basis
    an IDENTITY_CONFLICT contig (c13) is in no pool of steps 6-8: counted once, in its final
    MAG. recruit/bins alone (the literal rule) would route it in step 7 without a step-6 row and
    cluster.py would then pool it again as a step-7-only row."""
    from mag_pipeline import cluster as CL
    from mag_pipeline import recruit as RC
    rd = toy["rd"]
    final_orig = {C.split_contig_name(n)[1]
                  for recs in RC.mag_contigs(os.path.join(rd, "final", "bins")).values()
                  for n, _ in recs}
    step6_pool = {C.split_contig_name(n)[1] for n, _ in RC.unbinned_pool(toy["asm"], final_orig, S)}
    assert "c13" not in step6_pool and set(STEP6) <= step6_pool
    ca = C.read_tsv(os.path.join(rd, "recruit", "contig_assignments.tsv"))

    def step8(rows):
        routing = [{"fragment": r["fragment"], "length": r["length"], "route": "pool",
                    "genome_key": ""} for r in rows]
        names, _, info = CL.pool_contigs(ca, routing)
        return {C.split_contig_name(n)[1] for n in names}, info["routing"]["n_step7_only_pooled"]

    inp = Fr.pool_inputs(rd)
    rows, _, info = Fr.build_pool(inp, _floors())
    assert "c13" not in {r["original_contig"] for r in rows} and info["n_pool_not_in_step6"] == 0
    pooled8, only7 = step8(rows)
    assert "c13" not in pooled8 and only7 == 0
    literal = dict(inp, bins=[os.path.join(rd, "recruit", "bins")], pool_basis="recruit/bins")
    rows_l, _, info_l = Fr.build_pool(literal, _floors())
    assert "c13" in {r["original_contig"] for r in rows_l} and info_l["n_pool_not_in_step6"] == 1
    pooled8_l, only7_l = step8(rows_l)
    assert "c13" in pooled8_l and only7_l == 1


# ------------------------------------------------------------------------ genome keys
def test_genome_key_sorted_shared_hashed_and_validated():
    assert Fr.genome_key(S, ["200.1", "100.1", "100.1"]) == f"{S}__frag.100.1_200.1"
    many = [f"{i}.1" for i in range(1000, 1040)]
    k = Fr.genome_key(S, many)
    assert len(k) <= Fr.KEY_MAX and k.startswith(f"{S}__frag.n40_")
    assert k == Fr.genome_key(S, list(reversed(many)))
    with pytest.raises(ValueError):
        Fr.genome_key(S, ["GCA_000000100.1"])
    with pytest.raises(ValueError):
        Fr.genome_key(S, [])


def _sel(f, gids, ident, L=3000, tier="species", engine="e1"):
    return {"engine": engine, "length": L, "best_identity": ident, "tier": tier,
            "n_selected": len(gids), "selected": list(gids), "flags": [],
            "consensus_family": "F1",
            "selected_full": [{"genome_id": g, "identity": ident, "equivalent_genomes":
                               [{"genome_id": f"eq{f}", "identity": ident}]} for g in gids]}


def test_group_by_key_and_canonical_record():
    sel = {"a": _sel("a", ["200.1", "100.1"], 0.97, L=4000),
           "b": _sel("b", ["100.1", "200.1"], 0.99, L=3000, tier="genus"),
           "c": _sel("c", ["100.1"], 0.99),
           "d": dict(_sel("d", [], 0.0), n_selected=0)}
    groups = Fr.group_by_key(sel, S)
    assert groups == {f"{S}__frag.100.1_200.1": ["a", "b"], f"{S}__frag.100.1": ["c"]}
    rec = Fr.canonical_record(groups[f"{S}__frag.100.1_200.1"], sel)
    assert [s["genome_id"] for s in rec["selected"]] == ["100.1", "200.1"]
    assert rec["representative"] == "b" and rec["tier"] == "genus" and rec["n_selected"] == 2
    assert [e["genome_id"] for e in rec["selected"][0]["equivalent_genomes"]] == ["eqa", "eqb"]


# ------------------------------------------------------------------------ selection
def _write_paf(path, frags, plan):
    lines = []
    for f, L in sorted(frags.items()):
        for gid, ident, aln in plan.get(f.split("|", 1)[1], []):
            m = int(round(ident * aln))
            lines.append(f"{f}\t{L}\t0\t{aln}\t+\t{gid}|ctg\t100000\t0\t{aln}\t{m}\t{aln}\t60\t"
                         f"tp:A:P\tAS:i:{2 * m - aln}\n")
    with gzip.open(path, "wt") as fh:
        fh.writelines(lines)


def _write_skani(path, frags, plan):
    with gzip.open(path, "wt") as fh:
        fh.write(SKANI_HEADER)
        for f in sorted(frags):
            for acc, ani, afq in plan.get(f.split("|", 1)[1], []):
                fh.write(f"/db/{acc}_genomic.fna.gz\tq.fa\t{ani}\t5.0\t{afq}\tref\t{f}\n")


def test_select_e1_from_a_stored_paf(tmp_path):
    frags = {f"{UB}|c5": 2500, f"{UB}|c9": 4999, f"{UB}|c4": 1500}
    paf = str(tmp_path / "e1.paf.gz")
    _write_paf(paf, frags, E1_HITS)
    out = Fr.select_e1(paf, frags, Fr.settings_knobs(), lineage_fn=NCBI.get)
    assert out[f"{UB}|c5"]["selected"] == ["100.1"] and out[f"{UB}|c5"]["code"] == "resolved"
    assert out[f"{UB}|c5"]["tier"] == "species"
    assert out[f"{UB}|c4"]["code"] == "no_hit" and out[f"{UB}|c4"]["n_selected"] == 0
    with pytest.raises(ValueError, match="length"):
        Fr.select_e1(paf, {**frags, f"{UB}|c9": 5000}, Fr.settings_knobs(), lineage_fn=NCBI.get)
    with pytest.raises(ValueError, match="not E1 fragments"):
        Fr.select_e1(paf, {f"{UB}|c4": 1500}, Fr.settings_knobs(), lineage_fn=NCBI.get)


def test_outcome_codes_follow_the_selection_verdict(tmp_path):
    """With tie_on 'score' the selection judges the best-scoring covering hit: here 100.1
    covers all of x1 at 0.79 (AS 1160) and 200.1 covers 55% at 0.99 (AS 1078), so the tie set is
    100.1 alone and the selection abstains below family. That is low_identity (it was labelled
    'abstain' when the code compared the record's best covering identity, 0.99)."""
    frags = {f"{UB}|x1": 2000, f"{UB}|x2": 3000, f"{UB}|x3": 2000, f"{UB}|x4": 2000}
    plan = {"x1": [("100.1", 0.79, 2000), ("200.1", 0.99, 1100)],
            "x2": [("100.1", 0.99, 1499)],                   # coverage 0.4997 < 0.5
            "x3": [("100.1", 0.70, 2000)],                   # every covering hit < 0.80
            "x4": [("100.1", 0.79, 2000), ("200.1", 0.99, 2000)]}   # 0.99 is the best score
    paf = str(tmp_path / "e1.paf.gz")
    _write_paf(paf, frags, plan)
    kn = Fr.settings_knobs()
    out = Fr.select_e1(paf, frags, kn, lineage_fn=NCBI.get)
    x1 = out[f"{UB}|x1"]
    assert x1["flags"] == ["abstain_below_family"] and x1["n_selected"] == 0
    assert x1["code"] == "low_identity"
    assert x1["detail"] == ("identity 0.7900 of the best-scoring covering hit(s) < t_family 0.8; "
                            "best covering identity 0.9900 at a lower score")
    assert (x1["best_identity"], x1["judged_identity"]) == (0.99, 0.79)
    x2 = out[f"{UB}|x2"]
    assert x2["code"] == "low_coverage" and x2["judged_identity"] is None
    assert x2["detail"] == "no hit covers >= 0.5 of the fragment (best 0.4997)"
    x3 = out[f"{UB}|x3"]
    assert x3["code"] == "low_identity" and x3["detail"] == (
        "identity 0.7000 of the best-scoring covering hit(s) < t_family 0.8")
    assert out[f"{UB}|x4"]["code"] == "resolved" and out[f"{UB}|x4"]["selected"] == ["200.1"]
    # a family floor above t_family abstains through the reliability gate: low_identity too
    hi = Fr.settings_knobs({"family_floor": 0.995})
    x4 = Fr.select_e1(paf, frags, hi, lineage_fn=NCBI.get)[f"{UB}|x4"]
    assert x4["flags"][-1] == "abstain_reliability" and x4["code"] == "low_identity"
    assert x4["detail"].startswith("identity 0.9900 of the best-scoring covering hit(s) < "
                                   "family_floor 0.995")
    # the identity tie rule judges the record's best covering identity: x1 resolves to 200.1
    idr = Fr.select_e1(paf, frags, Fr.settings_knobs({"tie_on": "identity"}),
                       lineage_fn=NCBI.get)
    assert idr[f"{UB}|x1"]["code"] == "resolved" and idr[f"{UB}|x1"]["selected"] == ["200.1"]
    assert idr[f"{UB}|x3"]["detail"] == "identity 0.7000 of the best covering hit < t_family 0.8"
    assert {o["code"] for o in (*out.values(), *idr.values())} <= set(Fr.OUTCOME_CODES)


def test_select_e2_translates_gtdb_hits_and_flags_unmapped_best_hits(tmp_path, monkeypatch):
    monkeypatch.setattr(R, "gtdb_lineage", lambda acc: dict(GTDB.get(acc, {})))
    frags = {f"{UB}|e2a": 6000, f"{UB}|e2b": 6000, f"{UB}|e2c": 6000, f"{UB}|e2d": 6000,
             f"{UB}|e2e": 8000, f"{UB}|e2f": 6000}
    plan = {"e2a": [("GCA_000000100.1", 99.0, 90.0), ("GCA_000000999.1", 99.8, 95.0)],
            "e2b": [("GCA_000000999.1", 98.0, 90.0)],
            "e2d": [("GCA_000000100.1", 99.0, 30.0)],
            "e2e": [("GCA_000000300.1", 97.0, 80.0), ("GCA_000000400.1", 97.0, 80.0)],
            # the unmapped best is exactly TIE_BAND (0.005) above the kept best: a tie, as in
            # refs.translate_record (0.995 - 0.99 is 0.0050000000000000044 in floating point)
            "e2f": [("GCA_000000100.1", 99.0, 90.0), ("GCA_000000999.1", 99.5, 95.0)]}
    tsv = str(tmp_path / "e2.tsv.gz")
    _write_skani(tsv, frags, plan)
    out = Fr.select_e2(tsv, frags, Fr.settings_knobs(), amap=ACC_MAP)
    a = out[f"{UB}|e2a"]
    assert a["selected"] == ["100.1"] and a["best_hit_unmapped"] is True
    assert a["n_unmapped"] == 1 and a["unmapped"][0]["gtdb_accession"] == "GCA_000000999.1"
    assert a["unmapped"][0]["match_type"] == "not_in_map"
    assert a["lineage_system"] == "gtdb_r226"
    f = out[f"{UB}|e2f"]
    assert f["selected"] == ["100.1"] and f["n_unmapped"] == 1
    assert f["best_hit_unmapped"] is False
    assert out[f"{UB}|e2b"]["code"] == "hits_unmapped"
    assert out[f"{UB}|e2c"]["code"] == "no_hit"
    assert out[f"{UB}|e2d"]["code"] == "low_coverage"
    e = out[f"{UB}|e2e"]                  # one GTDB species: one representative, one equivalent
    assert e["n_selected"] == 1 and len(e["selected_full"][0]["equivalent_genomes"]) == 1


def test_the_e2_tie_band_is_refs_tie_band():
    """Step 7's best_hit_unmapped band is step 1's: fragments.TIE_BAND is refs.TIE_BAND (the
    same object, not an equal copy), 0.005 (DESIGN.md 3.2). fragments binds the name when it
    is imported, so select_e2 does not follow a later monkeypatch of refs.TIE_BAND; the band
    itself is exercised by the e2f case above (a gap of exactly 0.005 is a tie)."""
    assert Fr.TIE_BAND is R.TIE_BAND
    assert Fr.TIE_BAND == R.TIE_BAND == 0.005


def test_translate_skani_reads_match_type_and_falls_back_to_reason(monkeypatch):
    """An unmapped accession's match_type is refs' 'match_type'; an entry with only 'reason'
    (the key's former name, which refs may still write as an alias) is read through the
    fallback, and match_type wins when both are present. The entries are canned, so the result
    does not depend on whether refs still writes the alias."""
    canned = [{"gtdb_accession": "GCA_000000001.1", "identity": 0.99, "match_type": "not_in_map"},
              {"gtdb_accession": "GCA_000000002.1", "identity": 0.98, "reason": "deprecated_only"},
              {"gtdb_accession": "GCA_000000003.1", "identity": 0.97,
               "match_type": "length_rejected", "reason": "stale"}]
    monkeypatch.setattr(R, "translate_record",
                        lambda rec, amap, **kw: {"top20": [], "unmapped_hits": canned})
    raw = {u["gtdb_accession"]: {"aligned_len": 5000, "identity": u["identity"], "score": 1.0,
                                 "af_query": 90.0} for u in canned}
    gh, info = Fr.translate_skani(raw, {})
    assert gh == {} and (info["n_accessions"], info["n_mapped"]) == (3, 0)
    assert info["unmapped"] == [
        {"gtdb_accession": "GCA_000000001.1", "identity": 0.99, "match_type": "not_in_map"},
        {"gtdb_accession": "GCA_000000002.1", "identity": 0.98, "match_type": "deprecated_only"},
        {"gtdb_accession": "GCA_000000003.1", "identity": 0.97, "match_type": "length_rejected"}]


# ------------------------------------------------------------------------ the full run
@pytest.fixture
def fakes(monkeypatch, tmp_path):
    # e1_plan: the E1 hits the fake minimap2 writes; unloadable: source genomes the fake builder
    # cannot load (a key whose every reference is unloadable fails, as build_for_asv's 'no
    # source genome could be built'; one with some loadable is 'built' from those, as
    # build_for_asv does); during_map: called while the fake minimap2 runs
    calls = {"map": 0, "skani": 0, "build": [], "e1_plan": E1_HITS, "unloadable": {"200.1"},
             "during_map": None}
    cache = tmp_path / "genome_cache"            # never the pipeline's real genome cache
    cache.mkdir()
    monkeypatch.setattr(C, "GENOME_CACHE", str(cache))

    def fake_map(q, out, *, preset, threads, split_index="4G", gids=None,
                 targets_listing=None, **kw):
        # refdb.map's contract: the targets, their digest and listing come from one manifest
        # scan taken before mapping
        calls["map"] += 1
        assert preset == "map-ont" and split_index == "4G"
        # E1 maps at -N 1000 since 2026-12-10 and -p 0.2 since 2026-12-11 (fragments.E1_MM_EXTRA), not refdb's
        # map-ont default (-N 50 -p 0.5)
        assert tuple(kw.get("extra") or ()) == Fr.E1_MM_EXTRA == ("-c", "-N", "1000", "-p", "0.2")
        rows = RD.target_rows(gids)
        digest = RD.targets_digest(rows)
        if targets_listing:
            RD.write_target_listing(targets_listing, rows)
        if calls["during_map"]:
            calls["during_map"]()
        _write_paf(out, C.fasta_lengths(q), calls["e1_plan"])
        return {"cmd": ["minimap2"], "paf_lines": 4, "peak_child_rss_gb": 0.1,
                "refdb": {"manifest_stamp_sha256": "stamp1", "n_targets": len(rows),
                          "targets_digest": digest}}

    def fake_skani(q, out, *, db, threads, min_af):
        calls["skani"] += 1
        _write_skani(out, C.fasta_lengths(q), E2_ROWS)
        return {"cmd": ["skani"], "rows": 3}

    def builder(selection, synth_dir, keys):
        (key,) = keys
        rec = selection[key]
        want = [s["genome_id"] for s in rec["selected"]]
        calls["build"].append((key, want))
        ok = [g for g in want if g not in calls["unloadable"]]
        if not ok:
            raise RuntimeError("no source genome could be built")
        os.makedirs(os.path.join(synth_dir, "provenance"), exist_ok=True)
        for rel in (f"{key}.json", f"provenance/{key}.json"):
            with open(os.path.join(synth_dir, rel), "w") as fh:
                json.dump({"id": key, "genomes": ok}, fh)
        return ({key: {"status": "built", "tier": rec["tier"], "genome_file": f"{key}.json",
                       "provenance_file": f"provenance/{key}.json", "n_genomes": len(ok),
                       "genomes": ok, "failed": [{"genome_id": g, "error": "fetch failed"}
                                                 for g in want if g not in ok]}},
                {g: "digest" for g in ok}, set())

    monkeypatch.setattr(RD, "map", fake_map)
    refdb_rows = [{"gid": "100.1", "bp": 10**6, "path": "/x/100.1.fna", "size": 1, "mtime_ns": 1},
                  {"gid": "200.1", "bp": 10**6, "path": "/x/200.1.fna", "size": 1, "mtime_ns": 1}]
    monkeypatch.setattr(RD, "manifest", lambda rebuild=False: refdb_rows)
    monkeypatch.setattr(RD, "manifest_info", lambda: {"stamp_sha256": "stamp1",
                                                      "total_bp": 41.5e9})
    monkeypatch.setattr(RD, "describe", lambda: {"n_genomes": 2})
    monkeypatch.setattr(RD, "ensure_lineages", lambda gids, resolver=None: 0)
    monkeypatch.setattr(RD, "lineage", lambda g: dict(NCBI.get(g, {})))
    monkeypatch.setattr(F, "search_skani", fake_skani)
    monkeypatch.setattr(R, "acc_map", lambda: ACC_MAP)
    monkeypatch.setattr(R, "gtdb_lineage", lambda acc: dict(GTDB.get(acc, {})))
    monkeypatch.setattr(C, "code_provenance", lambda extra=(): {"stub": True})
    return {"calls": calls, "builder": builder, "refdb_rows": refdb_rows}


def _reconcile(summ, P):
    """routing.tsv reasons and summary.json counts agree: every outcome '<e>:<code>' equals
    the reason count '<e>_<code>', except resolved = resolved + build_failed + build_partial;
    selection.json carries the same codes."""
    rows = C.read_tsv(P["routing"])
    reasons = collections.Counter(r["reason"].split(":", 1)[0] for r in rows)
    assert dict(reasons) == summ["routing"]["reasons"]
    out = summ["routing"]["outcomes"]
    for e in ("e1", "e2"):
        for code in Fr.OUTCOME_CODES:
            n = reasons[f"{e}_{code}"]
            if code == "resolved":
                n += reasons[f"{e}_build_failed"] + reasons[f"{e}_build_partial"]
            assert out.get(f"{e}:{code}", 0) == n, (e, code)
    assert sum(out.values()) + reasons["below_floor"] == len(rows) == summ["routing"]["n"]
    sel = {f: v for f, v in C.read_json(P["selection"]).items() if f != "_meta"}
    assert collections.Counter(f"{s['engine']}:{s['code']}" for s in sel.values()) == out
    by_res = collections.Counter(r["resolved"] for r in rows if r["engine"])
    assert by_res["1"] == sum(v for k, v in out.items() if k.endswith(":resolved"))


def test_run_routes_builds_shares_keys_and_labels_floors(toy, fakes):
    rd = toy["rd"]
    kw = dict(min_len_e1=2000, min_len_e2=5000, mem_guard=False, builder=fakes["builder"])
    summ = Fr.run(rd, **kw)
    P = Fr.paths(rd)
    with open(P["routing"]) as fh:
        assert fh.readline().rstrip("\n").split("\t") == list(Fr.ROUTING_COLUMNS)
    rows = {r["fragment"].split("|", 1)[1]: r for r in C.read_tsv(P["routing"])}
    assert sorted(rows) == ["c12", "c4", "c5", "c6", "c7", "c8", "c9"]
    tok = "floor_source=user; min_len_e1=2000; min_len_e2=5000"
    assert all(r["reason"].endswith(tok) for r in rows.values())
    key = f"{S}__frag.100.1"
    for c in ("c5", "c9", "c6"):                        # E1 and E2 fragments share a genome
        assert (rows[c]["route"], rows[c]["genome_key"], rows[c]["resolved"]) == (
            "own_genome", key, "1")
    assert rows["c5"]["engine"] == "e1" and rows["c6"]["engine"] == "e2"
    assert "best covering GTDB hit has no BV-BRC id" in rows["c6"]["reason"]
    assert rows["c7"]["route"] == "pool" and rows["c7"]["genome_key"] == ""
    assert rows["c7"]["reason"].startswith(f"e1_build_failed: {S}__frag.200.1")
    assert rows["c8"]["route"] == "pool" and rows["c8"]["reason"].startswith("e2_hits_unmapped")
    for c in ("c4", "c12"):
        assert (rows[c]["route"], rows[c]["engine"], rows[c]["resolved"]) == ("pool", "", "0")
        assert rows[c]["reason"].startswith("below_floor")
    assert summ["floor_source"] == "user" and summ["floors"]["e1"]["min_len"] == 2000
    assert summ["routing"]["by_route"] == {"own_genome": 3, "pool": 4}
    assert summ["routing"]["reasons"] == {"below_floor": 2, "e1_build_failed": 1,
                                          "e1_resolved": 2, "e2_hits_unmapped": 1,
                                          "e2_resolved": 1}
    assert summ["routing"]["outcomes"] == {"e1:resolved": 3, "e2:hits_unmapped": 1,
                                           "e2:resolved": 1}
    _reconcile(summ, P)
    assert summ["genomes"]["n_keys"] == 2 and summ["genomes"]["built"] == 1
    assert summ["genomes"]["failed"] == [f"{S}__frag.200.1"]
    assert summ["reads"]["considered"] is False and summ["stages_run_now"] == [
        "pool", "e1", "e2", "build"]
    man = C.read_json(P["manifest"])
    assert man["_meta"]["floor_source"] == "user" and man["_meta"]["floors"]["e2"]["min_len"] == 5000
    assert man[key]["members"] == [f"{UB}|c5", f"{UB}|c6", f"{UB}|c9"]
    assert man[key]["floor_source"] == "user" and man[key]["floors"] == {"e1": 2000, "e2": 5000}
    assert man[key]["engines"] == {"e1": 2, "e2": 1} and man[key]["own_refs"] == ["100.1"]
    assert man[key]["status"] == "built" and man[key]["missing_refs"] == []
    assert man[key]["selected_refs"] == ["100.1"] and man[key]["genome_path"].endswith(
        f"{key}.json")
    assert man[f"{S}__frag.200.1"]["own_refs"] == [] and "genome_path" not in man[
        f"{S}__frag.200.1"]
    assert fakes["calls"]["map"] == 1 and fakes["calls"]["skani"] == 1
    assert sorted(C.fasta_lengths(P["pool_fa"])) == sorted(r["fragment"] for r in rows.values())
    failed_warning = [w for w in summ["warnings"] if "failed to build" in w]
    assert len(summ["warnings"]) == 1 and failed_warning and f"{S}__frag.200.1" in \
        failed_warning[0]
    assert summ["genomes"]["partial"] == [] and summ["genomes"]["quarantined"] == []
    # every key was stamped into progress.json and the per-key log folded in
    prog = C.read_json(P["progress"])
    assert sorted(prog["entries"]) == [key, f"{S}__frag.200.1"]
    assert not os.path.exists(P["progress_log"])
    assert set(prog["entries"][key]["files"]) == {"genome", "provenance"}

    # resume: no search again, same routing bytes (the failed key is retried and fails again)
    before = open(P["routing"], "rb").read()
    summ2 = Fr.run(rd, **kw)
    assert open(P["routing"], "rb").read() == before
    assert fakes["calls"]["map"] == 1 and fakes["calls"]["skani"] == 1
    assert summ2["stages_run_now"] == ["build"] and summ2["warnings"] == summ["warnings"]
    # REFDB grew after E1: resumed, but flagged
    fakes["refdb_rows"].append({"gid": "300.1", "bp": 1, "path": "/x/300.1.fna", "size": 1,
                                "mtime_ns": 1})
    assert "E1 targets changed" in Fr.run(rd, **kw)["warnings"][0]
    fakes["refdb_rows"].pop()
    assert [k for k, _ in fakes["calls"]["build"]].count(key) == 1

    # other floors: refused until the pool stage is redone
    with pytest.raises(Fr.StaleStage, match="pool"):
        Fr.run(rd, **{**kw, "min_len_e1": 2500})
    # other knobs: the hits stay valid, the genomes do not
    with pytest.raises(Fr.StaleStage, match="build"):
        Fr.run(rd, **{**kw, "knobs": {"cov_min": 0.6}})
    s3 = Fr.run(rd, **{**kw, "knobs": {"cov_min": 0.6}, "redo_from": "build"})
    assert s3["knob_overrides"] == {"cov_min": 0.6} and fakes["calls"]["map"] == 1
    s4 = Fr.run(rd, **{**kw, "min_len_e1": 2500, "redo_all": True})
    assert s4["floors"]["e1"]["min_len"] == 2500 and fakes["calls"]["map"] == 2
    rows4 = {r["fragment"].split("|", 1)[1]: r for r in C.read_tsv(P["routing"])}
    assert rows4["c7"]["reason"].startswith("below_floor")


def test_run_with_a_max_fragments_sample_and_until(toy, fakes):
    rd = toy["rd"]
    assert Fr.run(rd, min_len_e1=2000, min_len_e2=5000, max_fragments=3, mem_guard=False,
                  until="pool") is None
    pool = C.read_json(Fr.paths(rd)["pool_json"])
    assert pool["strata"] == {"below": [2, 1], "e1": [3, 1], "e2": [2, 1]}
    assert pool["n_sampled"] == 3 and fakes["calls"]["map"] == 0
    s = Fr.run(rd, min_len_e1=2000, min_len_e2=5000, max_fragments=3, mem_guard=False,
               builder=fakes["builder"])
    assert s["pilot"] is True and s["routing"]["n"] == 3


def test_run_with_reads_eligible_needs_skip_reads_and_records_it(toy, fakes):
    rd = toy["rd"]
    kw = dict(min_len_e1=150, min_len_e2=2000, mem_guard=False, builder=fakes["builder"])
    with pytest.raises(NotImplementedError):
        Fr.run(rd, **kw)
    assert fakes["calls"]["map"] == 0 and fakes["calls"]["skani"] == 0
    s = Fr.run(rd, skip_reads=True, **kw)
    assert s["reads"]["status"] == "eligible_skipped" and s["reads"]["lowest_floor"] == 150
    w = [x for x in s["warnings"] if "routing reads is not" in x.replace("\n", " ")]
    assert len(w) == 1 and Fr.READS_DECISION in w[0]           # the decision, verbatim
    assert s["pool"]["pool_bands"] == {"e1": 2, "e2": 5}


def test_a_pool_built_before_the_gate_refuses_and_is_rebuilt(toy, fakes):
    """Without a gate the pool key keeps its composition (assembly, bins and step-6 stamps,
    floors, sample size). recruit-qc's gate applied afterwards changes the MAG basis and the
    table's sha256, so the stored pool refuses (StaleStage naming both bases) until it is built
    again with --redo-from pool, now holding the GATE_REVERTED contig."""
    from mag_pipeline import recruit as RC
    rd = toy["rd"]
    P = Fr.paths(rd)
    _gateable(toy)
    kw = dict(min_len_e1=2000, min_len_e2=5000, mem_guard=False, until="pool")
    assert Fr.run(rd, **kw) is None
    pool = C.read_json(P["pool_json"])
    assert pool["pool_basis"] == "final/bins+recruit/bins"
    assert pool["recruit_gate"] == {"state": "absent", "note": Fr.GATE_ABSENT}
    inp = Fr.pool_inputs(rd)
    assert pool["key"] == Fr._key({"v": Fr.VERSION, "assembly": inp["assembly_stamp"],
                                   "bins": inp["bins_stamp"], "step6": inp["step6_stamp"],
                                   "min_contig": Fr.MIN_CONTIG,
                                   "floors": {"e1": 2000, "e2": 5000}, "max_fragments": None})
    assert "c10" not in {r["original_contig"] for r in C.read_tsv(P["pool_tsv"])}
    _gate(toy, False)
    with pytest.raises(Fr.StaleStage, match="redo-from pool") as ei:
        Fr.run(rd, **kw)
    msg = str(ei.value)
    assert "built from final/bins+recruit/bins" in msg and "now final/bins+recruit/bins_gated" in msg
    assert Fr.run(rd, redo_from="pool", **kw) is None
    pool = C.read_json(P["pool_json"])
    assert pool["pool_basis"] == "final/bins+recruit/bins_gated"
    assert pool["recruit_gate"]["reverted"] == [f"{S}__binA"]
    assert pool["inputs"]["step6_stamp"]["sha256"] == RC.gate_state(
        os.path.join(rd, "recruit"))["table_sha256"]
    prow = {r["original_contig"]: r for r in C.read_tsv(P["pool_tsv"])}
    assert prow["c10"]["step6_status"] == "GATE_REVERTED"
    assert Fr.run(rd, **kw) is None                       # resumes: same gate, same key


def test_launcher_script(toy, fakes, tmp_path):
    Fr.run(toy["rd"], min_len_e1=2000, min_len_e2=5000, mem_guard=False, until="pool")
    script, ests = Fr.launcher(toy["rd"], str(tmp_path / "launch.sh"), threads=16,
                               min_len_e1=2000, min_len_e2=5000)
    text = open(script).read()
    assert list(ests) == ["as launched"]
    est = ests["as launched"]
    assert "systemd-run --user" in text and "-p LimitNOFILE=1048576" in text
    assert "--nice=10" in text and "MemoryMax=44G" in text and "MemAvailable" in text
    # at MemoryMax the unit is stopped, never pushed into FM's swap
    assert "-p MemoryMax=44G -p MemorySwapMax=0" in text
    assert "--min-len-e1 2000 --min-len-e2 5000" in text and "ALLOW_NO_STEP6" in text
    assert "--skip-reads" not in text and "reads gate: too_short" in text
    pre = [x for x in text.splitlines() if x.endswith("--check || { echo \"pre-flight failed "
                                                      "(message above): not launching\" >&2; "
                                                      "exit 1; }")]
    unit = [x for x in text.splitlines() if "mag_pipeline fragments" in x and "--check" not in x]
    assert len(pre) == 1 and len(unit) == 1
    assert pre[0].split(" --check")[0].strip() == unit[0].strip()   # same arguments
    assert text.index("--check ||") < text.index("systemd-run --user")
    assert est["e1_queries"] == 3 and est["e2_queries"] == 2 and est["e1_parts"] == 11
    assert est["e1_hours"][0] <= est["e1_hours"][1] and est["peak_gb"] == Fr.E2_NEED_GB
    assert subprocess.run(["bash", "-n", script]).returncode == 0

    # floors at the length-study pilot's L* (150/2000): 2x151 bp reads could reach them
    with pytest.raises(ValueError, match="routing reads is not implemented"):
        Fr.launcher(toy["rd"], str(tmp_path / "l150.sh"), min_len_e1=150, min_len_e2=2000)
    s150, e150 = Fr.launcher(toy["rd"], str(tmp_path / "l150.sh"), min_len_e1=150,
                             min_len_e2=2000, skip_reads=True)
    t150 = open(s150).read()
    assert "--min-len-e1 150 --min-len-e2 2000 --skip-reads" in t150
    assert "reads gate: eligible_skipped" in t150
    assert (e150["as launched"]["e1_queries"], e150["as launched"]["e2_queries"]) == (2, 5)
    assert list(e150) == ["as launched"]           # user floors: no study comparison

    # floors from a study report: the header names the deciding L* and the primary beside it,
    # and the estimates add the primary L* (E2 1000: the 1-2 kb contigs go to E2) as a
    # comparison only
    rep = _report(tmp_path, 150, 2000, name="full.json")
    sd, ed = Fr.launcher(toy["rd"], str(tmp_path / "ldec.sh"), study_report=rep,
                         skip_reads=True)
    td = open(sd).read()
    prim = "primary L* (literal exclusion; comparison only, not a floor)"
    assert list(ed) == ["as launched", prim]
    assert (ed["as launched"]["e1_queries"], ed["as launched"]["e2_queries"]) == (2, 5)
    assert (ed[prim]["e1_queries"], ed[prim]["e2_queries"]) == (0, 7)
    assert "floors now: floor_source=panel_length_study; min_len_e1=150; min_len_e2=2000" in td
    assert "# floor e2: " in td and "deciding.e2.l_star = 2000 (excl_v4 exclusion" in td
    assert "engines.e2.primary.l_star = 1000" in td
    assert f"[{prim}: min_len_e1=150, min_len_e2=1000]" in td
    unit_line = [x for x in td.splitlines() if "mag_pipeline fragments" in x
                 and "--check" not in x][0]
    assert "--min-len" not in unit_line and "--study-report" in unit_line
    assert subprocess.run(["bash", "-n", sd]).returncode == 0

    # no floors now (no study report): the header says so, the estimates are scenarios
    nf, enf = Fr.launcher(toy["rd"], str(tmp_path / "nofloor.sh"),
                          study_report="/nonexistent/report.json",
                          scenarios=[("pilot L*", 150, 2000), ("user", 2000, 5000)])
    tnf = open(nf).read()
    assert "floors unresolved now" in tnf
    assert not any("--min-len" in x for x in tnf.splitlines() if "mag_pipeline fragments" in x)
    assert "[pilot L*: min_len_e1=150, min_len_e2=2000]" in tnf
    assert {k: (v["e1_queries"], v["e2_queries"]) for k, v in enf.items()} == {
        "pilot L*": (2, 5), "user": (3, 2)}
    # ... and its pre-flight stops it before systemd-run (a fake one on PATH, never reached)
    fake_bin = tmp_path / "bin"
    fake_bin.mkdir()
    (fake_bin / "systemd-run").write_text("#!/bin/sh\necho FAKE systemd-run; exit 3\n")
    os.chmod(fake_bin / "systemd-run", 0o755)
    env = {**os.environ, "PATH": f"{fake_bin}:{os.environ['PATH']}"}
    r = subprocess.run(["bash", nf], capture_output=True, text=True, env=env)
    assert r.returncode == 1 and "pre-flight failed" in r.stderr and "FAKE" not in r.stdout
    assert "no length-study report" in r.stderr

    # the launcher refuses to start before step 6 (no contig_assignments.tsv)
    os.remove(os.path.join(toy["rd"], "recruit", "contig_assignments.tsv"))
    r = subprocess.run(["bash", script], capture_output=True, text=True, env=env)
    assert r.returncode == 1 and "step 6 has not run" in r.stderr


# ------------------------------------------------------------------ resume and durability
E1_TIE = {**E1_HITS, "c5": [("100.1", 0.99, 2500), ("200.1", 0.99, 2500)]}   # a score tie
KW = dict(min_len_e1=2000, min_len_e2=5000, mem_guard=False)


def _routes(P):
    return {r["fragment"].split("|", 1)[1]: r for r in C.read_tsv(P["routing"])}


def _n_built(fakes, key):
    return [k for k, _ in fakes["calls"]["build"]].count(key)


def test_partial_build_goes_to_the_pool_and_is_built_again_on_resume(toy, fakes):
    """build_for_asv calls a key 'built' as soon as one source genome loads: a key built from
    part of its selected references is 'partial', its fragments go to the pool, its manifest
    entry names the references it was built from, and the resumed run builds it again."""
    rd, P = toy["rd"], Fr.paths(toy["rd"])
    fakes["calls"]["e1_plan"] = E1_TIE
    kw = dict(KW, builder=fakes["builder"])
    summ = Fr.run(rd, **kw)
    both = f"{S}__frag.100.1_200.1"
    rows = _routes(P)
    assert (rows["c5"]["route"], rows["c5"]["genome_key"], rows["c5"]["resolved"]) == (
        "pool", "", "1")
    assert rows["c5"]["reason"].startswith(
        f"e1_build_partial: {both}: built from 1 of 2 selected references (missing 200.1)")
    man = C.read_json(P["manifest"])
    assert man[both]["status"] == "partial" and man[both]["own_refs"] == ["100.1"]
    assert man[both]["selected_refs"] == ["100.1", "200.1"]
    assert man[both]["missing_refs"] == ["200.1"] and "genome_path" not in man[both]
    g = summ["genomes"]
    assert g["partial"] == [both] and g["partial_missing_refs"] == {both: ["200.1"]}
    assert g["built"] == 1 and both not in g["failed"]
    assert any("only part of their selected references" in w for w in summ["warnings"])
    assert summ["routing"]["by_route"] == {"own_genome": 2, "pool": 5}

    # 200.1 loads now: the resumed run builds the partial and the failed key again, only them
    fakes["calls"]["unloadable"] = set()
    n0 = len(fakes["calls"]["build"])
    summ2 = Fr.run(rd, **kw)
    assert [k for k, _ in fakes["calls"]["build"][n0:]] == [both, f"{S}__frag.200.1"]
    rows2 = _routes(P)
    assert (rows2["c5"]["route"], rows2["c5"]["genome_key"]) == ("own_genome", both)
    man2 = C.read_json(P["manifest"])
    assert man2[both]["status"] == "built" and man2[both]["own_refs"] == ["100.1", "200.1"]
    assert man2[both]["missing_refs"] == [] and summ2["genomes"]["partial"] == []
    assert summ2["warnings"] == [] and summ2["routing"]["by_route"] == {"own_genome": 4,
                                                                        "pool": 3}
    # a third run builds nothing and writes the same routing
    before, n0 = open(P["routing"], "rb").read(), len(fakes["calls"]["build"])
    assert Fr.run(rd, **kw)["stages_run_now"] == []
    assert len(fakes["calls"]["build"]) == n0 and open(P["routing"], "rb").read() == before


def test_e1_records_the_targets_it_mapped_before_mapping(toy, fakes):
    """REFDB's reference cache grows while minimap2 runs: e1/map.json keeps the digest (and
    e1/targets.tsv the list) of the targets taken before mapping, so the first run warns."""
    rd, P = toy["rd"], Fr.paths(toy["rd"])
    orig = [dict(r) for r in fakes["refdb_rows"]]
    fakes["calls"]["during_map"] = lambda: fakes["refdb_rows"].append(
        {"gid": "300.1", "bp": 1, "path": "/x/300.1.fna", "size": 1, "mtime_ns": 1})
    summ = Fr.run(rd, builder=fakes["builder"], **KW)
    e1 = C.read_json(P["e1_json"])
    assert e1["targets_digest"] == RD.targets_digest(orig)
    assert [r["gid"] for r in C.read_tsv(P["e1_targets"])] == ["100.1", "200.1"]
    assert "E1 targets changed" in summ["warnings"][0]
    meta = C.read_json(P["manifest"])["_meta"]["engines"]["e1"]
    assert meta["targets_digest"] == e1["targets_digest"]
    assert meta["refdb_changed_since_e1"] is True and meta["refdb"]["n_targets"] == 2
    assert meta["targets_listing"] == P["e1_targets"]
    # a marker from before the digest was recorded: the summary says it cannot be checked
    e1.pop("targets_digest")
    C.write_json(P["e1_json"], e1)
    s2 = Fr.run(rd, builder=fakes["builder"], **KW)
    assert any("records no targets digest" in w for w in s2["warnings"])
    assert not any("E1 targets changed" in w for w in s2["warnings"])


def test_missing_or_changed_hits_refuse_instead_of_reading_as_no_hits(toy, fakes, tmp_path):
    rd, P = toy["rd"], Fr.paths(toy["rd"])
    kw = dict(KW, builder=fakes["builder"])
    Fr.run(rd, **kw)
    before = open(P["routing"], "rb").read()
    for stage, hits in (("e1", P["e1_paf"]), ("e2", P["e2_tsv"])):
        keep = str(tmp_path / f"{stage}.keep")
        shutil.copy2(hits, keep)
        os.remove(hits)
        with pytest.raises(Fr.StaleStage, match=f"stage {stage}: .* is missing"):
            Fr.run(rd, **kw)
        lines = gzip.decompress(open(keep, "rb").read()).splitlines(keepends=True)
        with gzip.open(hits, "wb") as fh:                      # one line lost
            fh.write(b"".join(lines[:-1]))
        with pytest.raises(Fr.StaleStage, match=f"stage {stage}: .* changed since the search"):
            Fr.run(rd, **kw)
        shutil.copy2(keep, hits)
    Fr.run(rd, **kw)
    assert open(P["routing"], "rb").read() == before
    # a marker that records no search while the pool has fragments of that band
    m = C.read_json(P["e1_json"])
    C.write_json(P["e1_json"], {"key": m["key"], "n_queries": 0, "skipped": "no E1 fragments"})
    with pytest.raises(Fr.StaleStage, match="records no search"):
        Fr.run(rd, **kw)
    # the selection functions never read a missing file as 'no hits'
    with pytest.raises(FileNotFoundError):
        Fr.select_e1(str(tmp_path / "none.paf.gz"), {f"{UB}|c5": 2500}, Fr.settings_knobs(),
                     lineage_fn=NCBI.get)
    with pytest.raises(FileNotFoundError):
        Fr.select_e2(str(tmp_path / "none.tsv.gz"), {f"{UB}|c6": 6000}, Fr.settings_knobs(),
                     amap=ACC_MAP)


def test_build_progress_is_one_line_per_key_and_a_crash_resumes(toy, fakes):
    rd, P = toy["rd"], Fr.paths(toy["rd"])
    first, second = f"{S}__frag.100.1", f"{S}__frag.200.1"
    fakes["calls"]["unloadable"] = set()
    seen = {}

    def crashing(selection, synth_dir, keys):
        if keys == [second]:
            # on disk while the second key builds: the first is one line of progress.jsonl;
            # progress.json was not rewritten for it
            with open(P["progress_log"]) as fh:
                seen["log"] = [json.loads(x)["genome_key"] for x in fh]
            seen["json"] = sorted(C.read_json(P["progress"])["entries"])
            raise KeyboardInterrupt                   # killed mid-build, not a build failure
        return fakes["builder"](selection, synth_dir, keys)

    with pytest.raises(KeyboardInterrupt):
        Fr.run(rd, builder=crashing, **KW)
    assert seen == {"log": [first], "json": []} and not os.path.exists(P["routing"])
    with open(P["progress_log"], "a") as fh:          # a line cut short by the crash
        fh.write('{"key": "' + "x" * 10)
    summ = Fr.run(rd, builder=fakes["builder"], **KW)
    assert [k for k, _ in fakes["calls"]["build"]] == [first, second]   # first not rebuilt
    assert summ["genomes"]["built"] == 2 and summ["routing"]["by_route"]["own_genome"] == 4
    assert not os.path.exists(P["progress_log"])
    assert sorted(C.read_json(P["progress"])["entries"]) == [first, second]


def test_a_genome_file_cut_short_is_built_again_on_resume(toy, fakes):
    rd, P = toy["rd"], Fr.paths(toy["rd"])
    kw = dict(KW, builder=fakes["builder"])
    Fr.run(rd, **kw)
    key = f"{S}__frag.100.1"
    gpath = os.path.join(P["synth"], f"{key}.json")
    before = open(P["routing"], "rb").read()
    with open(gpath, "r+b") as fh:
        fh.truncate(5)
    Fr.run(rd, **kw)
    assert _n_built(fakes, key) == 2 and json.load(open(gpath))["id"] == key
    assert open(P["routing"], "rb").read() == before
    # entries written before the stamps (no 'files'): kept, and stamped, when the genome file
    # parses; built again when it does not
    prog = C.read_json(P["progress"])
    prog["entries"][key].pop("files")
    C.write_json(P["progress"], prog)
    Fr.run(rd, **kw)
    assert _n_built(fakes, key) == 2 and "files" in C.read_json(P["progress"])["entries"][key]
    prog = C.read_json(P["progress"])
    prog["entries"][key].pop("files")
    C.write_json(P["progress"], prog)
    with open(gpath, "w") as fh:
        fh.write('{"id": ')
    Fr.run(rd, **kw)
    assert _n_built(fakes, key) == 3 and open(P["routing"], "rb").read() == before


def test_a_cache_genome_that_does_not_parse_is_moved_aside_and_fetched_again(toy, fakes):
    """build_genome trusts any existing cache file, so one cut short (a power cut after a
    write that was not fsynced) would fail every build that uses it: once it was last written
    >= QUARANTINE_MIN_AGE_S ago it is moved aside and the key built again at once."""
    rd, P = toy["rd"], Fr.paths(toy["rd"])
    cache = C.GENOME_CACHE

    def cache_builder(selection, synth_dir, keys):
        # like build_genome: an existing cache file is loaded as is (a parse error fails that
        # source), a missing one is fetched
        bad = set()
        for s in selection[keys[0]]["selected"]:
            p = os.path.join(cache, f"{s['genome_id']}.json")
            if not os.path.exists(p):
                with open(p, "w") as fh:
                    json.dump({"id": s["genome_id"]}, fh)
            try:
                with open(p) as fh:
                    json.load(fh)
            except ValueError:
                bad.add(s["genome_id"])
        fakes["calls"]["unloadable"] = bad
        return fakes["builder"](selection, synth_dir, keys)

    key = f"{S}__frag.100.1"
    p = os.path.join(cache, "100.1.json")
    with open(p, "w") as fh:
        fh.write('{"id": "100.1", "features": [')       # cut short, written just now
    s1 = Fr.run(rd, builder=cache_builder, **KW)
    q1 = s1["genomes"]["quarantined"]
    assert [x["genome_id"] for x in q1] == ["100.1"] and q1[0]["moved_to"] is None
    assert os.path.isfile(p) and key in s1["genomes"]["failed"]
    assert any("written too recently" in w for w in s1["warnings"])
    assert _routes(P)["c5"]["reason"].startswith(f"e1_build_failed: {key}")
    old = time.time() - 2 * Fr.QUARANTINE_MIN_AGE_S
    os.utime(p, (old, old))
    n0 = _n_built(fakes, key)
    s2 = Fr.run(rd, builder=cache_builder, **KW)
    assert _n_built(fakes, key) == n0 + 2               # failed, moved aside, built at once
    q2 = s2["genomes"]["quarantined"]
    assert q2[0]["moved_to"].startswith(p + ".corrupt.") and os.path.isfile(q2[0]["moved_to"])
    with open(p) as fh:
        assert json.load(fh) == {"id": "100.1"}
    assert (_routes(P)["c5"]["route"], s2["genomes"]["failed"]) == ("own_genome", [])
    # a symlink into the shared cache is never moved
    os.remove(p)
    shared = os.path.join(os.path.dirname(cache), "shared_100.1.json")
    with open(shared, "w") as fh:
        fh.write("{")
    os.utime(shared, (old, old))
    os.symlink(shared, p)
    assert Fr._quarantine_unreadable(["100.1"]) == [] and os.path.islink(p)


def test_the_memory_guard_refuses_each_search_before_it_starts(toy, fakes, monkeypatch):
    rd, P = toy["rd"], Fr.paths(toy["rd"])
    kw = dict(min_len_e1=2000, min_len_e2=5000, builder=fakes["builder"])
    monkeypatch.setattr(Fr, "_mem_available_gb", lambda: 15.0)    # below the 20 GB floor alone
    with pytest.raises(RuntimeError, match="E1 minimap2: only 15 GB available"):
        Fr.run(rd, **kw)
    assert fakes["calls"]["map"] == 0 and not os.path.exists(P["e1_json"])
    monkeypatch.setattr(Fr, "_mem_available_gb", lambda: 21.0)   # E1 (~0.4 GB) fits, E2 not
    with pytest.raises(RuntimeError, match="E2 skani: only 21 GB available"):
        Fr.run(rd, **kw)
    assert (fakes["calls"]["map"], fakes["calls"]["skani"]) == (1, 0)
    assert C.read_json(P["e1_json"])["mem_available_gb_at_start"] == 21.0
    assert not os.path.exists(P["e2_json"])
    monkeypatch.setattr(Fr, "_mem_available_gb", lambda: 80.0)
    s = Fr.run(rd, **kw)
    assert fakes["calls"]["skani"] == 1 and s["engines"]["e2"]["mem_available_gb_at_start"] == 80


def test_pool_files_cut_short_are_written_again_from_the_same_inputs(toy, fakes):
    rd, P = toy["rd"], Fr.paths(toy["rd"])
    kw = dict(KW, builder=fakes["builder"])
    Fr.run(rd, **kw)
    want = {k: open(P[k], "rb").read() for k in Fr.POOL_OUTPUTS}
    with open(P["q_e1"], "r+b") as fh:
        fh.truncate(10)
    os.remove(P["pool_fa"])
    Fr.run(rd, **kw)
    assert {k: open(P[k], "rb").read() for k in Fr.POOL_OUTPUTS} == want
    assert fakes["calls"]["map"] == 1


def test_durable_writes_leave_the_old_file_or_the_whole_new_one(tmp_path):
    p = str(tmp_path / "x.json")
    Fr._durable(C.write_json, p, {"a": 1})

    def cut_short(path, obj):
        with open(path, "w") as fh:
            fh.write('{"a": ')
        raise OSError("No space left on device")

    with pytest.raises(OSError):
        Fr._durable(cut_short, p, {"a": 2})
    assert C.read_json(p) == {"a": 1} and os.listdir(tmp_path) == ["x.json"]
    Fr._durable(C.write_json, str(tmp_path / "y.json.gz"), {"b": 2})
    assert C.read_json(str(tmp_path / "y.json.gz")) == {"b": 2}


def test_append_progress_refuses_a_symlinked_progress_log(tmp_path):
    """progress.jsonl is appended in place (_append_progress opens it with 'a'): a symlink at its
    name is refused before anything is written, and the link's target keeps its bytes."""
    target = tmp_path / "elsewhere.jsonl"
    target.write_text("keep\n")
    synth = tmp_path / "synth"
    synth.mkdir()
    P = {"progress_log": str(synth / "progress.jsonl"), "synth": str(synth)}
    os.symlink(target, P["progress_log"])
    with pytest.raises(PermissionError, match="symlink"):
        Fr._append_progress(P, None, {"key": "k", "status": "built"})
    assert target.read_text() == "keep\n"


def test_run_with_fragments_dir_symlinked_to_another_disk(toy, fakes, tmp_path):
    """The 38-run fan-out puts each run's fragments/ on /mnt/hot through a symlink made before the run
    (the root disk is too full): step 7 runs through the link, writes only at its target, and
    resumes through it."""
    rd = toy["rd"]
    elsewhere = tmp_path / "hot" / "fragments"
    elsewhere.mkdir(parents=True)
    os.symlink(str(elsewhere), os.path.join(rd, "fragments"))
    P = Fr.paths(rd)
    summ = Fr.run(rd, builder=fakes["builder"], **KW)
    assert os.path.islink(os.path.join(rd, "fragments"))
    assert os.path.isfile(elsewhere / "routing.tsv") and os.path.isfile(P["manifest"])
    assert os.path.realpath(P["manifest"]).startswith(str(elsewhere))
    n_build = len(fakes["calls"]["build"])
    again = Fr.run(rd, builder=fakes["builder"], **KW)
    retried = [str(c) for c in fakes["calls"]["build"][n_build:]]
    assert retried and all("200.1" in c for c in retried)          # resumed: only the failed key again
    assert _routes(P) and summ["routing"]["by_route"] == again["routing"]["by_route"] == {"own_genome": 3, "pool": 4}


# ------------------------------------------------------------------------------ reuse
def _reuse_setup(toy, fakes, monkeypatch, digest="digest"):
    """Run A built in full (every reference loadable; the builder also writes the converter's
    genome_objects and taxonomies copies), then run B: the same sample's inputs copied, no
    fragments/ yet. Source digests come from _source_digest (patched: `digest`, which the fake
    builder records for every source)."""
    monkeypatch.setattr(C, "GENE_SEQS_STORE", "")
    fakes["calls"]["unloadable"] = set()
    for g in ("100.1", "200.1"):
        with open(os.path.join(C.GENOME_CACHE, f"{g}.json"), "w") as fh:
            json.dump({"id": g}, fh)
    base = fakes["builder"]

    def builder(selection, synth_dir, keys):
        out = base(selection, synth_dir, keys)
        for k in keys:
            for d in ("genome_objects", "taxonomies"):
                os.makedirs(os.path.join(synth_dir, d), exist_ok=True)
                with open(os.path.join(synth_dir, d, f"{k}.json"), "w") as fh:
                    json.dump({"id": k, "d": d}, fh)
        return out

    monkeypatch.setattr(Fr, "_source_digest", lambda g: digest)
    a = toy["rd"]
    sa = Fr.run(a, builder=builder, **KW)
    b = str(toy["tmp"] / "run_b")
    shutil.copytree(a, b, ignore=shutil.ignore_patterns("fragments"))
    return a, b, sa, builder


def _bytes(synth):
    out = {}
    for dp, _, fs in os.walk(synth):
        for f in fs:
            p = os.path.join(dp, f)
            if f.endswith(".json") and not f.startswith(("progress", "manifest")) \
                    and "pfunc" not in dp:
                out[os.path.relpath(p, synth)] = open(p, "rb").read()
    return out


def test_reuse_links_unchanged_genomes_and_writes_the_same_routing(toy, fakes, monkeypatch):
    """--reuse-from: every key whose record, files and sources are unchanged is linked (all four
    KEY_FILES, same inode), nothing is built, the entries name this run's paths and where they
    came from, and routing equals the old run's."""
    a, b, sa, builder = _reuse_setup(toy, fakes, monkeypatch)
    n0 = len(fakes["calls"]["build"])
    sb = Fr.run(b, builder=builder, reuse_from=a, **KW)
    assert len(fakes["calls"]["build"]) == n0                 # nothing built
    PA, PB = Fr.paths(a), Fr.paths(b)
    keys = sorted(k for k in C.read_json(PA["manifest"]) if k != "_meta")
    assert keys and sb["genomes"]["reuse"]["linked_keys"] == len(keys)
    assert sb["genomes"]["reuse"]["now"] == {"reused": len(keys), "built": 0, "not_reused": {}}
    man = C.read_json(PB["manifest"])
    assert man["_meta"]["reuse"]["from"] == os.path.abspath(a)
    for k in keys:
        for rel in Fr._key_files(k, man[k]):
            assert os.path.samefile(os.path.join(PA["synth"], rel), os.path.join(PB["synth"], rel))
        assert man[k]["genome_path"].startswith(PB["synth"])
        prog = C.read_json(PB["progress"])["entries"][k]
        assert prog["genome_path"].startswith(PB["synth"])
        assert prog["reused_from"]["run_dir"] == os.path.abspath(a)
        assert len(prog["reused_from"]["linked"]) == 4
    assert open(PA["routing"], "rb").read() == open(PB["routing"], "rb").read()
    assert sa["routing"] == sb["routing"]
    # resumed: the linked entries are complete builds, nothing is linked or built again
    again = Fr.run(b, builder=builder, reuse_from=a, **KW)
    assert len(fakes["calls"]["build"]) == n0 and again["genomes"]["reuse"]["now"]["reused"] == 0


def test_reuse_builds_keys_whose_source_changed_and_never_writes_into_the_old_run(
        toy, fakes, monkeypatch):
    """A source genome whose digest differs from the one the old run recorded: its keys are
    built, into new files; the old run's bytes are unchanged."""
    a, b, sa, builder = _reuse_setup(toy, fakes, monkeypatch)
    before = _bytes(Fr.paths(a)["synth"])
    monkeypatch.setattr(Fr, "_source_digest", lambda g: "other" if g == "200.1" else "digest")
    n0 = len(fakes["calls"]["build"])
    sb = Fr.run(b, builder=builder, reuse_from=a, **KW)
    rebuilt = [k for k, _ in fakes["calls"]["build"][n0:]]
    assert rebuilt and all("200.1" in k for k in rebuilt)
    r = sb["genomes"]["reuse"]["now"]
    assert r["built"] == len(rebuilt) and r["not_reused"] == {"source genome changed":
                                                              len(rebuilt)}
    PA, PB = Fr.paths(a), Fr.paths(b)
    for k in rebuilt:
        assert not os.path.samefile(os.path.join(PA["synth"], f"{k}.json"),
                                    os.path.join(PB["synth"], f"{k}.json"))
    assert _bytes(PA["synth"]) == before


def test_a_rebuild_of_a_linked_key_unlinks_first(toy, fakes, monkeypatch):
    """The builder writes in place: when a linked key is built again (here its entry is marked
    failed), its linked files are unlinked first, so the old run keeps its bytes and inodes,
    with or without --reuse-from."""
    a, b, sa, builder = _reuse_setup(toy, fakes, monkeypatch)
    Fr.run(b, builder=builder, reuse_from=a, **KW)
    PA, PB = Fr.paths(a), Fr.paths(b)
    before = _bytes(PA["synth"])
    prog = C.read_json(PB["progress"])
    k = sorted(prog["entries"])[0]
    prog["entries"][k]["status"] = "failed"
    C.write_json(PB["progress"], prog)

    def writer(selection, synth_dir, keys):          # writes different bytes in place
        out = builder(selection, synth_dir, keys)
        for rel in Fr._key_files(keys[0], out[0][keys[0]]):
            with open(os.path.join(synth_dir, rel), "w") as fh:
                json.dump({"rebuilt": True}, fh)
        return out

    n0 = len(fakes["calls"]["build"])
    Fr.run(b, builder=writer, **KW)
    assert [x for x, _ in fakes["calls"]["build"][n0:]] == [k]
    assert _bytes(PA["synth"]) == before
    for rel in Fr._key_files(k, prog["entries"][k]):
        pb = os.path.join(PB["synth"], rel)
        assert os.stat(pb).st_nlink == 1 and json.load(open(pb)) == {"rebuilt": True}


def test_reuse_refuses_other_knobs_another_sample_and_another_filesystem(toy, fakes,
                                                                         monkeypatch):
    a, b, sa, builder = _reuse_setup(toy, fakes, monkeypatch)
    with pytest.raises(Fr.StaleStage, match="other knobs"):
        Fr.run(b, builder=builder, reuse_from=a, knobs={"cov_min": 0.6}, **KW)
    shutil.rmtree(os.path.join(b, "fragments"))
    real_stat = os.stat
    old_synth = Fr.paths(a)["synth"]

    class _St:
        def __init__(self, st):
            self._st = st

        def __getattr__(self, n):
            return 12345 if n == "st_dev" else getattr(self._st, n)

    monkeypatch.setattr(Fr.os, "stat", lambda p, *x, **kw: _St(real_stat(p, *x, **kw))
                        if os.path.abspath(p) == old_synth else real_stat(p, *x, **kw))
    with pytest.raises(OSError, match="another filesystem"):
        Fr.run(b, builder=builder, reuse_from=a, **KW)
    monkeypatch.setattr(Fr.os, "stat", real_stat)
    pool = C.read_json(Fr.paths(a)["pool_json"])
    C.write_json(Fr.paths(a)["pool_json"], dict(pool, sample="S2"))
    with pytest.raises(ValueError, match="sample S2"):
        Fr.run(b, builder=builder, reuse_from=a, **KW)


def test_reuse_refuses_other_build_code_unless_each_module_is_accepted(toy, fakes, monkeypatch):
    """The build code (BUILD_CODE, BUILD_EXTERNAL) of the old run's summary.json must equal this
    process's: a differing module refuses the reuse until it is named in reuse_accept_code; the
    old and new sha256 and the accepted names are recorded."""
    a, b, sa, builder = _reuse_setup(toy, fakes, monkeypatch)
    PA = Fr.paths(a)

    def rec(**old):
        return {"files": {f: {"sha256": old.get(f, f"new-{f}")} for f in Fr.BUILD_CODE},
                "external_modules": {m: {"path": "/x", "sha256": old.get(m, f"new-{m}")}
                                     for m in Fr.BUILD_EXTERNAL}}
    monkeypatch.setattr(C, "code_provenance", lambda extra=(): rec())
    summ = C.read_json(PA["summary"])
    summ["code"] = rec(**{"build_synthetic_genomes.py": "old-bsg", "bvbrc_to_kbase_genome": "old-conv"})
    C.write_json(PA["summary"], summ)
    with pytest.raises(Fr.StaleStage, match="bvbrc_to_kbase_genome old-conv -> .*build_synthetic"
                                            "|build_synthetic_genomes.py old-bsg"):
        Fr.run(b, builder=builder, reuse_from=a, **KW)
    with pytest.raises(Fr.StaleStage, match="bvbrc_to_kbase_genome old-conv"):
        Fr.run(b, builder=builder, reuse_from=a, reuse_accept_code=("build_synthetic_genomes.py",), **KW)
    with pytest.raises(ValueError, match="name no build module"):
        Fr.run(b, builder=builder, reuse_from=a, reuse_accept_code=("cluster.py",), **KW)
    n0 = len(fakes["calls"]["build"])
    sb = Fr.run(b, builder=builder, reuse_from=a,
                reuse_accept_code=("build_synthetic_genomes.py", "bvbrc_to_kbase_genome"), **KW)
    assert len(fakes["calls"]["build"]) == n0                   # linked, nothing built
    code = C.read_json(Fr.paths(b)["manifest"])["_meta"]["reuse"]["code"]
    assert code["accepted"] == ["build_synthetic_genomes.py", "bvbrc_to_kbase_genome"]
    assert code["refused"] == [] and code["differs"]["bvbrc_to_kbase_genome"]["old"] == "old-conv"
    assert sb["genomes"]["reuse"]["code"] == code
    assert set(code["compared"]) == set(Fr.BUILD_CODE) | set(Fr.BUILD_EXTERNAL)


# refdb's own ensure_lineages / lineage, captured at import (the `fakes` fixture replaces them)
_REAL_ENSURE_LINEAGES, _REAL_LINEAGE = RD.ensure_lineages, RD.lineage
_REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def test_step7_refuses_a_stale_lineage_table_before_writing_selection(toy, fakes, monkeypatch,
                                                                       tmp_path):
    """select_e1 resolves its hits' genomes through the real refdb.ensure_lineages: a lineage
    table whose stamp is not current (here the shape of the live table of 2026-12-27: version 1,
    taxdump nodes.dmp + names.dmp only) stops step 7 with LineageTableStale after E1/E2 were
    mapped and before selection.json is written; the table is left as it was and nothing is
    resolved. Every lineage input is a tmp file; the resolver must not be reached."""
    for m in (RD, Fr):
        assert os.path.abspath(m.__file__).startswith(_REPO + os.sep), m.__file__
    monkeypatch.setattr(RD, "ensure_lineages", _REAL_ENSURE_LINEAGES)
    monkeypatch.setattr(RD, "lineage", _REAL_LINEAGE)
    lin = tmp_path / "lineage_inputs"
    lin.mkdir()
    dump = tuple(str(lin / f) for f in ("nodes.dmp", "names.dmp", "merged.dmp"))
    for f in dump:
        with open(f, "w") as fh:
            fh.write(os.path.basename(f) + "\n")
    (lin / "truth.json").write_text("{}")
    (lin / "sludge_gtdb.json").write_text("{}")
    monkeypatch.setattr(RD, "REFDB_DIR", str(tmp_path / "refdb"))
    monkeypatch.setattr(RD, "TAXDUMP", dump)
    monkeypatch.setattr(RD, "PANEL_TRUTH", str(lin / "truth.json"))
    monkeypatch.setattr(RD, "SLUDGE_GTDB_TAXONOMY", str(lin / "sludge_gtdb.json"))
    monkeypatch.setattr(RD, "_SERVED_CHECK", {"checked": set(), "logged": False})

    def no_resolver(taxa):
        raise AssertionError(f"a stale table was resolved into: {sorted(taxa)}")
    monkeypatch.setattr(RD, "NCBI_RESOLVER", no_resolver)
    P = RD._paths()
    assert P["lineages"].startswith(str(tmp_path) + os.sep)
    os.makedirs(RD.REFDB_DIR)
    C.write_tsv(P["lineages"], [{"gid": g, "taxon_id": int(g.split(".")[0]), "source": "taxopy",
                                 "organism": NCBI[g]["Species"], **NCBI[g]} for g in NCBI],
                RD.LINEAGE_COLUMNS)
    inputs = RD._lineage_inputs()
    inputs.update(version=1, taxdump=inputs["taxdump"][:2])
    C.write_json(P["lineages_stamp"], {"inputs": inputs, "created": "2026-12-27 01:03:29 CST"})
    before = tuple(open(P[k], "rb").read() for k in ("lineages", "lineages_stamp"))
    kw = dict(min_len_e1=2000, min_len_e2=5000, mem_guard=False, builder=fakes["builder"])
    with pytest.raises(RD.LineageTableStale) as e:
        Fr.run(toy["rd"], **kw)
    msg = str(e.value)
    assert f"version (table 1, now {RD.LINEAGE_VERSION})" in msg and "Nothing was written." in msg
    assert "taxdump (table: nodes.dmp, names.dmp; now: nodes.dmp, names.dmp, merged.dmp)" in msg
    Pr = Fr.paths(toy["rd"])
    assert fakes["calls"]["map"] == 1 and os.path.isfile(Pr["e1_paf"])   # E1 was mapped
    assert not os.path.exists(Pr["selection"]) and not os.path.exists(Pr["routing"])
    assert fakes["calls"]["build"] == []
    assert tuple(open(P[k], "rb").read() for k in ("lineages", "lineages_stamp")) == before
