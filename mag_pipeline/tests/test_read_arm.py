"""Read arm of the step-7 length study (mag_pipeline/validation/length_study/read_arm.py): pair
simulation and its seeding, the per-pair hit path (exclusion, minimap2-selection emulation with
sr's min_diff, per-mate aggregation, cluster.merge_mates), the PAF pair reader, a toy
end-to-end arm (prepare from a toy full study -> handcrafted PAF -> score -> report beside E1's
rows, which must equal the toy study's report.json), post-hoc vs physical exclusion with the
real minimap2 on tiny genomes, and the FM launcher's guards (fake MEMINFO, systemd-run,
systemctl and interpreter). Writes only to tmp dirs.

Run from prFBA/:
    ~/Documents/py_venv/bin/python -m pytest -q mag_pipeline/tests/test_read_arm.py
"""
import gzip
import os
import subprocess
import sys
import zlib

import numpy as np
import pytest

from mag_pipeline import cluster as CL
from mag_pipeline import common as C
from mag_pipeline import fragsearch as F
from mag_pipeline.validation.cluster_sim import simulate as SIM
from mag_pipeline.validation.length_study import read_arm as RA
from mag_pipeline.validation.length_study import report as R
from mag_pipeline.validation.length_study import study as ST

LAUNCHER = os.path.join(os.path.dirname(RA.__file__), "run_read_arm_fm.sh")
_COMP = str.maketrans("ACGT", "TGCA")


def _rc(s):
    return s.translate(_COMP)[::-1]


def _seq(rng, n):
    return "".join(rng.choice(list("ACGT"), n))


def _mutate(rng, s, rate):
    a = np.frombuffer(s.encode(), dtype=np.uint8).copy()
    hit = rng.random(len(a)) < rate
    for i in np.flatnonzero(hit):
        a[i] = ord(rng.choice([b for b in "ACGT" if ord(b) != a[i]]))
    return a.tobytes().decode()


def _blk(genome, qs, qe, matches, AS, s1, tp="S", ts=0, te=None, blen=None, ms=None):
    te = ts + (qe - qs) if te is None else te
    blen = max(qe - qs, te - ts) if blen is None else blen
    return F.Block(f"{genome}|c1", genome, qs, qe, "+", ts, te, matches, blen, 0, tp, AS,
                   AS if ms is None else ms, s1)


# ------------------------------------------------------------------------- constants
def test_flags_filter_and_variants():
    assert RA.READ_STUDY_MM_EXTRA == ("-c", "-N", "1000", "-p", "0.01", "--secondary=yes",
                                      "--frag=no")
    assert RA.READ_ADDED == ("--secondary=yes", "--frag=no") and RA.PRESET == "sr"
    # production's selection for reads: -p 0.5 -N 50 from cluster.READ_MM_EXTRA, min_diff 2k
    assert RA.READ_FILTER == dict(pri_ratio=0.5, best_n=50, mask_level=0.5, min_diff=42)
    assert F.PRODUCTION_FILTER["min_diff"] == 30                    # map-ont: 2 x 15
    assert list(RA.VARIANTS) == ["excl_v4", "primary", "excl_genus", "excl_af15"]
    assert RA.DECIDING == R.DECIDING["variant"] == "excl_v4"
    assert RA.PAIR_L == 300 and RA.CELL_COLS[:len(ST.CELL_COLS)] == ST.CELL_COLS


# ------------------------------------------------------------------------ simulation
def test_pairs_are_seeded_per_pair_and_match_the_truth():
    rng = np.random.default_rng(3)
    contigs = [("9.1|a", _seq(rng, 5000)), ("9.1|b", _seq(rng, 400))]
    p3 = RA.simulate_genome_pairs("9.1", contigs, 3)
    p5 = RA.simulate_genome_pairs("9.1", contigs, 5)
    assert p3 == p5[:3]                                             # pair i does not depend on n
    assert RA.simulate_genome_pairs("9.2", contigs, 3) != p3
    assert SIM.seed_of(RA.SEED_KEY, "9.1", 4) == zlib.crc32(b"lenstudy-readarm|9.1|4")
    seqs = dict(contigs)
    n_sub = 0
    for i, m1, m2, t in p5:
        frag = seqs[t["contig"]][t["start"]:t["start"] + t["insert"]]
        frag = _rc(frag) if t["strand"] == "-" else frag
        assert len(m1) == len(m2) == 150 and SIM.INSERT_MIN <= t["insert"]
        mm = sum(a != b for a, b in zip(m1, frag[:150])) + \
            sum(a != b for a, b in zip(m2, _rc(frag[-150:])))
        assert mm == t["n_sub"]
        n_sub += mm
    assert RA.pair_id("9.1", 7) == "9.1__p7" and RA.split_pair("9.1__p7") == ("9.1", 7)
    with pytest.raises(ValueError):
        RA.split_pair("9.1__L150__w0")


# ---------------------------------------------------------------------- pair hit path
def test_pair_hits_merge_math_and_exclusion():
    m1 = [_blk("1.1", 0, 150, 150, 300, 140, tp="P"),
          _blk("2.1", 0, 150, 147, 280, 130),
          # a gapped block: q 0-140, t 0-141, block length 142 -> 139 aligned columns
          _blk("3.1", 0, 140, 133, 230, 120, te=141, blen=142)]
    m2 = [_blk("1.1", 0, 150, 150, 300, 140, tp="P"),
          _blk("2.1", 0, 150, 144, 270, 128)]
    hits, info = RA.pair_hits({"1": m1, "2": m2}, 300, {"1.1"})
    assert set(hits) == {"2.1", "3.1"} and info["raw"] == {"1.1", "2.1", "3.1"}
    h = hits["2.1"]
    assert (h["score"], h["matches"], h["n_mates"], h["n_blocks"]) == (550, 291, 2, 2)
    assert h["identity"] == pytest.approx(291 / 300) and h["aligned_len"] == 300
    h = hits["3.1"]                                                 # one mate only
    assert (h["n_mates"], h["aligned_len"]) == (1, 139)
    assert h["identity"] == pytest.approx(133 / 139)
    # the same numbers as cluster's read path: genome_hits per mate + merge_mates
    s, m, b = CL.merge_mates(CL.genome_hits(m1[1:]), CL.genome_hits(m2[1:]))["2.1"]
    assert (s, m, b) == (550, 291, 300)
    assert info["n_mates_hit"] == 2 and not info["prod_capped"]
    # aligned_len is capped at the pair's length
    hits, _ = RA.pair_hits({"1": m1, "2": m2}, 250, {"1.1"})
    assert hits["2.1"]["aligned_len"] == 250
    # a mate whose only hit is excluded contributes nothing
    hits, info = RA.pair_hits({"1": m1[:1], "2": m2}, 300, {"1.1"})
    assert set(hits) == {"2.1"} and hits["2.1"]["n_mates"] == 1 and info["n_mates_hit"] == 1
    # allowed (pilot target subset) filters before anything else
    hits, info = RA.pair_hits({"1": m1, "2": m2}, 300, {"1.1"}, allowed={"1.1", "3.1"})
    assert set(hits) == {"3.1"} and info["raw"] == {"1.1", "3.1"}


def test_emulation_uses_sr_min_diff_and_flags_the_cap():
    # chain scores 70 (primary) and 30 (secondary): 30 < 0.5 x 70, so the secondary survives
    # only through min_diff: 30 + 42 >= 70 (sr) but 30 + 30 < 70 (map-ont)
    mate = [_blk("2.1", 0, 150, 145, 250, 70), _blk("3.1", 0, 150, 140, 210, 30)]
    hits, _ = RA.pair_hits({"1": mate}, 300)
    assert set(hits) == {"2.1", "3.1"}
    hits, _ = RA.pair_hits({"1": mate}, 300, filt=F.PRODUCTION_FILTER)
    assert set(hits) == {"2.1"}
    # self-hit shadow: with the source present, both relatives are below half its chain score
    src = _blk("1.1", 0, 150, 150, 300, 150, tp="P")
    hits, _ = RA.pair_hits({"1": [src] + mate}, 300)
    assert set(hits) == {"1.1"}
    hits, _ = RA.pair_hits({"1": [src] + mate}, 300, {"1.1"})        # excluded: both come back
    assert set(hits) == {"2.1", "3.1"}
    # production's -N 50: 60 secondaries passing the ratio test are cut to 50
    many = [_blk("1.1", 0, 150, 150, 300, 150, tp="P")] + [
        _blk(f"{10 + k}.1", 0, 150, 140, 260, 120) for k in range(60)]
    hits, info = RA.pair_hits({"1": many}, 300)
    assert len(hits) == 51 and info["prod_capped"]
    hits, info = RA.pair_hits({"1": many[:41]}, 300)
    assert len(hits) == 41 and not info["prod_capped"]


def _paf_line(q, qlen, genome, qs, qe, matches, AS, s1, tp="S", ts=0):
    return "\t".join(map(str, [q, qlen, qs, qe, "+", f"{genome}|c1", 100000, ts, ts + qe - qs,
                               matches, qe - qs, 0, f"tp:A:{tp}", f"AS:i:{AS}", f"ms:i:{AS}",
                               f"s1:i:{s1}"])) + "\n"


def test_iter_pair_blocks_fills_missing_pairs_and_checks_order(tmp_path):
    pairs = {"5.1__p0": (150, 150), "5.1__p1": (150, 150), "5.1__p2": (150, 148)}
    paf = str(tmp_path / "h.paf.gz")
    with gzip.open(paf, "wt") as fh:
        fh.write(_paf_line("5.1__p0/1", 150, "5.1", 0, 150, 150, 300, 140, "P"))
        fh.write(_paf_line("5.1__p0/2", 150, "5.1", 0, 150, 150, 300, 140, "P"))
        fh.write(_paf_line("5.1__p2/2", 148, "6.1", 0, 148, 140, 250, 100, "P"))
    got = [(p, sorted(m)) for p, m, _ in RA.iter_pair_blocks(paf, pairs)]
    assert got == [("5.1__p0", ["1", "2"]), ("5.1__p1", []), ("5.1__p2", ["2"])]
    bad = str(tmp_path / "bad.paf.gz")
    with gzip.open(bad, "wt") as fh:                                 # p2 before p0
        fh.write(_paf_line("5.1__p2/1", 150, "5.1", 0, 150, 150, 300, 140, "P"))
        fh.write(_paf_line("5.1__p0/1", 150, "5.1", 0, 150, 150, 300, 140, "P"))
    with pytest.raises(ValueError, match="out of order"):
        list(RA.iter_pair_blocks(bad, pairs))
    with gzip.open(bad, "wt") as fh:                                 # length mismatch
        fh.write(_paf_line("5.1__p2/2", 150, "5.1", 0, 150, 150, 300, 140, "P"))
    with pytest.raises(ValueError, match="148"):
        list(RA.iter_pair_blocks(bad, pairs))
    with gzip.open(bad, "wt") as fh:                                 # not a pair of the arm
        fh.write(_paf_line("7.1__p0/1", 150, "5.1", 0, 150, 150, 300, 140, "P"))
    with pytest.raises(ValueError, match="unexpected query"):
        list(RA.iter_pair_blocks(bad, pairs))


# --------------------------------------------------------------------- toy end to end
N_SRC = 24
N_PAIRS = 8
V4_EXCLUDES_RELATIVE = 3        # sources 0-2: their relative is a 'v4' exclusion row
NO_HIT = N_SRC - 1              # the last source has no PAF row at all


def _src(k):
    return f"{1000 + k}.1"


def _rel(k):
    return f"{2000 + k}.1"


def _sib(k):
    return f"{1000 + k}.2"


@pytest.fixture
def toy(tmp_path):
    """A toy full study (24 sources with windows at 150 and 300 bp, E1 cells for the four
    exclusion variants, report.json from report.compute) and its toy panel."""
    rng = np.random.default_rng(11)
    study, cdir = str(tmp_path / "study"), str(tmp_path / "contigs")
    os.makedirs(study)
    os.makedirs(cdir)
    lin, targets, ex_rows, cells, wins, grows = {}, [], [], [], [], []
    for k in range(N_SRC):
        s = _seq(rng, 3000)
        for g, seq in ((_src(k), s), (_sib(k), _mutate(rng, s, 0.005)),
                       (_rel(k), _mutate(rng, s, 0.07))):
            path = os.path.join(cdir, g + ".fna")
            C.write_fasta(path, [(f"{g}|c1", seq)])
            targets.append(path)
        lin[_src(k)] = lin[_sib(k)] = dict(Family="F", Genus=f"G{k}", Species=f"G{k} a")
        lin[_rel(k)] = dict(Family="F", Genus=f"G{k}", Species=f"G{k} b")
        ex_rows += [dict(src=_src(k), gid=_src(k), reasons="self"),
                    dict(src=_src(k), gid=_sib(k), reasons="species")]
        if k < V4_EXCLUDES_RELATIVE:
            ex_rows.append(dict(src=_src(k), gid=_rel(k), reasons="v4", v4_identity=0.99))
        grows.append(dict(gid=_src(k), phylum="P" if k % 2 else "Q", v4_outcome="ok",
                          v4_f1=0.5, v4_truth_size=100, genome_bp=3000, n_contigs=1,
                          max_contig_bp=3000, role="source"))
        for L in (150, 300):
            for w in range(3):
                q = ST.fragment_id(_src(k), L, w)
                wins.append(dict(fragment=q, src=_src(k), L=L, window=w, contig=f"{_src(k)}|c1",
                                 start=0, end=L, bp=L, acgt_bp=L))
                for v in RA.VARIANTS:
                    ok = not (L == 150 and w == 2) and not (v == "excl_v4" and k < 2)
                    f1 = 0.4 + 0.01 * k + (0.05 if L == 300 else 0.0)
                    cells.append(dict(engine="e1", variant=v, fragment=q, src=_src(k), L=L,
                                      window=w, n_hits_raw=3, n_hits_excluded=2,
                                      n_hits=1 if ok else 0, capped=False,
                                      tier="genus" if ok else "below", n_selected=int(ok),
                                      selected=[_rel(k)] if ok else [], truth_size=100,
                                      pred_size=100 if ok else 0, f1=f1 if ok else None,
                                      outcome="ok" if ok else "abstained"))
    C.write_tsv(os.path.join(study, "genomes.tsv"), grows, ST.GENOME_COLS)
    C.write_tsv(os.path.join(study, "windows.tsv"), wins, ST.WINDOW_COLS)
    C.write_tsv(os.path.join(study, "shortfall.tsv"), [], ST.SHORTFALL_COLS)
    C.write_tsv(os.path.join(study, "exclusion.tsv"), ex_rows, ST.EXCL_COLS)
    C.write_tsv(os.path.join(study, "cells.tsv.gz"), cells, ST.CELL_COLS)
    C.write_json(os.path.join(study, "lineages.json"), lin)
    with open(os.path.join(study, "targets.txt"), "w") as fh:
        fh.write("".join(p + "\n" for p in targets))
    C.write_json(os.path.join(study, "config.json"), dict(
        pilot=False, ladder=[150, 300], windows_per_genome=3, n_genomes=N_SRC,
        n_targets=len(targets), targets_all_panel=True, variants=ST.VARIANTS,
        inputs=dict(contigs_dir=cdir)))
    R.write_report(study, png=False)
    pg = str(tmp_path / "pgfam_panel.json")
    pgf = {}
    for k in range(N_SRC):
        pgf[_src(k)] = list(range(0, 100))
        pgf[_sib(k)] = list(range(0, 100))
        pgf[_rel(k)] = list(range(10, 110))                   # F1 vs the source: 0.9
    C.write_json(pg, {"genomes": pgf})
    return dict(study=study, pgfams=pg, arm=str(tmp_path / "arm"))


def _write_toy_paf(arm):
    """Per pair of source k (k != NO_HIT): every mate hits the source (primary) and its sibling;
    the relative is hit by both mates (pairs i % 4 in {0, 1}), by mate 1 end to end (i % 4 ==
    2: covers 150 of 300 = cov_min) or by mate 1 over 140 bp only (i % 4 == 3: no hit covers)."""
    with gzip.open(os.path.join(arm, "hits.paf.gz"), "wt") as fh:
        for r in C.read_tsv(os.path.join(arm, "pairs.tsv")):
            src, i = RA.split_pair(r["pair"])
            k = int(src.split(".")[0]) - 1000
            if k == NO_HIT:
                continue
            for mate in ("1", "2"):
                q = f"{r['pair']}/{mate}"
                fh.write(_paf_line(q, 150, src, 0, 150, 150, 300, 140, "P"))
                fh.write(_paf_line(q, 150, _sib(k), 0, 150, 149, 296, 138))
                if i % 4 in (0, 1):
                    fh.write(_paf_line(q, 150, _rel(k), 0, 150, 140, 220, 60))
                elif mate == "1" and i % 4 == 2:
                    fh.write(_paf_line(q, 150, _rel(k), 0, 150, 140, 220, 60))
                elif mate == "1":
                    fh.write(_paf_line(q, 150, _rel(k), 10, 150, 131, 200, 55))


def test_toy_arm_prepare_score_report(toy):
    study, arm = toy["study"], toy["arm"]
    RA.main(["prepare", "--work", arm, "--study", study, "--pairs", str(N_PAIRS)])
    cfg = RA.read_config(arm)
    assert (cfg["n_genomes"], cfg["n_pairs"], cfg["genomes_are_common_set"]) == \
        (N_SRC, N_SRC * N_PAIRS, True)
    assert cfg["targets_all_panel"] and cfg["n_targets"] == 3 * N_SRC
    assert cfg["mm_extra"] == list(RA.READ_STUDY_MM_EXTRA)
    assert len(dict((n, s) for n, _, s in C.read_fasta(os.path.join(arm, "pairs.fa")))) == \
        2 * N_SRC * N_PAIRS
    # the pairs are the simulator's, seeded per (genome, pair)
    first = C.read_tsv(os.path.join(arm, "pairs.tsv"))[0]
    seq = [s for n, _, s in C.read_fasta(os.path.join(arm, "pairs.fa"))][:2]
    i, m1, m2, t = RA.simulate_genome_pairs(
        first["src"], F.load_contigs(os.path.join(os.path.dirname(arm), "contigs",
                                                  first["src"] + ".fna")), 1)[0]
    assert [m1, m2] == seq and int(first["start"]) == t["start"]
    _write_toy_paf(arm)
    C.write_json(os.path.join(arm, "map.json"), dict(seconds=1.0, paf_lines=0, threads=1,
                                                     split_index="4G", peak_child_rss_gb=0.1,
                                                     finished=C.now_ct()))
    RA.main(["score", "--work", arm, "--pgfams", toy["pgfams"]])
    cells = {(c["variant"], c["fragment"]): c
             for c in C.read_tsv(os.path.join(arm, "cells.tsv.gz"))}
    assert len(cells) == 4 * N_SRC * N_PAIRS
    c = cells[("primary", "1005.1__p0")]                            # both mates hit the relative
    assert (c["outcome"], c["selected"], c["n_hits_raw"], c["n_hits_excluded"], c["n_hits"]) \
        == ("ok", "2005.1", "3", "2", "1")
    assert (c["n_mates_hit"], c["n_mates_anchor"], c["L"], c["window"]) == ("2", "2", "300", "0")
    assert float(c["f1"]) == pytest.approx(0.9) and float(c["best_coverage"]) == 1.0
    assert float(c["best_identity"]) == pytest.approx(round(280 / 300, 4))
    c = cells[("primary", "1005.1__p2")]                            # one mate, end to end
    assert (c["outcome"], c["n_mates_anchor"], float(c["best_coverage"])) == ("ok", "1", 0.5)
    c = cells[("primary", "1005.1__p3")]                            # one mate, 140 bp: < cov_min
    assert (c["outcome"], c["n_hits"]) == ("abstained", "1")
    c = cells[("excl_v4", "1001.1__p0")]                            # V4 removed the relative
    assert (c["outcome"], c["n_hits_excluded"], c["n_hits"]) == ("abstained", "3", "0")
    assert cells[("primary", "1001.1__p0")]["outcome"] == "ok"
    c = cells[("primary", f"{_src(NO_HIT)}__p0")]                   # no PAF row
    assert (c["outcome"], c["n_hits_raw"], c["n_mates_hit"]) == ("abstained", "0", "0")
    sc = C.read_json(os.path.join(arm, "score.json"))
    assert sc["truth_size_mismatches"] == [] and sc["n_pairs"] == N_SRC * N_PAIRS

    rep = RA.write_report(arm)
    n_ans = {"primary": N_SRC - 1, "excl_v4": N_SRC - 1 - V4_EXCLUDES_RELATIVE}
    for v, n in n_ans.items():
        row = rep["rows"][v][RA.LABEL]
        assert row["L"] == 300 and row["n_windows"] == N_SRC * N_PAIRS
        assert row["cond"]["n"] == n and row["pop"]["n"] == N_SRC
        assert row["cond"]["mean_fragment"] == pytest.approx(0.9)
        assert row["cond"]["mean_diff"] == pytest.approx(0.4) and row["cond"]["holds"]
        assert row["window_resolve_rate"] == pytest.approx(n * 6 / (N_SRC * N_PAIRS))
        assert row["single_window_resolve_rate"] == pytest.approx(n * 6 / 8 / N_SRC)
        assert row["genome_answer_rate"] == pytest.approx(n / N_SRC)
        f3 = rep["rows"][v][RA.LABEL_FIRST]                         # pairs 0-2 all resolve
        assert f3["n_windows"] == 3 * N_SRC and f3["single_window_resolve_rate"] == \
            pytest.approx(n / N_SRC)
        assert rep["mates"][v] == dict(n_ok=6 * n, anchor_both_mates=4 * n, anchor_one_mate=2 * n)
        # the verdict is the all-pairs row; the first-3-pairs row is reported beside it
        assert RA.VERDICT_ROW == RA.LABEL
        assert rep["verdict"][v] == dict(row=RA.LABEL, holds=True, estimable=True)
        assert rep["like_for_like"][v] == dict(row=RA.LABEL_FIRST, holds=True, estimable=True)
        # E1 beside it: recomputed on the arm's genomes == the study's report.json common view
        e1 = rep["e1"][v]
        assert e1["matches_report_json"] is True
        assert e1["report_json"][150]["cond"]["n"] == e1["recomputed"][150]["cond"]["n"]
    assert rep["e1"]["excl_v4"]["recomputed"][300]["cond"]["n"] == N_SRC - 2
    assert rep["meta"]["n_pairs_other_len"] == 0 and rep["meta"]["genomes_are_common_set"]
    md = open(os.path.join(arm, "REPORT.md")).read()
    assert "pair 2x150 (sr)" in md and "E1 150 bp window" in md and "non-inferior (holds)" in md
    assert "equal report.json's: yes" in md
    assert rep["meta"]["verdict_row"] == RA.LABEL and rep["meta"]["sub_rate"] == SIM.SUB_RATE
    assert (f"non-inferior (holds) for '{RA.LABEL}' (the verdict row: all {N_PAIRS} pairs of "
            "each genome)") in md
    assert f"Like-for-like row '{RA.LABEL_FIRST}'" in md and "the two rows agree." in md
    assert "simulator's 0.5% substitutions" in md and "exact substrings" in md
    assert "mid_occ 1000 per -I index part" in md
    # a like-for-like row that does not hold is shown beside the verdict, never folded into it
    rep2 = dict(rep, like_for_like=dict(rep["like_for_like"]))
    rep2["like_for_like"]["excl_v4"] = dict(row=RA.LABEL_FIRST, holds=False, estimable=False)
    md2 = RA.markdown(rep2)
    assert "non-inferior (holds) for 'pair 2x150 (sr)'" in md2
    assert "not estimable (n < 20); the two rows DISAGREE." in md2

    ex = RA.explain(arm, "1005.1__p0", pgfams=toy["pgfams"])
    assert ex["selection"]["selected"] == ["2005.1"] and ex["cell"]["outcome"] == "ok"
    assert ex["merged"]["2005.1"]["score"] == 440 and ex["direct"]["f1"] == pytest.approx(0.9)
    assert sorted(ex["per_mate"]["1"]["excluded"]) == ["1005.1", "1005.2"]


def test_toy_arm_prepare_refusals(toy):
    study, arm = toy["study"], toy["arm"]
    wins = C.read_tsv(os.path.join(study, "windows.tsv"))
    C.write_tsv(os.path.join(study, "windows.tsv"),                 # the study changed
                [w for w in wins if not (w["src"] == _src(0) and w["L"] == "300")],
                ST.WINDOW_COLS)
    with pytest.raises(SystemExit, match="n_common"):
        RA.main(["prepare", "--work", arm, "--study", study])
    C.write_tsv(os.path.join(study, "windows.tsv"), wins, ST.WINDOW_COLS)
    cfg = C.read_json(os.path.join(study, "config.json"))
    C.write_json(os.path.join(study, "config.json"), dict(cfg, pilot=True))
    with pytest.raises(SystemExit, match="pilot study"):
        RA.main(["prepare", "--work", arm, "--study", study])


# -------------------------------------------------- post-hoc vs physical, real minimap2
@pytest.mark.skipif(not os.path.exists(C.MINIMAP2), reason="minimap2 not installed")
def test_post_hoc_exclusion_equals_physical_exclusion_with_minimap2(tmp_path):
    """Pairs of genome 1.1 mapped permissively against {1.1, its 3% / 6% variants, an unrelated
    genome}, minus 1.1 after the fact and re-selected with READ_FILTER, give the same per-genome
    hits and selections as production's flags against the targets without 1.1."""
    rng = np.random.default_rng(5)
    a = _seq(rng, 20000)
    genomes = {"1.1": a, "2.1": _mutate(rng, a, 0.03), "3.1": _mutate(rng, a, 0.06),
               "4.1": _seq(rng, 20000)}
    paths = {}
    for g, s in genomes.items():
        paths[g] = str(tmp_path / f"{g}.fna")
        C.write_fasta(paths[g], [(f"{g}|c1", s)])
    recs, pairs = [], {}
    for i, m1, m2, _ in RA.simulate_genome_pairs("1.1", [("1.1|c1", a)], 12):
        p = RA.pair_id("1.1", i)
        recs += [(f"{p}/1", m1), (f"{p}/2", m2)]
        pairs[p] = (len(m1), len(m2))
    qfa = str(tmp_path / "pairs.fa")
    C.write_fasta(qfa, recs)
    perm, phys = str(tmp_path / "perm.paf.gz"), str(tmp_path / "phys.paf.gz")
    F.map_fragments(qfa, [paths[g] for g in sorted(paths)], perm, preset=RA.PRESET, threads=1,
                    split_index=None, extra=RA.READ_STUDY_MM_EXTRA)
    F.map_fragments(qfa, [paths[g] for g in sorted(paths) if g != "1.1"], phys,
                    preset=RA.PRESET, threads=1, split_index=None, extra=RA.STUDY_PRODUCTION_READ_MM_EXTRA)
    a_ = {p: m for p, m, _ in RA.iter_pair_blocks(perm, pairs)}
    b_ = {p: m for p, m, _ in RA.iter_pair_blocks(phys, pairs)}
    n_rel = 0
    for p in pairs:
        hs, _ = RA.pair_hits(a_[p], 300, {"1.1"})
        hp, _ = RA.pair_hits(b_[p], 300, filt=None)
        key = lambda h: {g: (x["score"], x["matches"], x["aligned_len"]) for g, x in h.items()}  # noqa: E731
        assert key(hs) == key(hp), p
        sel = [F.selected_gids(F.select_fragment(F.to_record(p, 300, h, None), F.FRAGMENT_KNOBS))
               for h in (hs, hp)]
        assert sel[0] == sel[1], p
        n_rel += "2.1" in hs
    assert n_rel >= 10                       # the 3% variant is found once the source is gone


@pytest.mark.skipif(not os.path.exists(C.MINIMAP2), reason="minimap2 not installed")
def test_post_hoc_exclusion_departs_from_physical_where_excluded_copies_cross_sr_mid_occ(
        tmp_path):
    """Documents the limit of the post-hoc path (module docstring): sr's fixed occurrence cutoff
    (minimap2 2.28 -x sr: mid_occ 1000 per index part). Source 1.1 holds a 300 bp region R once;
    kept relative 2.1 holds R with two substitutions per mate; excluded genome 3.1 holds n
    exact copies of R; the pair is R's two ends. The minimizers 2.1 shares with R occur n + 2
    times in the permissive index, the others n + 1 times. n = 998: 1000, kept, and post hoc
    equals physical. n = 999: 1001, so the permissive map drops exactly the seeds 2.1 needs,
    still finds 1.1 and 3.1 through the others (no re-chaining) and loses 2.1 with no mate at
    the -N 1000 cap: silent. Production (2.1 and 4.1 only) finds it. n = 1001: the permissive
    -N 1000 cap binds as well, which `capped` does flag."""
    rng = np.random.default_rng(7)
    r = _seq(rng, 300)
    k = list(r)
    for i in (70, 75, 220, 225):                                     # two per mate
        k[i] = {"A": "C", "C": "G", "G": "T", "T": "A"}[k[i]]
    genomes = {"1.1": _seq(rng, 2000) + r + _seq(rng, 2000),
               "2.1": _seq(rng, 2000) + "".join(k) + _seq(rng, 2000),
               "4.1": _seq(rng, 4300)}
    spacers = [_seq(rng, 60) for _ in range(1001)]
    pairs = {"1.1__p0": (150, 150)}
    qfa = str(tmp_path / "pairs.fa")
    C.write_fasta(qfa, [("1.1__p0/1", r[:150]), ("1.1__p0/2", _rc(r[150:]))])
    cap = ST._n_cap(RA.READ_STUDY_MM_EXTRA)
    got = {}
    for n in (998, 999, 1001):
        d = tmp_path / f"n{n}"
        d.mkdir()
        paths = {}
        for g, s in dict(genomes, **{"3.1": "".join(r + spacers[i] for i in range(n))}).items():
            paths[g] = str(d / f"{g}.fna")
            C.write_fasta(paths[g], [(f"{g}|c1", s)])
        perm, phys = str(d / "perm.paf.gz"), str(d / "phys.paf.gz")
        F.map_fragments(qfa, [paths[g] for g in sorted(paths)], perm, preset=RA.PRESET,
                        threads=1, split_index=None, extra=RA.READ_STUDY_MM_EXTRA)
        F.map_fragments(qfa, [paths["2.1"], paths["4.1"]], phys, preset=RA.PRESET, threads=1,
                        split_index=None, extra=RA.STUDY_PRODUCTION_READ_MM_EXTRA)
        a = {p: m for p, m, _ in RA.iter_pair_blocks(perm, pairs)}["1.1__p0"]
        b = {p: m for p, m, _ in RA.iter_pair_blocks(phys, pairs)}["1.1__p0"]
        hs, info = RA.pair_hits(a, 300, {"1.1", "3.1"})
        hp, _ = RA.pair_hits(b, 300, filt=None)
        sel = [F.selected_gids(F.select_fragment(F.to_record("1.1__p0", 300, h, None),
                                                 F.FRAGMENT_KNOBS)) for h in (hs, hp)]
        capped = any(sum(1 for x in bl if x.tp == "S") >= cap for bl in a.values())
        got[n] = (sorted(info["raw"]), sorted(hs), sel, capped)
        assert sorted(hp) == ["2.1"] and hp["2.1"]["n_mates"] == 2      # production finds it
        with gzip.open(perm, "rt") as fh:                    # nor does the PAF's rl tag show it
            rl = {t for line in fh for t in line.rstrip("\n").split("\t")[12:]
                  if t.startswith("rl:i:")}
        assert rl == {"rl:i:0"}, (n, rl)
    assert got[998] == (["1.1", "2.1", "3.1"], ["2.1"], [["2.1"], ["2.1"]], False)
    assert got[999] == (["1.1", "3.1"], [], [[], ["2.1"]], False)     # lost, nothing flags it
    assert got[1001] == (["1.1", "3.1"], [], [[], ["2.1"]], True)     # the cap: flagged


# --------------------------------------------------------------------------- launcher
def _launcher_env(tmp_path, mem_gb, active=False):
    study = tmp_path / "study"
    study.mkdir(exist_ok=True)
    (study / "report.json").write_text("{}\n")
    meminfo = tmp_path / "meminfo"
    meminfo.write_text(f"MemTotal: 263000000 kB\nMemAvailable: {int(mem_gb * 1048576)} kB\n")
    fake_run = tmp_path / "systemd-run"
    fake_run.write_text(f"#!/bin/sh\nprintf '%s\\n' \"$@\" > {tmp_path}/args\n")
    fake_ctl = tmp_path / "systemctl"
    fake_ctl.write_text(f"#!/bin/sh\nexit {0 if active else 3}\n")
    for f in (fake_run, fake_ctl):
        f.chmod(0o755)
    return dict(_clean_env(), STUDY=str(study), W=str(tmp_path / "arm"), MEMINFO=str(meminfo),
                SYSTEMD_RUN=str(fake_run), SYSTEMCTL=str(fake_ctl), PY=sys.executable,
                PRFBA=C.PRFBA)


def _clean_env():
    """The caller's environment without the launcher's own knobs."""
    return {k: v for k, v in os.environ.items()
            if k not in ("MEM_CAP_GB", "THREADS", "SPLIT", "KEEP_FREE_GB", "UNIT", "DRY_RUN",
                         "W", "STUDY", "PY", "PRFBA", "MEMINFO", "SYSTEMD_RUN", "SYSTEMCTL")}


def _launch(env, *args):
    return subprocess.run(["bash", LAUNCHER, *args], env=env, capture_output=True, text=True)


def test_launcher_guards_and_unit_command(tmp_path):
    assert subprocess.run(["bash", "-n", LAUNCHER]).returncode == 0
    env = _launcher_env(tmp_path, 80)                     # < 44 + 40
    r = _launch(env)
    assert r.returncode == 1 and "not launching" in r.stderr and "needs 84 GB" in r.stderr
    assert not os.path.exists(tmp_path / "args")
    for bad in (dict(THREADS="17"), dict(SPLIT="8G"), dict(SPLIT="4x"), dict(KEEP_FREE_GB="30"),
                # not whole numbers: '[' would error inside the if and let the launch through
                dict(THREADS="abc"), dict(THREADS="0x10"), dict(THREADS=" 12"),
                dict(KEEP_FREE_GB="x"), dict(MEM_CAP_GB="4x"), dict(MEM_CAP_GB="44.5")):
        r = _launch(dict(_launcher_env(tmp_path, 200), **bad))
        assert r.returncode == 2, bad
        assert not os.path.exists(tmp_path / "args"), bad
    r = _launch(_launcher_env(tmp_path, 200, active=True))
    assert r.returncode == 1 and "already active" in r.stderr
    r = _launch(_launcher_env(tmp_path, 90))
    assert r.returncode == 0, r.stderr
    args = (tmp_path / "args").read_text().split("\n")
    for want in ("--user", "--collect", "LimitNOFILE=1048576", "Nice=10", "MemoryMax=44G",
                 "MemorySwapMax=0", "THREADS=12", "SPLIT=4G", "MEM_CAP_GB=44", "KEEP_FREE_GB=40",
                 "lenstudy-readarm", "--stages"):
        assert want in args, want
    i = args.index("nice")
    assert args[i:i + 4] == ["nice", "-n", "10", "bash"] and args[i + 4] == LAUNCHER
    assert "MemoryMax=44G" in r.stdout or "MemoryMax 44G" in r.stdout


def test_launcher_stages_skip_finished_outputs(tmp_path):
    w = tmp_path / "arm"
    log = tmp_path / "calls"
    fake_py = tmp_path / "py"
    fake_py.write_text("#!/bin/bash\n"
                       f"echo \"$3\" >> {log}\n"            # -m <module> <subcommand>
                       "case \"$3\" in\n"
                       f"  prepare) touch {w}/config.json; echo x > {w}/config.json ;;\n"
                       f"  map) echo x > {w}/hits.paf.gz ;;\n"
                       f"  score) echo x > {w}/cells.tsv.gz ;;\n"
                       "esac\n")
    fake_py.chmod(0o755)
    env = dict(_clean_env(), W=str(w), PY=str(fake_py), MEM_CAP_GB="44", PRFBA=C.PRFBA)
    assert _launch(env, "--stages").returncode == 0
    assert log.read_text().split() == ["prepare", "map", "score", "report"]
    assert _launch(env, "--stages").returncode == 0                 # resume: report only
    assert log.read_text().split() == ["prepare", "map", "score", "report", "report"]
    run_log = (w / "run.log").read_text()
    assert "--min-free-gb 40 --expect-gb 44" in run_log and "--split-index 4G" in run_log
    for s in ("prepare", "map", "score"):
        assert f"start: {s}: " in run_log and f"end: {s} (exit 0)" in run_log
    assert run_log.count("end: report (exit 0)") == 2 and "failed" not in run_log


def test_launcher_stages_log_a_failed_stage_by_name_and_stop(tmp_path):
    w = tmp_path / "arm"
    log = tmp_path / "calls"
    fake_py = tmp_path / "py"
    fake_py.write_text("#!/bin/bash\n"
                       f"echo \"$3\" >> {log}\n"
                       "case \"$3\" in\n"
                       f"  prepare) echo x > {w}/config.json ;;\n"
                       "  map) exit 3 ;;\n"
                       "esac\n")
    fake_py.chmod(0o755)
    env = dict(_clean_env(), W=str(w), PY=str(fake_py), MEM_CAP_GB="44", PRFBA=C.PRFBA)
    r = _launch(env, "--stages")
    assert r.returncode == 3
    assert log.read_text().split() == ["prepare", "map"]             # score / report not run
    run_log = (w / "run.log").read_text()
    assert "end: prepare (exit 0)" in run_log and "failed: map (exit 3)" in run_log
    assert "end: map" not in run_log and "start: score" not in run_log


def test_map_memory_guard_is_on_by_default_for_a_full_arm(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(ST, "mem_available_gb", lambda: 80.0)
    monkeypatch.setattr(F, "map_fragments", lambda *a, **k: calls.append(k) or {"seconds": 0})
    for pilot in (False, True):
        w = tmp_path / ("pilot" if pilot else "full")
        w.mkdir()
        C.write_json(str(w / "config.json"), dict(pilot=pilot))
        (w / "targets.txt").write_text("")
        if pilot:                                       # <= 0.4 Gbp of targets: no default guard
            RA.main(["map", "--work", str(w), "--split-index", "200M"])
            assert len(calls) == 1 and calls[0]["extra"] == RA.READ_STUDY_MM_EXTRA
            continue
        with pytest.raises(SystemExit, match="only 80 GB available.*44 GB and 40 GB"):
            RA.main(["map", "--work", str(w)])          # 80 < 44 + 40
        assert not calls
        RA.main(["map", "--work", str(w), "--min-free-gb", "0"])        # explicitly off
        RA.main(["map", "--work", str(w), "--expect-gb", "30"])         # 80 >= 30 + 40
        assert len(calls) == 2
        calls.clear()
