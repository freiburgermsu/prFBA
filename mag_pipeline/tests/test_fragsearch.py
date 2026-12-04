"""fragsearch, the fragment search engine of steps 7-8, on toy data: three random genomes
(100.1 in two contigs, 200.1, 300.1) plus mutated copies of 100.1 at 2% (100.2), 8% (100.4) and
15% (100.3) substitutions. The minimap2 and skani tests run the real binaries
(common.MINIMAP2 / common.SKANI) on 0.36 Mbp of targets with 1-2 threads (seconds).

Run from prFBA/:
    ~/Documents/py_venv/bin/python -m pytest -q mag_pipeline/tests/test_fragsearch.py
"""
import gzip
import json
import os
import random

import pytest

from mag_pipeline import common as C
from mag_pipeline import fragsearch as F

HAVE_MM2 = os.access(C.MINIMAP2, os.X_OK)
HAVE_SKANI = os.access(C.SKANI, os.X_OK)


def _rand(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(seq, rate, rng):
    out = list(seq)
    for i, b in enumerate(out):
        if rng.random() < rate:
            out[i] = rng.choice([x for x in "ACGT" if x != b])
    return "".join(out)


@pytest.fixture(scope="module")
def toy(tmp_path_factory):
    d = tmp_path_factory.mktemp("toy_genomes")
    rng = random.Random(20261203)
    G = {"100.1": [("c1", _rand(rng, 40000)), ("c2", _rand(rng, 20000))],
         "200.1": [("c1", _rand(rng, 60000))],
         "300.1": [("c1", _rand(rng, 60000))]}
    for gid, rate in (("100.2", 0.02), ("100.4", 0.08), ("100.3", 0.15)):
        G[gid] = [(n, _mutate(s, rate, rng)) for n, s in G["100.1"]]
    paths = {}
    for gid, contigs in G.items():
        p = str(d / f"{gid}.fna")
        # 300.1 keeps bare contig names: map_fragments must rename them on the fly
        C.write_fasta(p, [(n if gid == "300.1" else f"{gid}|{n}", s) for n, s in contigs])
        paths[gid] = p
    return dict(dir=d, genomes=G, paths=paths)


def _queries(toy, path, lengths, n=3, seed="t|100.1"):
    q = []
    for L in lengths:
        for w in F.sample_windows(toy["paths"]["100.1"], L, n, seed)["windows"]:
            q.append((f"100.1__L{L}__w{w['window']}", w["seq"]))
    C.write_fasta(path, q)
    return q


# ---------------------------------------------------------------------------- windows
def test_window_u_is_deterministic_and_in_range():
    a = [F.window_u("k|g", i) for i in range(5)]
    assert a == [F.window_u("k|g", i) for i in range(5)]
    assert all(0 <= x < 1 for x in a)
    assert a != [F.window_u("k|h", i) for i in range(5)]


def test_sample_windows_deterministic_with_the_same_u_at_every_L(toy):
    p = toy["paths"]["100.1"]
    contigs = F.load_contigs(p)
    seqs = dict(contigs)
    for L in (150, 1000, 20000, 30000):
        a = F.sample_windows(p, L, 3, "seed|100.1")
        assert a == F.sample_windows(p, L, 3, "seed|100.1", contigs=contigs)
        elig = [(n, s) for n, s in contigs if len(s) >= L]
        S = sum(len(s) - L + 1 for _, s in elig)
        assert a["eligible_starts"] == S and a["n_eligible_contigs"] == len(elig)
        assert a["reason"] is None and len(a["windows"]) == 3
        for w in a["windows"]:
            # window i starts at floor(u_i * S) of the concatenated eligible start space
            u = (w["window"] + F.window_u("seed|100.1", w["window"])) / 3
            pos, off = min(int(u * S), S - 1), 0
            for n, s in elig:
                span = len(s) - L + 1
                if pos < off + span:
                    assert (w["contig"], w["start"]) == (n, pos - off)
                    break
                off += span
            assert w["bp"] == L == w["end"] - w["start"] == len(w["seq"]) == w["acgt_bp"]
            assert w["seq"] == seqs[w["contig"]][w["start"]:w["end"]]
    # contigs shorter than L are not eligible (100.1 = 40 kb + 20 kb)
    assert {w["contig"] for w in F.sample_windows(p, 30000, 3, "x")["windows"]} == {"100.1|c1"}
    assert (F.sample_windows(p, 1000, 3, "other")["windows"]
            != F.sample_windows(p, 1000, 3, "seed|100.1")["windows"])


def test_sample_windows_shortfalls_and_acgt(tmp_path):
    p = str(tmp_path / "500.1.fna")
    C.write_fasta(p, [("500.1|a", "ACGT" * 250), ("500.1|b", "A" * 300 + "N" * 200)])
    r = F.sample_windows(p, 2000, 3, "k")
    assert r["windows"] == [] and r["reason"] == "no_contig_ge_L"
    r = F.sample_windows(p, 1000, 3, "k")           # one eligible start: the windows coincide
    assert len(r["windows"]) == 1 and r["reason"] == "duplicate_windows"
    assert r["eligible_starts"] == 1 and r["n_requested"] == 3
    q = str(tmp_path / "501.1.fna")
    C.write_fasta(q, [("501.1|b", "A" * 300 + "N" * 200)])
    w = F.sample_windows(q, 500, 1, "k")["windows"][0]
    assert (w["bp"], w["acgt_bp"]) == (500, 300)
    with pytest.raises(ValueError):
        F.sample_windows(p, 0, 3, "k")


# ------------------------------------------------------------------------- PAF helpers
def test_fix_headers_renames_only_when_needed():
    ok = b">600.1|c1 desc\nACGT\n>600.1|c2\nGG\n"
    assert F._fix_headers(ok, "600.1") == (ok, 2, 0)
    data = b">600.1|c1 desc\nACGT\n>c2 other words\nGGCC\n>600.1x\nAC\n"
    out, n, ren = F._fix_headers(data, "600.1")
    assert (n, ren) == (3, 2)
    assert out == b">600.1|c1\nACGT\n>600.1|c2\nGGCC\n>600.1|600.1x\nAC\n"


def test_strip_tags_drops_cigar_cs_md_only():
    line = (b"q\t100\t0\t100\t+\tt\t1000\t0\t100\t99\t100\t60\tNM:i:1\tms:i:190\t"
            b"cg:Z:100M\tcs:Z::50*ag:49\n")
    assert F._strip_tags(line) == b"q\t100\t0\t100\t+\tt\t1000\t0\t100\t99\t100\t60\tNM:i:1\tms:i:190\n"
    plain = b"q\t100\t0\t100\t+\tt\t1000\t0\t100\t99\t100\t60\tNM:i:1\n"
    assert F._strip_tags(plain) is plain


def B(target, qs, qe, *, AS, s1=None, ms=None, matches=None, blen=None, tp="P", ts=0):
    blen = qe - qs if blen is None else blen
    matches = blen if matches is None else matches
    return F.Block(target, F.genome_of(target), qs, qe, "+", ts, ts + qe - qs, matches, blen,
                   60, tp, AS, AS if ms is None else ms, AS if s1 is None else s1)


def _paf_line(q, qlen, qs, qe, target, matches, blen, *, tp="P", AS=None, s1=None):
    AS = 2 * matches - blen if AS is None else AS
    f = [q, qlen, qs, qe, "+", target, 100000, 0, qe - qs, matches, blen, 60,
         f"NM:i:{blen - matches}", f"tp:A:{tp}", f"AS:i:{AS}", f"ms:i:{AS}",
         f"s1:i:{AS // 2 if s1 is None else s1}", "cg:Z:10M"]
    return "\t".join(map(str, f)) + "\n"


def test_aggregate_blocks_union_identity_score_and_overlap_removal():
    bl = [B("700.1|a", 0, 600, AS=1100, matches=590),
          B("700.1|b", 580, 1000, AS=700, matches=380),   # 20 bp overlap <= 10% of 420: kept
          B("700.1|c", 0, 600, AS=900, matches=560),      # the same region again (paralog): dropped
          B("700.1|d", 500, 1000, AS=650, matches=480),   # 100 bp overlap > 10% of 500: dropped
          B("800.1|a", 100, 400, AS=500, matches=270)]
    h = F.aggregate_blocks(bl)
    assert set(h) == {"700.1", "800.1"}
    a = h["700.1"]
    assert (a["aligned_len"], a["n_blocks"], a["score"], a["matches"]) == (1000, 2, 1800, 970)
    assert a["identity"] == pytest.approx(970 / 1020)
    assert h["800.1"] == dict(aligned_len=300, identity=0.9, score=500, matches=270, n_blocks=1)


def test_aggregate_blocks_identity_and_coverage_exclude_gaps():
    # one block: 1,000 query bp against 800 target bp in 1,050 columns -> M = 750 aligned pairs,
    # I = 250 inserted query bases, D = 50 deleted ones; 720 matches
    g = F.Block("900.1|a", "900.1", 0, 1000, "+", 0, 800, 720, 1050, 60, "P", 900, 900, 900)
    assert F.aligned_columns(g) == 750
    h = F.aggregate_blocks([g])["900.1"]
    assert h["identity"] == pytest.approx(720 / 750)          # not 720 / 1050 = 0.686
    assert h["aligned_len"] == 750                            # not the 1,000-bp query span
    # two blocks: aligned_len is capped by the union of the query intervals
    g2 = F.Block("900.1|b", "900.1", 1000, 1400, "+", 900, 1300, 396, 400, 60, "P", 780, 780, 780)
    h = F.aggregate_blocks([g, g2])["900.1"]
    assert (h["aligned_len"], h["matches"]) == (1150, 1116)
    assert h["identity"] == pytest.approx(1116 / 1150)
    assert F.aligned_columns(F.Block("t|x", "t", 0, 10, "+", 0, 10, 0, 50, 0, "S", 0, 0, 0)) == 0


def test_parse_paf_exclusion_counts_and_missing_fragments(tmp_path):
    p = str(tmp_path / "x.paf.gz")
    with gzip.open(p, "wt") as fh:
        fh.write(_paf_line("fA", 1000, 0, 1000, "1.1|c", 1000, 1000, AS=2000))
        fh.write(_paf_line("fA", 1000, 0, 1000, "2.1|c", 950, 1000, tp="S"))
        fh.write(_paf_line("fA", 1000, 0, 400, "3.1|c", 390, 400, tp="S"))
        fh.write(_paf_line("fB", 2000, 0, 2000, "2.1|c", 1990, 2000))
    out = F.parse_paf(p)
    assert set(out) == {"fA", "fB"}
    assert (out["fA"]["length"], out["fA"]["n_blocks"], out["fA"]["n_secondary"]) == (1000, 3, 2)
    assert out["fA"]["hits"]["2.1"]["identity"] == pytest.approx(0.95)
    assert out["fA"]["hits"]["3.1"]["aligned_len"] == 400
    ex = F.parse_paf(p, exclude=lambda q: {"1.1", "2.1"} if q == "fA" else set())
    assert set(ex["fA"]["hits"]) == {"3.1"} and ex["fA"]["n_excluded_blocks"] == 2
    assert set(ex["fB"]["hits"]) == {"2.1"} and ex["fB"]["n_excluded_blocks"] == 0
    bad = str(tmp_path / "bad.paf")
    with open(bad, "w") as fh:
        fh.write(_paf_line("fA", 1000, 0, 1000, "1.1|c", 1000, 1000))
        fh.write(_paf_line("fB", 1000, 0, 1000, "1.1|c", 1000, 1000))
        fh.write(_paf_line("fA", 1000, 0, 1000, "2.1|c", 1000, 1000, tp="S"))
    with pytest.raises(ValueError):
        list(F.iter_paf(bad))
    # read scale: no global set of query names; the caller checks the order itself
    assert [q for q, _, _ in F.iter_paf(bad, check_contiguous=False)] == ["fA", "fB", "fA"]


def test_iter_paf_refuses_two_sequences_sharing_a_name(tmp_path):
    p = str(tmp_path / "mates.paf")
    with open(p, "w") as fh:     # SRA-style mates: both named r1, each with its own primary
        fh.write(_paf_line("r1", 150, 0, 150, "1.1|c", 150, 150, AS=300))
        fh.write(_paf_line("r1", 150, 0, 148, "1.1|c", 148, 148, AS=296))
    with pytest.raises(ValueError, match="share this name"):
        list(F.iter_paf(p))
    with pytest.raises(ValueError, match="share this name"):     # the guard of parse_paf too
        F.parse_paf(p)
    other = str(tmp_path / "other.paf")
    with open(other, "w") as fh:  # primaries to different genomes over the same bases (hand-made
        # test PAFs mark every line primary; aggregation is per genome, so nothing collapses);
        # lines without a tp tag (read as primary) are not checked
        fh.write(_paf_line("c5", 2500, 0, 2500, "100.1|c", 2475, 2500))
        fh.write(_paf_line("c5", 2500, 0, 2500, "200.1|c", 2250, 2500))
        for _ in range(2):
            fh.write("\t".join(map(str, ["c6", 900, 0, 900, "+", "300.1|c", 100000, 0, 900, 880,
                                          900, 60])) + "\n")
    assert {q: sorted(F.parse_paf(other)[q]["hits"]) for q in ("c5", "c6")} == {
        "c5": ["100.1", "200.1"], "c6": ["300.1"]}
    ok = str(tmp_path / "ok.paf")
    with open(ok, "w") as fh:    # distinct mate names; a split (supplementary) primary; a secondary
        fh.write(_paf_line("r1/1", 150, 0, 150, "1.1|c", 150, 150, AS=300))
        fh.write(_paf_line("r1/2", 150, 0, 150, "1.1|c", 150, 150, AS=300))
        fh.write(_paf_line("c1", 5000, 0, 3000, "1.1|c", 3000, 3000))
        fh.write(_paf_line("c1", 5000, 2900, 5000, "2.1|c", 2100, 2100))
        fh.write(_paf_line("c1", 5000, 0, 3000, "3.1|c", 2900, 3000, tp="S"))
    assert [q for q, _, _ in F.iter_paf(ok)] == ["r1/1", "r1/2", "c1"]
    assert set(F.parse_paf(ok)["c1"]["hits"]) == {"1.1", "2.1", "3.1"}


# ----------------------------------------------------------------------- emulation
def test_emulate_mm_filter_selection_without_the_excluded_genome():
    self_ = B("100.1|c", 0, 5000, AS=10000, s1=5000)
    relA = B("100.2|c", 0, 5000, AS=9000, s1=3000, tp="S")    # 0.60 x self: kept either way
    relB = B("100.3|c", 0, 5000, AS=6000, s1=1600, tp="S")    # 0.32 x self, 0.53 x relA
    relC = B("100.4|c", 0, 5000, AS=4000, s1=1000, tp="S")    # 0.20 x self, 0.33 x relA
    other = B("200.1|c", 5200, 6000, AS=300, s1=200)          # no overlap: its own primary
    allb = [relC, other, relA, self_, relB]
    kept = F.emulate_mm_filter(allb, **F.PRODUCTION_FILTER)
    assert {b.genome for b in kept} == {"100.1", "100.2", "200.1"}
    kept = F.emulate_mm_filter([b for b in allb if b.genome != "100.1"], **F.PRODUCTION_FILTER)
    assert {b.genome for b in kept} == {"100.2", "100.3", "200.1"}       # relB was shadowed
    # best_n: at most 50 secondaries, the best by chain score
    prim = B("900.1|p", 0, 1000, AS=2000, s1=1000)
    secs = [B(f"{901 + i}.1|s", 0, 1000, AS=1800 - i, s1=900 - i, tp="S") for i in range(60)]
    kept = F.emulate_mm_filter(secs + [prim], **F.PRODUCTION_FILTER)
    assert kept[0] is prim and len(kept) == 51
    assert {b.genome for b in kept[1:]} == {f"{901 + i}.1" for i in range(50)}
    # min_diff: a secondary within 30 of its parent's chain score is kept whatever the ratio
    p40 = B("1.1|a", 0, 100, AS=80, s1=40)
    assert len(F.emulate_mm_filter([p40, B("2.1|a", 0, 100, AS=30, s1=15)],
                                   **F.PRODUCTION_FILTER)) == 2
    assert len(F.emulate_mm_filter([p40, B("2.1|a", 0, 100, AS=30, s1=9)],
                                   **F.PRODUCTION_FILTER)) == 1


@pytest.mark.skipif(not HAVE_MM2, reason=f"minimap2 not found at {C.MINIMAP2}")
def test_map_split_index_and_post_hoc_exclusion_equal_physical_exclusion(toy, tmp_path):
    qfa = str(tmp_path / "q.fa")
    q = _queries(toy, qfa, (300, 1000, 5000))
    w = F.sample_windows(toy["paths"]["300.1"], 1000, 1, "t|300.1")["windows"][0]
    C.write_fasta(qfa, q + [("300.1__L1000__w0", w["seq"])])      # hits the renamed records
    allp = [toy["paths"][g] for g in sorted(toy["paths"])]
    study = str(tmp_path / "study.paf.gz")
    s = F.map_fragments(qfa, allp, study, threads=2, split_index="100k", extra=F.STUDY_MM_EXTRA)
    assert s["n_target_files"] == 6 and s["target_records_renamed"] == 1 and s["paf_lines"] > 0
    assert "--split-prefix" in s["cmd"] and not os.path.exists(str(tmp_path / f".mm2split.{os.getpid()}"))
    with gzip.open(study, "rt") as fh:
        lines = fh.read().splitlines()
    assert {x.split("\t")[5].split("|")[0] for x in lines} <= set(toy["paths"])
    assert "300.1|c1" in {x.split("\t")[5] for x in lines}
    assert not any(t in x for x in lines for t in ("\tcg:Z:", "\tcs:Z:", "\tMD:Z:"))
    # a four-part split index gives the hits of a one-part index (both with --split-prefix)
    single = str(tmp_path / "single.paf.gz")
    s1 = F.map_fragments(qfa, allp, single, threads=2, split_index=None, extra=F.STUDY_MM_EXTRA)
    assert "--split-prefix" in s1["cmd"]
    study_hits = {q: r["hits"] for q, r in F.parse_paf(study).items()}
    assert {q: r["hits"] for q, r in F.parse_paf(single).items()} == study_hits
    long_q = [q for q in study_hits if q.startswith("100.1__") and "__L300__" not in q]
    assert len(long_q) == 6 and all(len(study_hits[q]) == 4 for q in long_q)
    # why --split-prefix is forced: without it minimap2 2.28's rank filter drops the 8% and 15%
    # relatives of >= 500-bp windows that have a self hit and a 2% copy (module docstring)
    raw = str(tmp_path / "whole.paf")
    cat = str(tmp_path / "all.fa")
    with open(cat, "wb") as out:
        for g in sorted(toy["paths"]):
            with open(toy["paths"][g], "rb") as fh:
                out.write(F._fix_headers(fh.read(), g)[0])
    C.run([C.MINIMAP2, "-x", "map-ont", *F.STUDY_MM_EXTRA, "-t", "1", "-o", raw, cat, qfa],
          log_path=raw + ".log")
    whole = {q: set(r["hits"]) for q, r in F.parse_paf(raw).items()}
    assert all(whole[q] == {"100.1", "100.2"} for q in long_q)
    assert all(whole[q] == set(study_hits[q]) for q in study_hits if "__L300__" in q)  # < 500 bp
    # the self-hit shadow: with the frozen flags and the source among the targets, the 8% and
    # 15% relatives are (almost) never written
    prod = str(tmp_path / "prod.paf.gz")
    F.map_fragments(qfa, allp, prod, threads=2, split_index=None, extra=F.PRODUCTION_MM_EXTRA)
    shadow = F.parse_paf(prod, exclude={"100.1", "100.2", "100.4"})
    assert not any(r["hits"] for q, r in shadow.items() if q.startswith("100.1__"))
    # post-hoc exclusion + emulation of the permissive run = mapping without those genomes
    for ex in ({"100.1"}, {"100.1", "100.2"}, {"100.1", "100.2", "100.4"}):
        phys = str(tmp_path / f"phys{len(ex)}.paf.gz")
        F.map_fragments(qfa, [toy["paths"][g] for g in sorted(toy["paths"]) if g not in ex], phys,
                        threads=2, split_index=None, extra=F.PRODUCTION_MM_EXTRA)
        want = {q: r["hits"] for q, r in F.parse_paf(phys).items()}
        got = {q: r["hits"] for q, r in F.parse_paf(study, exclude=ex,
                                                     emulate=F.PRODUCTION_FILTER).items()
               if r["hits"]}
        assert got == want and len(want) >= 9 + (len(ex) < 3)
    assert want.pop("300.1__L1000__w0").keys() == {"300.1"}
    assert len(want) >= 8 and all(set(h) == {"100.3"} for h in want.values())
    assert all(0.80 <= h["100.3"]["identity"] <= 0.90 for h in want.values())


def test_map_fragments_refuses_a_whole_index_above_the_limit(toy, tmp_path):
    with pytest.raises(ValueError):
        F.map_fragments(str(tmp_path / "q.fa"), [toy["paths"]["100.1"]],
                        str(tmp_path / "x.paf.gz"), split_index=None, max_single_index_bp=1000)


def test_size_bp_and_explicit_part_sizes_above_the_limit(toy, tmp_path):
    assert F.size_bp("4G") == 4e9 and F.size_bp("100k") == 1e5 and F.size_bp("2.5m") == 2.5e6
    assert F.size_bp(5000) == 5000
    for bad in ("4 GB", "4T", "", "-1G"):
        with pytest.raises(ValueError):
            F.size_bp(bad)
    allp = [toy["paths"][g] for g in sorted(toy["paths"])]         # ~0.36 MB of targets
    for split in ("10M", "200k"):     # a part larger than the limit (or all targets) is refused
        with pytest.raises(ValueError, match="index part"):
            F.map_fragments(str(tmp_path / "q.fa"), allp, str(tmp_path / "x.paf.gz"),
                            split_index=split, max_single_index_bp=100_000)
    assert not os.path.exists(str(tmp_path / "x.paf.gz"))


@pytest.mark.skipif(not HAVE_MM2, reason=f"minimap2 not found at {C.MINIMAP2}")
def test_map_fragments_parts_at_the_limit_run(toy, tmp_path):
    qfa = str(tmp_path / "q.fa")
    _queries(toy, qfa, (1000,), n=1)
    s = F.map_fragments(qfa, [toy["paths"][g] for g in sorted(toy["paths"])],
                        str(tmp_path / "x.paf.gz"), threads=1, split_index="100k",
                        max_single_index_bp=100_000)
    assert s["paf_lines"] > 0 and s["cmd"][s["cmd"].index("-I") + 1] == "100k"


def _our_processes_with(token):
    """pids of this user's processes whose command line contains token."""
    out = []
    for pid in filter(str.isdigit, os.listdir("/proc")):
        try:
            if os.stat(f"/proc/{pid}").st_uid != os.getuid():
                continue
            with open(f"/proc/{pid}/cmdline", "rb") as fh:
                if token.encode() in fh.read():
                    out.append(int(pid))
        except OSError:
            continue
    return out


@pytest.mark.skipif(not HAVE_MM2, reason=f"minimap2 not found at {C.MINIMAP2}")
def test_map_fragments_fails_cleanly_when_writing_the_paf_fails(toy, tmp_path, monkeypatch):
    """ENOSPC while writing the PAF: minimap2 is killed (it used to block forever on the full
    pipe), the error propagates, and no temporary PAF or split directory is left."""
    import signal
    seq = toy["genomes"]["200.1"][0][1]
    qfa = str(tmp_path / "many.fa")       # ~5,800 PAF lines (~0.7 MB), far above a pipe buffer
    C.write_fasta(qfa, [(f"w{i}", seq[(i * 17) % 59000:(i * 17) % 59000 + 150])
                        for i in range(3000)])
    real, n = F._strip_tags, [0]

    def full_disk(line):
        n[0] += 1
        if n[0] == 2:
            raise OSError(28, "No space left on device")
        return real(line)
    monkeypatch.setattr(F, "_strip_tags", full_disk)

    def hung(signum, frame):
        raise TimeoutError("map_fragments hung after a write error")
    old = signal.signal(signal.SIGALRM, hung)
    signal.alarm(60)
    try:
        with pytest.raises(OSError, match="No space"):
            F.map_fragments(qfa, [toy["paths"][g] for g in sorted(toy["paths"])],
                            str(tmp_path / "out" / "x.paf.gz"), threads=1, split_index="100k")
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, old)
    left = os.listdir(str(tmp_path / "out"))
    assert not [x for x in left if ".tmp." in x or x.startswith(".mm2split")], left
    assert not os.path.exists(str(tmp_path / "out" / "x.paf.gz"))
    assert not _our_processes_with(qfa)                    # minimap2 is gone


@pytest.mark.skipif(not HAVE_MM2, reason=f"minimap2 not found at {C.MINIMAP2}")
def test_identity_and_coverage_of_an_alignment_bridging_an_indel(tmp_path):
    """A relative at 4% substitutions that lacks 3 kb of the source: minimap2 (map-ont) bridges
    the gap in one block, whose PAF column 10 / column 11 is ~0.67; the hit's identity over
    aligned columns stays ~0.96 (a local ANI) and its aligned length excludes the 3 kb."""
    rng = random.Random(20261203)
    src = _rand(rng, 40000)
    rel = _mutate(src[:15000] + src[18000:], 0.04, rng)
    paths = []
    for gid, s in (("500.1", src), ("500.2", rel)):
        paths.append(str(tmp_path / f"{gid}.fna"))
        C.write_fasta(paths[-1], [(f"{gid}|c1", s)])
    qfa = str(tmp_path / "q.fa")
    C.write_fasta(qfa, [("w10k", src[10000:20000])])
    out = str(tmp_path / "x.paf.gz")
    F.map_fragments(qfa, paths, out, threads=1, split_index=None, extra=F.STUDY_MM_EXTRA)
    blocks = {b.genome: b for _, _, bl in F.iter_paf(out) for b in bl}
    b = blocks["500.2"]
    assert b.matches / b.blen < 0.70 and b.qe - b.qs > 9900         # one bridged block
    h = F.parse_paf(out)["w10k"]["hits"]["500.2"]
    assert 0.94 <= h["identity"] <= 0.98
    assert 6900 <= h["aligned_len"] <= 7100
    assert h["identity"] == pytest.approx(b.matches / F.aligned_columns(b))


# ------------------------------------------------------------------- records, selection
LIN = {"100.1": dict(Family="Fa", Genus="Ga", Species="Ga alpha"),
       "100.2": dict(Family="Fa", Genus="Ga", Species="Ga alpha"),
       "200.1": dict(Family="Fa", Genus="Ga", Species="Ga beta"),
       "300.1": dict(Family="Fb", Genus="Gb", Species="Gb gamma")}


def _hit(aln, ident, score=None):
    return dict(aligned_len=aln, identity=ident, matches=int(aln * ident), n_blocks=1,
                score=int(2 * aln * ident) if score is None else score)


def test_to_record_shape_order_and_coverage_aware_best_identity():
    hits = {"300.1": _hit(1000, 0.9, 1500), "100.1": _hit(1000, 0.99, 1900),
            "200.1": _hit(400, 1.0, 800)}
    rec = F.to_record("f1", 1000, hits, LIN.get)
    assert [h["genome_id"] for h in rec["top20"]] == ["100.1", "300.1", "200.1"]
    assert [h["rank"] for h in rec["top20"]] == [1, 2, 3]
    h = rec["top20"][0]
    assert (h["taxon_id"], h["organism"], h["align_score"], h["aligned_len"]) == (100, "Ga alpha",
                                                                                1900, 1000)
    assert h["edlib_identity"] is None
    assert h["lineage"] == {"Family": "Fa", "Genus": "Ga", "Species": "Ga alpha"}
    assert rec["asv_len"] == 1000 and rec["midas_taxonomy"] is None
    assert rec["best_identity"] == 0.99           # the 1.0 hit covers 40% < cov_min 0.5
    assert F.best_identity(rec, 0.3) == 1.0
    assert F.best_identity(hits, 0.5, length=1000) == 0.99
    assert F.to_record("f0", 1000, {}, LIN.get)["best_identity"] is None
    assert F.to_record("f2", 1000, {"9.1": _hit(1000, 0.912345)}, None)["top20"][0][
        "identity"] == 0.9123


def test_selection_score_ties_identity_ties_species_dedup_coverage_and_floor():
    hits = {"100.1": _hit(1000, 0.97, 1900), "100.2": _hit(1000, 0.97, 1900),   # one species
            "200.1": _hit(990, 0.970041, 1880),    # another species, an identity tie at 4 dp
            "300.1": _hit(1000, 0.96, 1850)}       # 0.01 below the best: outside window 0.0
    assert F.FRAGMENT_KNOBS["tie_on"] == "score"   # DESIGN 8.2: exact-score ties
    sel = F.select_fragment(F.to_record("f", 1000, hits, LIN.get))
    assert sel["tier"] == "species" and (sel["tie_on"], sel["n_tied"]) == ("score", 2)
    assert F.selected_gids(sel) == ["100.1"]                    # 100.2 deduped into 100.1
    ident = dict(F.FRAGMENT_KNOBS, tie_on="identity")           # the identity_ties variant
    sel_i = F.select_fragment(F.to_record("f", 1000, hits, LIN.get), ident)
    assert sorted(F.selected_gids(sel_i)) == ["100.1", "200.1"] and sel_i["n_tied"] is None
    # score ties: every best-score hit is unioned whatever its identity (no identity band)
    tied = dict(hits, **{"300.1": _hit(1000, 0.96, 1900)})
    assert sorted(F.selected_gids(F.select_fragment(F.to_record("f", 1000, tied, LIN.get)))) == [
        "100.1", "300.1"]
    with pytest.raises(ValueError):
        F.select_fragment(F.to_record("f", 1000, hits, LIN.get), dict(F.FRAGMENT_KNOBS, tie_on="x"))
    # selection runs from stored hits: a JSON round trip of the record selects the same set
    rec = json.loads(json.dumps(F.to_record("f", 1000, hits, LIN.get)))
    assert F.selected_gids(F.select_fragment(rec)) == F.selected_gids(sel)
    assert F.selected_gids(F.select_fragment(rec, ident)) == F.selected_gids(sel_i)
    # coverage gate (cov_min 0.5; a cov_min sweep re-selects the stored record)
    rec = F.to_record("f", 1000, {"100.1": _hit(400, 1.0)}, LIN.get)
    assert F.select_fragment(rec)["n_selected"] == 0
    assert F.selected_gids(F.select_fragment(rec, dict(F.FRAGMENT_KNOBS, cov_min=0.3))) == ["100.1"]
    # identity floor 0.80 (tier 'below' abstains), family tier above it
    sel = F.select_fragment(F.to_record("f", 1000, {"300.1": _hit(1000, 0.79)}, LIN.get))
    assert sel["n_selected"] == 0 and sel["tier"] == "below"
    sel = F.select_fragment(F.to_record("f", 1000, {"300.1": _hit(1000, 0.81)}, LIN.get))
    assert F.selected_gids(sel) == ["300.1"] and sel["tier"] == "family"
    assert F.selected_gids({"selected": [{"genome_id": "1.1"}, {"genome_id": "1.1"}]}) == ["1.1"]


def test_score_ties_keep_the_full_length_hit_over_a_partial_one():
    """A 150-bp window: a full-length hit and a 76-bp partial hit of another family, both at
    identity 1.0 (coverage 0.507 passes cov_min 0.5). Identity ties union them; score ties keep
    the full-length hit. With a 90% full-length relative, identity ties drop it altogether for
    an 80-bp perfect partial hit (and call the tier species); score ties keep the relative."""
    a = {"100.1": dict(aligned_len=150, identity=1.0, score=300, matches=150, n_blocks=1),
         "300.1": dict(aligned_len=76, identity=1.0, score=152, matches=76, n_blocks=1)}
    ident = dict(F.FRAGMENT_KNOBS, tie_on="identity")
    assert sorted(F.selected_gids(F.select_fragment(F.to_record("w", 150, a, LIN.get), ident))) == [
        "100.1", "300.1"]
    sel = F.select_fragment(F.to_record("w", 150, a, LIN.get))
    assert (F.selected_gids(sel), sel["tier"]) == (["100.1"], "species")
    b = {"100.1": dict(aligned_len=150, identity=0.90, score=210, matches=135, n_blocks=1),
         "300.1": dict(aligned_len=80, identity=1.0, score=160, matches=80, n_blocks=1)}
    sel_i = F.select_fragment(F.to_record("w", 150, b, LIN.get), ident)
    assert (F.selected_gids(sel_i), sel_i["tier"]) == (["300.1"], "species")
    sel = F.select_fragment(F.to_record("w", 150, b, LIN.get))
    assert (F.selected_gids(sel), sel["tier"], sel["best_identity"]) == (["100.1"], "genus", 0.9)
    # the tier comes from the tie set: a best-score hit below the family floor abstains even
    # when a lower-scoring covering hit is above it
    c = {"100.1": dict(aligned_len=150, identity=0.79, score=200, matches=118, n_blocks=1),
         "300.1": dict(aligned_len=80, identity=0.95, score=130, matches=76, n_blocks=1)}
    sel = F.select_fragment(F.to_record("w", 150, c, LIN.get))
    assert sel["n_selected"] == 0 and sel["tier"] == "below"
    assert F.select_fragment(F.to_record("w", 150, {}, LIN.get))["n_selected"] == 0


# ------------------------------------------------------------------------------- skani
def test_parse_skani_rows(tmp_path):
    p = tmp_path / "e2.tsv"
    p.write_text("\n".join([
        "Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\tRef_name\tQuery_name",
        "/db/100.1.fna\tq.fa\t99.50\t1.2\t80.00\t100.1|c1\tfragA",
        "/db/100.1.fna\tq.fa\t99.00\t1.0\t90.00\t100.1|c2\tfragA",  # same genome, higher id x aln
        "/db/200.1.fna\tq.fa\t85.00\t0.5\t40.00\t200.1|c1\tfragA",
        "/db/100.1.fna\tq.fa\t100.00\t2.0\t100.00\t100.1|c1\tfragB"]) + "\n")
    out = F.parse_skani(str(p), {"fragA": 2000, "fragB": 1000})
    a = out["fragA"]["hits"]
    assert a["100.1"]["identity"] == pytest.approx(0.99) and a["100.1"]["aligned_len"] == 1800
    assert a["200.1"]["aligned_len"] == 800 and a["200.1"]["n_blocks"] is None
    assert out["fragB"]["hits"]["100.1"]["score"] == pytest.approx(1000.0)
    ex = F.parse_skani(str(p), {"fragA": 2000, "fragB": 1000}, exclude=lambda q: {"100.1"})
    assert set(ex) == {"fragA"} and set(ex["fragA"]["hits"]) == {"200.1"}


@pytest.mark.skipif(not HAVE_SKANI, reason=f"skani not found at {C.SKANI}")
def test_skani_engine_floor_and_detection(toy, tmp_path):
    db = str(tmp_path / "skdb")
    C.run([C.SKANI, "sketch", "-t", "1", "-o", db, *[toy["paths"][g] for g in sorted(toy["paths"])]],
          log_path=str(tmp_path / "sketch.log"))
    q = []
    for L in (400, 500, 10000, 30000):
        for w in F.sample_windows(toy["paths"]["100.1"], L, 2, "t|100.1")["windows"]:
            q.append((f"100.1__L{L}__w{w['window']}", w["seq"]))
    lengths = {n: int(n.split("__L")[1].split("__")[0]) for n, _ in q}
    qfa = str(tmp_path / "q.fa")
    C.write_fasta(qfa, q)
    s = F.search_skani(qfa, str(tmp_path / "e2.tsv.gz"), db=db, threads=1)
    assert s["rows"] > 0
    out = F.parse_skani(str(tmp_path / "e2.tsv.gz"), lengths)
    # below skani's floor (~520-550 bp) there is no output at all, not even the source itself
    assert not [n for n in out if lengths[n] < F.SKANI_FLOOR_BP]
    for n in (n for n in lengths if lengths[n] >= 10000):
        h = out[n]["hits"]
        assert h["100.1"]["identity"] == 1.0 and h["100.1"]["aligned_len"] >= 0.9 * lengths[n]
        assert 0.97 <= h["100.2"]["identity"] <= 0.99
        assert not {"200.1", "300.1"} & set(h)
