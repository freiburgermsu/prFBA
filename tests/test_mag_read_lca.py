#!/usr/bin/env python
"""
test_mag_read_lca.py — checks mag_read_lca.py, the Kaiju-style nucleotide read classifier:
synthetic taxonomy (MAG leaves, grouped references share their MAG's leaf, ungrouped references
dedup to one leaf per GTDB species), the tie -> LCA rule, the identity tiers, the one-alignment-
per-genome rule, and an end-to-end minimap2 run on random genomes (skipped without minimap2).

Runs standalone (`python tests/test_mag_read_lca.py`) or under pytest.

Interpreter: ~/Documents/py_venv/bin/python
"""
from __future__ import annotations

import gzip
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import mag_read_lca as M  # noqa: E402

LIN = {
    # two MAGs in genus G1, one in genus G2, all in family F1; one MAG in family F2
    "magA": dict(phylum="P", **{"class": "C"}, order="O", family="F1", genus="G1"),
    "magB": dict(phylum="P", **{"class": "C"}, order="O", family="F1", genus="G1"),
    "magC": dict(phylum="P", **{"class": "C"}, order="O", family="F1", genus="G2"),
    "magD": dict(phylum="P", **{"class": "C"}, order="O", family="F2", genus=""),
}
REFS_TSV = ("accession\ttaxonomy\n"
            "GCA_000000001.1\td__Bacteria;p__P;c__C;o__O;f__F1;g__G1;s__G1 sp1\n"
            "GCA_000000002.1\td__Bacteria;p__P;c__C;o__O;f__F1;g__G2;s__G2 sp9\n"
            "GCA_000000003.1\td__Bacteria;p__P;c__C;o__O;f__F1;g__G2;s__G2 sp9\n")
GROUPS = {"GCA_000000001.1": "magA"}


def _rand_seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(rng, s, rate):
    return "".join(rng.choice("ACGT".replace(c, "")) if rng.random() < rate else c for c in s)


def _make_db(tmp, seqs=None, exclude=None, index=False):
    """Write MAG and reference FASTAs + lineage files, run `build`, return the DB dir."""
    rng = random.Random(7)
    seqs = seqs or {g: _rand_seq(rng, 3000) for g in list(LIN) + ["GCA_000000001.1",
                                                                   "GCA_000000002.1",
                                                                   "GCA_000000003.1"]}
    mdir, rdir = os.path.join(tmp, "mags"), os.path.join(tmp, "refs")
    os.makedirs(mdir, exist_ok=True)
    os.makedirs(rdir, exist_ok=True)
    for g, s in seqs.items():
        d, ext = (mdir, ".fa") if g in LIN else (rdir, "_genomic.fna")
        with open(os.path.join(d, g + ext), "w") as fh:
            fh.write(f">contig_1 some description\n{s}\n")
    json.dump(LIN, open(os.path.join(tmp, "mag_tax.json"), "w"))
    open(os.path.join(tmp, "refs.tsv"), "w").write(REFS_TSV)
    json.dump(GROUPS, open(os.path.join(tmp, "groups.json"), "w"))
    out = os.path.join(tmp, "db" + ("_" + exclude.replace(",", "_") if exclude else ""))
    argv = ["build", "--genomes", mdir, "--genomes", rdir, "--taxonomy",
            os.path.join(tmp, "mag_tax.json"), "--taxonomy", os.path.join(tmp, "refs.tsv"),
            "--genome-groups", os.path.join(tmp, "groups.json"), "--out", out]
    if exclude:
        argv += ["--exclude", exclude]
    if not index:
        argv += ["--no-index"]
    M.main(argv)
    return out, seqs


def _paf(read, target, AS, ident, block=1000, rlen=1000, qs=0, qe=1000, tp="P"):
    nm = int(round(ident * block))
    return "\t".join(map(str, [read, rlen, qs, qe, "+", target, 3000, 0, block, nm, block, 60,
                               f"tp:A:{tp}", f"de:f:{1 - ident:.4f}", f"AS:i:{AS}",
                               "cg:Z:1000M"])) + "\n"


def _decide(db, lines, **knobs):
    gt, tax = M.GenomeTable(db), M.Taxonomy.from_dmp(db)
    hits, _, _ = M.collect_hits(lines, gt, knobs)
    out = {}
    for rid in {l.split("\t")[0] for l in lines}:
        pre = M.resolve_read(hits.get(rid), gt, tax, knobs)
        cu, node, tier, reason = M.apply_tiers(pre, tax, knobs)
        out[rid] = (cu, tax.name.get(node, ""), tax.rank.get(node, ""), reason, pre)
    return out, gt, tax


def test_taxonomy_leaves_and_groups():
    tmp = tempfile.mkdtemp()
    try:
        db, _ = _make_db(tmp)
        gt, tax = M.GenomeTable(db), M.Taxonomy.from_dmp(db)
        leaf = {g: r["leaf_taxid"] for g, r in gt.rows.items()}
        # a grouped reference shares its MAG's leaf; MAGs are their own species leaves
        assert leaf["GCA_000000001.1"] == leaf["magA"]
        assert len({leaf["magA"], leaf["magB"], leaf["magC"], leaf["magD"]}) == 4
        # two ungrouped references of one GTDB species dedup to one leaf, under genus G2 with magC
        assert leaf["GCA_000000002.1"] == leaf["GCA_000000003.1"]
        assert tax.name[leaf["GCA_000000002.1"]] == "s__G2 sp9"
        assert tax.parent[leaf["GCA_000000002.1"]] == tax.parent[leaf["magC"]]
        # a blank genus gets a placeholder private to that MAG
        assert tax.name[tax.parent[leaf["magD"]]] == "g__unnamed[magD]"
        assert tax.name[tax.lca([leaf["magA"], leaf["magC"]])] == "f__F1"
        assert tax.rank[tax.lca([leaf["magA"], leaf["magD"]])] == "order"
    finally:
        shutil.rmtree(tmp)


def test_tie_rules_and_tiers():
    tmp = tempfile.mkdtemp()
    try:
        db, _ = _make_db(tmp)
        lines = (
            # r1: unique best at 0.99 -> magA leaf
            _paf("r1", "magA::contig_1", 1800, 0.99) + _paf("r1", "magB::contig_1", 900, 0.90, tp="S")
            # r2: exact AS tie across genera G1/G2 -> family F1
            + _paf("r2", "magA::contig_1", 1500, 0.97) + _paf("r2", "magC::contig_1", 1500, 0.97, tp="S")
            # r3: best identity 0.90 -> leaf demoted (to family by default; genus with t_genus 0.85)
            + _paf("r3", "magB::contig_1", 1000, 0.90)
            # r4: 0.82 -> family cap; r5: 0.79 -> below the floor -> unclassified (subthreshold)
            + _paf("r4", "magC::contig_1", 700, 0.82) + _paf("r5", "magC::contig_1", 600, 0.79)
            # r6: two alignments to ONE genome are not a tie; best one wins
            + _paf("r6", "magB::contig_1", 1700, 0.98) + _paf("r6", "magB::contig_1", 1700, 0.97, tp="S")
            # r7: MAG and its grouped reference tie -> still the MAG leaf
            + _paf("r7", "magA::contig_1", 1600, 0.98) + _paf("r7", "GCA_000000001.1::contig_1", 1600, 0.98, tp="S")
            # r8: only the grouped reference -> leaf credit to magA
            + _paf("r8", "GCA_000000001.1::contig_1", 1600, 0.98)
            # r9: a block below 200 bp does not count
            + _paf("r9", "magA::contig_1", 300, 0.99, block=150)
            # r10: ungrouped reference beats the MAG -> the reference species leaf, not magC
            + _paf("r10", "GCA_000000002.1::contig_1", 1800, 0.99) + _paf("r10", "magC::contig_1", 1200, 0.93, tp="S")
            # r11: 16S 'fig|' targets are outside the DB; legacy 'magA' alias resolves
            + _paf("r11", "fig|1.1.rna.1", 1900, 1.0) + _paf("r11", "magA::contig_1", 1700, 0.98)
        )
        lines = lines.splitlines(keepends=True)
        out, gt, tax = _decide(db, lines)
        assert out["r1"][:4] == ("C", "magA", "species", "leaf")
        assert out["r2"][:3] == ("C", "f__F1", "family") and out["r2"][3] == "lca"
        assert out["r3"][:4] == ("C", "f__F1", "family", "tier_cap")
        out_g, _, _ = _decide(db, lines, t_genus=0.85)
        assert out_g["r3"][:4] == ("C", "g__G1", "genus", "tier_cap")
        assert out_g["r4"][:3] == ("C", "f__F1", "family")
        assert out["r4"][:4] == ("C", "f__F1", "family", "tier_cap")
        assert out["r5"][0] == "U" and out["r5"][4] is None
        assert out["r6"][:2] == ("C", "magB") and out["r6"][4]["tied"] == ["magB"]
        assert out["r7"][:2] == ("C", "magA") and len(out["r7"][4]["tied"]) == 2
        assert out["r8"][:2] == ("C", "magA")
        assert out["r9"][0] == "U"
        assert out["r10"][:2] == ("C", "s__G2 sp9")
        assert out["r10"][4]["second_genome"] == "magC"
        assert out["r11"][:2] == ("C", "magA")
        # a tolerance on AS widens the tie set: r1 then ties magA (G1) with magB (G1) -> genus G1
        out2, _, _ = _decide(db, lines, tie_as=900)
        assert out2["r1"][1] == "g__G1"
        # ... and so does a relative band: 900 >= (1 - 0.5) * 1800
        assert _decide(db, lines, tie_frac=0.5)[0]["r1"][1] == "g__G1"
        assert _decide(db, lines, tie_frac=0.4)[0]["r1"][1] == "magA"
        # with species credit at 0.99, r7 (0.98) is demoted to genus G1
        out3, _, _ = _decide(db, lines, t_species=0.99)
        assert out3["r7"][1] == "g__G1"
    finally:
        shutil.rmtree(tmp)


def test_deficit_gate():
    tmp = tempfile.mkdtemp()
    try:
        db, _ = _make_db(tmp)
        gt, tax = M.GenomeTable(db), M.Taxonomy.from_dmp(db)
        lines = _paf("q", "magA::contig_1", 1000, 0.93).splitlines(keepends=True)
        hits, _, _ = M.collect_hits(lines, gt, {})
        pre = M.resolve_read(hits["q"], gt, tax, {})
        kn = {"species_gate": "deficit", "t_deficit": 0.02}
        # a Q10-ish read (expected identity 0.94) at 0.93 identity keeps the leaf ...
        assert tax.rank[M.apply_tiers(pre, tax, kn, 0.94)[1]] == "species"
        # ... a high-quality read (0.99 expected) at 0.93 is a relative: capped at family
        assert tax.rank[M.apply_tiers(pre, tax, kn, 0.99)[1]] == "family"
        assert tax.rank[M.apply_tiers(pre, tax, {**kn, "t_genus": 0.85}, 0.99)[1]] == "genus"
        # the plain identity gate demotes both
        assert tax.rank[M.apply_tiers(pre, tax, {}, 0.94)[1]] == "family"
        assert abs(M.expected_identity("+" * 10) - 0.9) < 1e-9      # Q10 -> 90%
    finally:
        shutil.rmtree(tmp)


def test_end_to_end_minimap2():
    _end_to_end("cpu")


def test_end_to_end_gpu():
    if not M.gpu_available():
        print("skip: no gpusw.warp / CUDA GPU")
        return
    _end_to_end("cuda")


def _end_to_end(backend):
    mm = M.MINIMAP2_DEFAULT
    if not os.path.exists(mm) and not shutil.which("minimap2"):
        print("skip: no minimap2")
        return
    mm = mm if os.path.exists(mm) else shutil.which("minimap2")
    tmp = tempfile.mkdtemp()
    try:
        rng = random.Random(11)
        shared = _rand_seq(rng, 1500)          # identical in magA and magC (genera G1, G2)
        seqs = {g: _rand_seq(rng, 6000) for g in list(LIN) + ["GCA_000000002.1", "GCA_000000003.1"]}
        seqs["magA"] = seqs["magA"][:3000] + shared + seqs["magA"][3000:]
        seqs["magC"] = seqs["magC"][:2000] + shared + seqs["magC"][2000:]
        seqs["GCA_000000001.1"] = _mutate(rng, seqs["magA"], 0.01)   # same species as magA
        extra = _rand_seq(rng, 2000)                                    # reference-only region
        seqs["GCA_000000001.1"] += extra
        db, _ = _make_db(tmp, seqs, index=True)
        assert os.path.exists(os.path.join(db, "db.map-ont.mmi"))   # classify reuses it
        reads = {
            "own": seqs["magB"][1000:2500],                       # magB leaf
            "shared": shared[100:1400],                           # tie G1/G2 -> f__F1
            "refonly": extra[200:1800],                           # only the grouped ref -> magA
            "relative": _mutate(rng, seqs["magB"][3000:4500], 0.10),   # 90% -> family F1
            "nothing": _rand_seq(rng, 1500),
        }
        rf = os.path.join(tmp, "reads.fq")
        with open(rf, "w") as fh:
            for r, s in reads.items():
                fh.write(f"@{r}\n{s}\n+\n{'I' * len(s)}\n")
        out = os.path.join(tmp, "out", "s")
        M.main(["--minimap2", mm, "classify", "--db", db, "--reads", rf, "--out", out,
                "--threads", "2", "--preset", "map-ont", "--backend", backend])
        calls = {}
        for line in open(out + ".reads.tsv"):
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            calls[f[1]] = (f[0], f[-2], f[13])
        assert calls["own"][:2] == ("C", "magB"), calls["own"]
        assert calls["shared"][:2] == ("C", "f__F1"), calls["shared"]
        assert calls["refonly"][:2] == ("C", "magA"), calls["refonly"]
        assert calls["relative"][:2] == ("C", "f__F1"), calls["relative"]
        assert calls["nothing"][0] == "U"
        mags = {l.split("\t")[0]: l.split("\t") for l in open(out + ".mags.tsv") if not l.startswith("mag\t")}
        assert mags["magA"][4:7] == ["1", "0", "1"]           # nt_leaf, own, ref-only
        summ = json.load(open(out + ".summary.json"))
        assert summ["reads"] == 5 and summ["leaf_reads_ref_only"] == 1
        # reuse the saved slim PAF: same calls without minimap2
        M.main(["classify", "--db", db, "--reads", rf, "--out", out + "_re", "--paf", out + ".paf.gz"])
        assert open(out + "_re.reads.tsv").read() == open(out + ".reads.tsv").read()
        # Kaiju's own kaiju2table reads columns 1-3 of our output, if it is built here
        k2t = os.path.expanduser("~/Documents/prFBA/kaiju_read_recruitment/work/tools/"
                                 "kaiju_src/kaiju-1.10.4/bin/kaiju2table")
        if os.path.exists(k2t):
            tbl = os.path.join(tmp, "k2t.tsv")
            subprocess.run([k2t, "-t", os.path.join(db, "nodes.dmp"), "-n",
                            os.path.join(db, "names.dmp"), "-r", "genus", "-o", tbl,
                            out + ".reads.tsv"], check=True, capture_output=True)
            txt = open(tbl).read()
            assert "G2" in txt or "G1" in txt, txt
    finally:
        shutil.rmtree(tmp)



def test_paired_streaming_and_cascade():
    """Paired reads (pair = unit), streaming classify, build --include, and a two-tier cascade, on the
    CPU backend and (when available) the GPU-native backend."""
    _paired_cascade("cpu")
    if M.gpu_seed_available():
        _paired_cascade("gpu")
        _paired_cascade("gpu", calls="parquet")


def _paired_cascade(backend, calls="text"):
    mm = M.MINIMAP2_DEFAULT if os.path.exists(M.MINIMAP2_DEFAULT) else shutil.which("minimap2")
    if not mm:
        print("skip: no minimap2")
        return
    tmp = tempfile.mkdtemp()
    try:
        rng = random.Random(21)
        seqs = {g: _rand_seq(rng, 5000) for g in list(LIN) + ["GCA_000000001.1", "GCA_000000002.1",
                                                               "GCA_000000003.1"]}
        db_all, _ = _make_db(tmp, seqs)                     # every genome (tier 2)
        open(os.path.join(tmp, "t1.txt"), "w").write("magA\n")
        mdir, rdir = os.path.join(tmp, "mags"), os.path.join(tmp, "refs")
        M.main(["build", "--genomes", mdir, "--genomes", rdir, "--taxonomy", os.path.join(tmp, "mag_tax.json"),
                "--taxonomy", os.path.join(tmp, "refs.tsv"), "--genome-groups", os.path.join(tmp, "groups.json"),
                "--include", "@" + os.path.join(tmp, "t1.txt"), "--out", os.path.join(tmp, "db_t1"), "--no-index"])
        assert open(os.path.join(tmp, "db_t1", "names.dmp")).read() == open(os.path.join(db_all, "names.dmp")).read()

        def rc(x):
            return x.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        pairs = {"pA": ("magA", 100), "pB": ("magB", 2000), "pC": ("magC", 3000), "pN": (None, 0)}
        with open(os.path.join(tmp, "r1.fq"), "w") as f1, open(os.path.join(tmp, "r2.fq"), "w") as f2:
            for name, (g, pos) in pairs.items():
                s_ = seqs[g] if g else _rand_seq(rng, 5000)
                a_, b_ = s_[pos:pos + 150], rc(s_[pos + 250:pos + 400])
                f1.write(f"@{name}/1\n{a_}\n+\n{'I' * 150}\n")
                f2.write(f"@{name}/2\n{b_}\n+\n{'I' * 150}\n")
        out = os.path.join(tmp, "o", "s")
        M.main(["--minimap2", mm, "cascade", "--tier", f"own={os.path.join(tmp, 'db_t1')}",
                "--tier", f"dataset={db_all}", "--reads", os.path.join(tmp, "r1.fq"),
                "--reads2", os.path.join(tmp, "r2.fq"), "--out", out, "--threads", "2",
                "--min-block", "50", "--cov-min", "0.8", "--backend", backend, "--calls", calls])
        if calls == "parquet":
            import pyarrow.parquet as pq
            ft = pq.read_table(out + ".final.parquet").to_pydict()
            tn = ["own", "dataset"]
            final = {}
            for rid, ti, tx, d in zip(ft["read_id"], ft["final_tier"], ft["taxid"], ft["depth"]):
                if ti < 0:
                    final[rid] = [rid, "", "U", "unclassified"]
                else:
                    tax_ = M.Taxonomy.from_dmp(os.path.join(tmp, "db_t1"))
                    final[rid] = [rid, tn[ti], "C", tax_.name[tx]]
        else:
            final = {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in gzip.open(out + ".final.tsv.gz", "rt")
                     if not l.startswith("#")}
        assert final["pA"][1:4] == ["own", "C", "magA"], final["pA"]
        assert final["pB"][1:4] == ["dataset", "C", "magB"], final["pB"]
        assert final["pC"][1:4] == ["dataset", "C", "magC"], final["pC"]
        assert final["pN"][2] == "U"
        man = json.load(open(out + ".manifest.json"))
        assert man["tiers"][0]["reads_in"] == 4 and man["tiers"][0]["passed_on"] == 3
        for t in ("own", "dataset"):
            assert os.path.exists(f"{out}.{t}.paf.gz") or os.path.exists(f"{out}.{t}.mappings.parquet")
        if backend == "gpu" and calls == "parquet":
            # lean store: same calls; stored rows = the full store pruned by lean_keep_mask; no identity column
            import numpy as np
            import pyarrow.parquet as pq
            lean = os.path.join(tmp, "lean", "s")
            M.main(["cascade", "--tier", f"own={os.path.join(tmp, 'db_t1')}", "--tier", f"dataset={db_all}",
                    "--reads", os.path.join(tmp, "r1.fq"), "--reads2", os.path.join(tmp, "r2.fq"), "--out", lean,
                    "--min-block", "50", "--cov-min", "0.8", "--backend", "gpu", "--calls", "parquet",
                    "--store-min-columns", "50"])
            assert pq.read_table(lean + ".final.parquet").to_pandas().equals(pq.read_table(out + ".final.parquet").to_pandas())
            for t in ("own", "dataset"):
                full = pq.read_table(f"{out}.{t}.mappings.parquet").to_pydict()
                got = pq.read_table(f"{lean}.{t}.mappings.parquet")
                assert "identity" not in got.column_names
                f = {k: np.asarray(v) for k, v in full.items()}
                keep = M.lean_keep_mask(f["read_ordinal"], f["mate"], f["score"], f["columns"], 50)
                exp = sorted(zip(*(f[k][keep].tolist() for k in got.column_names)))
                assert sorted(zip(*(got[k].to_pylist() for k in got.column_names))) == exp
                meta = json.load(open(f"{lean}.{t}.mappings.meta.json"))
                assert "identity" not in meta["columns"] and "50" in meta["stored"]
    finally:
        shutil.rmtree(tmp)


def test_lean_keep_mask():
    import numpy as np
    ro = np.array([0, 0, 0, 1, 1, 2, 2, 2])
    mate = np.array([1, 1, 2, 1, 1, 1, 2, 2], np.int8)
    score = np.array([40, 60, 30, 80, 80, 300, 20, 25])
    cols = np.array([20, 30, 19, 40, 45, 150, 19, 21])
    keep = M.lean_keep_mask(ro, mate, score, cols, 50)
    # read 0 mate 1: best = score 60; mate 2: its only row; read 1: tie on score -> most columns (45);
    # read 2 mate 1: 150 columns; mate 2: best = score 25
    assert keep.tolist() == [False, True, True, False, True, True, False, True]


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print("ok", name)


def test_best_contig_counts():
    import numpy as np
    # mate 0: candidates on contigs 2 (score 50) and 1 (score 80) -> 1
    # mate 1: tie on score 60; contig 0 has more columns -> 0
    # mate 3: tie on score and columns between contigs 2 and 1 -> lowest id 1
    read = np.array([0, 0, 1, 1, 3, 3])
    cid = np.array([2, 1, 2, 0, 2, 1])
    score = np.array([50, 80, 60, 60, 70, 70])
    cols = np.array([100, 90, 100, 120, 100, 100])
    got = M.best_contig_counts(read, cid, score, cols, 4).tolist()
    assert got == [1, 2, 0, 0], got
    assert M.best_contig_counts(np.zeros(0), np.zeros(0), np.zeros(0), np.zeros(0), 3).tolist() == [0, 0, 0]


def test_unassembled_gpu_contig_mates():
    """Pass 0 on the GPU writes per-contig mate counts that sum to mates_aligned."""
    if not M.gpu_seed_available():
        print("skip: no gpusw.seedmap / CUDA GPU")
        return
    tmp = tempfile.mkdtemp()
    try:
        rng = random.Random(7)
        contigs = {f"NODE_{i}": _rand_seq(rng, 5000) for i in range(3)}
        contigs["NODE_short"] = _rand_seq(rng, 500)                 # below --min-contig: not indexed
        with open(os.path.join(tmp, "asm.fa"), "w") as fh:
            for k, v in contigs.items():
                fh.write(f">{k}\n{v}\n")

        def rc(x):
            return x.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        noise = _rand_seq(rng, 5000)
        pairs = [("p0", contigs["NODE_0"][100:250], rc(contigs["NODE_0"][350:500])),
                 ("p1", contigs["NODE_0"][2000:2150], rc(contigs["NODE_0"][2300:2450])),
                 ("p2", contigs["NODE_1"][1000:1150], noise[0:150]),
                 ("p3", noise[1000:1150], noise[2000:2150])]
        with open(os.path.join(tmp, "r1.fq"), "w") as f1, open(os.path.join(tmp, "r2.fq"), "w") as f2:
            for name, a_, b_ in pairs:
                f1.write(f"@{name}/1\n{a_}\n+\n{'I' * len(a_)}\n")
                f2.write(f"@{name}/2\n{b_}\n+\n{'I' * len(b_)}\n")
        out = os.path.join(tmp, "o", "s")
        os.makedirs(os.path.dirname(out))
        M.main(["unassembled", "--backend", "gpu", "--assembly", os.path.join(tmp, "asm.fa"), "--min-contig", "1000",
                "--reads", os.path.join(tmp, "r1.fq"), "--reads2", os.path.join(tmp, "r2.fq"), "--out", out])
        summ = json.load(open(out + ".unassembled.json"))
        rows = [l.rstrip("\n").split("\t") for l in open(out + ".assembly.contig_mates.tsv")]
        assert rows[0] == ["contig", "mates"]
        got = {k: int(v) for k, v in rows[1:]}
        assert got == {"NODE_0": 4, "NODE_1": 1, "NODE_2": 0}, got
        assert summ["mates_aligned"] == 5 and summ["contig_mates_total"] == 5, summ
        assert summ["unassembled_pairs"] == 1
    finally:
        shutil.rmtree(tmp)
