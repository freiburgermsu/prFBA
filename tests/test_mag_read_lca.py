#!/usr/bin/env python
"""
test_mag_read_lca.py — checks mag_read_lca.py, the Kaiju-style nucleotide read classifier:
synthetic taxonomy (MAG leaves, grouped references share their MAG's leaf, ungrouped references
dedup to one leaf per GTDB species), the tie -> LCA rule, the identity tiers, the one-alignment-
per-genome rule, and an end-to-end minimap2 run on random genomes (skipped without minimap2).
Species groups: chains resolve to their root, member leaves keep or drop without renumbering,
.mags.tsv credits a shared leaf once, --exclude-species / --exclude-groups, and calibrate's
species-present / species-absent leave-out pools.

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
from collections import Counter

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
MAGS_TSV_LEGACY = ["mag", "leaf_taxid", "genus", "family", "nt_leaf", "nt_leaf_own", "nt_leaf_ref", "pct_leaf",
                   "genus_node_reads", "family_node_reads", "in_db"]
MAGS_TSV_NEW = ["species_rep", "species_group_size", "species_group_in_db"]


def _rand_seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(rng, s, rate):
    return "".join(rng.choice("ACGT".replace(c, "")) if rng.random() < rate else c for c in s)


def _make_db(tmp, seqs=None, exclude=None, index=False, groups=None, extra=(), name=None):
    """Write MAG and reference FASTAs + lineage files, run `build`, return the DB dir.
    groups: the genome group map (None = GROUPS; {} = ungrouped); extra: more build args;
    name: the DB dir name under tmp (default 'db' + the excluded ids)."""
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
    gfile = os.path.join(tmp, "groups.json" if groups is None else f"groups_{name or 'db'}.json")
    json.dump(GROUPS if groups is None else groups, open(gfile, "w"))
    out = os.path.join(tmp, name or ("db" + ("_" + exclude.replace(",", "_") if exclude else "")))
    argv = ["build", "--genomes", mdir, "--genomes", rdir, "--taxonomy",
            os.path.join(tmp, "mag_tax.json"), "--taxonomy", os.path.join(tmp, "refs.tsv"),
            "--genome-groups", gfile, "--out", out]
    if exclude:
        argv += ["--exclude", exclude]
    if not index:
        argv += ["--no-index"]
    M.main(argv + list(extra))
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
        header = open(out + ".mags.tsv").readline().rstrip("\n").split("\t")
        assert header[:11] == MAGS_TSV_LEGACY and header[11:] == MAGS_TSV_NEW, header   # 11 kept, 3 appended
        mags = {l.split("\t")[0]: l.split("\t") for l in open(out + ".mags.tsv") if not l.startswith("mag\t")}
        assert mags["magA"][4:7] == ["1", "0", "1"]           # nt_leaf, own, ref-only
        summ = json.load(open(out + ".summary.json"))
        assert summ["reads"] == 5 and summ["leaf_reads_ref_only"] == 1
        # reuse the saved slim PAF: same calls without minimap2
        M.main(["classify", "--db", db, "--reads", rf, "--out", out + "_re", "--paf", out + ".paf.gz",
                "--backend", "cpu"])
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


# ------------------------------------------------------------------------- species groups
def _lineages():
    """LIN + REFS_TSV as build's lineage dicts, without files (for build_tree directly)."""
    lin = {g: {r: ranks.get(r, "") for r in M.RANKS} for g, ranks in LIN.items()}
    for line in REFS_TSV.splitlines()[1:]:
        acc, tx = line.split("\t")
        lin[acc] = M.split_lineage(tx)
    return lin


def _raises_exit(fn, *args, **kw):
    try:
        fn(*args, **kw)
    except SystemExit:
        return True
    return False


def _exit_msg(fn, *args, **kw):
    """The SystemExit message fn raises ('' when it returns), to pin WHICH check stopped it."""
    try:
        fn(*args, **kw)
    except SystemExit as e:
        return str(e)
    return ""


def test_group_chains_and_cycles():
    assert M.resolve_groups({"a": "b", "b": "c", "d": "b"}) == {"a": "c", "b": "c", "d": "c"}
    lin, mags = _lineages(), set(LIN)
    p0, r0, n0, g0 = M.build_tree(lin, mags, {})
    # a star map numbers the tree exactly like no groups: the member keeps its (unused) path and leaf
    p1, r1, n1, g1 = M.build_tree(lin, mags, {"magB": "magA"})
    assert (p1, r1, n1) == (p0, r0, n0)
    assert g1["magB"] == g1["magA"] and n1[g1["magB"]] == "magA"
    # a reference grouped to a member reaches the representative's leaf (the old sorted loop left it on
    # magB's orphan leaf, because the reference key sorts before magB)
    g = M.build_tree(lin, mags, {"GCA_000000001.1": "magB", "magB": "magA"})[3]
    assert g["GCA_000000001.1"] == g["magB"] == g["magA"]
    for chain, root in (({"magC": "magB", "magB": "magA"}, "magA"), ({"magA": "magB", "magB": "magC"}, "magC")):
        p, r, n, g = M.build_tree(lin, mags, chain)
        assert g["magA"] == g["magB"] == g["magC"] and n[g["magA"]] == root, chain
        assert (p, r, n) == (p0, r0, n0)
    assert M.build_tree(lin, mags, {"magA": "magA"}) == (p0, r0, n0, g0)     # a self-map is no group
    assert _raises_exit(M.build_tree, lin, mags, {"magA": "magB", "magB": "magA"})   # cycle
    # a cycle among genomes outside the build's genome set still stops it, and says so
    msg = _exit_msg(M.resolve_groups, {"zz1": "zz2", "zz2": "zz1", "magB": "magA"}, set(lin))
    assert "cycle" in msg and "not in this genome set" in msg
    assert _raises_exit(M.build_tree, lin, mags, {"magA": "nope"})                   # root not in the set


def test_member_leaves_drop():
    tmp = tempfile.mkdtemp()
    try:
        grp = {"GCA_000000001.1": "magA", "magD": "magC"}      # magD: blank genus, family F2 of its own
        db_star, _ = _make_db(tmp, name="db_star")             # GROUPS only
        db_keep, _ = _make_db(tmp, groups=grp, name="db_keep")
        db_drop, _ = _make_db(tmp, groups=grp, name="db_drop", extra=["--member-leaves", "drop"])

        def rd(d, f):
            return open(os.path.join(d, f)).read()
        # keep (the default): numbering identical to the build without the MAG group (constraint a)
        for f in ("nodes.dmp", "names.dmp"):
            assert rd(db_keep, f) == rd(db_star, f)
        tk, td = M.Taxonomy.from_dmp(db_keep), M.Taxonomy.from_dmp(db_drop)
        # drop: a subset, survivors unchanged (gaps, no renumbering), exactly magD's private nodes gone
        assert set(td.parent) < set(tk.parent)
        assert all((td.parent[t], td.rank[t], td.name[t]) == (tk.parent[t], tk.rank[t], tk.name[t]) for t in td.parent)
        assert {tk.name[t] for t in set(tk.parent) - set(td.parent)} == {"magD", "g__unnamed[magD]", "f__F2"}
        gd = M.GenomeTable(db_drop)
        on_lineage = set()
        for r in gd.rows.values():
            on_lineage.update(td.lineage(r["leaf_taxid"]))
        assert on_lineage == set(td.parent)
        assert {t for t in td.parent if td.rank[t] == "species"} == {r["leaf_taxid"] for r in gd.rows.values()}
        assert gd.rows["magD"]["leaf_taxid"] == gd.rows["magC"]["leaf_taxid"] and gd.rows["magD"]["group"] == "magC"
        info_k = json.load(open(os.path.join(db_keep, "build_info.json")))
        info_d = json.load(open(os.path.join(db_drop, "build_info.json")))
        assert info_d["argv"][-2:] == ["--member-leaves", "drop"] and "--member-leaves" not in info_k["argv"]
        assert info_d["taxonomy_nodes"] == len(td.parent) == info_k["taxonomy_nodes"] - 3
        assert info_d["member_leaves"] == "drop" and info_d["mags_grouped"] == 1
        # a campaign-style replay of the recorded argv with --include gives the same taxonomy
        rep = os.path.join(tmp, "db_replay")
        M.main(["build"] + info_d["argv"] + ["--include", "magA,magB,magC", "--no-index", "--out", rep])
        for f in ("nodes.dmp", "names.dmp"):
            assert rd(rep, f) == rd(db_drop, f)
        # a read that hits only the member is a leaf call on the representative's leaf
        out, _, _ = _decide(db_drop, _paf("q", "magD::contig_1", 1800, 0.99).splitlines(keepends=True))
        assert out["q"][:4] == ("C", "magC", "species", "leaf")
        try:
            import numpy  # noqa: F401
        except ImportError:
            return
        vt = M._VecTax(td)                          # the GPU decision path on sparse taxids
        lc = gd.rows["magC"]["leaf_taxid"]
        assert vt.depth[lc] == 6 and vt.names[lc] == "magC"
    finally:
        shutil.rmtree(tmp)


def test_decide_batch_matches_cpu_on_groups():
    """The GPU backend's vectorized decision (_decide_batch, numpy only: no gpusw, no CUDA) gives the CPU
    rule's node / leaf / own-credit on a chain + drop DB (sparse taxids) and on the keep DB."""
    try:
        import numpy as np
    except ImportError:
        print("skip: no numpy")
        return
    tmp = tempfile.mkdtemp()
    try:
        chain = {"GCA_000000001.1": "magB", "magB": "magA", "magD": "magC"}
        P = _paf
        lines = (
            P("m1", "magB::contig_1", 1800, 0.99)                                     # member only -> magA's leaf, own
            + P("m2", "GCA_000000001.1::contig_1", 1800, 0.99)                         # chained reference only -> magA, ref
            + P("m3", "magD::contig_1", 1800, 0.99)                                    # dropped member leaf -> magC
            + P("m4", "magA::contig_1", 1700, 0.98) + P("m4", "magB::contig_1", 1700, 0.98)   # tie inside the group
            + P("m5", "magA::contig_1", 1500, 0.97) + P("m5", "magC::contig_1", 1500, 0.97)   # tie across genera
            + P("m6", "magB::contig_1", 1800, 0.99) + P("m6", "magC::contig_1", 1750, 0.98)   # inside a 5% band
            + P("m7", "GCA_000000002.1::contig_1", 1800, 0.99) + P("m7", "magD::contig_1", 1200, 0.93)
            + P("m8", "magD::contig_1", 1000, 0.90)                                    # tier cap
            + P("m9", "magB::contig_1", 600, 0.79)                                     # under id_floor: no hit
            + P("m10", "GCA_000000001.1::contig_1", 1800, 0.99) + P("m10", "magB::contig_1", 1790, 0.99)
        ).splitlines(keepends=True)
        for name, extra in (("db_cd", ["--member-leaves", "drop"]), ("db_ck", [])):
            db, _ = _make_db(tmp, groups=chain, name=name, extra=extra)
            gt, tax = M.GenomeTable(db), M.Taxonomy.from_dmp(db)
            names = np.array(sorted(gt.rows), dtype=object)
            gidx = {g: i for i, g in enumerate(names)}
            leaf_of = np.array([gt.rows[str(g)]["leaf_taxid"] for g in names], np.int64)
            is_mag = np.array([gt.rows[str(g)]["kind"] == "mag" for g in names], bool)
            vt = M._VecTax(tax)
            for tf in (0.0, 0.05):
                kn = {**M.DEFAULT_READ_KNOBS, "tie_frac": tf}
                hits, _, _ = M.collect_hits(lines, gt, kn)
                rids = sorted({ln.split("\t")[0] for ln in lines})
                cols = {c: [] for c in ("unit", "score", "columns", "identity", "gid", "matches", "read")}
                for ui, rid in enumerate(rids):
                    for g, (AS, nm, ident, blen, _qs) in hits.get(rid, {}).items():
                        for c, x in zip(cols, (ui, AS, blen, ident, gidx[g], nm, ui)):
                            cols[c].append(x)
                best = {c: np.array(v) for c, v in cols.items()}
                b = dict(n=len(rids), err=None, lens=np.full(len(rids), 1000, np.int64))
                R = M._decide_batch(b, best, kn, vt, leaf_of, is_mag)
                gpu = {rids[u]: (0 if R["below"][j] else int(R["node"][j]), bool(R["isleaf"][j]),
                                 bool(R["own"][j] and R["isleaf"][j]), M.REASONS[R["reason"][j]])
                       for j, u in enumerate(R["uu"])}
                cpu = {}
                for rid in rids:
                    pre = M.resolve_read(hits.get(rid) or None, gt, tax, kn)
                    if pre is None:
                        continue
                    cu, node, tier, reason = M.apply_tiers(pre, tax, kn)
                    isleaf = cu == "C" and tax.rank.get(node) == "species"
                    own = isleaf and any(gt.rows[g]["kind"] == "mag" and gt.rows[g]["leaf_taxid"] == node
                                         for g in pre["tied"])
                    cpu[rid] = (node if cu == "C" else 0, isleaf, own, reason)
                assert gpu == cpu, (name, tf)
                la = gt.rows["magA"]["leaf_taxid"]
                assert cpu["m1"] == (la, True, True, "leaf") and cpu["m2"] == (la, True, False, "leaf")
                assert cpu["m3"][:3] == (gt.rows["magC"]["leaf_taxid"], True, True)
                assert cpu["m4"][:2] == (la, True) and "m9" not in cpu
                # the 5% band ties magB with magC: the call climbs to family F1
                assert (tax.name[cpu["m6"][0]] == "f__F1") == (tf == 0.05)
    finally:
        shutil.rmtree(tmp)


def test_mags_table_species_groups():
    tmp = tempfile.mkdtemp()
    try:
        H = {c: i for i, c in enumerate(MAGS_TSV_LEGACY + MAGS_TSV_NEW)}
        grp = {"GCA_000000001.1": "magA", "magB": "magA"}

        def table(db, tag):
            """_write_tables on hand-made counters: magA's leaf 10 (7 own, 3 via the reference), magC's
            leaf 3, genus G1 node 4, the s__G2 sp9 reference leaf 2."""
            gt, tax = M.GenomeTable(db), M.Taxonomy.from_dmp(db)
            la, lc = gt.rows["magA"]["leaf_taxid"], gt.rows["magC"]["leaf_taxid"]
            direct, own, ref = Counter(), Counter(), Counter()
            direct[la] += 10
            direct[lc] += 3
            direct[tax.parent[la]] += 4
            direct[gt.rows["GCA_000000002.1"]["leaf_taxid"]] += 2
            own[la] += 7
            own[lc] += 3
            ref[la] += 3
            out = os.path.join(tmp, tag)
            summ = M._write_tables(out, 30, Counter(), Counter(), direct, own, ref, 30, 30, gt, tax,
                                   dict(M.DEFAULT_READ_KNOBS), {})
            lines = open(out + ".mags.tsv").read().splitlines()
            rows = [ln.split("\t") for ln in lines[1:]]
            return lines[0].split("\t"), rows, {r[0]: r for r in rows}, summ, gt, tax, direct, own, ref

        def col(row, *names):
            return [row[H[c]] for c in names]
        db, _ = _make_db(tmp, groups=grp, name="db_g")
        header, rows, by, summ, *_ = table(db, "g")
        assert header == MAGS_TSV_LEGACY + MAGS_TSV_NEW
        a, b = by["magA"], by["magB"]
        assert col(a, "nt_leaf", "nt_leaf_own", "nt_leaf_ref", "species_rep", "species_group_size",
                   "species_group_in_db") == ["10", "7", "3", "magA", "2", "2"]
        assert col(b, "nt_leaf", "nt_leaf_own", "nt_leaf_ref", "pct_leaf", "species_rep") == ["0", "0", "0", "0.0000", "magA"]
        assert b[H["leaf_taxid"]] == a[H["leaf_taxid"]] and b[H["genus_node_reads"]] == a[H["genus_node_reads"]] == "4"
        names = [r[0] for r in rows]
        assert names.index("magB") == names.index("magA") + 1
        # 13: no double count of the shared leaf (23 before), and the reference-species leaf has no MAG row
        assert sum(int(r[H["nt_leaf"]]) for r in rows) == 13 == summ["mags_table"]["leaf_reads"]
        assert summ["mags_table"]["rows"] == 4 and summ["mags_table"]["credited_rows"] == 3
        # representative held out: the included member carries the leaf
        db_x, _ = _make_db(tmp, groups=grp, name="db_xA", exclude="magA")
        _, rows, by, _, *_ = table(db_x, "xA")
        assert by["magA"][H["species_rep"]] == by["magB"][H["species_rep"]] == "magB"
        assert col(by["magA"], "nt_leaf", "in_db") == ["0", "0"] and by["magB"][H["nt_leaf"]] == "10"
        assert by["magB"][H["species_group_in_db"]] == "1"
        # ... no member in the DB (only the grouped reference): the representative keeps the reads
        db_x2, _ = _make_db(tmp, groups=grp, name="db_xAB", exclude="magA,magB")
        _, rows, by, _, *_ = table(db_x2, "xAB")
        assert col(by["magA"], "species_rep", "nt_leaf", "species_group_in_db") == ["magA", "10", "0"]
        assert sum(int(r[H["nt_leaf"]]) for r in rows) == 13
        # ungrouped DB: the 11 legacy columns are byte-identical to the old formula
        db_u, _ = _make_db(tmp, groups={}, name="db_u")
        _, rows, _, _, gt, tax, direct, own, ref = table(db_u, "u")
        old = []
        for r in sorted([r for r in gt.rows.values() if r["kind"] == "mag"],
                        key=lambda r: (-direct[r["leaf_taxid"]], r["genome"])):
            t = r["leaf_taxid"]
            gn, fn = tax.ancestor_at_rank(t, "genus"), tax.ancestor_at_rank(t, "family")
            old.append(f"{r['genome']}\t{t}\t{tax.name.get(gn, '')}\t{tax.name.get(fn, '')}\t"
                       f"{direct[t]}\t{own[t]}\t{ref[t]}\t{100 * direct[t] / 30:.4f}\t"
                       f"{direct.get(gn, 0)}\t{direct.get(fn, 0)}\t{r['included']}")
        assert ["\t".join(r[:11]) for r in rows] == old
        # members of different lengths, representative out: the longest included member is credited
        sub = os.path.join(tmp, "len")
        os.makedirs(sub)
        rng = random.Random(3)
        seqs = {g: _rand_seq(rng, 3000) for g in list(LIN) + ["GCA_000000001.1", "GCA_000000002.1",
                                                               "GCA_000000003.1"]}
        seqs["magC"] = _rand_seq(rng, 4000)
        db_l, _ = _make_db(sub, seqs=seqs, groups={"magB": "magA", "magC": "magA"}, name="db_len", exclude="magA")
        credit, size, in_db = M.mag_leaf_credit(M.GenomeTable(db_l))
        la = M.GenomeTable(db_l).rows["magA"]["leaf_taxid"]
        assert (credit[la], size[la], in_db[la]) == ("magC", 3, 2)
    finally:
        shutil.rmtree(tmp)


def test_exclude_species_and_groups():
    tmp = tempfile.mkdtemp()
    try:
        chain = {"GCA_000000001.1": "magB", "magB": "magA"}

        def excluded(name, groups, *args):
            db, _ = _make_db(tmp, groups=groups, name=name, extra=list(args))
            info = json.load(open(os.path.join(db, "build_info.json")))
            return set(info["excluded"]), info, db
        ex, info, db = excluded("s1", chain, "--exclude", "magB", "--exclude-species")
        assert ex == {"magA", "magB", "GCA_000000001.1"}
        assert info["exclude_species"] is True and "--exclude-species" not in info["argv"]
        assert info["group_chains"] == {"GCA_000000001.1": "magA"} and info["mags_grouped"] == 1
        gt = M.GenomeTable(db)          # genomes.tsv: 'group' is the direct target, leaf_name the root
        assert (gt.rows["GCA_000000001.1"]["group"], gt.rows["GCA_000000001.1"]["leaf_name"]) == ("magB", "magA")
        assert excluded("g1", chain, "--exclude", "magA", "--exclude-groups")[0] == {"magA", "magB", "GCA_000000001.1"}
        assert excluded("g2", chain, "--exclude", "magB", "--exclude-groups")[0] == {"magB", "GCA_000000001.1"}
        assert excluded("g3", None, "--exclude", "magA", "--exclude-groups")[0] == {"magA", "GCA_000000001.1"}
        # --exclude-species closes over explicit --exclude ids only, never the --include complement
        ex, _, _ = excluded("i1", chain, "--include", "magA,magB", "--exclude-species")
        assert ex == {"magC", "magD", "GCA_000000001.1", "GCA_000000002.1", "GCA_000000003.1"}
    finally:
        shutil.rmtree(tmp)


def _run_files(prefix, hits, reads):
    """Synthetic classify outputs for calibrate: PREFIX.paf.gz from (read, genome, identity) and a
    PREFIX.reads.tsv listing every read (calibrate reads columns 2, 8 and 9)."""
    with gzip.open(prefix + ".paf.gz", "wt") as fh:
        for rid, g, ident in hits:
            fh.write(_paf(rid, g + "::contig_1", int(2000 * ident), ident))
    with open(prefix + ".reads.tsv", "w") as fh:
        fh.write("#status\tread_id\n")
        for rid in reads:
            fh.write("\t".join(["U", rid, "0", "", "", "", "", "1000", ""] + [""] * 11) + "\n")


def test_calibrate_species_present_absent():
    tmp = tempfile.mkdtemp()
    try:
        grp = {"magB": "magA"}
        db, _ = _make_db(tmp, groups=grp, name="db_g")
        db_p, _ = _make_db(tmp, groups=grp, name="db_looP", exclude="magB")
        db_x, _ = _make_db(tmp, groups=grp, name="db_looX", exclude="magC")
        db_s, _ = _make_db(tmp, groups=grp, name="db_looS", exclude="magB", extra=["--exclude-species"])
        b_reads = [f"b{i}" for i in range(20)]
        split = os.path.join(tmp, "split.tsv")
        with open(split, "w") as fh:
            fh.write("read_id\tstatus\tbest_mag\n")
            fh.writelines(f"{r}\trecovered\tmagB\n" for r in b_reads)
            fh.write("c0\trecovered\tmagC\ng0\trecovered\tghost\nl0\tleftover\t\n")
        reads = b_reads + ["c0", "g0", "l0"]
        full, p_pre, x_pre, s_pre = (os.path.join(tmp, x) for x in ("full", "looP", "looX", "looS"))
        _run_files(full, [(r, "magB", 0.99) for r in b_reads] + [("c0", "magC", 0.99), ("g0", "magD", 0.99),
                                                                ("l0", "magD", 0.99)], reads)
        # identity 0.972: off the 0.005 grid, so 0.97 keeps the leaf and 0.975 drops it
        _run_files(p_pre, [(r, "magA", 0.972) for r in b_reads], reads)
        _run_files(x_pre, [("c0", "magB", 0.972)], reads)
        # the whole species out (magA and magB): magB's reads can only reach another genome
        _run_files(s_pre, [(r, "magC", 0.972) for r in b_reads], reads)

        def cal(tag, *loo, pool="all", db_=db):
            out = os.path.join(tmp, f"cal_{tag}.json")
            argv = ["calibrate", "--db", db_, "--split", split, "--full", full, "--targets", "0.05",
                    "--out", out] + (["--gate-pool", pool] if pool else [])
            for spec in loo:
                argv += ["--loo", spec]
            M.main(argv)
            return json.load(open(out))
        spec_p, spec_x = f"P:{p_pre}:magB:{db_p}", f"X:{x_pre}:magC:{db_x}"
        res = cal("all", spec_p, spec_x)
        row = next(r for r in res["identity_gate"] if r["t_species"] == 0.95)
        # magB held out, magA kept: species PRESENT, its reads on the shared leaf are right
        assert row["loo_pooled_present"]["right_leaf"] == 1.0 and row["loo_pooled_present"]["n"] == 20
        # magC held out: species ABSENT, its read on magA's leaf is false credit
        assert row["loo_pooled_absent"]["wrong_leaf"] == 1.0 and row["loo_pooled_absent"]["n"] == 1
        assert row["loo_pooled"]["n"] == 21 and res["loo"] == {"P": 20, "X": 1}
        assert res["tie_band"][0]["loo_pooled_present"]["n"] == 20
        sp = res["loo_species"]["P"]["mags"]["magB"]
        assert (sp["state"], sp["conspecifics_in_db"], sp["n_reads"]) == ("present", ["magA"], 20)
        assert sp["reads_hitting_conspecific"] == 20 and sp["top_wrong_genome"] is None
        assert res["loo_species"]["P"]["db"] == db_p and res["loo_species"]["P"]["state_source"] == "loo_db"
        sx = res["loo_species"]["X"]["mags"]["magC"]
        assert sx["state"] == "absent" and sx["top_wrong_leaf"] == {"name": "magA", "share": 1.0}
        # the shared leaf carries the representative's name; the genome that took the read is magB
        assert sx["top_wrong_genome"] == {"name": "magB", "share": 1.0}
        assert sx["outcomes"]["0.95"]["wrong_leaf"] == 1.0
        # the species-present tests, listed apart: 20 of the 21 leave-out reads are outside the absent pool
        assert res["loo_pooled_present_reads"] == 20
        assert res["loo_present_mags"] == [dict(tag="P", mag="magB", n_reads=20, leaf_name="magA",
                                                conspecifics_in_db=["magA"], tested_absent=False)]
        assert res["truth_not_in_db"] == 1 and res["truth_not_in_db_mags"] == ["ghost"] and res["n_truth"] == 21
        assert res["length_strata"]["0.95"]["loo_absent|1000-3000"]["wrong_leaf"] == 1
        # gate pool: all reads pick 0.80 (1/21 = 0.048 <= 0.05); the absent pool needs 0.975
        assert res["gate_pool"] == "all" and res["chosen"]["0.05"]["identity"]["t_species"] == 0.8
        res_a = cal("absent", spec_p, spec_x, pool="absent")
        ch = res_a["chosen"]["0.05"]["identity"]
        assert res_a["gate_pool"] == "absent" and ch["t_species"] == 0.975 and ch["gate_pool"] == "absent"
        assert ch["loo_absent_wrong_leaf"] == 0.0 and ch["loo_present_right_leaf"] == 0.0
        # the DB field is what makes the state honest: with the whole species left out it is absent
        res_s = cal("honest", f"S:{s_pre}:magB:{db_s}", f"N:{p_pre}:magB")
        ss, sn = res_s["loo_species"]["S"], res_s["loo_species"]["N"]
        assert ss["mags"]["magB"]["state"] == "absent" and ss["state_source"] == "loo_db"
        assert sn["mags"]["magB"]["state"] == "present" and sn["state_source"] == "assumed"
        assert ss["mags"]["magB"]["top_wrong_genome"] == {"name": "magC", "share": 1.0}
        # N's magB is also tested with its whole species out (S), so it is not 'only present'
        assert [p["tested_absent"] for p in res_s["loo_present_mags"]] == [True]
        # without LOO_DB, a run whose DB dropped the whole species is still assumed present; its reads never
        # reach the conspecific (the pattern the WARNING flags), and that is recorded
        nz = cal("nohit", f"N:{s_pre}:magB")["loo_species"]["N"]
        assert (nz["state_source"], nz["mags"]["magB"]["state"], nz["mags"]["magB"]["reads_hitting_conspecific"]) \
            == ("assumed", "present", 0)
        # an assumed (no LOO_DB) species-present state cannot feed the absent gate pool
        assert "no LOO_DB" in _exit_msg(cal, "assumed", f"N:{p_pre}:magB", spec_x, pool="absent")
        # the run must not align to genomes its LOO_DB excludes (magA is out of db_looS) or to its own MAGS
        assert "its LOO_DB excludes" in _exit_msg(cal, "mismatch", f"S:{p_pre}:magB:{db_s}")
        assert "among its MAGS" in _exit_msg(cal, "selfhit", f"F:{full}:magB")
        # ... and behind that guard, an absent species can never be called at its own leaf (backstop)
        keep = M._count_targets
        try:
            M._count_targets = lambda lines, gt, counter: lines          # disable the PAF guard
            assert "called at their own leaf" in _exit_msg(cal, "backstop", f"S:{p_pre}:magB:{db_s}")
        finally:
            M._count_targets = keep
        # a spec that is not a leave-out for its MAGs, an unknown MAG, an empty absent pool, a repeated tag: errors
        assert "not a leave-out DB" in _exit_msg(cal, "bad", f"X:{x_pre}:magC:{db_p}")
        assert "not in the --db" in _exit_msg(cal, "unknown", f"Z:{x_pre}:nope")
        assert "no leave-out read" in _exit_msg(cal, "nopool", spec_p, pool="absent")
        assert "given twice" in _exit_msg(cal, "dup", spec_p, f"P:{x_pre}:magC:{db_x}")
        # MAGs share a leaf in --db: the gate pool must be chosen explicitly
        assert "--gate-pool" in _exit_msg(cal, "nogate", spec_p, spec_x, pool=None)
        # ungrouped --db: every left-out MAG is absent, so the absent pool is the legacy pool; the default is 'all'
        db_u, _ = _make_db(tmp, groups={}, name="db_u")
        res_u = cal("u", f"P:{p_pre}:magB", f"X:{x_pre}:magC", db_=db_u, pool=None)
        assert res_u["gate_pool"] == "all" and res_u["loo_pooled_present_reads"] == 0 and res_u["loo_present_mags"] == []
        for r in res_u["identity_gate"]:
            assert r["loo_pooled_absent"] == r["loo_pooled"] and r["loo_pooled_present"] == {"n": 0}
    finally:
        shutil.rmtree(tmp)


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
            print("ok", name)
