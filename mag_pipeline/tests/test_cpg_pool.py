import numpy as np

from mag_pipeline import cpg_pool as P


def test_hard_labels_max_weight_and_build_order_ties():
    fid = [0, 0, 1, 1, 2, 3, 3]
    tgt = ["seed.b", "seed.a", "seed.x", "seed.y", "MAG1", "seed.c", "seed.d"]
    w = [0.3, 0.7, 0.5, 0.5, 1.0, 0.5, 0.5]
    lab, tied = P.hard_labels(fid, tgt, w)
    assert lab == {0: "seed.a", 1: "seed.x", 2: "MAG1", 3: "seed.c"}   # a tie goes to the first row in build order
    assert tied == {1, 3}


def test_live_genomes_only_alive_seeds_in_order():
    rows = [dict(genome="seed.2", cls="seed", alive="True", refs="g2;g3"),
            dict(genome="M", cls="mag", alive="True", refs="g9"),
            dict(genome="seed.1", cls="seed", alive="False", refs="g1"),
            dict(genome="seed.0", cls="seed", alive="True", refs="g0")]
    assert P.live_genomes(rows) == [("seed.2", ["g2", "g3"]), ("seed.0", ["g0"])]


def test_hard_labels_empty():
    lab, tied = P.hard_labels(np.zeros(0, np.int64), np.zeros(0, object), np.zeros(0))
    assert lab == {} and tied == set()


def test_constants_are_step8s():
    """The greedy stage's code move (2026-12-15): step 8's formats come from cluster, with the values cpg_pool copied."""
    from mag_pipeline import cluster as K
    assert (P.TH_OK, P.TH_NO_HIT, P.TH_UNINFORMATIVE) == (K.TH_OK, K.TH_NO_HIT, K.TH_UNINFORMATIVE) == (0, 1, 2)
    assert P.FRAGMENT_STATUS == K.FRAGMENT_STATUS == {0: "clustered", 1: "no_hit", 2: "uninformative"}
    assert P.STATUS_UNCLUSTERED == K.STATUS_UNCLUSTERED == "unclustered"
    assert P.KIND_NAMES == K.KIND_NAMES == ("contig", "read_pair")


# ================================================================ format version 2: the no-hit rules (B1, routes, A1)
import os  # noqa: E402
import shutil  # noqa: E402

import pyarrow as pa  # noqa: E402
import pyarrow.parquet as pq  # noqa: E402
import pytest  # noqa: E402

from mag_pipeline import common as C  # noqa: E402

V1_FRAGMENT_COLUMNS = ["fragment", "kind", "length", "cluster", "n_tophits", "best_gid", "best_identity", "status"]
V1_GREEDY_MAP_COLUMNS = ["cluster", "genome_key", "greedy_genome", "refs", "n_contigs", "n_read_pairs",
                         "contigs_tie_decided", "fold_outcome", "fold_rank", "fold_targets"]
V1_COUNT_KEYS = {"fragments", "contigs", "read_pairs", "status", "genomes", "genomes_with_contigs", "contigs_in_genomes",
                 "contig_bp_in_genomes", "read_pairs_in_genomes", "assigned_to_mag_targets", "contigs_to_mag_targets",
                 "tie_decided", "contigs_tie_decided", "genomes_folding", "on_mag_targets_but_not_informative",
                 "in_genomes_but_not_informative"}


def _make_run(tmp_path, contigs, pairs, genomes, assign, hits_rows=None, gate_rows=(), keep=None):
    """A run with step 8's pool and top hits, a build and (hits_rows given) the build's hits.npz.
    contigs [(length, step-8 status)] named S__unbinned|c<i>; pairs [(ordinal, length, status)]; genomes [(name, cls,
    refs)], all alive; assign [(fid, target, w)] in build order; hits_rows [(fid, gid, m, c, source)]; gate_rows
    [(contig index, mag, status)] for recruit/contig_assignments.tsv; keep {mag: keep_final} for step 9's
    final/refine_summary.tsv, one row per MAG target (cls mag), '1' where not given. Returns (run, build, tophits, hits
    or None)."""
    rd, b = tmp_path / "run", tmp_path / "build"
    os.makedirs(rd / "clusters" / "work")
    os.makedirs(rd / "recruit")
    os.makedirs(b)
    C.write_json(str(rd / "run.json"), {"sample": "S"})
    np.savez(str(rd / "clusters" / "work" / "pool.npz"),
             contig_names=np.array([f"S__unbinned|c{i}" for i in range(len(contigs))]),
             contig_len=np.array([x[0] for x in contigs]), read_ordinal=np.array([x[0] for x in pairs]),
             read_len=np.array([x[1] for x in pairs]))
    status = np.array([x[1] for x in contigs] + [x[2] for x in pairs], np.int8)
    np.savez(str(rd / "clusters" / "work" / "tophits.npz"), status=status, n_top=(status == 0).astype(np.int32),
             best_g=np.where(status == 0, 0, -1).astype(np.int32),
             best_id=np.where(status == 0, 0.97, np.nan).astype(np.float32), vocab=np.array(["gA"]))
    C.write_tsv(str(b / "genomes.tsv"), [dict(genome=g, cls=k, alive="True", refs=r) for g, k, r in genomes],
                ("genome", "cls", "alive", "refs"))
    C.write_tsv(str(b / "fold_genus.tsv"), [dict(genome=g, tier="species", outcome="kept_separate", fold_rank="",
                                                 fold_targets="") for g, k, _ in genomes if k == "seed"],
                ("genome", "tier", "outcome", "fold_rank", "fold_targets"))
    pq.write_table(pa.table({"fid": pa.array([a[0] for a in assign], pa.int64()), "target": [a[1] for a in assign],
                             "w": [float(a[2]) for a in assign]}), str(b / "assignment.parquet"))
    C.write_tsv(str(rd / "final" / "refine_summary.tsv"),
                [dict(mag=g, status="CONVERGED", keep_final=(keep or {}).get(g, "1")) for g, k, _ in genomes
                 if k == "mag"], ("mag", "status", "keep_final"))
    C.write_tsv(str(rd / "recruit" / "contig_assignments.tsv"),
                [dict(contig=f"S__unbinned|c{i}", length=contigs[i][0], mag=m, status=st, reason="test")
                 for i, m, st in gate_rows],
                ("contig", "length", "mag", "identity", "aln_frac", "runner_up_identity", "tnf_z", "cov_z", "status",
                 "reason"))
    hp = None
    if hits_rows is not None:
        vocab = []
        for r in hits_rows:
            if r[1] not in vocab:
                vocab.append(r[1])
        hp = str(tmp_path / "hits.npz")
        np.savez(hp, f=np.array([r[0] for r in hits_rows], np.int64),
                 g=np.array([vocab.index(r[1]) for r in hits_rows], np.int64),
                 m=np.array([r[2] for r in hits_rows], np.float32), c=np.array([r[3] for r in hits_rows], np.float32),
                 s=np.array([r[4] for r in hits_rows], np.int8), vocab=np.array(vocab).astype(str))
    return str(rd), str(b), str(rd / "clusters" / "work" / "tophits.npz"), hp


def _b1_run(tmp_path):
    """5 contigs c0-c4 and 4 read pairs (ordinals 10-13). seed.A (live) holds c0 (clustered), c1 (no_hit: B1) and pair
    10 (no_hit: B1); seed.B (live) holds only c2 (no_hit: B1, so it is left empty); seed.C (live) holds c3 and pair 11
    (clustered); MAG1 holds c4 (no_hit) and pair 12 (clustered); pair 13 is no_hit and unplaced. No hits.npz."""
    rd, b, th, _ = _make_run(
        tmp_path, contigs=[(1000, 0), (1500, 1), (2000, 1), (1200, 0), (900, 1)],
        pairs=[(10, 300, 1), (11, 300, 0), (12, 300, 0), (13, 300, 1)],
        genomes=[("MAG1", "mag", "gM"), ("seed.A", "seed", "gA"), ("seed.B", "seed", "gB"), ("seed.C", "seed", "gC")],
        assign=[(0, "seed.A", 1), (1, "seed.A", 1), (2, "seed.B", 1), (3, "seed.C", 1), (4, "MAG1", 1),
                (5, "seed.A", 1), (6, "seed.C", 1), (7, "MAG1", 1)])
    return rd, b, th


def _cols(path):
    return pq.read_table(path).to_pydict()


def test_b1_no_hit_fragments_lose_greedy_membership(tmp_path):
    rd, b, th = _b1_run(tmp_path)
    out = str(tmp_path / "fmt")
    counts = P.write_cluster_format(rd, b, th, out, "S", nohit_rules=True)
    t = _cols(f"{out}/fragment_clusters.parquet")
    assert list(t) == V1_FRAGMENT_COLUMNS + ["nohit_route"]
    cl = dict(zip(t["fragment"], t["cluster"]))
    ro = dict(zip(t["fragment"], t["nohit_route"]))
    st = dict(zip(t["fragment"], t["status"]))
    # B1: no membership, step 8's no_hit kept, routed residual_from_greedy
    for f in ("S__unbinned|c1", "S__unbinned|c2", "S__reads|10"):
        assert cl[f] is None and st[f] == "no_hit" and ro[f] == "residual_from_greedy", f
    # the others: members keep their genome; no hits.npz, so the MAG-placed no-hit contig has no bar; the unplaced
    # no-hit pair is residual; informative fragments carry no route
    assert (cl["S__unbinned|c0"], cl["S__unbinned|c3"], cl["S__reads|11"]) == (0, 2, 2)
    assert ro["S__unbinned|c4"] == "residual_mag_no_bar" and cl["S__unbinned|c4"] is None
    assert ro["S__reads|13"] == "residual"
    assert ro["S__unbinned|c0"] is None and ro["S__reads|12"] is None
    # every no-hit fragment keeps step 8's status (the clearinghouse queries them all; A1 credits none here)
    assert sorted(f for f, s in st.items() if s == "no_hit") == ["S__reads|10", "S__reads|13", "S__unbinned|c1",
                                                                  "S__unbinned|c2", "S__unbinned|c4"]
    # genome rows and keys stay (seed.B is left with no members); counts are after the removal
    rows = {r["genome_key"]: r for r in C.read_tsv(f"{out}/clusters.tsv")}
    assert list(rows) == ["S__greedy.0000", "S__greedy.0001", "S__greedy.0002"]
    assert (rows["S__greedy.0000"]["n_members"], rows["S__greedy.0000"]["bp"]) == ("1", "1000")
    assert (rows["S__greedy.0001"]["n_members"], rows["S__greedy.0001"]["bp"]) == ("0", "0")
    gm = {r["genome_key"]: r for r in C.read_tsv(f"{out}/greedy_map.tsv")}
    assert list(gm["S__greedy.0000"]) == V1_GREEDY_MAP_COLUMNS + ["nohit_removed_contigs", "nohit_removed_read_pairs"]
    assert (gm["S__greedy.0000"]["n_contigs"], gm["S__greedy.0000"]["n_read_pairs"]) == ("1", "0")
    assert (gm["S__greedy.0000"]["nohit_removed_contigs"], gm["S__greedy.0000"]["nohit_removed_read_pairs"]) == ("1", "1")
    assert (gm["S__greedy.0001"]["n_contigs"], gm["S__greedy.0001"]["nohit_removed_contigs"]) == ("0", "1")
    man = C.read_json(f"{out}/synth/manifest.json")
    assert sorted(man) == sorted(rows) and man["S__greedy.0001"]["built_refs"] == ["gB"]   # refs, not fragments
    assert counts["in_genomes_but_not_informative"] == {}
    assert counts["nohit_removed_from_genomes"] == dict(contigs=2, read_pairs=1, contig_bp=3500, genomes=2,
                                                        genomes_losing_all_contigs=1, genomes_left_empty=1)
    assert counts["on_mag_targets_but_not_informative"] == {"no_hit:contig": 1}       # the build's placement
    assert (counts["contigs_in_genomes"], counts["read_pairs_in_genomes"], counts["genomes_with_contigs"]) == (2, 1, 2)
    assert counts["nohit_route"] == {"residual_from_greedy:contig": 2, "residual_from_greedy:read_pair": 1,
                                     "residual_mag_no_bar:contig": 1, "residual:read_pair": 1}
    a1 = counts["a1"]
    assert (a1["evidence"], a1["contigs_no_bar"], a1["contigs_credited"], a1["no_own_alignment"]) == (None, 1, 0, None)
    mc = C.read_tsv(f"{out}/mag_credit.tsv")
    assert [(r["mag"], r["credit_kind"], r["contigs_no_bar"], r["contigs_credited"]) for r in mc] == \
        [("MAG1", "a1_placed_nohit", "1", "0")]
    af = _cols(f"{out}/a1_fragments.parquet")
    assert af["fragment"] == ["S__unbinned|c4"] and af["m"] == [None] and af["c"] == [None]
    assert af["gate_reverted_same_mag"] == [False]          # the table is there, c4 is not gate-reverted


def test_shadow_default_is_format_version_1(tmp_path):
    """shadow()'s default (taxfold's run_sample.sh call) writes format version 1: no route column, no new greedy_map
    columns or counts, no A1 outputs, B1's fragments keep their membership."""
    rd, b, th = _b1_run(tmp_path)
    counts = P.shadow(rd, b, th, str(tmp_path / "sh"))
    cl = str(tmp_path / "sh" / "clusters")
    t = _cols(f"{cl}/fragment_clusters.parquet")
    assert list(t) == V1_FRAGMENT_COLUMNS
    assert dict(zip(t["fragment"], t["cluster"]))["S__unbinned|c1"] == 0                # B1 not applied
    assert list(C.read_tsv(f"{cl}/greedy_map.tsv")[0]) == V1_GREEDY_MAP_COLUMNS
    assert set(counts) == V1_COUNT_KEYS
    assert counts["in_genomes_but_not_informative"] == {"no_hit:contig": 2, "no_hit:read_pair": 1}
    assert not any(os.path.exists(f"{cl}/{n}") for n in P.NOHIT_FORMAT)
    assert "nohit_rules" not in C.read_json(f"{cl}/summary.json")
    with pytest.raises(ValueError, match="only under nohit_rules"):
        P.write_cluster_format(rd, b, th, str(tmp_path / "x"), "S", hits=str(tmp_path / "h.npz"))
    # with the rules: the same writer as the greedy stage's
    c2 = P.shadow(rd, b, th, str(tmp_path / "sh2"), nohit_rules=True)
    assert c2["nohit_removed_from_genomes"]["contigs"] == 2
    assert C.read_json(str(tmp_path / "sh2" / "clusters" / "summary.json"))["nohit_rules"]["a1"] == P.a1_params()


def test_shadow_cli_flags(tmp_path):
    rd, b, th = _b1_run(tmp_path)
    P.main(["shadow", "--run-dir", rd, "--build", b, "--tophits", th, "--shadow", str(tmp_path / "v1")])
    assert "nohit_route" not in pq.read_schema(str(tmp_path / "v1" / "clusters" / "fragment_clusters.parquet")).names
    P.main(["shadow", "--run-dir", rd, "--build", b, "--tophits", th, "--shadow", str(tmp_path / "v2"), "--nohit-rules"])
    assert "nohit_route" in pq.read_schema(str(tmp_path / "v2" / "clusters" / "fragment_clusters.parquet")).names
    with pytest.raises(SystemExit):
        P.main(["shadow", "--run-dir", rd, "--build", b, "--tophits", th, "--shadow", str(tmp_path / "v3"),
                "--hits", str(tmp_path / "h.npz")])


def test_b1_cluster_pool_bins_and_outcomes(tmp_path):
    """cluster-pool reads the v2 membership: B1 contigs are in no bin; a genome left with no contigs (or none at all)
    is NOT_ASSESSABLE, with no change to cluster_pool."""
    from mag_pipeline import cluster_pool as CP
    rd, b, th = _b1_run(tmp_path)
    P.write_cluster_format(rd, b, th, os.path.join(rd, "greedy"), "S", nohit_rules=True)
    frags = CP._fragments(rd, "greedy")
    mem = CP.member_contigs(frags)
    assert dict(mem) == {0: [("S__unbinned|c0", 1000)], 2: [("S__unbinned|c3", 1200)]}
    assert CP.read_pair_counts(frags) == {2: 1}
    assert CP.outcome(len(mem.get(1, ())), None) == "NOT_ASSESSABLE"


def test_b1_cluster_pool_run_with_an_emptied_genome(tmp_path, monkeypatch):
    """cluster-pool's full run (fake CheckM2/GUNC) on the v2 format: bins hold no B1 contig; seed.B, left with no
    members, is NOT_ASSESSABLE and keeps its row and key; n_read_pairs agree with greedy_map's."""
    from mag_pipeline import cluster_pool as CP
    from mag_pipeline import greedy as G
    from mag_pipeline import qc as Q
    rd, b, th = _b1_run(tmp_path)
    P.write_cluster_format(rd, b, th, os.path.join(rd, "greedy"), "S", nohit_rules=True)
    # the greedy stage's record of a v2 format (a reader may check its version and key)
    C.write_json(os.path.join(rd, "greedy", "summary.json"), {"stage": "greedy:format", "key": "test",
                                                              "version": G.VERSIONS["format"]})
    C.write_json(os.path.join(rd, "recruit", "plan.json"), {"groups": {"gM": "MAG1"}})
    C.write_tsv(os.path.join(rd, "final", "refine_summary.tsv"),
                [dict(mag="MAG1", status="CONVERGED", keep_final="1", hq_final="0", checkm2_completeness_final="70",
                      checkm2_contamination_final="2", gunc_pass_final="1")],
                ("mag", "status", "keep_final", "hq_final", "checkm2_completeness_final", "checkm2_contamination_final",
                 "gunc_pass_final"))
    C.write_json(os.path.join(rd, "final", "manifest.json"), {"MAG1": {"genomes": ["gM"], "gene_dna": {"coverage": 1}}})
    lens = [1000, 1500, 2000, 1200, 900]
    C.write_fasta(os.path.join(rd, "fragments", "pool.fa"), [(f"S__unbinned|c{i}", "A" * L) for i, L in enumerate(lens)])
    seen = []

    def fake_checkm2(inp, out, threads=16):
        names = sorted(f[:-3] for f in os.listdir(inp))
        seen.append({n: [h for h, _, _ in C.read_fasta(os.path.join(inp, n + ".fa"))] for n in names})
        C.write_tsv(os.path.join(out, "out", "quality_report.tsv"),
                    [dict(Name=n, Completeness_General="20", Completeness_Specific="20",
                          Completeness_Model_Used="Gradient Boost (General Model)", Contamination="1") for n in names],
                    ("Name", "Completeness_General", "Completeness_Specific", "Completeness_Model_Used", "Contamination"))
        C.write_json(os.path.join(out, Q.CHECKM2_RECIPE_FILE), {"recipe": Q.CHECKM2_RECIPE})

    def fake_gunc(inp, out, threads=16):
        names = sorted(f[:-3] for f in os.listdir(inp))
        C.write_tsv(os.path.join(out, "GUNC.progenomes_2.1.maxCSS_level.tsv"),
                    [{"genome": n, "pass.GUNC": "True", "clade_separation_score": "0.1", "contamination_portion": "0",
                      "reference_representation_score": "0.9", "taxonomic_level": "kingdom"} for n in names],
                    ("genome", "pass.GUNC", "clade_separation_score", "contamination_portion",
                     "reference_representation_score", "taxonomic_level"))
    monkeypatch.setattr(Q, "run_checkm2", fake_checkm2)
    monkeypatch.setattr(Q, "run_gunc", fake_gunc)
    s = CP.run(rd, threads=1, clusters_subdir="greedy")
    assert seen == [{"S__greedy.0000": ["S__unbinned|c0"], "S__greedy.0002": ["S__unbinned|c3"]}]
    q = {r["genome_key"]: r for r in C.read_tsv(os.path.join(rd, "pool", "cluster_qc.tsv"))}
    assert q["S__greedy.0001"]["outcome"] == "NOT_ASSESSABLE" and q["S__greedy.0001"]["n_members"] == "0"
    assert s["outcomes"] == {"POOLED_HQ": 0, "POOLED_MQ": 0, "FAILED_QC": 2, "NOT_ASSESSABLE": 1}
    gm = {r["genome_key"]: r for r in C.read_tsv(os.path.join(rd, "greedy", "greedy_map.tsv"))}
    assert all(q[k]["n_read_pairs"] == gm[k]["n_read_pairs"] for k in gm)       # compare_old_new.py's check


# ---------------------------------------------------------------------------------------------------------- A1
MAGS = [("MAG1", "mag", "MAG1;gM"), ("MAG2", "mag", "MAG2"), ("MAG3", "mag", "MAG3"), ("seed.A", "seed", "gA")]
A1_CONTIGS = [(1000, 0),            # c0  clustered, seed.A
              (900, 1),             # c1  MAG1, own cols 500 (m 480): credited
              (900, 1),             # c2  MAG1, own cols 499: below
              (3000, 1),            # c3  MAG1, a single exact 127-bp end block: below
              (2500, 1),            # c4  MAG1 placed through its grouped reference (source 0 and 1): no own row
              (1000, 1),            # c5  MAG1, two own rows summed: m 550, c 560: credited
              (1000, 1),            # c6  tie MAG1 / MAG2 at 0.5, MAG1 first in build order; own cols 600: credited
              (1000, 1),            # c7  MAG1, m/c 949/1000: credited, below a 0.95 floor
              (1000, 1),            # c8  MAG1, m/c 950/1000: credited also at a 0.95 floor
              (5000, 1),            # c9  MAG1, 4990/5000; step 6 GATE_REVERTED from MAG1
              (4000, 1),            # c10 MAG1, 3990/4000; step 6 GATE_REVERTED from MAG2 (another MAG)
              (800, 1),             # c11 unplaced no_hit: residual
              (1000, 2)]            # c12 uninformative on MAG1: no route
A1_PAIRS = [(20, 250, 1),           # f13 MAG1, c 200 = 0.80 L, m 192 = 0.96 c: credited
            (21, 300, 1),           # f14 MAG1, c 237 = 0.79 L, m 228: below (coverage)
            (22, 1250, 1),          # f15 MAG1, c 1000 = 0.80 L, m 959 = 0.959 c: below (identity)
            (23, 300, 1),           # f16 MAG1, no own row: below
            (24, 300, 1),           # f17 MAG2, 300/300: credited
            (25, 300, 0)]           # f18 clustered on MAG1: no route
A1_ASSIGN = [(0, "seed.A", 1), (1, "MAG1", 1), (2, "MAG1", 1), (3, "MAG1", 1), (4, "MAG1", 1), (5, "MAG1", 1),
             (6, "MAG1", 0.5), (6, "MAG2", 0.5), (7, "MAG1", 1), (8, "MAG1", 1), (9, "MAG1", 1), (10, "MAG1", 1),
             (12, "MAG1", 1), (13, "MAG1", 1), (14, "MAG1", 1), (15, "MAG1", 1), (16, "MAG1", 1), (17, "MAG2", 1),
             (18, "MAG1", 1)]
A1_HITS = [(0, "gA", 1000, 1000, 0),
           (1, "MAG1", 480, 500, 1), (1, "gM", 900, 900, 1),        # the grouped reference's row is not MAG1's own
           (2, "MAG1", 499, 499, 1),
           (3, "MAG1", 127, 127, 1),
           (4, "gM", 900, 1000, 0), (4, "gM", 1000, 1000, 1),
           (5, "MAG1", 300, 300, 1), (5, "MAG1", 250, 260, 1),
           (6, "MAG1", 600, 600, 1), (6, "MAG2", 600, 600, 1), (6, "MAG3", 600, 600, 1),
           (7, "MAG1", 949, 1000, 1), (7, "MAG1", 999, 1000, 0),     # a source-0 row on the MAG's name never counts
           (8, "MAG1", 950, 1000, 1),
           (9, "MAG1", 4990, 5000, 1), (10, "MAG1", 3990, 4000, 1),
           (13, "MAG1", 192, 200, 1), (14, "MAG1", 228, 237, 1), (15, "MAG1", 959, 1000, 1), (16, "gM", 290, 300, 1),
           (17, "MAG2", 300, 300, 1), (18, "MAG1", 300, 300, 1)]
A1_GATE = [(9, "MAG1", "GATE_REVERTED"), (10, "MAG2", "GATE_REVERTED"), (1, "MAG1", "LOW_IDENTITY")]


def _a1_run(tmp_path, keep=None):
    return _make_run(tmp_path, A1_CONTIGS, A1_PAIRS, MAGS, A1_ASSIGN, A1_HITS, A1_GATE, keep=keep)


#: the bar these tests' expectations are written for: Andrew's of 2026-12-16 (a1_bar.py's comments). They pin it, so a
#: flip of an a1_bar.py constant is one line and no test edit (amendment 1); test_no_hit_rule_constants reads the file.
BAR_1216 = dict(A1_CONTIG_MIN_COLS=500, A1_CONTIG_MIN_IDENTITY=None, A1_EXCLUDE_GATE_REVERTED=False,
                A1_PAIR_BAR=(0.80, 0.96), A1_REQUIRE_MAG_QC=False, A1_MOVE_TO_PASSING_MAG=False)
#: Andrew's of 2026-12-20 (9:37 PM CST "id >=0.92, any cov"; 9:39 PM CST "Only QC-passing MAGs"; 10:01 PM CST "Move to
#: best passing MAG")
BAR_1220 = dict(A1_CONTIG_MIN_COLS=500, A1_CONTIG_MIN_IDENTITY=None, A1_EXCLUDE_GATE_REVERTED=False,
                A1_PAIR_BAR=(0.0, 0.92), A1_REQUIRE_MAG_QC=True, A1_MOVE_TO_PASSING_MAG=True)


@pytest.fixture
def bar_1216(monkeypatch):
    for k, v in BAR_1216.items():
        monkeypatch.setattr(P, k, v)


def _routes(out):
    t = _cols(f"{out}/fragment_clusters.parquet")
    return dict(zip(t["fragment"], t["nohit_route"]))


def C_(i):
    return f"S__unbinned|c{i}"


def R_(o):
    return f"S__reads|{o}"


def test_a1_routes_and_counts_at_the_default_bar(tmp_path, bar_1216):
    rd, b, th, hp = _a1_run(tmp_path)
    out = str(tmp_path / "fmt")
    counts = P.write_cluster_format(rd, b, th, out, "S", hits=hp, nohit_rules=True)
    ro = _routes(out)
    assert [ro[C_(i)] for i in range(13)] == [
        None, "a1_credited", "residual_mag_below_bar", "residual_mag_below_bar", "residual_mag_below_bar",
        "a1_credited", "a1_credited", "a1_credited", "a1_credited", "a1_credited", "a1_credited", "residual", None]
    assert [ro[R_(o)] for o in range(20, 26)] == ["a1_credited", "residual_mag_below_bar", "residual_mag_below_bar",
                                                  "residual_mag_below_bar", "a1_credited", None]
    t = _cols(f"{out}/fragment_clusters.parquet")
    st = dict(zip(t["fragment"], t["status"]))
    assert all(st[f] == "no_hit" for f, r in ro.items() if r is not None)          # step 8's word stays
    assert all(c is None for f, c in zip(t["fragment"], t["cluster"]) if st[f] == "no_hit")
    a1 = counts["a1"]
    assert (a1["contig_min_cols"], a1["contig_min_identity"], a1["exclude_gate_reverted"], a1["pair_bar"]) == \
        (500, None, False, [0.8, 0.96])
    assert (a1["mag_placed_nohit_contigs"], a1["mag_placed_nohit_read_pairs"]) == (10, 5)
    assert (a1["contigs_credited"], a1["contigs_below_bar"], a1["read_pairs_credited"], a1["read_pairs_below_bar"]) == \
        (7, 3, 2, 3)
    assert a1["contig_bp_credited"] == 900 + 1000 + 1000 + 1000 + 1000 + 5000 + 4000
    assert a1["aligned_cols_credited"] == 500 + 560 + 600 + 1000 + 1000 + 5000 + 4000
    assert a1["read_pair_bp_credited"] == 250 + 300
    assert a1["no_own_alignment"] == {"contigs": 1, "read_pairs": 1}
    assert (a1["mags_with_credit"], a1["tie_decided"]) == (2, 1)
    assert (a1["contigs_passing_bar_gate_reverted"], a1["contigs_gate_reverted_excluded"],
            a1["contigs_below_identity_floor"]) == (1, 0, 0)
    assert a1["gate_status_table"] == "present" and a1["credit_kind"] == "a1_placed_nohit"
    assert a1["read_pair_scale"] == {"pool_json": False}                # no step-8 pool record in this fixture
    assert counts["nohit_route"] == {"a1_credited:contig": 7, "residual_mag_below_bar:contig": 3, "residual:contig": 1,
                                     "a1_credited:read_pair": 2, "residual_mag_below_bar:read_pair": 3}
    assert counts["on_mag_targets_but_not_informative"] == {"no_hit:contig": 10, "uninformative:contig": 1,
                                                            "no_hit:read_pair": 5}
    assert counts["nohit_removed_from_genomes"]["contigs"] == 0
    # a1_fragments.parquet: every MAG-placed no-hit fragment, in pool order, with its evidence
    af = _cols(f"{out}/a1_fragments.parquet")
    assert tuple(af) == P.A1_FRAGMENT_COLUMNS
    assert af["fragment"] == [C_(i) for i in range(1, 11)] + [R_(o) for o in range(20, 25)]
    row = {f: {k: af[k][i] for k in af} for i, f in enumerate(af["fragment"])}
    assert (row[C_(1)]["m"], row[C_(1)]["c"], row[C_(1)]["identity"], row[C_(1)]["mag"]) == (480, 500, 0.96, "MAG1")
    assert (row[C_(4)]["m"], row[C_(4)]["c"], row[C_(4)]["identity"]) == (0, 0, None)    # no own row
    assert (row[C_(5)]["m"], row[C_(5)]["c"]) == (550, 560)                              # two own rows summed
    assert (row[C_(6)]["tie_decided"], row[C_(6)]["w"], row[C_(6)]["mag"]) == (True, 0.5, "MAG1")
    assert row[C_(7)]["m"] == 949                                                       # its source-0 row is not read
    assert (row[R_(20)]["coverage"], row[R_(20)]["identity"], row[R_(20)]["kind"]) == (0.8, 0.96, "read_pair")
    assert (row[R_(21)]["coverage"], row[R_(22)]["identity"]) == (0.79, 0.959)
    assert (row[C_(9)]["gate_reverted_same_mag"], row[C_(10)]["gate_reverted_same_mag"],
            row[C_(1)]["gate_reverted_same_mag"], row[R_(20)]["gate_reverted_same_mag"]) == (True, False, False, None)
    # mag_credit.tsv: one row per MAG target, zeros included
    mc = {r["mag"]: r for r in C.read_tsv(f"{out}/mag_credit.tsv")}
    assert list(mc) == ["MAG1", "MAG2", "MAG3"] and tuple(C.read_tsv(f"{out}/mag_credit.tsv")[0]) == \
        P.MAG_CREDIT_COLUMNS
    m1 = mc["MAG1"]
    assert (m1["contigs_credited"], m1["contig_bp_credited"], m1["aligned_cols_credited"], m1["read_pairs_credited"],
            m1["read_pair_bp_credited"], m1["contigs_below_bar"], m1["read_pairs_below_bar"],
            m1["contigs_no_own_alignment"], m1["read_pairs_no_own_alignment"], m1["credited_tie_decided"]) == \
        ("7", "13900", "12660", "1", "250", "3", "3", "1", "1", "1")
    assert (m1["credit_kind"], m1["contig_min_cols"], m1["contig_min_identity"], m1["exclude_gate_reverted"],
            m1["pair_min_coverage"], m1["pair_min_identity"]) == ("a1_placed_nohit", "500", "", "0", "0.8", "0.96")
    assert (mc["MAG2"]["read_pairs_credited"], mc["MAG2"]["read_pair_bp_credited"], mc["MAG2"]["contigs_credited"]) == \
        ("1", "300", "0")
    assert all(mc["MAG3"][k] == "0" for k in P.MAG_CREDIT_COLUMNS
               if k.startswith(("contigs_", "read_pairs_", "contig_bp", "read_pair_bp", "aligned", "credited")))


def _a1_with(tmp_path, monkeypatch, **const):
    """The A1 toy formatted at the 12-16 bar with const's constants changed (const={}: the bar as it is set now)."""
    for k, v in ({**BAR_1216, **const} if const else {}).items():
        monkeypatch.setattr(P, k, v)
    rd, b, th, hp = _a1_run(tmp_path)
    out = str(tmp_path / "fmt")
    return P.write_cluster_format(rd, b, th, out, "S", hits=hp, nohit_rules=True), _routes(out), out


def test_a1_contig_identity_floor(tmp_path, monkeypatch, bar_1216):
    """A1_CONTIG_MIN_IDENTITY 0.95: a contig at m/c 0.949 is below, one at 0.95 is credited."""
    counts, ro, out = _a1_with(tmp_path, monkeypatch, A1_CONTIG_MIN_IDENTITY=0.95)
    assert (ro[C_(7)], ro[C_(8)]) == ("residual_mag_below_bar", "a1_credited")
    assert ro[C_(1)] == "a1_credited"                                   # 0.96
    a1 = counts["a1"]
    assert (a1["contig_min_identity"], a1["contigs_credited"], a1["contigs_below_bar"],
            a1["contigs_below_identity_floor"]) == (0.95, 6, 4, 1)
    assert a1["read_pairs_credited"] == 2                                # pairs have their own bar
    assert C.read_tsv(f"{out}/mag_credit.tsv")[0]["contig_min_identity"] == "0.95"


def test_a1_gate_reverted_exclusion_on_and_off(tmp_path, monkeypatch, bar_1216):
    """A1_EXCLUDE_GATE_REVERTED: a contig recruit-qc's gate reverted from the MAG it is placed on is not credited
    (residual_mag_gate_reverted); one reverted from another MAG stays credited. Off: both credited, the reverted one
    counted."""
    counts, ro, out = _a1_with(tmp_path / "on", monkeypatch, A1_EXCLUDE_GATE_REVERTED=True)
    assert (ro[C_(9)], ro[C_(10)]) == ("residual_mag_gate_reverted", "a1_credited")
    a1 = counts["a1"]
    assert (a1["exclude_gate_reverted"], a1["contigs_credited"], a1["contigs_gate_reverted_excluded"],
            a1["contigs_passing_bar_gate_reverted"]) == (True, 6, 1, 1)
    assert counts["nohit_route"]["residual_mag_gate_reverted:contig"] == 1
    m1 = C.read_tsv(f"{out}/mag_credit.tsv")[0]
    assert (m1["contigs_gate_reverted"], m1["exclude_gate_reverted"], m1["contigs_credited"]) == ("1", "1", "6")
    monkeypatch.setattr(P, "A1_EXCLUDE_GATE_REVERTED", False)
    counts, ro, out = _a1_with(tmp_path / "off", monkeypatch)
    assert (ro[C_(9)], ro[C_(10)]) == ("a1_credited", "a1_credited")
    assert (counts["a1"]["contigs_gate_reverted_excluded"], counts["a1"]["contigs_passing_bar_gate_reverted"]) == (0, 1)


def test_a1_gate_reverted_exclusion_needs_step6s_table(tmp_path, monkeypatch, bar_1216):
    monkeypatch.setattr(P, "A1_EXCLUDE_GATE_REVERTED", True)
    rd, b, th, hp = _a1_run(tmp_path)
    os.remove(os.path.join(rd, "recruit", "contig_assignments.tsv"))
    with pytest.raises(FileNotFoundError, match="contig_assignments.tsv is missing"):
        P.write_cluster_format(rd, b, th, str(tmp_path / "fmt"), "S", hits=hp, nohit_rules=True)
    assert not os.path.exists(tmp_path / "fmt")                          # refused before anything is written
    monkeypatch.setattr(P, "A1_EXCLUDE_GATE_REVERTED", False)            # off: no table needed, flags unknown
    counts = P.write_cluster_format(rd, b, th, str(tmp_path / "fmt"), "S", hits=hp, nohit_rules=True)
    assert counts["a1"]["gate_status_table"] == "missing" and counts["a1"]["contigs_credited"] == 7
    assert set(_cols(str(tmp_path / "fmt" / "a1_fragments.parquet"))["gate_reverted_same_mag"]) == {None}


def test_a1_pair_bar_none_leaves_pairs_residual(tmp_path, monkeypatch, bar_1216):
    counts, ro, out = _a1_with(tmp_path, monkeypatch, A1_PAIR_BAR=None)
    assert [ro[R_(o)] for o in range(20, 25)] == ["residual_mag_no_bar"] * 5
    assert ro[C_(1)] == "a1_credited"
    a1 = counts["a1"]
    assert (a1["pair_bar"], a1["read_pairs_credited"], a1["read_pairs_no_bar"], a1["contigs_credited"]) == \
        (None, 0, 5, 7)
    m1 = C.read_tsv(f"{out}/mag_credit.tsv")[0]
    assert (m1["pair_min_coverage"], m1["pair_min_identity"], m1["read_pairs_no_bar"]) == ("", "", "4")


def test_a1_pair_bar_moved(tmp_path, monkeypatch, bar_1216):
    """A later 0.97 identity (a one-constant flip): the 0.96 pair falls below."""
    counts, ro, _ = _a1_with(tmp_path, monkeypatch, A1_PAIR_BAR=(0.80, 0.97))
    assert (ro[R_(20)], ro[R_(24)]) == ("residual_mag_below_bar", "a1_credited")
    assert counts["a1"]["pair_bar"] == [0.8, 0.97]


def _a1_1220(tmp_path, monkeypatch, keep=None, **const):
    """The A1 toy formatted at Andrew's 2026-12-20 bar (BAR_1220, const's constants changed), step 9's keep_final from
    keep."""
    for k, v in {**BAR_1220, **const}.items():
        monkeypatch.setattr(P, k, v)
    rd, b, th, hp = _a1_run(tmp_path, keep=keep)
    out = str(tmp_path / "fmt")
    return P.write_cluster_format(rd, b, th, out, "S", hits=hp, nohit_rules=True), _routes(out), out


def test_a1_bar_1220_pairs_at_any_coverage_need_an_own_alignment(tmp_path, monkeypatch):
    """Identity >= 0.92 at coverage 0: f14 (coverage 0.79) and f15 (identity 0.959) are credited now; f16, placed on
    MAG1 with no own-MAG row (c = 0, which passes c >= 0 x L and m >= 0.92 x c), is not. Every MAG passes QC."""
    counts, ro, out = _a1_1220(tmp_path, monkeypatch)
    assert [ro[R_(o)] for o in range(20, 25)] == ["a1_credited", "a1_credited", "a1_credited",
                                                  "residual_mag_below_bar", "a1_credited"]
    a1 = counts["a1"]
    assert (a1["pair_bar"], a1["require_mag_qc"], a1["move_to_passing_mag"], a1["mag_qc_table"]) == \
        ([0.0, 0.92], True, True, "read")
    assert (a1["read_pairs_credited"], a1["read_pairs_below_bar"], a1["contigs_credited"]) == (4, 1, 7)
    assert (a1["contigs_mag_failed_qc"], a1["read_pairs_mag_failed_qc"], a1["mags_failed_qc_with_placements"],
            a1["contigs_moved_to_passing_mag"], a1["read_pairs_moved_to_passing_mag"]) == (0, 0, 0, 0, 0)
    af = _cols(f"{out}/a1_fragments.parquet")
    assert set(af["mag_qc_passed"]) == {True}
    mc = {r["mag"]: r for r in C.read_tsv(f"{out}/mag_credit.tsv")}
    assert (mc["MAG1"]["pair_min_coverage"], mc["MAG1"]["pair_min_identity"], mc["MAG1"]["require_mag_qc"],
            mc["MAG1"]["mag_qc_passed"]) == ("0.0", "0.92", "1", "1")


def test_a1_qc_gate_routes_fragments_on_a_failed_mag_to_the_clearinghouse(tmp_path, monkeypatch):
    """No move (A1_MOVE_TO_PASSING_MAG False). MAG1 keep_final 0: every no-hit fragment placed on it (also the tie c6,
    whose build-order winner is MAG1) is residual_mag_failed_qc, whatever its evidence, and stays a clearinghouse
    query; the counts say how many would have cleared the bar (7 contigs, 3 pairs: f16 has no own row). MAG2 ('True',
    cluster_pool's other passing spelling) keeps its credit."""
    counts, ro, out = _a1_1220(tmp_path, monkeypatch, keep={"MAG1": "0", "MAG2": "True"}, A1_MOVE_TO_PASSING_MAG=False)
    assert [ro[C_(i)] for i in range(1, 11)] == ["residual_mag_failed_qc"] * 10
    assert [ro[R_(o)] for o in range(20, 25)] == ["residual_mag_failed_qc"] * 4 + ["a1_credited"]
    assert ro[C_(11)] == "residual" and ro[C_(0)] is None
    a1 = counts["a1"]
    assert (a1["contigs_credited"], a1["contigs_below_bar"], a1["contigs_mag_failed_qc"],
            a1["contigs_passing_bar_mag_failed_qc"]) == (0, 0, 10, 7)
    assert (a1["read_pairs_credited"], a1["read_pairs_below_bar"], a1["read_pairs_mag_failed_qc"],
            a1["read_pairs_passing_bar_mag_failed_qc"]) == (1, 0, 4, 3)
    assert (a1["mags_with_credit"], a1["mags_failed_qc_with_placements"], a1["contig_bp_credited"]) == (1, 1, 0)
    assert (a1["contigs_recorded_only"], a1["read_pairs_recorded_only"], a1["contigs_moved_to_passing_mag"]) == \
        (10, 4, 0)
    assert counts["nohit_route"] == {"residual_mag_failed_qc:contig": 10, "residual:contig": 1,
                                     "residual_mag_failed_qc:read_pair": 4, "a1_credited:read_pair": 1}
    af = _cols(f"{out}/a1_fragments.parquet")
    qc = dict(zip(af["fragment"], af["mag_qc_passed"]))
    assert qc[C_(1)] is False and qc[R_(24)] is True
    mod = dict(zip(af["fragment"], af["modeling_credit"]))
    assert mod[C_(1)] is False and mod[R_(24)] is True and not any(af["moved_to_passing_mag"])
    assert dict(zip(af["fragment"], af["credited_mag"]))[R_(24)] == "MAG2"
    mc = {r["mag"]: r for r in C.read_tsv(f"{out}/mag_credit.tsv")}
    assert (mc["MAG1"]["mag_qc_passed"], mc["MAG1"]["contigs_credited"], mc["MAG1"]["contigs_mag_failed_qc"],
            mc["MAG1"]["contigs_passing_bar_mag_failed_qc"], mc["MAG1"]["read_pairs_mag_failed_qc"],
            mc["MAG1"]["read_pairs_passing_bar_mag_failed_qc"]) == ("0", "0", "10", "7", "4", "3")
    assert (mc["MAG2"]["mag_qc_passed"], mc["MAG2"]["read_pairs_credited"]) == ("1", "1")
    assert mc["MAG3"]["mag_qc_passed"] == "1"
    # the export skips only CLEARINGHOUSE_SKIP_ROUTES: every no-hit contig is a query again (none is credited)
    t = _cols(f"{out}/fragment_clusters.parquet")
    nohit_contigs = {f for f, k, st in zip(t["fragment"], t["kind"], t["status"]) if st == "no_hit" and k == "contig"}
    skipped = {f for f, r in zip(t["fragment"], t["nohit_route"]) if r in P.CLEARINGHOUSE_SKIP_ROUTES}
    assert len(nohit_contigs) == 11 and not (nohit_contigs & skipped) and skipped == {R_(24)}


def test_a1_move_credits_the_best_passing_mag(tmp_path, monkeypatch):
    """Andrew's 2026-12-20 rule (BAR_1220, the move on). MAG1 keep_final 0: c6, placed on MAG1, aligns to MAG2 and MAG3
    (600/600 each, over 500 columns): it moves to MAG2, first in build order, flagged as a tie. No other fragment on
    MAG1 has an own-MAG row on a passing MAG: 9 contigs and 4 pairs stay recorded only (queries). f17 stays on MAG2."""
    counts, ro, out = _a1_1220(tmp_path, monkeypatch, keep={"MAG1": "0"})
    assert ro[C_(6)] == "a1_credited" and ro[R_(24)] == "a1_credited"
    assert [ro[C_(i)] for i in (1, 2, 3, 4, 5, 7, 8, 9, 10)] == ["residual_mag_failed_qc"] * 9
    assert [ro[R_(o)] for o in range(20, 24)] == ["residual_mag_failed_qc"] * 4
    a1 = counts["a1"]
    assert (a1["contigs_credited"], a1["read_pairs_credited"], a1["contigs_moved_to_passing_mag"],
            a1["read_pairs_moved_to_passing_mag"], a1["contigs_recorded_only"], a1["read_pairs_recorded_only"],
            a1["move_tie_decided"], a1["contigs_mag_failed_qc"], a1["contigs_passing_bar_mag_failed_qc"]) == \
        (1, 1, 1, 0, 9, 4, 1, 10, 7)
    assert (a1["mags_with_credit"], a1["contig_bp_credited"], a1["aligned_cols_credited"], a1["tie_decided"]) == \
        (1, 1000, 600, 0)
    af = _cols(f"{out}/a1_fragments.parquet")
    row = {f: {k: af[k][i] for k in af} for i, f in enumerate(af["fragment"])}
    c6 = row[C_(6)]
    assert (c6["mag"], c6["credited_mag"], c6["credited_m"], c6["credited_c"], c6["moved_to_passing_mag"],
            c6["move_tie_decided"], c6["modeling_credit"], c6["mag_qc_passed"], c6["m"], c6["c"]) == \
        ("MAG1", "MAG2", 600, 600, True, True, True, False, 600, 600)
    assert (row[C_(1)]["credited_mag"], row[C_(1)]["credited_m"], row[C_(1)]["modeling_credit"]) == (None, None, False)
    mc = {r["mag"]: r for r in C.read_tsv(f"{out}/mag_credit.tsv")}
    assert (mc["MAG2"]["contigs_credited"], mc["MAG2"]["contigs_moved_in"], mc["MAG2"]["read_pairs_credited"],
            mc["MAG2"]["credited_tie_decided"], mc["MAG2"]["aligned_cols_credited"]) == ("1", "1", "1", "1", "600")
    assert (mc["MAG1"]["contigs_credited"], mc["MAG1"]["contigs_moved_out"], mc["MAG1"]["contigs_mag_failed_qc"],
            mc["MAG1"]["move_to_passing_mag"]) == ("0", "1", "10", "1")
    assert mc["MAG3"]["contigs_credited"] == "0"
    # the move needs a passing MAG: with MAG2 and MAG3 failing too, c6 stays recorded only
    counts, ro, _ = _a1_1220(tmp_path / "all_failed", monkeypatch, keep={"MAG1": "0", "MAG2": "0", "MAG3": "0"})
    assert ro[C_(6)] == "residual_mag_failed_qc" and counts["a1"]["contigs_credited"] == 0


def _b1_hits_run(tmp_path):
    """_b1_run's layout with source-0 rows for the B1 fragments (seed.A's refs gA and gA2), a row on a reference
    outside the genome (gX) and a source-1 row; c4 (no_hit on MAG1) has no own-MAG row."""
    return _make_run(
        tmp_path, contigs=[(1000, 0), (1500, 1), (2000, 1), (1200, 0), (900, 1)],
        pairs=[(10, 300, 1), (11, 300, 0), (12, 300, 0), (13, 300, 1)],
        genomes=[("MAG1", "mag", "gM"), ("seed.A", "seed", "gA;gA2"), ("seed.B", "seed", "gB"),
                 ("seed.C", "seed", "gC")],
        assign=[(0, "seed.A", 1), (1, "seed.A", 1), (2, "seed.B", 1), (3, "seed.C", 1), (4, "MAG1", 1),
                (5, "seed.A", 1), (6, "seed.C", 1), (7, "MAG1", 1)],
        hits_rows=[(1, "gA", 1400, 1480, 0), (1, "gA", 10, 20, 0), (1, "gA2", 1300, 1500, 0), (1, "gX", 1499, 1500, 0),
                   (1, "gA2", 1500, 1500, 1), (2, "gB", 900, 1000, 0), (5, "gA2", 280, 300, 0)])


def test_b1_record_keeps_the_greedy_placement(tmp_path):
    """b1_fragments.parquet: every B1 fragment with the greedy genome the build placed it in (name and key), its
    weight, and the genome's reference with the most matched bases over source-0 rows (summed per reference; a row on
    a reference outside the genome or of source 1 is not read). A record only: modeling_credit False, still a query."""
    rd, b, th, hp = _b1_hits_run(tmp_path)
    out = str(tmp_path / "fmt")
    P.write_cluster_format(rd, b, th, out, "S", hits=hp, nohit_rules=True)
    t = _cols(f"{out}/b1_fragments.parquet")
    assert tuple(t) == P.B1_FRAGMENT_COLUMNS
    assert t["fragment"] == [C_(1), C_(2), R_(10)] and t["genome"] == ["seed.A", "seed.B", "seed.A"]
    gm = {r["greedy_genome"]: r["genome_key"] for r in C.read_tsv(f"{out}/greedy_map.tsv")}
    assert t["genome_key"] == [gm["seed.A"], gm["seed.B"], gm["seed.A"]]
    assert (t["ref"], t["m"], t["c"]) == (["gA", "gB", "gA2"], [1410, 900, 280], [1500, 1000, 300])
    assert t["identity"] == [0.94, 0.9, 0.933333] and t["coverage"] == [1.0, 0.5, 1.0]
    assert set(t["modeling_credit"]) == {False} and set(t["nohit_route"]) == {"residual_from_greedy"}
    ro = _routes(out)
    assert [ro[C_(1)], ro[C_(2)], ro[R_(10)]] == ["residual_from_greedy"] * 3


def test_a1_qc_gate_needs_step9s_table_with_every_mag_target(tmp_path, monkeypatch):
    for k, v in BAR_1220.items():
        monkeypatch.setattr(P, k, v)
    rd, b, th, hp = _a1_run(tmp_path)
    qc_table = os.path.join(rd, "final", "refine_summary.tsv")
    rows = C.read_tsv(qc_table)
    os.remove(qc_table)
    with pytest.raises(FileNotFoundError, match="refine_summary.tsv is missing"):
        P.write_cluster_format(rd, b, th, str(tmp_path / "fmt"), "S", hits=hp, nohit_rules=True)
    assert not os.path.exists(tmp_path / "fmt")                          # refused before anything is written
    C.write_tsv(qc_table, [r for r in rows if r["mag"] != "MAG3"], ("mag", "status", "keep_final"))
    with pytest.raises(ValueError, match=r"no row for 1 MAG target.*MAG3"):
        P.write_cluster_format(rd, b, th, str(tmp_path / "fmt"), "S", hits=hp, nohit_rules=True)
    monkeypatch.setattr(P, "A1_REQUIRE_MAG_QC", False)                   # off: the table is not read
    with pytest.raises(ValueError, match="move_to_passing_mag needs require_mag_qc"):
        P.write_cluster_format(rd, b, th, str(tmp_path / "fmt"), "S", hits=hp, nohit_rules=True)
    monkeypatch.setattr(P, "A1_MOVE_TO_PASSING_MAG", False)
    os.remove(qc_table)
    counts = P.write_cluster_format(rd, b, th, str(tmp_path / "fmt"), "S", hits=hp, nohit_rules=True)
    assert counts["a1"]["mag_qc_table"] == "not read" and counts["a1"]["read_pairs_credited"] == 4
    assert set(_cols(str(tmp_path / "fmt" / "a1_fragments.parquet"))["mag_qc_passed"]) == {None}


def test_check_a1_coverage_zero_and_the_qc_switch():
    a1 = dict(contig_min_cols=500, contig_min_identity=None, exclude_gate_reverted=False, pair_bar=[0.0, 0.92],
              require_mag_qc=True, move_to_passing_mag=True)
    assert P.check_a1(dict(a1)) == a1
    for bad in ([-0.1, 0.92], [0.8, 0.0], [1.1, 0.9], [0.8, 1.01]):
        with pytest.raises(ValueError, match="pair_bar"):
            P.check_a1({**a1, "pair_bar": bad})
    with pytest.raises(ValueError, match="require_mag_qc"):
        P.check_a1({**a1, "require_mag_qc": 1})
    with pytest.raises(ValueError, match="move_to_passing_mag"):
        P.check_a1({**a1, "move_to_passing_mag": "yes"})
    with pytest.raises(ValueError, match="needs require_mag_qc"):
        P.check_a1({**a1, "require_mag_qc": False})
    with pytest.raises(ValueError, match="A1 parameters"):
        P.check_a1({k: v for k, v in a1.items() if k != "require_mag_qc"})


def test_a1_without_hits_gives_no_bar(tmp_path):
    rd, b, th, _ = _a1_run(tmp_path)
    out = str(tmp_path / "fmt")
    counts = P.write_cluster_format(rd, b, th, out, "S", nohit_rules=True)
    ro = _routes(out)
    assert {ro[C_(i)] for i in range(1, 11)} == {ro[R_(o)] for o in range(20, 25)} == {"residual_mag_no_bar"}
    assert (counts["a1"]["contigs_no_bar"], counts["a1"]["read_pairs_no_bar"], counts["a1"]["contigs_credited"]) == \
        (10, 5, 0)


def test_a1_explicit_bar_overrides_the_constants(tmp_path, monkeypatch):
    """The greedy stage passes the bar its key holds (a1=...); it wins over the module constants."""
    monkeypatch.setattr(P, "A1_CONTIG_MIN_COLS", 10 ** 9)
    rd, b, th, hp = _a1_run(tmp_path)
    out = str(tmp_path / "fmt")
    a1 = dict(contig_min_cols=500, contig_min_identity=None, exclude_gate_reverted=False, pair_bar=[0.8, 0.96],
              require_mag_qc=False, move_to_passing_mag=False)
    counts = P.write_cluster_format(rd, b, th, out, "S", hits=hp, nohit_rules=True, a1=a1)
    assert counts["a1"]["contigs_credited"] == 7
    with pytest.raises(ValueError, match="A1 parameters"):
        P.write_cluster_format(rd, b, th, out, "S", hits=hp, nohit_rules=True, a1={**a1, "extra": 1})
    with pytest.raises(ValueError, match="pair_bar"):
        P.write_cluster_format(rd, b, th, out, "S", hits=hp, nohit_rules=True, a1={**a1, "pair_bar": [0.8]})


def test_a1_evidence_reads_only_own_mag_source1_rows(tmp_path):
    rd, b, th, hp = _a1_run(tmp_path)
    m, c = P.a1_evidence(hp, [1, 4, 5, 7, 13, 99], ["MAG1", "MAG1", "MAG1", "MAG1", "MAG1", "NOT_IN_VOCAB"])
    assert m.tolist() == [480, 0, 550, 949, 192, 0] and c.tolist() == [500, 0, 560, 1000, 200, 0]
    m, c = P.a1_evidence(hp, [], [])
    assert len(m) == len(c) == 0


def test_no_hit_rule_constants():
    from mag_pipeline import recruit as RC
    assert P.GATE_REVERTED == RC.GATE_REVERTED
    assert P.CLEARINGHOUSE_SKIP_ROUTES == ("a1_credited",) and set(P.CLEARINGHOUSE_SKIP_ROUTES) <= set(P.ROUTES)
    assert P.ROUTE_MAG_FAILED_QC in P.ROUTES and P.ROUTE_MAG_FAILED_QC not in P.CLEARINGHOUSE_SKIP_ROUTES
    assert P.ROUTE_COLUMN == "nohit_route" and len(set(P.ROUTES)) == len(P.ROUTES)
    # the bar comes from a1_bar.py's five constants, whatever their values (a flip edits that file only: amendment 1's
    # one-constant flip; the decided values and their times are in a1_bar.py's comments)
    from mag_pipeline import a1_bar as B
    assert P.a1_params() == P.check_a1(dict(
        contig_min_cols=B.A1_CONTIG_MIN_COLS, contig_min_identity=B.A1_CONTIG_MIN_IDENTITY,
        exclude_gate_reverted=bool(B.A1_EXCLUDE_GATE_REVERTED),
        pair_bar=None if B.A1_PAIR_BAR is None else [float(x) for x in B.A1_PAIR_BAR],
        require_mag_qc=bool(B.A1_REQUIRE_MAG_QC), move_to_passing_mag=bool(B.A1_MOVE_TO_PASSING_MAG)))
    assert tuple(P.a1_params()) == P.A1_KEYS
    assert all(getattr(P, n) is getattr(B, n) for n in A1_NAMES)


A1_NAMES = ("A1_CONTIG_MIN_COLS", "A1_CONTIG_MIN_IDENTITY", "A1_EXCLUDE_GATE_REVERTED", "A1_PAIR_BAR",
            "A1_REQUIRE_MAG_QC", "A1_MOVE_TO_PASSING_MAG")


def test_a1_bar_module_holds_only_the_a1_constants():
    """a1_bar.py is outside the code digests (greedy.CODE_MODULES, the golden test's _CODE_MODULES), so it may hold
    nothing but its docstring and one literal assignment per A1 constant: no logic can change outside the digests."""
    import ast
    from mag_pipeline import a1_bar as B
    from mag_pipeline import greedy as G
    tree = ast.parse(open(B.__file__).read())
    body = tree.body
    assert isinstance(body[0], ast.Expr) and isinstance(body[0].value, ast.Constant)            # the docstring
    names = []
    for node in body[1:]:
        assert isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name), \
            ast.dump(node)
        ast.literal_eval(node.value)                                  # a literal: a number, None, a bool, a tuple
        names.append(node.targets[0].id)
    assert sorted(names) == sorted(A1_NAMES)
    assert "a1_bar" not in G.CODE_MODULES


def _gate():
    import importlib.util
    path = os.path.join(os.path.dirname(P.__file__), "analysis", "greedy_stage", "landing2_gate.py")
    spec = importlib.util.spec_from_file_location("landing2_gate_cpg", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.parametrize("keep,move", [(None, True), ({"MAG1": "0"}, True), ({"MAG1": "0"}, False),
                                       ({"MAG1": "0", "MAG2": "0", "MAG3": "0"}, True), ("b1", True)])
def test_landing2_gate_recount_equals_the_format_under_the_1220_rules(tmp_path, monkeypatch, keep, move):
    """landing2_gate.py's import-free recount (QC gate, the move, the B1 record) agrees with write_cluster_format on
    the A1 toy laid out as a greedy stage run; a tampered credited MAG then fails it."""
    from mag_pipeline import greedy as G
    for k, v in {**BAR_1220, "A1_MOVE_TO_PASSING_MAG": move}.items():
        monkeypatch.setattr(P, k, v)
    rd, b, th, hp = _a1_run(tmp_path, keep=keep) if keep != "b1" else _b1_hits_run(tmp_path)
    g = os.path.join(rd, "greedy")
    shutil.copytree(b, os.path.join(g, "build"))
    os.makedirs(os.path.join(g, "stage"))
    shutil.copy(hp, os.path.join(g, "stage", "hits.npz"))
    counts = P.write_cluster_format(rd, os.path.join(g, "build"), th, g, "S", hits=hp, nohit_rules=True)
    C.write_json(os.path.join(g, "build", "build.json"), {"version": G.VERSIONS["build"], "params": {}})
    C.write_json(os.path.join(g, "summary.json"), {"version": G.VERSIONS["format"], "key": "k",
                                                   "params": {"nohit_rules": {"a1": P.a1_params()}},
                                                   "counts": counts})
    gate = _gate()
    out = str(tmp_path / "gate.json")
    assert gate.main(["--run-dir", rd, "--out", out]) == 0, C.read_json(out)["failed"]
    res = C.read_json(out)
    assert {"format.a1_fragments_credited_mag", "format.mag_credit_by_credited_mag", "format.b1_record_set",
            "format.route_failed_qc_set", "format.no_credit_on_failed_qc_mag"} <= set(res["checks"])
    if keep == "b1":                                                     # B1's record: a tampered reference fails
        assert res["checks"]["format.b1_record_evidence"]["ok"] and len(_cols(os.path.join(g, "b1_fragments.parquet"))
                                                                          ["fragment"]) == 3
        t = pq.read_table(os.path.join(g, "b1_fragments.parquet")).to_pandas()
        t.loc[0, "ref"] = "gA2"
        pq.write_table(pa.Table.from_pandas(t, preserve_index=False), os.path.join(g, "b1_fragments.parquet"))
        assert gate.main(["--run-dir", rd, "--out", out]) == 3
        assert C.read_json(out)["failed"] == ["format.b1_record_evidence"]
    af = pq.read_table(os.path.join(g, "a1_fragments.parquet")).to_pandas()
    if (af.moved_to_passing_mag).any():
        af.loc[af.moved_to_passing_mag, "credited_mag"] = "MAG3"
        pq.write_table(pa.Table.from_pandas(af, preserve_index=False), os.path.join(g, "a1_fragments.parquet"))
        assert gate.main(["--run-dir", rd, "--out", out]) == 3
        assert "format.a1_fragments_credited_mag" in C.read_json(out)["failed"]
