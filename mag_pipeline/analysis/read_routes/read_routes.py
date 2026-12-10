#!/usr/bin/env python
"""read_routes.py -- every route a read pair (and a contig) of one sample takes through the
mag_pipeline, through taxfold and the `_c` cluster genomes: compute (a JSON of per-pair counts with
exact partition checks) and plot (a Sankey in the read_flow deck style).

This extends analysis/read_flow (the owner session's figure, left untouched) by two columns: the
step-9 pool outcome of each cluster and the destination after taxfold (analysis/taxfold) and
cluster_pgenome (analysis/cluster_pgenome).

HYBRID PREVIEW. The MAGs, steps 1-5, 8 and 9 are the R2A_B_H2O.v2 run; step 6's credit is the
production read-credit table (salterns_all/R2A_B_H2O.combined_031, tiers t_P 0.98 / t_L 0.96), the
table the taxfold and cluster_pgenome pilots excluded. Both tables index the same raw read pairs
(read_ordinal), but production's MAG set differs from v2's, so this is a preview, not a production
run.

Per-pair precedence (each pair counted once):
  column 1: binned (v2: outside v2's step-6 pool) | unbinned contigs only | unassembled (campaign mask)
  column 2, pairs of v2's step-6 pool: credited P (v2 RECRUITED, or production tier P) |
            credited L (production tier L) | hit, not credited (v2 DECOY, AMBIGUOUS, LOW_IDENTITY) |
            no reliable hit (v2 UNCLASSIFIED)
  column 3, step 8 (v2's 2 M-pair subsample of its 19.06 M uncredited pairs, scale 9.531):
            clustered | too many hits (uninformative) | no hit; per column-2 cell, clustered and
            uninformative are the sampled count x scale, and no hit is the rest of the cell (stated:
            the subsample's own no-hit count x scale is recorded beside it)
  column 4, clustered pairs by the cluster's step-9 outcome: POOLED_HQ / POOLED_MQ / FAILED_QC /
            NOT_ASSESSABLE / too_small
  column 5, destination: in a MAG (binned + P + L) | folded onto a QC-passed MAG (taxfold, pool
            fold) | pooled cluster genome | folded onto a failed-QC MAG (taxfold amendment 6) |
            `_c` cluster genome (cluster_pgenome) | unassigned (S(top) below the 0.01 floor, or a top
            hit below family)

  ~/Documents/py_venv/bin/python read_routes.py compute --out read_routes.json
  ~/Documents/py_venv/bin/python read_routes.py plot --json read_routes.json --out read_routes.png

Read-only on every input. Times are US Central.
"""
import argparse
import collections
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
WT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))           # the prFBA-taxfold worktree
sys.path.insert(0, WT)
from mag_pipeline import common as C  # noqa: E402

RUN = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/R2A_B_H2O.v2"
PROD_RA = ("/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_all/R2A_B_H2O.combined_031/"
           "recruit/read_assignments.parquet")
TAXFOLD = os.path.join(WT, "mag_pipeline", "analysis", "taxfold", "pilot_R2A_B_H2O_v2_nonpoolfold")
CPG = os.path.join(WT, "mag_pipeline", "analysis", "cluster_pgenome", "pilot_R2A_B_H2O_v2_nonpoolfold")

CREDITED = ("RECRUITED", "CLUSTER_CREDIT")
HIT = ("DECOY", "AMBIGUOUS", "LOW_IDENTITY")
S6 = ("credP", "credL", "hit", "nohit")                 # column 2 classes, codes 0..3
FATES = ("clustered", "unclustered", "uninformative", "no_hit")
OUTCOMES = ("POOLED_HQ", "POOLED_MQ", "FAILED_QC", "NOT_ASSESSABLE", "too_small")
DESTS = ("fold_pass", "pooled", "fold_fail", "cgenome", "unassigned")


def unpack(path, n):
    m = np.load(path, allow_pickle=False)
    if m.dtype == np.bool_ and m.shape == (n,):
        return m
    if m.dtype != np.uint8 or m.shape != ((n + 7) // 8,):
        raise ValueError(f"{path}: {m.dtype} {m.shape} is neither bool[{n}] nor packbits of {n}")
    return np.unpackbits(m, count=n).astype(bool)


def status_array(ra_path, n, cols=("read_ordinal", "status")):
    """read_ordinal -> status string index (and credit tier) over all n pairs; -1 = no row."""
    import pyarrow.parquet as pq
    pf = pq.ParquetFile(ra_path)
    names = pf.schema_arrow.names
    want = list(cols) + (["credit_tier"] if "credit_tier" in names else [])
    vocab = {}
    st = np.full(n, -1, np.int16)
    tier = np.zeros(n, np.int8)                            # 0 none, 1 P, 2 L
    for g in range(pf.num_row_groups):
        t = pf.read_row_group(g, columns=want)
        o = t.column("read_ordinal").to_numpy().astype(np.int64)
        s = t.column("status").to_pylist()
        code = np.fromiter((vocab.setdefault(v, len(vocab)) for v in s), np.int16, len(s))
        if np.any(st[o] != -1):
            raise ValueError(f"{ra_path}: read_ordinal listed twice")
        st[o] = code
        if "credit_tier" in want:
            ct = t.column("credit_tier").to_pylist()
            tier[o] = np.fromiter((2 if v == "L" else 1 if v == "P" else 0 for v in ct), np.int8, len(ct))
    inv = {v: k for k, v in vocab.items()}
    return st, tier, inv


def is_in(st, inv, names):
    codes = [c for c, v in inv.items() if v in names]
    return np.isin(st, codes) if codes else np.zeros(len(st), bool)


def compute(out, run_dir=RUN, prod_ra=PROD_RA, taxfold_dir=TAXFOLD, cpg_dir=CPG):
    import pyarrow.parquet as pq
    rs = C.read_json(os.path.join(run_dir, "recruit", "summary.json"))
    rp = rs["reads"]["pool"]
    n = int(rp["pairs"])
    key = C.read_json(os.path.join(run_dir, "recruit", "reads", "reads_all.done.json"))["key"]
    unasm_path = key["campaign"]["mask"]["path"]
    unasm = unpack(unasm_path, n)
    pool = unpack(os.path.join(run_dir, "recruit", "reads", "unbinned.mask.npy"), n)
    assert int(unasm.sum()) == rp["unassembled"] and int(pool.sum()) == rp["unbinned_pairs"]
    assert not np.any(unasm & ~pool), "an unassembled pair outside step 6's pool"
    binned = ~pool
    ubc = pool & ~unasm
    origin = np.where(binned, 0, np.where(unasm, 2, 1)).astype(np.int8)   # 0 binned, 1 ubc, 2 unasm

    # ---- step 6: v2 status, production tier
    v2, _, v2inv = status_array(os.path.join(run_dir, "recruit", "read_assignments.parquet"), n)
    assert np.array_equal(v2 >= 0, pool), "v2's step-6 table is not exactly its pool"
    pr, ptier, prinv = status_array(prod_ra, n)
    prod_cred = is_in(pr, prinv, CREDITED)
    prod_P = prod_cred & (ptier != 2)                     # tier P, or a credited row without a tier
    prod_L = prod_cred & (ptier == 2)
    v2_cred = is_in(v2, v2inv, CREDITED)
    v2_hit = is_in(v2, v2inv, HIT)
    v2_none = is_in(v2, v2inv, ("UNCLASSIFIED",))
    assert np.array_equal(v2_cred | v2_hit | v2_none, pool), "unknown v2 step-6 status"
    h6 = np.full(n, -1, np.int8)
    credP = pool & (v2_cred | prod_P)
    credL = pool & ~credP & prod_L
    h6[credP] = 0
    h6[credL] = 1
    h6[pool & ~credP & ~credL & v2_hit] = 2
    h6[pool & ~credP & ~credL & v2_none] = 3
    assert np.array_equal(h6 >= 0, pool)
    s6 = {og: {s: int(np.sum((h6 == i) & (origin == oi))) for i, s in enumerate(S6)}
          for oi, og in ((1, "unbinned_contig"), (2, "unassembled"))}

    # ---- which MAGs: QC-passed (final keep, the pool's MAGs) or failed-QC, per run's own MAG set.
    # Binned pairs: the MAG of the pair's highest-scoring final-MAG mapping row, ties split
    # (taxfold.binned_pairs). Credited pairs: production's MAG for production P / L, else v2's.
    from mag_pipeline import taxfold as TF

    def keep_of(rd):
        return {r["mag"]: r["keep_final"] in ("1", "True")
                for r in C.read_tsv(os.path.join(rd, "final", "refine_summary.tsv"))}

    def cred_mag(ra_path):
        t = pq.read_table(ra_path, columns=["read_ordinal", "mag", "status"]).to_pandas()
        t = t[t.status.isin(CREDITED)]
        return dict(zip(t.read_ordinal.to_numpy(np.int64), t.mag))

    prod_dir = os.path.dirname(os.path.dirname(os.path.abspath(prod_ra)))
    keep_v2, keep_prod = keep_of(run_dir), keep_of(prod_dir)
    rj = C.read_json(os.path.join(run_dir, "run.json"))
    mem = C.read_tsv(os.path.join(run_dir, "final", "membership.tsv"))
    contig_mag = {r["original_contig"]: r["mag"] for r in mem}
    mags = sorted(set(contig_mag.values()))
    b_arr, b_stats, b_mask = TF.binned_pairs(rj["inputs"]["campaign_dir"], rs["sample"], contig_mag, mags)
    if not np.array_equal(b_mask, binned):
        raise ValueError("taxfold.binned_pairs's binned set is not v2's (outside the step-6 pool)")
    unknown = [m for m in mags if m not in keep_v2]
    if unknown:
        raise ValueError(f"v2 MAGs without a refine_summary row: {unknown[:3]}")
    binned_by = {"pass": float(sum(v for m, v in zip(mags, b_arr) if keep_v2[m])),
                 "fail": float(sum(v for m, v in zip(mags, b_arr) if not keep_v2[m]))}
    m_v2, m_prod = cred_mag(os.path.join(run_dir, "recruit", "read_assignments.parquet")), cred_mag(prod_ra)
    cred_by = {"credP": collections.Counter(), "credL": collections.Counter()}
    for name, sel in (("credP", credP), ("credL", credL)):
        for o, pp in zip(np.flatnonzero(sel), prod_cred[sel]):
            if pp:
                k = keep_prod.get(m_prod[o])
            else:
                k = keep_v2.get(m_v2[o])
            if k is None:
                raise ValueError(f"credited pair {o}: its MAG has no refine_summary row")
            cred_by[name]["pass" if k else "fail"] += 1
    mag_split = dict(binned=binned_by, credP=dict(cred_by["credP"]), credL=dict(cred_by["credL"]),
                     n_mags=dict(v2_pass=sum(keep_v2.values()), v2_fail=len(keep_v2) - sum(keep_v2.values()),
                                 prod_pass=sum(keep_prod.values()),
                                 prod_fail=len(keep_prod) - sum(keep_prod.values())),
                     rule="binned: the MAG of the highest-scoring final-MAG mapping row (ties split, "
                          "taxfold.binned_pairs); credited: production's MAG when production credits the "
                          "pair (P or L), else v2's; QC-passed = final/refine_summary.tsv keep_final")
    xt = {"credP_from": {"v2_and_prod": int(np.sum(pool & v2_cred & prod_P)),
                         "v2_only": int(np.sum(pool & v2_cred & ~prod_P)),
                         "prod_P_only": int(np.sum(pool & ~v2_cred & prod_P))},
          "v2_recruited_prod_L": int(np.sum(pool & v2_cred & prod_L)),
          "prod_credit_on_v2_binned": {"P": int(np.sum(binned & prod_P)), "L": int(np.sum(binned & prod_L))},
          "prod_credit_by_v2_status": {
              f"{v2inv[c]}|{t}": int(np.sum((v2 == c) & m))
              for c in v2inv for t, m in (("P", prod_P), ("L", prod_L))},
          "prod_rows_outside_v2_pool": int(np.sum(binned & (pr >= 0))),
          "prod_status": {prinv[c]: int(np.sum(pr == c)) for c in prinv},
          "prod_tiers": {"P": int(prod_P.sum()), "L": int(prod_L.sum())}}

    # ---- step 8: v2's subsample
    cdir = os.path.join(run_dir, "clusters")
    pj = C.read_json(os.path.join(cdir, "work", "pool.json"))
    n_before, n_sub = int(pj["reads"]["n_pool_before_cap"]), int(pj["n_read_pairs"])
    scale = n_before / n_sub
    assert n_before == int(pool.sum() - (pool & v2_cred).sum()), "step 8's pool is not v2's uncredited pairs"
    fc = pq.read_table(os.path.join(cdir, "fragment_clusters.parquet"),
                       columns=["fragment", "kind", "cluster", "status"]).to_pandas()
    rpf = fc[fc.kind == "read_pair"]
    assert len(rpf) == n_sub
    ords = rpf.fragment.map(lambda f: int(f.rsplit("|", 1)[-1])).to_numpy(np.int64)
    if np.any(v2_cred[ords]) or not np.all(pool[ords]):
        raise ValueError("a step-8 sampled pair is v2-credited or outside v2's pool")
    cell = h6[ords]
    fate = rpf.status.to_numpy()
    bad = set(fate) - set(FATES)
    if bad:
        raise ValueError(f"unknown step-8 statuses {bad}")
    sub = {s: {f: int(np.sum((cell == i) & (fate == f))) for f in FATES} for i, s in enumerate(S6)}
    now_credited = int(np.sum(cell <= 1))
    now_credited_clustered = int(np.sum((cell <= 1) & (fate == "clustered")))
    # per (origin, cell): estimates; no_hit = the rest of the cell
    est = {}
    for oi, og in ((1, "unbinned_contig"), (2, "unassembled")):
        est[og] = {}
        for i, s in ((2, "hit"), (3, "nohit")):
            tot = int(np.sum((h6 == i) & (origin == oi)))
            m = (cell == i) & (origin[ords] == oi)
            e = {f: scale * int(np.sum(m & (fate == f))) for f in ("clustered", "unclustered", "uninformative")}
            e["no_hit_sampled_x_scale"] = scale * int(np.sum(m & (fate == "no_hit")))
            e["no_hit"] = tot - e["clustered"] - e["unclustered"] - e["uninformative"]
            if e["no_hit"] < 0:
                raise ValueError(f"negative no-hit residual in {og}|{s}: {e}")
            e["cell_total"] = tot
            est[og][s] = e

    # ---- step 9 outcome and destination per cluster
    tf = {int(r["cluster"]): r for r in C.read_tsv(os.path.join(taxfold_dir, "clusters.tsv"))}
    cs = {int(r["cluster"]): r for r in C.read_tsv(os.path.join(cpg_dir, "cluster_scores.tsv"))}
    qc = {int(r["cluster"]): r for r in C.read_tsv(os.path.join(run_dir, "pool", "cluster_qc.tsv"))}
    ct = {int(r["cluster"]): r for r in C.read_tsv(os.path.join(cdir, "clusters.tsv"))}
    outcome = {c: (qc[c]["outcome"] if c in qc else r["status"]) for c, r in ct.items()}

    def dest(c):
        o = outcome[c]
        if o.startswith("POOLED"):
            return "pooled"
        r = tf.get(c)
        if r is None:
            return None                                  # no sampled uncredited pair: not in taxfold's table
        if r["fold_kind"] == "pool":
            return "fold_pass"
        if r["fold_kind"] == "nonpool":
            return "fold_fail"
        s = cs[c]
        return "unassigned" if s["abstain"] else "cgenome"

    clu = rpf[(cell >= 2) & (fate == "clustered")]
    n_by = clu.cluster.astype(np.int64).value_counts().to_dict()
    for c, k in n_by.items():
        if c in tf and int(tf[c]["n_sampled"]) != k:
            raise ValueError(f"cluster {c}: {k} sampled pairs here, taxfold {tf[c]['n_sampled']}")
        if c in cs and int(cs[c]["n_read_pairs"]) != k:
            raise ValueError(f"cluster {c}: {k} sampled pairs here, cluster_pgenome {cs[c]['n_read_pairs']}")
        if c not in tf and not outcome[c].startswith("POOLED"):
            raise ValueError(f"cluster {c} ({outcome[c]}) has sampled pairs but no taxfold row")
    flow45 = collections.Counter()                     # (outcome, dest) -> sampled pairs
    abst = collections.Counter()
    for c, k in n_by.items():
        d = dest(c)
        flow45[(outcome[c], d)] += k
        if d == "unassigned":
            abst[cs[c]["abstain"]] += k
    unknown_out = {o for o, _ in flow45} - set(OUTCOMES)
    if unknown_out:
        raise ValueError(f"unknown cluster outcomes {unknown_out}")
    # contigs (all of step 8's contigs; not subsampled, not touched by production's read table)
    cf = fc[fc.kind != "read_pair"]
    contig_fate = cf.status.value_counts().to_dict()
    cclu = cf[cf.status == "clustered"].cluster.astype(np.int64).value_counts().to_dict()
    contig45 = collections.Counter()
    for c, k in cclu.items():
        contig45[(outcome[c], dest(c) or "no_taxfold_row")] += k

    # ---- contigs through step 7 (fragments/summary.json)
    fsum = C.read_json(os.path.join(run_dir, "fragments", "summary.json"))
    step7 = dict(assembly_contigs=fsum["pool"]["n_assembly_contigs"], binned=fsum["pool"]["n_binned"],
                 pool=fsum["pool"]["n_pool"], own_genome=fsum["routing"]["by_route"]["own_genome"],
                 to_step8=fsum["routing"]["by_route"]["pool"], genomes_built=fsum["genomes"]["built"],
                 recruited_postgate=fsum["pool"]["n_step6_rows_binned"],
                 gate_reverted=fsum["pool"]["n_gate_reverted_step6"])
    if step7["to_step8"] != sum(contig_fate.values()):
        raise ValueError(f"step 7 sends {step7['to_step8']} contigs to step 8, step 8 has {sum(contig_fate.values())}")

    # ---- totals and checks
    T = dict(pairs=n, binned=int(binned.sum()), unbinned_contig=int(ubc.sum()), unassembled=int(unasm.sum()))
    tot6 = {s: sum(s6[o][s] for o in s6) for s in S6}
    col3 = {f: sum(est[o][s][f] for o in est for s in est[o]) for f in ("clustered", "unclustered",
                                                                          "uninformative", "no_hit")}
    col4 = {o: scale * sum(v for (oo, _), v in flow45.items() if oo == o) for o in OUTCOMES}
    col5 = {d: scale * sum(v for (_, dd), v in flow45.items() if dd == d) for d in DESTS}
    mag = T["binned"] + tot6["credP"] + tot6["credL"]
    checks = {
        "col1": T["binned"] + T["unbinned_contig"] + T["unassembled"] == n,
        "col2": abs(T["binned"] + sum(tot6.values()) - n) == 0,
        "col3": abs(T["binned"] + tot6["credP"] + tot6["credL"] + sum(col3.values()) - n) < 1e-3,
        "col4_vs_clustered": abs(sum(col4.values()) - col3["clustered"]) < 1e-3,
        "col5": abs(mag + sum(col5.values()) + col3["uninformative"] + col3["no_hit"] + col3["unclustered"]
                    - n) < 1e-3,
        "clustered_sampled_eq_taxfold": int(sum(n_by.values())) == 261211,
        "now_credited_clustered_eq_taxfold": now_credited_clustered == 57078,
    }
    checks["mag_split"] = (abs(binned_by["pass"] + binned_by["fail"] - T["binned"]) < 1e-3
                           and sum(cred_by["credP"].values()) == tot6["credP"]
                           and sum(cred_by["credL"].values()) == tot6["credL"])
    tfs = C.read_json(os.path.join(taxfold_dir, "summary.json"))
    cps = C.read_json(os.path.join(cpg_dir, "summary.json"))
    leaf = {"fold_pass": (col5["fold_pass"], tfs["pairs"]["folded"]),
            "fold_fail": (col5["fold_fail"], tfs["pairs"]["folded_onto_nonpool_mags"]),
            "unassigned": (col5["unassigned"], sum(cps["abstained_pairs"].values()))}
    for k, (a, b) in leaf.items():
        checks[f"leaf_{k}"] = abs(a - b) < 1.0
    checks["outcomes_eq_taxfold"] = all(
        sum(v for (oo, _), v in flow45.items() if oo == o) == tfs["sampled_read_pairs_by_cluster_outcome"].get(o, 0)
        for o in OUTCOMES)
    if not all(checks.values()):
        raise AssertionError(f"checks failed: {[k for k, v in checks.items() if not v]}")
    res = dict(
        stage="read_routes compute", created=C.now_ct(), sample=rs["sample"], run_dir=run_dir,
        preview="v2 MAGs, steps 1-5 and 8-9; production step-6 credit tiers (combined_031)",
        totals=T, mags=int(rs["plan"]["mags"]), db_genomes=int(rs["db"]["genomes"]), refs=int(rs["db"]["refs"]),
        step6=dict(by_origin=s6, totals=tot6, crosstab=xt), mag_split=mag_split,
        step8=dict(pool=n_before, subsample=n_sub, scale=scale, sub=sub, est=est, col3=col3,
                   now_credited_sampled=now_credited, now_credited_clustered_sampled=now_credited_clustered,
                   refdb_genomes=int(C.read_json(os.path.join(cdir, "work", "map.json"))["targets"]["n"])),
        step9=dict(flow_sampled={f"{o}|{d}": v for (o, d), v in sorted(flow45.items())},
                   outcomes_pairs=col4, abstained_sampled=dict(abst),
                   n_clusters_by_outcome=dict(collections.Counter(outcome.values()))),
        destination=dict(mag=mag, **col5),
        fold_onto_pooled_cluster_genomes=sum(float(r["fold_total"]) for r in C.read_tsv(
            os.path.join(taxfold_dir, "targets.tsv")) if r["kind"].startswith("cluster_genome")),
        contigs=dict(step7=step7, step8_fates=contig_fate,
                     clustered_by_outcome_dest={f"{o}|{d}": v for (o, d), v in sorted(contig45.items())},
                     recruit=rs["contigs"]["by_status"]),
        checks=checks, leaf_vs_pilot={k: [round(a, 1), round(b, 1)] for k, (a, b) in leaf.items()},
        inputs={"recruit/summary.json": C.file_stamp(os.path.join(run_dir, "recruit", "summary.json")),
                "v2 read_assignments": C.file_stamp(os.path.join(run_dir, "recruit", "read_assignments.parquet")),
                "production read_assignments": C.file_stamp(prod_ra),
                "unbinned mask": C.file_stamp(os.path.join(run_dir, "recruit", "reads", "unbinned.mask.npy")),
                "unassembled mask": C.file_stamp(unasm_path),
                "fragment_clusters": C.file_stamp(os.path.join(cdir, "fragment_clusters.parquet")),
                "clusters.tsv": C.file_stamp(os.path.join(cdir, "clusters.tsv")),
                "cluster_qc.tsv": C.file_stamp(os.path.join(run_dir, "pool", "cluster_qc.tsv")),
                "taxfold clusters.tsv": C.file_stamp(os.path.join(taxfold_dir, "clusters.tsv")),
                "cluster_pgenome cluster_scores.tsv": C.file_stamp(os.path.join(cpg_dir, "cluster_scores.tsv"))})
    C.write_json(out, res)
    print(f"wrote {out}")
    return res


# ============================================================================ plot
def plot(d, out, figsize=(20.0, 8.9), dpi=120):
    """Two panels. A: every read pair of the sample, from assembly to where it ends after step 8 (in a
    MAG, clustered, too many hits, no hit). B: the clustered pairs, magnified, by their cluster's
    step-9 outcome and their destination after taxfold and cluster_pgenome."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from matplotlib.patches import PathPatch, Polygon, Rectangle
    from matplotlib.path import Path
    for f in glob.glob("/usr/share/fonts/truetype/crosextra/Carlito-*.ttf"):
        font_manager.fontManager.addfont(f)
    # deck palette. The four outcome classes (MAG teal #028090, failed-QC MAG violet, cluster genome
    # orange, not placed light grey #C5CDD0) pass the dataviz CVD and normal-vision separation for every
    # pair (OKLab dE x100 >= 15; checked with a Python port of validate_palette.js, node being absent).
    # Teal is 0.005 under the chroma floor (the deck's house colour, kept). Tier L's light teal is close
    # to the transit grey under protan/deutan simulation, so L also carries a hatch; orange and the greys
    # are below 3:1 contrast on PAPER, so every node carries a text label in the text inks.
    TEAL, TEAL_LT, VIOLET = "#028090", "#7DBFC7", "#6A4CE2"
    ORANGE, ORANGE_LT, GREY, GREY_LT = "#E8871A", "#F4C38C", "#9AA6AB", "#C5CDD0"
    DEEP, DARK, MUTED, PAPER = "#05343D", "#10292E", "#5B7179", "#FAFCFC"
    FILL = {"all": DEEP, "mag": TEAL, "magL": TEAL_LT, "fail": VIOLET, "failL": VIOLET, "cluster": ORANGE,
            "small": ORANGE_LT, "transit": GREY, "end": GREY_LT}
    ALPHA = {"all": 0.3, "mag": 0.42, "magL": 0.55, "fail": 0.45, "failL": 0.3, "cluster": 0.5, "small": 0.65,
             "transit": 0.3, "end": 0.5}
    plt.rcParams.update({"font.family": "Carlito", "text.color": DARK, "figure.facecolor": PAPER,
                         "savefig.facecolor": PAPER, "axes.facecolor": PAPER})
    T, N = d["totals"], d["totals"]["pairs"]
    s6, t6 = d["step6"]["by_origin"], d["step6"]["totals"]
    s8, s9, D = d["step8"], d["step9"], d["destination"]
    est, c3, scale = s8["est"], s8["col3"], s8["scale"]
    fl = {tuple(k.split("|")): v * scale for k, v in s9["flow_sampled"].items()}
    o4 = s9["outcomes_pairs"]
    clu = c3["clustered"] + c3["unclustered"]

    def fn(v, approx=False):
        a = "≈ " if approx else ""
        return (f"{a}{v / 1e6:.2f} M" if v >= 1e6 else f"{a}{v / 1e3:.0f} k" if v >= 1e4
                else f"{a}{v / 1e3:.1f} k" if v >= 1e3 else f"{a}{v:,.0f}")

    def fp(v):
        p = 100 * v / N
        return f"{p:.1f} %" if p >= 0.1 else f"{p:.2f} %"

    def lab(name, v, approx=False, extra=None):
        return [name, f"{fn(v, approx)} · {fp(v)}"] + ([extra] if extra else [])

    ms = d["mag_split"]
    mp = {c: ms["binned"][c] + ms["credP"].get(c, 0) + ms["credL"].get(c, 0) for c in ("pass", "fail")}

    def split_lab(c):
        return f"binned {fn(ms['binned'][c])} · P {fn(ms['credP'].get(c, 0))} · L {fn(ms['credL'].get(c, 0))}"
    # ---------------------------------------------------------------- panel A
    A_nodes = [(1, "binned", T["binned"], lab("On binned contigs", T["binned"]), "mag"),
               (1, "ubc", T["unbinned_contig"], lab("Only on unbinned contigs", T["unbinned_contig"]), "transit"),
               (1, "unasm", T["unassembled"], lab("Unassembled", T["unassembled"]), "transit"),
               (2, "credP", t6["credP"], lab("Credited P (≥ 0.98)", t6["credP"]), "mag"),
               (2, "credL", t6["credL"], lab("Credited L (0.96–0.98)", t6["credL"]), "magL"),
               (2, "hit", t6["hit"], lab("Hit, not credited", t6["hit"]), "transit"),
               (2, "nohit6", t6["nohit"], lab(f"No reliable hit ({d['db_genomes']} genomes)", t6["nohit"]),
                "transit"),
               (3, "magpass", mp["pass"], lab("In a QC-passed MAG", mp["pass"], extra=split_lab("pass")), "mag"),
               (3, "magfail", mp["fail"], lab("In a failed-QC MAG", mp["fail"], extra=split_lab("fail")), "fail"),
               (3, "clu", clu, lab("Clustered", clu, True, "magnified at right"), "cluster"),
               (3, "uninf", c3["uninformative"], lab("Too many hits to place", c3["uninformative"], True), "end"),
               (3, "nohit8", c3["no_hit"], lab(f"No hit in {s8['refdb_genomes']:,} references", c3["no_hit"], True),
                "end")]
    A_links = []
    for og, src in (("unbinned_contig", "ubc"), ("unassembled", "unasm")):
        A_links += [(src, "credP", s6[og]["credP"], "mag"), (src, "credL", s6[og]["credL"], "magL"),
                    (src, "hit", s6[og]["hit"], "transit"), (src, "nohit6", s6[og]["nohit"], "transit")]
    for s, src in (("hit", "hit"), ("nohit", "nohit6")):
        e = {f: sum(est[og][s][f] for og in est) for f in FATES}
        A_links += [(src, "clu", e["clustered"] + e["unclustered"], "cluster"),
                    (src, "uninf", e["uninformative"], "end"), (src, "nohit8", e["no_hit"], "end")]
    for src, part, k in (("binned", "binned", "mag"), ("credP", "credP", "mag"), ("credL", "credL", "magL")):
        A_links += [(src, "magpass", ms[part].get("pass", 0), k),
                    (src, "magfail", ms[part].get("fail", 0), "failL" if part == "credL" else "fail")]
    gA = 0.03 * N
    A_top = {}
    y = 0.0
    for k in ("binned", "ubc", "unasm"):
        A_top[k] = y
        y -= T[{"binned": "binned", "ubc": "unbinned_contig", "unasm": "unassembled"}[k]] + gA
    y = -(T["binned"] + gA)
    for k in ("credP", "credL", "hit", "nohit6"):        # room for the two small credited nodes' labels
        A_top[k] = y
        y -= t6[{"credP": "credP", "credL": "credL", "hit": "hit", "nohit6": "nohit"}[k]] + (
            2.2 * gA if k in ("credP", "credL") else gA)
    y = 0.0
    for k, v in (("magpass", mp["pass"]), ("magfail", mp["fail"]), ("clu", clu), ("uninf", c3["uninformative"]),
                 ("nohit8", c3["no_hit"])):
        A_top[k] = y
        y -= v + gA
    XA = {1: 0.008, 2: 0.165, 3: 0.335}
    # ---------------------------------------------------------------- panel B (the clustered pairs)
    out_lab = {"POOLED_HQ": ("Pooled, HQ", "member contigs pass HQ"),
               "POOLED_MQ": ("Pooled, MQ", "member contigs pass MQ"),
               "FAILED_QC": ("Failed QC", "member contigs fail MQ"),
               "NOT_ASSESSABLE": ("Not assessable", "reads only, no contigs"),
               "too_small": ("Too small", "< 20 members and < 5 kb")}
    B_nodes = [(0, "clu", clu, ["Clustered", f"{fn(clu, True)} · {fp(clu)}"], "cluster")]
    B_links = []
    for o in OUTCOMES:
        if o4.get(o, 0) > 0:
            B_nodes.append((1, o, o4[o], lab(out_lab[o][0], o4[o], True, out_lab[o][1]),
                            "small" if o == "too_small" else "cluster"))
            B_links.append(("clu", o, o4[o], "small" if o == "too_small" else "cluster"))
    dest = [("pooled", "Pooled cluster genome", None, "cluster"),
            ("fold_pass", "Folded onto a QC-passed MAG", "same species, genus or family", "mag"),
            ("fold_fail", "Folded onto a failed-QC MAG", "no QC-passed MAG matches", "fail"),
            ("cgenome", "_c cluster genome", "S(top) ≥ 0.01 · ≤ 5 references", "cluster"),
            ("unassigned", "Unassigned", "S(top) < 0.01, or below family", "end")]
    dkind = {k: kd for k, _, _, kd in dest}
    for k, name, extra, kd in dest:
        B_nodes.append((2, k, D[k], lab(name, D[k], True, extra), kd))
    for (o, dd), v in fl.items():
        B_links.append((o, dd, v, dkind[dd]))
    gB = 0.035 * clu
    B_top = {"clu": 0.0}
    y = 0.0
    for c, k, v, *_ in B_nodes:
        if c == 1:
            B_top[k] = y
            y -= v + gB
    y = 0.0
    for c, k, v, *_ in B_nodes:
        if c == 2:
            B_top[k] = y
            y -= v + gB
    XB = {0: 0.55, 1: 0.672, 2: 0.822}

    fig = plt.figure(figsize=figsize)
    axA = fig.add_axes([0.0, 0.045, 1.0, 0.815])
    axB = fig.add_axes([0.0, 0.045, 1.0, 0.815], sharex=axA)
    for ax in (axA, axB):
        ax.set_xlim(0, 1)
        ax.axis("off")
        ax.patch.set_alpha(0)
    labels_A = draw(axA, A_nodes, A_links, XA, A_top, N, FILL, ALPHA, DARK, MUTED, PAPER, Path, PathPatch,
                    Rectangle, minh_frac=0.0015)
    labels_B = draw(axB, B_nodes, B_links, XB, B_top, clu * 1.0, FILL, ALPHA, DARK, MUTED, PAPER, Path, PathPatch,
                    Rectangle, minh_frac=0.003)
    # vertical scales: both panels span the same axes height; B is magnified N / clu times
    botA = min(A_top[k] - v for _, k, v, *_ in A_nodes)
    axA.set_ylim(botA - 0.01 * N, 0.012 * N)
    botB = min(B_top[k] - v for _, k, v, *_ in B_nodes)
    hB = (0.012 * N - (botA - 0.01 * N)) * clu / N      # B's data span if it used A's scale
    mag_f = (0.012 * N - (botA - 0.01 * N)) / (0.012 * clu - (botB - 0.01 * clu))
    axB.set_ylim(botB - 0.01 * clu, 0.012 * clu)
    for ax, nodes, X, top, NN in ((axA, A_nodes, XA, A_top, N), (axB, B_nodes, XB, B_top, clu)):
        place_labels(ax, nodes, X, top, NN, DARK, MUTED, PAPER)
    # zoom wedge from A's clustered node to B's
    ta = axA.transData
    tb = axB.transData
    inv = fig.transFigure.inverted()
    a_top = inv.transform(ta.transform((XA[3] + 0.010, A_top["clu"])))
    a_bot = inv.transform(ta.transform((XA[3] + 0.010, A_top["clu"] - clu)))
    b_top = inv.transform(tb.transform((XB[0], 0.0)))
    b_bot = inv.transform(tb.transform((XB[0], -clu)))
    x_lab_end = 0.49
    fig.patches.append(Polygon([(x_lab_end, a_top[1]), b_top, b_bot, (x_lab_end, a_bot[1])], closed=True,
                               transform=fig.transFigure, facecolor=ORANGE, alpha=0.08, edgecolor="none",
                               zorder=0))
    for (p, q) in ((a_top, b_top), (a_bot, b_bot)):
        fig.add_artist(matplotlib.lines.Line2D([a_top[0], x_lab_end, q[0]], [p[1], p[1], q[1]],
                                               transform=fig.transFigure, color=ORANGE, lw=1.2, ls=(0, (4, 3)),
                                               alpha=0.8))
    heads = [(XA[1], f"{d['sample']} · steps 1–5", f"{N / 1e6:.2f} M QC pairs · {d['mags']} MAGs (v2)"),
             (XA[2], "Step 6 · recruit", f"MAGs + {d['refs']} references"),
             (XA[3], "Step 8 · top hits", f"≈ {s8['subsample'] / 1e6:.0f} M of {s8['pool'] / 1e6:.2f} M pairs × {scale:.2f}"),
             (XB[0], "Clustered", f"magnified {mag_f:.0f}×"),
             (XB[1], "Step 9 · pool QC", "of the cluster's contigs"),
             (XB[2], "Destination", "taxfold, then _c genomes")]
    for x, h1, h2 in heads:
        fig.text(x, 0.965, h1, ha="left", va="center", fontsize=18, fontweight="bold", color=DARK)
        fig.text(x, 0.92, h2, ha="left", va="center", fontsize=15, color=MUTED)
    fig.text(0.008, 0.018, "Preview: v2 MAGs and clusters with the production step-6 credit tiers · ≈ scaled "
             "from step 8's random subsample · % of all read pairs · read pairs only (contigs in the notes)",
             ha="left", va="center", fontsize=13.5, color=MUTED, style="italic")
    fig.savefig(out, dpi=dpi)
    plt.close(fig)
    print(f"wrote {out}")


def draw(ax, nodes, links, X, top, NN, FILL, ALPHA, DARK, MUTED, PAPER, Path, PathPatch, Rectangle, minh_frac):
    """Ribbons and node bars of one Sankey panel (labels: place_labels)."""
    val = {k: v for _, k, v, *_ in nodes}
    col = {k: c for c, k, *_ in nodes}
    links = [l for l in links if l[2] > 0]
    out_used = collections.Counter()
    in_used = collections.Counter()
    src_slot, dst_slot = {}, {}
    for l in sorted(links, key=lambda l: (l[0], -top[l[1]])):
        src_slot[l] = top[l[0]] - out_used[l[0]]
        out_used[l[0]] += l[2]
    for l in sorted(links, key=lambda l: (l[1], -top[l[0]], -src_slot[l])):
        dst_slot[l] = top[l[1]] - in_used[l[1]]
        in_used[l[1]] += l[2]
    for k in val:                                      # every node's flows add up (ribbons tile the bars)
        if out_used[k] and abs(out_used[k] - val[k]) > 1e-6 * NN:
            raise AssertionError(f"{k}: out {out_used[k]} != {val[k]}")
        if in_used[k] and abs(in_used[k] - val[k]) > 1e-6 * NN:
            raise AssertionError(f"{k}: in {in_used[k]} != {val[k]}")
    NW = 0.010
    for l in sorted(links, key=lambda l: (col[l[0]], -top[l[0]])):
        s, t, v, kind = l
        x0, x1 = X[col[s]] + NW, X[col[t]]
        y0a, y1a = src_slot[l], dst_slot[l]
        y0b, y1b = y0a - v, y1a - v
        xm = (x0 + x1) / 2
        verts = [(x0, y0a), (xm, y0a), (xm, y1a), (x1, y1a), (x1, y1b), (xm, y1b), (xm, y0b), (x0, y0b), (x0, y0a)]
        codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.LINETO, Path.CURVE4, Path.CURVE4,
                 Path.CURVE4, Path.CLOSEPOLY]
        ax.add_patch(PathPatch(Path(verts, codes), facecolor=FILL[kind], edgecolor="none", alpha=ALPHA[kind],
                               zorder=1))
        if kind in ("magL", "failL"):                    # tier L: a hatch as its second cue
            ax.add_patch(PathPatch(Path(verts, codes), facecolor="none", edgecolor="white", lw=0, hatch="///",
                                   alpha=0.9, zorder=1.1))
    for c, k, v, lb, kind in nodes:
        h = max(v, minh_frac * NN)
        ax.add_patch(Rectangle((X[c], top[k] - h), NW, h, facecolor=FILL[kind], edgecolor="none", zorder=3))
        if kind in ("magL", "failL"):
            ax.add_patch(Rectangle((X[c], top[k] - h), NW, h, facecolor="none", edgecolor="white", lw=0,
                                   hatch="///", zorder=3.1))


def place_labels(ax, nodes, X, top, NN, DARK, MUTED, PAPER, NW=0.010):
    """Labels right of each bar, pushed down so stacked labels do not overlap, with a leader line when a
    label had to move; the stack is lifted if it would run off the bottom."""
    lo, hi = ax.get_ylim()
    span = hi - lo
    fig_h = ax.figure.get_size_inches()[1] * ax.get_position().height
    line_h = span * (0.26 / fig_h)                      # ~0.26 in per line
    byc = collections.defaultdict(list)
    for c, k, v, lb, kind in nodes:
        byc[c].append((top[k] - v / 2, k, lb))
    for c, items in byc.items():
        items.sort(key=lambda t: -t[0])
        placed = []
        for yc, k, lb in items:
            h = line_h * len(lb)
            yt = yc + h / 2
            yt = min(yt, hi - 0.1 * line_h)
            if placed and yt > placed[-1][1] - 0.25 * line_h:
                yt = placed[-1][1] - 0.25 * line_h
            placed.append([yt, yt - h, yc, k, lb])
        over = (lo + 0.2 * line_h) - placed[-1][1]
        if over > 0:
            for p in placed:
                p[0] += over
                p[1] += over
        for yt, yb, yc, k, lb in placed:
            xl = X[c] + NW + 0.005
            ymid = (yt + yb) / 2
            if abs(ymid - yc) > 0.4 * line_h:
                ax.plot([X[c] + NW, xl - 0.0015], [yc, ymid], color=MUTED, lw=1.0, zorder=4)
            for i, txt in enumerate(lb):
                ax.text(xl, yt - (i + 0.5) * line_h, txt, ha="left", va="center", zorder=5,
                        fontsize=17 if i == 0 else 15, fontweight="bold" if i == 0 else "normal",
                        color=DARK if i == 0 else MUTED,
                        bbox=dict(boxstyle="square,pad=0.05", facecolor=PAPER, edgecolor="none", alpha=0.85))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    c = sp.add_parser("compute")
    c.add_argument("--out", required=True)
    c.add_argument("--run-dir", default=RUN)
    c.add_argument("--prod-ra", default=PROD_RA)
    c.add_argument("--taxfold-dir", default=TAXFOLD)
    c.add_argument("--cpg-dir", default=CPG)
    p = sp.add_parser("plot")
    p.add_argument("--json", required=True)
    p.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "compute":
        compute(a.out, a.run_dir, a.prod_ra, a.taxfold_dir, a.cpg_dir)
    else:
        plot(C.read_json(a.json), a.out)


if __name__ == "__main__":
    main()
