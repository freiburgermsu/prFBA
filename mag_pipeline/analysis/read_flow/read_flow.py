#!/usr/bin/env python
"""read_flow.py -- where every read pair of a mag_pipeline sample goes: a Sankey of the pilot's reads.

Columns (one fork each):
  0  all QC read pairs of the sample (run.json reads1/reads2)
  1  assembly and binning: a mate on a contig of the final MAGs | assembled only into unbinned contigs |
     unassembled (the GPU campaign's assembly test: no mate covered >= 90 % at >= 90 % identity by a
     contig >= 1 kb). Step 6's read pool is the last two (recruit/summary.json reads.pool).
  2  step 6, the unbinned pairs against the sample's MAGs and their reference genomes
     (recruit/read_assignments.parquet status): RECRUITED to a MAG | a species call that is no MAG's
     (DECOY, AMBIGUOUS) | genus or family call only (LOW_IDENTITY) | no hit (UNCLASSIFIED)
  3  step 8, top hits of the pairs step 6 did not credit, against REFDB
     (clusters/fragment_clusters.parquet status): clustered | uninformative | no hit
  4  step 9: clustered pairs in an eligible cluster (a consensus genome) | in a cluster below the size
     floor | and the MAG node, binned + recruited pairs.

Step 8 runs on a uniform random subsample of its pool (cluster --max-read-pairs; clusters/work/
pool.json). A pair's top hits depend only on that pair and the references, so the subsample's shares
per (origin, step-6 status) cell are applied to every pair of the cell ('est'); cluster counts and the
eligible share are the subsample's own, because they grow with depth.

  ~/Documents/py_venv/bin/python read_flow.py compute --run-dir RUN --out read_flow.json
  ~/Documents/py_venv/bin/python read_flow.py plot --json read_flow.json --out read_flow.png [--deck-copy DIR/F_readflow.png]

Read-only on the run directory and on the campaign's mask. Times are US Central.
"""
import argparse
import collections
import datetime
import hashlib
import json
import os
import shutil
import sys

import numpy as np

STEP6 = ("RECRUITED", "OTHER_SPECIES", "GENUS_FAMILY", "NO_HIT")
STEP6_OF = {"RECRUITED": "RECRUITED", "CLUSTER_CREDIT": "RECRUITED", "DECOY": "OTHER_SPECIES",
            "AMBIGUOUS": "OTHER_SPECIES", "LOW_IDENTITY": "GENUS_FAMILY", "UNCLASSIFIED": "NO_HIT"}
ORIGINS = ("unbinned_contig", "unassembled")
FATES = ("clustered", "unclustered", "uninformative", "no_hit")


def now_ct():
    return datetime.datetime.now().astimezone().strftime("%Y-%m-%d %H:%M:%S %Z")


def sha256(path, *, limit=None):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def stamp(path):
    st = os.stat(path)
    return {"path": path, "size": st.st_size, "sha256": sha256(path)}


def unpack(mask_path, n):
    m = np.load(mask_path, allow_pickle=False)
    if m.dtype == np.bool_ and m.shape == (n,):
        return m
    if m.dtype != np.uint8 or m.shape != ((n + 7) // 8,):
        raise ValueError(f"{mask_path}: {m.dtype} {m.shape} is neither bool[{n}] nor packbits of {n}")
    return np.unpackbits(m, count=n).astype(bool)


def compute(run_dir, out):
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    rs = json.load(open(os.path.join(run_dir, "recruit", "summary.json")))
    rp = rs["reads"]["pool"]
    n = int(rp["pairs"])
    key = json.load(open(os.path.join(run_dir, "recruit", "reads", "reads_all.done.json")))["key"]
    unasm_path = key["campaign"]["mask"]["path"]
    unasm = unpack(unasm_path, n)
    pool = unpack(os.path.join(run_dir, "recruit", "reads", "unbinned.mask.npy"), n)
    assert int(unasm.sum()) == rp["unassembled"], (int(unasm.sum()), rp["unassembled"])
    assert int(pool.sum()) == rp["unbinned_pairs"], (int(pool.sum()), rp["unbinned_pairs"])
    assert not np.any(unasm & ~pool), "an unassembled pair outside step 6's pool"
    assert rp["unassembled"] + rp["assembled_on_unbinned_only"] + rp["assembled_on_binned"] == n

    # step 6: origin x status over the whole pool
    ra = os.path.join(run_dir, "recruit", "read_assignments.parquet")
    pf = pq.ParquetFile(ra)
    status_of = np.full(n, -1, dtype=np.int8)           # index into STEP6, -1 = not in step 6's table
    raw = collections.Counter()
    for g in range(pf.num_row_groups):
        t = pf.read_row_group(g, columns=["read_ordinal", "status"])
        o = t.column("read_ordinal").to_numpy()
        st = t.column("status").to_pylist()
        for v, c in collections.Counter(st).items():
            raw[v] += c
        code = np.fromiter((STEP6.index(STEP6_OF[s]) for s in st), dtype=np.int8, count=len(st))
        if np.any(status_of[o] != -1):
            raise ValueError("read_ordinal listed twice")
        status_of[o] = code
    in_table = status_of >= 0
    assert np.array_equal(in_table, pool), "step 6's table is not exactly its pool"
    s6 = {og: {s: 0 for s in STEP6} for og in ORIGINS}
    for oi, og in enumerate(ORIGINS):
        sel = pool & (unasm if og == "unassembled" else ~unasm)
        cnt = np.bincount(status_of[sel], minlength=len(STEP6))
        for si, s in enumerate(STEP6):
            s6[og][s] = int(cnt[si])

    res = dict(stage="read_flow compute", created=now_ct(), sample=rs["sample"], run_dir=run_dir,
               totals=dict(pairs=n, binned=int(rp["assembled_on_binned"]),
                           unbinned_contig=int(rp["assembled_on_unbinned_only"]),
                           unassembled=int(rp["unassembled"])),
               mags=int(rs["plan"]["mags"]), db_genomes=int(rs["db"]["genomes"]), refs=int(rs["db"]["refs"]),
               step6=dict(raw_status=dict(raw), by_origin=s6,
                          recruited_by_mag=rs["reads"].get("recruited_by_mag"),
                          t_species=rs["reads"]["knobs"]["t_species"]),
               inputs={"recruit/summary.json": stamp(os.path.join(run_dir, "recruit", "summary.json")),
                       "recruit/read_assignments.parquet": stamp(ra),
                       "recruit/reads/unbinned.mask.npy": stamp(os.path.join(run_dir, "recruit", "reads",
                                                                             "unbinned.mask.npy")),
                       "campaign unassembled mask": stamp(unasm_path)})
    gate = os.path.join(run_dir, "recruit", "qc", "gate.json")
    if os.path.isfile(gate):
        g = json.load(open(gate))
        rev = g.get("reverted") or []
        res["step6"]["gate_reverted_mags"] = rev
        res["step6"]["recruited_pairs_in_gate_reverted_mags"] = sum(
            v for m, v in (rs["reads"].get("recruited_by_mag") or {}).items() if m in rev)

    # contigs, for the notes (steps 6-8)
    fs = os.path.join(run_dir, "fragments", "summary.json")
    if os.path.isfile(fs):
        f = json.load(open(fs))
        res["contigs"] = dict(unbinned=rs["contigs"]["n"], unbinned_bp=rs["contigs"]["bp"],
                              recruited_pregate=rs["contigs"]["by_status"]["RECRUITED"]["n"],
                              step7_pool=f["pool"]["n_pool"], step7_own_genome=f["routing"]["by_route"]["own_genome"],
                              step7_pooled=f["routing"]["by_route"]["pool"], step7_genomes=f["genomes"]["built"],
                              step7_bp_own_genome=f["genomes"]["bp_own_genome"],
                              l_star=f["floors"]["e1"]["min_len"], l_star_e2=f["floors"]["e2"]["min_len"])
        res["inputs"]["fragments/summary.json"] = stamp(fs)

    # step 8: the subsample's fates per (origin, step-6 status)
    cdir = os.path.join(run_dir, "clusters")
    pj = os.path.join(cdir, "work", "pool.json")
    fc = os.path.join(cdir, "fragment_clusters.parquet")
    ct = os.path.join(cdir, "clusters.tsv")
    sj = os.path.join(cdir, "summary.json")
    if not (os.path.isfile(pj) and os.path.isfile(fc) and os.path.isfile(ct) and os.path.isfile(sj)):
        res["step8"] = {"pending": True}
    else:
        p = json.load(open(pj))
        smry = json.load(open(sj))
        res["inputs"].update({"clusters/work/pool.json": stamp(pj), "clusters/fragment_clusters.parquet": stamp(fc),
                              "clusters/clusters.tsv": stamp(ct), "clusters/summary.json": stamp(sj)})
        cl = {}
        import csv
        with open(ct) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                cl[int(r["cluster"])] = r
        t = pq.read_table(fc, columns=["fragment", "kind", "length", "cluster", "status"])
        kind = t.column("kind").to_pylist()
        frag = t.column("fragment").to_pylist()
        stat = t.column("status").to_pylist()
        clus = t.column("cluster").to_pylist()
        leng = t.column("length").to_pylist()
        sub = {og: {s: {f: 0 for f in FATES} for s in STEP6} for og in ORIGINS}
        elig_status = collections.Counter(r["status"] for r in cl.values())
        pairs_by_cstatus = collections.Counter()
        pairs_by_tier = collections.Counter()
        contigs_by = collections.Counter()
        sub_cells = {og: {s: 0 for s in STEP6} for og in ORIGINS}
        # built clusters whose consensus references include one that credits a MAG in step 6
        # (recruit/plan.json 'groups': reference gid -> MAG)
        plan_p = os.path.join(run_dir, "recruit", "plan.json")
        groups = json.load(open(plan_p)).get("groups") or {}
        res["inputs"]["recruit/plan.json"] = stamp(plan_p)
        mag_ref = {c for c, r in cl.items() if r["status"] == "built" and set(r["top_gids"].split(";")) & set(groups)}
        pairs_mag_ref = 0
        contigs_mag_ref = 0
        seen = 0
        for k, fr, st, c, ln in zip(kind, frag, stat, clus, leng):
            if k != "read_pair":
                contigs_by[st if c is None else f"{st}:{cl[c]['status']}"] += 1
                contigs_mag_ref += c in mag_ref
                continue
            o = int(fr.rsplit("|", 1)[1])
            og = "unassembled" if unasm[o] else "unbinned_contig"
            s = STEP6[status_of[o]]
            if s == "RECRUITED":
                raise ValueError(f"credited pair {o} in step 8's pool")
            if st not in FATES:
                raise ValueError(f"unknown step-8 status {st!r}")
            sub[og][s][st] += 1
            sub_cells[og][s] += 1
            if c is not None:
                pairs_by_cstatus[cl[c]["status"]] += 1
                if cl[c]["status"] == "built":
                    pairs_by_tier[cl[c]["tier"]] += 1
                pairs_mag_ref += c in mag_ref
            seen += 1
        assert seen == p["n_read_pairs"], (seen, p["n_read_pairs"])
        # scale each (origin, status) cell of the whole pool by the subsample's fate shares in that cell
        est = {og: {s: {f: 0.0 for f in FATES} for s in STEP6} for og in ORIGINS}
        for og in ORIGINS:
            for s in STEP6[1:]:
                m = sub_cells[og][s]
                for f in FATES:
                    est[og][s][f] = (s6[og][s] * sub[og][s][f] / m) if m else 0.0
        n_clusters = len(cl)
        elig = {c: r for c, r in cl.items() if r["status"] != "too_small"}
        cst = (p.get("contigs") or {}).get("status_counts") or {}
        if "contigs" in res:                         # the step-6 contig table after the recruit-qc gate
            res["contigs"].update(recruited_postgate=cst.get("RECRUITED"), gate_reverted_rows=cst.get("GATE_REVERTED"))
        res["step8"] = dict(
            pending=False, pool=int(p["reads"]["n_pool_before_cap"]), subsample=int(p["n_read_pairs"]),
            seed=p["params"]["seed"], sub=sub, sub_cells=sub_cells, est=est,
            sub_fate={f: sum(sub[og][s][f] for og in ORIGINS for s in STEP6) for f in FATES},
            refdb_genomes=int(json.load(open(os.path.join(cdir, "work", "map.json")))["targets"]["n"]),
            pool_contigs=int(p["n_contigs"]), contig_fates=dict(contigs_by))
        # clusters/summary.json (cluster.py run()): 'calibration' is the label string, k / k0 / rule live
        # under 'clustering', the status counts under 'consensus'
        cfg = smry.get("clustering") or {}
        con = smry.get("consensus") or {}
        cal = smry.get("calibration")
        if con.get("n_clusters") is not None:
            assert con["n_clusters"] == n_clusters, (con["n_clusters"], n_clusters)
        res["step9"] = dict(
            n_clusters=n_clusters, cluster_status=dict(elig_status), n_eligible=len(elig),
            n_built=int(elig_status.get("built", 0)),
            n_genome_keys=len({r["genome_key"] for r in elig.values() if r.get("genome_key")}),
            pairs_by_cluster_status=dict(pairs_by_cstatus),
            pairs_by_built_tier=dict(pairs_by_tier),
            label=cal if isinstance(cal, str) else None, rule=cfg.get("rule"), k=cfg.get("k"), k0=cfg.get("k0"),
            n_neighbourhoods=cfg.get("n_neighbourhoods"), silhouette_full=cfg.get("silhouette_full"),
            summary_status_counts=con.get("status_counts"), tier_counts=con.get("tier_counts"),
            warnings=smry.get("warnings") or [],
            mag_ref=dict(
                n_clusters=len(mag_ref), pairs=pairs_mag_ref, contigs=contigs_mag_ref,
                tiers=dict(collections.Counter(cl[c]["tier"] for c in mag_ref)),
                largest=[dict(cluster=c, n_members=int(cl[c]["n_members"]), tier=cl[c]["tier"],
                              mags=sorted({groups[g] for g in cl[c]["top_gids"].split(";") if g in groups}))
                         for c in sorted(mag_ref, key=lambda c: -int(cl[c]["n_members"]))[:5]]))
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out + ".tmp", "w") as fh:
        json.dump(res, fh, indent=1)
    os.replace(out + ".tmp", out)
    print(f"wrote {out}")
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    c = sp.add_parser("compute")
    c.add_argument("--run-dir", required=True)
    c.add_argument("--out", required=True)
    p = sp.add_parser("plot")
    p.add_argument("--json", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--deck-copy")
    a = ap.parse_args(argv)
    if a.cmd == "compute":
        compute(os.path.abspath(a.run_dir), a.out)
    else:
        from read_flow_plot import plot
        plot(json.load(open(a.json)), a.out)
        if a.deck_copy:
            shutil.copy2(a.out, a.deck_copy)
            print(f"copied to {a.deck_copy}")


if __name__ == "__main__":
    sys.exit(main())
