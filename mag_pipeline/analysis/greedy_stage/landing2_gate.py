"""Landing 2's per-run gate (plan G2/G5): A1 and B1 recomputed import-free (numpy, pandas, pyarrow; no mag_pipeline
import) from the run's own build and evidence, and checked for equality with what the greedy format, cluster-pool and
the clearinghouse export wrote. Read-only on the run.

  ~/Documents/py_venv/bin/python mag_pipeline/analysis/greedy_stage/landing2_gate.py --run-dir R [--out gate.json]
      [--no-reads-fasta] [--control-profile <chain shadow>/clearinghouse/reads/profile_gtdb_r232.tsv]

Recomputed from <run>/greedy/build/{genomes.tsv, assignment.parquet}, greedy/stage/hits.npz,
clusters/work/{tophits.npz, pool.npz} and recruit/contig_assignments.tsv (step 6's GATE_REVERTED rows), with the A1 bar
the format recorded (greedy/summary.json params.nohit_rules.a1):
  hard label   each fragment's largest-weight target in assignment.parquet, ties to the first row in fid order (a
               stable sort by fid, then weight descending)
  B1           step 8's no_hit (tophits status 1) placed on a live greedy genome (genomes.tsv cls seed, alive True)
  A1           step 8's no_hit placed on a MAG target (cls mag); m and c summed over hits.npz rows of source 1 whose
               genome is that MAG (vocab); a contig is credited at c >= contig_min_cols (and m >= floor x c when a
               floor is set; not when the gate-reverted exclusion is on and step 6 reverted it from that MAG), a read
               pair at c >= cov x L and m >= id x c (L from pool.npz) when pair_bar is set
Checks (each {ok, got, want}; the gate passes when all pass; a part whose outputs do not exist yet is 'absent'):
  versions     build.json and summary.json at EXPECT_VERSIONS; counts.a1 records the bar of params.nohit_rules.a1
  format       counts.nohit_removed_from_genomes and counts.a1 equal the recount; the fragment table's nohit_route
               marks exactly the recounted B1 (residual_from_greedy) and A1 (a1_credited) fragments, and no no_hit
               fragment has a cluster; a1_fragments.parquet holds exactly the MAG-placed no-hit fragments with the
               recounted m, c and routes; mag_credit.tsv sums to counts.a1
  pool         pool/cluster_qc.tsv and greedy/greedy_map.tsv describe the same genomes (keys, refs, n_contigs,
               n_read_pairs); manifest _meta.greedy_key and greedy_fold.json greedy_key are greedy/summary.json's key
  export       export_version EXPECT_EXPORT; every no-hit contig not in queries.fa is a credited contig and every
               credited contig is out (queries gone == A1-credited contigs); the exported read pairs (nohit_1.fa.gz
               ordinals; skipped with --no-reads-fasta, then counts only) are the no-hit pairs minus the credited
               ones; hits_searched.json names one of the export's two query sets
  control      (with --control-profile, plan G2) the run's GTDB-only profile (reads/profile_gtdb_r232.tsv) against
               the chain's, column 1 (Sample_file, each run's own nohit_1.fa.gz path) dropped, rows compared as sorted
               sets: equal when A1 credited no read pair (a check); otherwise only the share shift is reported
               (evidence). The joint profile is never compared (its row order and twin winners vary between runs).
Evidence (not checked): credited contigs with a covering hit (AF_query >= 50) at species (ANI >= 95) or genus (>= 85)
in the reused skani tables (contigs/hits_<db>.tsv.gz), per database; the summary's pending flags.
Exit 0 when every check passes, 3 when one fails, 2 when a required input is missing.
"""
import argparse
import gzip
import hashlib
import json
import os
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

EXPECT_VERSIONS = {"build": 2, "format": 2}
EXPECT_EXPORT = 2
TH_NO_HIT = 1                        # step 8's tophits status of a fragment without a usable hit
GATE_REVERTED = "GATE_REVERTED"
AF_MIN, SPECIES, GENUS = 50.0, 95.0, 85.0


def jread(p):
    with open(p) as fh:
        return json.load(fh)


def tsv(p):
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False, quoting=3)


def split(v):
    """A ';'-joined list cell (common.write_tsv), empty items dropped."""
    return [x for x in str(v or "").split(";") if x]


class Gate:
    def __init__(self):
        self.checks, self.evidence = {}, {}

    def eq(self, name, got, want):
        self.checks[name] = dict(ok=bool(got == want), got=got, want=want)

    def ok(self, name, cond, detail=None):
        self.checks[name] = dict(ok=bool(cond), detail=detail)

    def absent(self, name, why):
        self.checks[name] = dict(ok=True, absent=why)


def hard_labels(asg):
    top = asg.sort_values(["fid", "w"], ascending=[True, False], kind="stable").drop_duplicates("fid")
    return top[["fid", "target"]]


def evidence_mc(hits_path, fids, mags):
    """(m, c) per (fid, mag), pandas: source-1 rows of hits.npz on the placed MAG's own vocab id, summed."""
    with np.load(hits_path, allow_pickle=False) as z:
        vocab = {str(x): i for i, x in enumerate(z["vocab"])}
        s1 = z["s"] == 1
        f = z["f"][s1]
        want = pd.DataFrame({"fid": np.asarray(fids, np.int64),
                             "gi": [vocab.get(t, -1) for t in mags]})
        keep = np.isin(f, want.fid.to_numpy())
        df = pd.DataFrame({"fid": f[keep], "gi": z["g"][s1][keep].astype(np.int64),
                           "m": z["m"][s1][keep].astype(np.float64), "c": z["c"][s1][keep].astype(np.float64)})
    agg = df.groupby(["fid", "gi"], sort=False)[["m", "c"]].sum()
    j = want.merge(agg, left_on=["fid", "gi"], right_index=True, how="left").fillna({"m": 0.0, "c": 0.0})
    return j.m.to_numpy(), j.c.to_numpy()


def recount(run_dir, a1):
    g = os.path.join(run_dir, "greedy")
    w8 = os.path.join(run_dir, "clusters", "work")
    pool = np.load(os.path.join(w8, "pool.npz"), allow_pickle=False)
    nc = len(pool["contig_names"])
    sample = jread(os.path.join(run_dir, "run.json"))["sample"]
    names = np.asarray([str(x) for x in pool["contig_names"]] +
                       [f"{sample}__reads|{int(o)}" for o in pool["read_ordinal"]], dtype=object)
    lengths = np.concatenate([pool["contig_len"], pool["read_len"]]).astype(np.float64)
    with np.load(os.path.join(w8, "tophits.npz"), allow_pickle=True) as z:
        status = np.asarray(z["status"])
    gen = tsv(os.path.join(g, "build", "genomes.tsv"))
    mags = set(gen.loc[gen.cls == "mag", "genome"])
    live = set(gen.loc[(gen.cls == "seed") & (gen.alive.str.lower() == "true"), "genome"])
    lab = hard_labels(pd.read_parquet(os.path.join(g, "build", "assignment.parquet"), columns=["fid", "target", "w"]))
    nohit = status[lab.fid.to_numpy()] == TH_NO_HIT
    b1 = lab[nohit & lab.target.isin(live).to_numpy()]
    pm = lab[nohit & lab.target.isin(mags).to_numpy()].sort_values("fid")
    fid = pm.fid.to_numpy()
    m, c = evidence_mc(os.path.join(g, "stage", "hits.npz"), fid, pm.target.tolist())
    L = lengths[fid]
    is_c = fid < nc
    gate = set()
    ca = os.path.join(run_dir, "recruit", "contig_assignments.tsv")
    if os.path.isfile(ca):
        t = tsv(ca)
        t = t[t.status == GATE_REVERTED]
        gate = set(zip(t.contig, t.mag))
    gated = np.asarray([bool(i) and (names[f], t) in gate for f, t, i in zip(fid, pm.target, is_c)], bool)
    cbar = c >= a1["contig_min_cols"]
    if a1["contig_min_identity"] is not None:
        cbar &= m >= a1["contig_min_identity"] * c
    ccred = is_c & cbar & ~(gated if a1["exclude_gate_reverted"] else np.zeros(len(fid), bool))
    if a1["pair_bar"] is not None:
        cov, ident = a1["pair_bar"]
        pcred = ~is_c & (c >= cov * L) & (m >= ident * c)
    else:
        pcred = np.zeros(len(fid), bool)
    cred = ccred | pcred
    return dict(nc=nc, names=names, lengths=lengths, status=status, sample=sample,
                b1_names=set(names[b1.fid.to_numpy()]), b1_contigs=int((b1.fid < nc).sum()),
                b1_pairs=int((b1.fid >= nc).sum()), b1_contig_bp=int(lengths[b1.fid[b1.fid < nc].to_numpy()].sum()),
                placed=pd.DataFrame({"fragment": names[fid], "mag": pm.target.to_numpy(), "m": m, "c": c,
                                     "kind_contig": is_c, "credited": cred, "L": L, "gated": gated}),
                counts=dict(mag_placed_nohit_contigs=int(is_c.sum()), mag_placed_nohit_read_pairs=int((~is_c).sum()),
                            contigs_credited=int(ccred.sum()), read_pairs_credited=int(pcred.sum()),
                            contig_bp_credited=int(L[ccred].sum()), read_pair_bp_credited=int(L[pcred].sum()),
                            contigs_below_bar=int((is_c & ~cbar).sum()),
                            read_pairs_below_bar=int((~is_c & ~pcred).sum()) if a1["pair_bar"] is not None else 0,
                            contigs_gate_reverted_excluded=int((is_c & cbar & gated).sum())
                            if a1["exclude_gate_reverted"] else 0,
                            no_own_alignment=dict(contigs=int((is_c & (c == 0)).sum()),
                                                  read_pairs=int((~is_c & (c == 0)).sum())),
                            mags_with_credit=int(pm.target[cred].nunique())))


def check_format(G, run_dir, summ, r):
    g = os.path.join(run_dir, "greedy")
    cnt = summ.get("counts") or {}
    rm = cnt.get("nohit_removed_from_genomes") or {}
    G.eq("format.b1_counts", {k: rm.get(k) for k in ("contigs", "read_pairs", "contig_bp")},
         dict(contigs=r["b1_contigs"], read_pairs=r["b1_pairs"], contig_bp=r["b1_contig_bp"]))
    a1 = cnt.get("a1") or {}
    G.eq("format.a1_counts", {k: a1.get(k) for k in r["counts"]}, r["counts"])
    ft = pq.read_table(os.path.join(g, "fragment_clusters.parquet"),
                       columns=["fragment", "kind", "cluster", "status", "nohit_route"]).to_pandas()
    G.eq("format.no_nohit_member", int(((ft.status == "no_hit") & ft.cluster.notna()).sum()), 0)
    G.eq("format.route_b1_set", set(ft.fragment[ft.nohit_route == "residual_from_greedy"]) == r["b1_names"], True)
    cred = set(r["placed"].fragment[r["placed"].credited])
    G.eq("format.route_a1_set", set(ft.fragment[ft.nohit_route == "a1_credited"]) == cred, True)
    G.eq("format.route_only_on_no_hit", int((ft.nohit_route.notna() != (ft.status == "no_hit")).sum()), 0)
    af = pq.read_table(os.path.join(g, "a1_fragments.parquet")).to_pandas()
    pl = r["placed"].set_index("fragment")
    G.eq("format.a1_fragments_set", set(af.fragment) == set(pl.index) and len(af) == len(pl), True)
    if set(af.fragment) == set(pl.index):
        x = af.set_index("fragment").loc[pl.index]
        G.eq("format.a1_fragments_mag", int((x.mag.to_numpy() != pl.mag.to_numpy()).sum()), 0)
        G.eq("format.a1_fragments_mc", int(((x.m.fillna(0).to_numpy() != pl.m.to_numpy()) |
                                            (x.c.fillna(0).to_numpy() != pl.c.to_numpy())).sum()), 0)
        G.eq("format.a1_fragments_credited", int(((x.nohit_route == "a1_credited").to_numpy() != pl.credited
                                                  .to_numpy()).sum()), 0)
    mc = tsv(os.path.join(g, "mag_credit.tsv"))
    G.eq("format.mag_credit_sums", dict(contigs=int(mc.contigs_credited.astype(int).sum()),
                                        read_pairs=int(mc.read_pairs_credited.astype(int).sum())),
         dict(contigs=r["counts"]["contigs_credited"], read_pairs=r["counts"]["read_pairs_credited"]))
    return ft


def check_pool(G, run_dir, summ):
    pool = os.path.join(run_dir, "pool")
    if not os.path.isfile(os.path.join(pool, "cluster_qc.tsv")):
        G.absent("pool", "no pool/cluster_qc.tsv")
        return
    gm = tsv(os.path.join(run_dir, "greedy", "greedy_map.tsv")).set_index("genome_key")
    qc = tsv(os.path.join(pool, "cluster_qc.tsv")).set_index("genome_key")
    G.eq("pool.join_keys", sorted(gm.index) == sorted(qc.index), True)
    if sorted(gm.index) == sorted(qc.index):
        q = qc.loc[gm.index]
        refs = [split(a) != split(b) for a, b in zip(gm.refs, q.built_refs)]     # as greedy_fold.join_guard
        G.eq("pool.join_fields", int((np.asarray(refs, bool) | (gm.n_contigs.str.strip() != q.n_contigs.str.strip())
                                      | (gm.n_read_pairs.str.strip() != q.n_read_pairs.str.strip())).sum()), 0)
    meta = jread(os.path.join(pool, "manifest.json")).get("_meta") or {}
    G.eq("pool.manifest_greedy_key", meta.get("greedy_key"), summ.get("key"))
    fj = os.path.join(pool, "greedy_fold.json")
    G.eq("pool.labels_greedy_key", jread(fj).get("greedy_key") if os.path.isfile(fj) else None, summ.get("key"))
    if os.path.isfile(fj):
        G.evidence["fold_labels"] = jread(fj).get("counts")


def fasta_names(path):
    out = []
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                out.append(line[1:].split()[0])
    return out


def check_export(G, run_dir, ft, r, reads_fasta=True):
    ch = os.path.join(run_dir, "clearinghouse")
    if not os.path.isfile(os.path.join(ch, "export.json")):
        G.absent("export", "no clearinghouse/export.json")
        return
    ex = jread(os.path.join(ch, "export.json"))
    G.eq("export.version", ex.get("export_version"), EXPECT_EXPORT)
    pl = r["placed"]
    cred_c = set(pl.fragment[pl.credited & pl.kind_contig])
    cred_p = set(pl.fragment[pl.credited & ~pl.kind_contig])
    nh = ft[ft.status == "no_hit"]
    all_c = set(nh.fragment[nh.kind == "contig"])
    queries = set(fasta_names(os.path.join(ch, "contigs", "queries.fa")))
    G.eq("export.queries_gone_eq_a1_contigs", (all_c - queries) == cred_c and not (queries - all_c), True)
    G.eq("export.contig_counts", dict(n=(ex.get("contigs") or {}).get("n"),
                                      skipped=((ex.get("contigs") or {}).get("a1_credited_skipped") or {}).get("n"),
                                      all_nohit=((ex.get("contigs") or {}).get("all_nohit") or {}).get("n")),
         dict(n=len(all_c) - len(cred_c), skipped=len(cred_c), all_nohit=len(all_c)))
    n_nohit_pairs = int(len(nh) - len(all_c))
    G.eq("export.read_pair_counts", dict(n=(ex.get("read_pairs") or {}).get("n"),
                                         skipped=((ex.get("read_pairs") or {}).get("a1_credited_skipped") or {}).get("n")),
         dict(n=n_nohit_pairs - len(cred_p), skipped=len(cred_p)))
    if reads_fasta and os.path.isfile(os.path.join(ch, "reads", "nohit_1.fa.gz")):
        got = {n.rsplit("/", 1)[0] for n in fasta_names(os.path.join(ch, "reads", "nohit_1.fa.gz"))}
        want = set(nh.fragment) - all_c - cred_p
        G.eq("export.read_pairs_eq_nohit_minus_credited", got == want, True)
    hs = os.path.join(ch, "contigs", "hits_searched.json")
    if os.path.isfile(hs):
        G.eq("export.hits_searched_names_a_query_set", jread(hs).get("queries_sha256") in (
            ex.get("contigs_sha256"), ex.get("contigs_sha256_all_nohit")), True)
    # evidence: credited contigs with species- or genus-level calls in the reused tables
    ev = {}
    for f in sorted(os.listdir(os.path.join(ch, "contigs"))):
        if not (f.startswith("hits_") and f.endswith(".tsv.gz")):
            continue
        best = {}
        with gzip.open(os.path.join(ch, "contigs", f), "rt") as fh:
            head = fh.readline().rstrip("\n").split("\t")
            ia, iq, iname = head.index("ANI"), head.index("Align_fraction_query"), head.index("Query_name")
            for line in fh:
                p = line.rstrip("\n").split("\t")
                q = p[iname].split()[0]
                if q in cred_c and float(p[iq]) >= AF_MIN:
                    best[q] = max(best.get(q, 0.0), float(p[ia]))
        v = np.asarray(list(best.values()))
        ev[f[5:-7]] = dict(credited_with_covering_hit=len(best), species=int((v >= SPECIES).sum()),
                           genus_or_finer=int((v >= GENUS).sum()),
                           median_ani_species=float(np.median(v[v >= SPECIES])) if (v >= SPECIES).any() else None)
    G.evidence["credited_contigs_in_reused_hit_tables"] = ev
    sp = os.path.join(ch, "summary.json")
    if os.path.isfile(sp):
        s = jread(sp)
        G.evidence["summary_pending"] = dict(contigs=(s.get("contigs") or {}).get("pending"),
                                             reads=(s.get("reads") or {}).get("pending"),
                                             joint=((s.get("reads") or {}).get("joint") or {}).get("pending"))


def profile_rows(path):
    """(header, rows) of a sylph profile with column 1 (Sample_file) dropped: the rest of each line, as text."""
    with open(path) as fh:
        lines = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    if not lines or lines[0][0] != "Sample_file":
        raise ValueError(f"{path}: not a sylph profile (no Sample_file column first)")
    return lines[0][1:], ["\t".join(p[1:]) for p in lines[1:]]


def check_control_profile(G, run_dir, control, credited_pairs):
    """The GTDB-only profile against the chain's (plan G2): equal rows without Sample_file when no pair was credited,
    else evidence only (the share shift)."""
    mine = os.path.join(run_dir, "clearinghouse", "reads", "profile_gtdb_r232.tsv")
    for p, what in ((mine, "the run's GTDB-only profile"), (control, "the control profile")):
        if not os.path.isfile(p):
            G.absent("control_profile", f"{what} is missing: {p}")
            return
    (h1, a), (h2, b) = profile_rows(mine), profile_rows(control)
    if h1 != h2:
        G.ok("control_profile.header", False, dict(run=h1, control=h2))
        return

    def share(rows):
        i = h1.index("Sequence_abundance")
        return round(sum(float(r.split("\t")[i]) for r in rows), 4)
    ev = dict(control=control, credited_pairs=credited_pairs, rows=len(a), control_rows=len(b),
              rows_equal=sorted(a) == sorted(b), row_order_equal=a == b, share_pct=share(a),
              control_share_pct=share(b), share_shift_pct=round(share(a) - share(b), 4),
              rows_only_here=len(set(a) - set(b)), rows_only_in_control=len(set(b) - set(a)))
    G.evidence["control_profile"] = ev
    if credited_pairs == 0:
        G.eq("control_profile.equal_without_sample_file", ev["rows_equal"], True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--run-dir", required=True)
    ap.add_argument("--out")
    ap.add_argument("--no-reads-fasta", action="store_true", help="check the exported read pairs by count only")
    ap.add_argument("--control-profile", help="the chain shadow's reads/profile_gtdb_r232.tsv (plan G2's control)")
    a = ap.parse_args(argv)
    rd = os.path.abspath(a.run_dir)
    g = os.path.join(rd, "greedy")
    need = [os.path.join(g, p) for p in ("summary.json", "build/build.json", "build/genomes.tsv",
                                         "build/assignment.parquet", "stage/hits.npz", "fragment_clusters.parquet",
                                         "a1_fragments.parquet", "mag_credit.tsv", "greedy_map.tsv")]
    need += [os.path.join(rd, "clusters", "work", p) for p in ("pool.npz", "tophits.npz")]
    missing = [p for p in need if not os.path.isfile(p)]
    if missing:
        print(f"landing2_gate: missing inputs {missing}", file=sys.stderr)
        return 2
    G = Gate()
    summ, build = jread(os.path.join(g, "summary.json")), jread(os.path.join(g, "build", "build.json"))
    G.eq("versions", dict(build=build.get("version"), format=summ.get("version")), EXPECT_VERSIONS)
    bar = ((summ.get("params") or {}).get("nohit_rules") or {}).get("a1") or {}
    bar = {k: bar.get(k) for k in ("contig_min_cols", "contig_min_identity", "exclude_gate_reverted", "pair_bar")}
    G.eq("versions.a1_bar_recorded", {k: (summ.get("counts") or {}).get("a1", {}).get(k) for k in bar}, bar)
    G.evidence["build_stop_tol"] = (build.get("params") or {}).get("stop_tol")
    G.evidence["a1_bar"] = bar
    r = recount(rd, bar)
    ft = check_format(G, rd, summ, r)
    check_pool(G, rd, summ)
    check_export(G, rd, ft, r, reads_fasta=not a.no_reads_fasta)
    if a.control_profile:
        pl = r["placed"]
        check_control_profile(G, rd, os.path.abspath(a.control_profile), int((pl.credited & ~pl.kind_contig).sum()))
    G.evidence["recount"] = dict(r["counts"], b1_contigs=r["b1_contigs"], b1_read_pairs=r["b1_pairs"])
    failed = sorted(k for k, v in G.checks.items() if not v["ok"])
    res = dict(gate="landing2_gate", run_dir=rd, sample=r["sample"], ok=not failed, failed=failed,
               checks=G.checks, evidence=G.evidence,
               code_sha256=hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest())
    text = json.dumps(res, indent=1, default=lambda o: sorted(o) if isinstance(o, set) else str(o))
    if a.out:
        tmp = f"{a.out}.tmp.{os.getpid()}"
        with open(tmp, "w") as fh:
            fh.write(text + "\n")
        os.replace(tmp, a.out)
    print(json.dumps(dict(sample=r["sample"], ok=res["ok"], failed=failed)))
    return 0 if res["ok"] else 3


if __name__ == "__main__":
    sys.exit(main())
