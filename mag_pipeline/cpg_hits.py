#!/usr/bin/env python
"""cpg_hits.py -- best hits of step 8's reads and contigs on the `_c` cluster genomes' gene DNA
(Andrew, 2026-12-09: "now that the probabilistic genomes have their DNA, hit the reads/contigs
against these probabilistic DNA sequences to find their best hits"). The rule is
analysis/cpg_hits/RULE.md.

  targets  every gene with DNA in the built `_c` genome objects, deduplicated on the md5 of the
           upper-case DNA itself -> <work>/targets.fa (one record u<N> per unique sequence) and
           <work>/targets_map.npz (which genome / feature position / probability carries each u<N>)
  map      step 8's minimap2 binary, presets and flags on step 8's own query files ->
           <work>/reads.paf.gz, <work>/contigs.paf.gz
  hits     each PAF row to u<N> becomes one block per genome carrying u<N>; blocks are aggregated per
           genome by step 8's functions (cluster.genome_hits = fragsearch.aggregate_blocks; mates by
           cluster.merge_mates); the top set is every genome >= TOPHIT_RATIO x the best, uncapped
           (ties are structural: genomes sharing a reference share its genes) -> <out>/
           fragment_hits.parquet, genome_hits.tsv, summary.json

Read-only on the run, the genome objects and the sequence store. Times are US Central.
"""
import argparse
import collections
import gzip
import hashlib
import json
import os
import subprocess
import sys
import time

import numpy as np

from . import cluster as K
from . import common as C

STAGE = "cpg_hits"
READ_ARGS = ("-x", K.READ_PRESET, *K.READ_MM_EXTRA)
CONTIG_PRESET = K.CONTIG_PRESET
SPLIT_INDEX = "8G"          # one index part: the unique targets are ~3.6 Gb
SEP = C.SEP


def log(msg):
    print(f"[magp {time.strftime('%Y-%m-%d %H:%M:%S %Z')} {STAGE}] {msg}", flush=True)


# ============================================================================ targets
def iter_genome_genes(obj_dir):
    """Yield (genome_key, feature position, feature id, probability, DNA upper case) for every
    feature with DNA, genomes in key order."""
    for fn in sorted(os.listdir(obj_dir)):
        if not fn.endswith(".json"):
            continue
        o = C.read_json(os.path.join(obj_dir, fn))
        o = o.get("data", o)
        key = fn[:-5]
        for i, x in enumerate(o.get("features", [])):
            s = (x.get("dna_sequence") or "").upper()
            if s:
                yield key, i, x.get("id", ""), float(x.get("probability", np.nan)), s


def build_targets(genes, fa_path):
    """Write the unique sequences to fa_path; return the map arrays (one row per gene) and counts.
    genes: iter_genome_genes()-shaped. A sequence's target index is the order of first sight."""
    seen, keys, kidx = {}, [], {}
    u, g, pos, prob = [], [], [], []
    n_bp = n_ubp = 0
    tmp = fa_path + ".tmp"
    with open(tmp, "w") as fa:
        for key, i, _, p, s in genes:
            h = hashlib.md5(s.encode()).hexdigest()
            t = seen.get(h)
            if t is None:
                t = seen[h] = len(seen)
                fa.write(f">u{t}\n{s}\n")
                n_ubp += len(s)
            gi = kidx.get(key)
            if gi is None:
                gi = kidx[key] = len(keys)
                keys.append(key)
            u.append(t)
            g.append(gi)
            pos.append(i)
            prob.append(p)
            n_bp += len(s)
    os.replace(tmp, fa_path)
    m = dict(u=np.asarray(u, np.int64), g=np.asarray(g, np.int32), pos=np.asarray(pos, np.int32),
             prob=np.asarray(prob, np.float32), keys=np.asarray(keys))
    counts = dict(n_genomes=len(keys), n_genes=len(u), gene_bp=int(n_bp), n_unique=len(seen),
                  unique_bp=int(n_ubp))
    return m, counts


class TargetMap:
    """u<N> -> [(genome_key, feature position)], as CSR over the gene rows sorted by target."""

    def __init__(self, u, g, pos, keys):
        order = np.argsort(u, kind="stable")
        self.u = np.asarray(u)[order]
        self.g = np.asarray(g)[order]
        self.pos = np.asarray(pos)[order]
        self.keys = [str(k) for k in keys]
        n = int(self.u.max()) + 1 if len(self.u) else 0
        self.offs = np.searchsorted(self.u, np.arange(n + 1))

    @classmethod
    def load(cls, path):
        z = np.load(path, allow_pickle=False)
        return cls(z["u"], z["g"], z["pos"], z["keys"])

    def carriers(self, t):
        a, b = self.offs[t], self.offs[t + 1]
        return [(self.keys[gi], int(p)) for gi, p in zip(self.g[a:b], self.pos[a:b])]

    def n_carriers(self, t):
        return int(self.offs[t + 1] - self.offs[t])


def expand(blocks, tmap):
    """Each block on target u<N> -> one block per genome carrying u<N>, target '<key>|<pos>'."""
    out = []
    for b in blocks:
        t = int(b.target[1:])
        for key, p in tmap.carriers(t):
            out.append(b._replace(target=f"{key}{SEP}{p}", genome=key))
    return out


# ============================================================================ best hits
def best_hits(hits):
    """hits {key: (score, matches, cols)} -> None, or dict(n_top, best, score, matches, cols,
    identity, top) with top the keys >= TOPHIT_RATIO x best in cluster.decide_tophits order,
    uncapped."""
    st, n, best, ident, top = K.decide_tophits(hits, max_tophits=10 ** 9)
    if st != K.TH_OK:
        return None
    s, m, b = hits[best]
    return dict(n_top=n, best=best, score=s, matches=m, cols=b, identity=ident,
                top=[t[0] for t in top])


def n_secondary(blocks):
    return sum(1 for b in blocks if b.tp == "S")


def iter_fragment_hits(paf, kind, tmap, n_cap):
    """Yield (index, best_hits dict or None, capped, n_rows) per fragment with PAF rows.
    kind 'contig': queries c<idx>; 'read_pair': queries r<j>/1, r<j>/2 (mates merged)."""
    if kind == "contig":
        for q, _, blocks in K.iter_paf_runs(paf):
            h = K.genome_hits(expand(blocks, tmap))
            yield int(q[1:]), best_hits(h), n_secondary(blocks) >= n_cap, len(blocks)
        return
    cur, mates, capped, nrow = None, [], False, 0
    for q, _, blocks in K.iter_paf_runs(paf):
        j = int(q.rpartition("/")[0][1:])
        if j != cur:
            if cur is not None:
                yield cur, best_hits(K.merge_mates(*mates)), capped, nrow
            cur, mates, capped, nrow = j, [], False, 0
        mates.append(K.genome_hits(expand(blocks, tmap)))
        capped = capped or n_secondary(blocks) >= n_cap
        nrow += len(blocks)
    if cur is not None:
        yield cur, best_hits(K.merge_mates(*mates)), capped, nrow


# ============================================================================ map
def mm2_binary(run_dir, clusters_subdir="clusters"):
    m = C.read_json(os.path.join(run_dir, clusters_subdir, "work", "map.json"))
    return m["contigs"]["cmd"][0]


def run_minimap2(mm2, args, targets_fa, query, out_gz, threads, log_path):
    cmd = [mm2, *args, "-t", str(threads), "-I", SPLIT_INDEX, targets_fa, query]
    log(" ".join(cmd))
    tmp = out_gz + ".tmp"
    with open(log_path, "a") as lg, open(tmp, "wb") as out:
        lg.write(f"[{time.strftime('%Y-%m-%d %H:%M:%S %Z')}] {' '.join(cmd)}\n")
        lg.flush()
        p1 = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=lg)
        p2 = subprocess.Popen(["gzip", "-1"], stdin=p1.stdout, stdout=out)
        p1.stdout.close()
        r2, r1 = p2.wait(), p1.wait()
    if r1 or r2:
        raise RuntimeError(f"minimap2 exit {r1}, gzip exit {r2}; see {log_path}")
    os.replace(tmp, out_gz)
    return cmd


def contig_args(n_contig):
    return ("-x", CONTIG_PRESET, "-c", "-N", str(n_contig), "-p", "0.5")


# ============================================================================ report
def classify_fragments(run_dir, clusters_subdir, taxfold_dir, cpg_dir, credited):
    """DataFrame per pool fragment (kind, idx, read_ordinal, length, step8 status, cluster, dest,
    own_key, credited). dest for clustered fragments: cgenome / abstain_floor / abstain_tier /
    fold_pass / fold_fail / pooled / other."""
    import pandas as pd
    import pyarrow.parquet as pq
    from . import taxfold as T
    work = os.path.join(run_dir, clusters_subdir, "work")
    pool = np.load(os.path.join(work, "pool.npz"), allow_pickle=False)
    fc = pq.read_table(os.path.join(run_dir, clusters_subdir, "fragment_clusters.parquet"),
                       columns=["fragment", "kind", "length", "cluster", "status"]).to_pandas()
    cidx = {n: i for i, n in enumerate(pool["contig_names"].tolist())}
    jidx = {int(o): j for j, o in enumerate(pool["read_ordinal"].tolist())}
    is_rp = (fc.kind == "read_pair").to_numpy()
    ords = np.full(len(fc), -1, np.int64)
    ords[is_rp] = fc.fragment[is_rp].map(T.read_ordinal_of).to_numpy(np.int64)
    idx = np.where(is_rp, pd.Series(ords).map(jidx).fillna(-1).to_numpy(np.int64),
                   fc.fragment.map(cidx).fillna(-1).to_numpy(np.int64))
    fc["read_ordinal"] = ords
    fc["idx"] = idx
    tf = {int(r["cluster"]): r for r in C.read_tsv(os.path.join(taxfold_dir, "clusters.tsv"))}
    cs = {int(r["cluster"]): r for r in C.read_tsv(os.path.join(cpg_dir, "cluster_scores.tsv"))}
    qc = {int(r["cluster"]): r.get("outcome", "") for r in
          C.read_tsv(os.path.join(run_dir, "pool", "cluster_qc.tsv"))}   # step 9's pool outcome

    def dest(cl):
        if cl is None or cl != cl:
            return ""
        cl = int(cl)
        if qc.get(cl) in T.POOLED:
            return "pooled"
        r = tf.get(cl)
        if r is None:
            return "other"
        if r.get("fold_kind") == "pool":
            return "fold_pass"
        if r.get("fold_kind") == "nonpool":
            return "fold_fail"
        s = cs.get(cl)
        if s is None:
            return "other"
        if s.get("genome_key"):
            return "cgenome"
        return {"score_below_floor": "abstain_floor", "tier_below": "abstain_tier"}.get(
            s.get("abstain"), "other")

    fc["dest"] = [dest(c) if st == "clustered" else "" for c, st in zip(fc.cluster, fc.status)]
    fc["own_key"] = [cs.get(int(c), {}).get("genome_key", "") if d == "cgenome" else ""
                     for c, d in zip(fc.cluster, fc.dest)]
    cr = np.asarray(credited, np.int64)
    pos = np.searchsorted(cr, ords)
    fc["credited"] = is_rp & (pos < len(cr)) & (cr[np.minimum(pos, max(len(cr) - 1, 0))] == ords) \
        if len(cr) else False
    return fc


def report(frag, hits, scale, genomes_tsv):
    """Summary dicts from the fragment table and the hits table (indexed by kind, idx)."""
    import pandas as pd
    h = hits.set_index(["kind", "idx"])
    f = frag.join(h, on=["kind", "idx"], how="left")
    f["hit"] = f.n_top.notna()
    f["unique"] = f.n_top == 1
    out = {}

    def tally(x):
        return dict(n=int(len(x)), hit=int(x.hit.sum()), unique_best=int(x.unique.sum()),
                    capped=int(x.capped.fillna(False).astype(bool).sum()))

    out["by_status"] = {f"{k}|{st}": tally(x) for (k, st), x in f.groupby(["kind", "status"])}
    cl = f[(f.status == "clustered") & ~f.credited]
    out["clustered_by_dest"] = {f"{k}|{d}": tally(x) for (k, d), x in cl.groupby(["kind", "dest"])}
    out["credited_clustered"] = {k: tally(x) for k, x in f[(f.status == "clustered") & f.credited]
                                 .groupby("kind")}
    m = cl[cl.dest == "cgenome"].copy()
    own_in = [isinstance(t, str) and o in t.split(";") for o, t in zip(m.own_key, m.top)]
    m["own_in_top"] = own_in
    m["own_unique"] = m.unique & (m.best == m.own_key)
    m["other_best"] = m.hit & (m.best != m.own_key)
    out["cgenome_members"] = {k: dict(n=int(len(x)), hit=int(x.hit.sum()),
                                      own_in_top=int(x.own_in_top.sum()),
                                      own_unique_best=int(x.own_unique.sum()),
                                      best_is_other=int(x.other_best.sum()),
                                      other_and_own_not_in_top=int((x.other_best & ~x.own_in_top).sum()))
                              for k, x in m.groupby("kind")}
    # per genome: uncredited fragments whose top set holds it, split 1 / n_top, by origin
    # (own = a member of one of the genome's own clusters; else the fragment's destination)
    ORIG = ("own", "cgenome", "fold_pass", "fold_fail", "abstain_floor", "abstain_tier", "pooled",
            "other", "not_clustered")
    acc = collections.defaultdict(lambda: collections.Counter())
    unc = f[~f.credited.astype(bool)]
    for k, t, n, d, own in zip(unc.kind, unc.top, unc.n_top, unc.dest, unc.own_key):
        if not isinstance(t, str):
            continue
        w = 1.0 / n
        for g in t.split(";"):
            o = "own" if g == own else (d or "not_clustered")
            acc[g][("pairs" if k == "read_pair" else "contigs", o)] += w
    gt = pd.read_csv(genomes_tsv, sep="\t")
    for kk in ("pairs", "contigs"):
        gt[f"hit_{kk}_sampled" if kk == "pairs" else "hit_contigs"] = gt.genome_key.map(
            lambda g: sum(v for (a, _), v in acc.get(g, {}).items() if a == kk))
        for o in ORIG:
            gt[f"hit_{kk}_{o}"] = gt.genome_key.map(lambda g: acc.get(g, {}).get((kk, o), 0.0))
    gt["hit_pairs"] = gt.hit_pairs_sampled * scale
    return f, gt, out


# ============================================================================ CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("targets")
    t.add_argument("--obj-dir", required=True)
    t.add_argument("--work", required=True)
    m = sub.add_parser("map")
    m.add_argument("--run-dir", required=True)
    m.add_argument("--clusters-subdir", default="clusters")
    m.add_argument("--work", required=True)
    m.add_argument("--threads", type=int, default=8)
    m.add_argument("--contig-n", type=int, default=50)
    m.add_argument("--reads-query", default=None)
    m.add_argument("--contigs-query", default=None)
    m.add_argument("--tag", default="", help="suffix of the PAF names (smoke runs)")
    m.add_argument("--only", choices=("reads", "contigs"), default=None)
    h = sub.add_parser("hits")
    h.add_argument("--run-dir", required=True)
    h.add_argument("--clusters-subdir", default="clusters")
    h.add_argument("--work", required=True)
    h.add_argument("--out", required=True)
    h.add_argument("--taxfold-dir", required=True)
    h.add_argument("--cpg-dir", required=True)
    h.add_argument("--exclude-credited-from", default=None)
    h.add_argument("--contig-n", type=int, default=50)
    h.add_argument("--tag", default="")
    a = ap.parse_args(argv)

    if a.cmd == "targets":
        os.makedirs(a.work, exist_ok=True)
        t0 = time.time()
        mp, counts = build_targets(iter_genome_genes(a.obj_dir), os.path.join(a.work, "targets.fa"))
        np.savez(os.path.join(a.work, "targets_map.npz"), **mp)
        counts.update(stage=f"{STAGE} targets", obj_dir=os.path.abspath(a.obj_dir),
                      created=time.strftime("%Y-%m-%d %H:%M:%S %Z"), seconds=round(time.time() - t0, 1))
        C.write_json(os.path.join(a.work, "targets.json"), counts)
        log(json.dumps(counts))
        return 0

    if a.cmd == "map":
        work = os.path.join(a.run_dir, a.clusters_subdir, "work")
        mm2 = mm2_binary(a.run_dir, a.clusters_subdir)
        fa = os.path.join(a.work, "targets.fa")
        lg = os.path.join(a.work, f"map{a.tag}.log")
        rec = {}
        if a.only in (None, "reads"):
            q = a.reads_query or os.path.join(work, "queries_reads.fa.gz")
            rec["reads"] = run_minimap2(mm2, READ_ARGS, fa, q, os.path.join(a.work, f"reads{a.tag}.paf.gz"),
                                        a.threads, lg)
        if a.only in (None, "contigs"):
            q = a.contigs_query or os.path.join(work, "queries_contigs.fa")
            rec["contigs"] = run_minimap2(mm2, contig_args(a.contig_n), fa, q,
                                          os.path.join(a.work, f"contigs{a.tag}.paf.gz"), a.threads, lg)
        C.write_json(os.path.join(a.work, f"map{a.tag}.json"),
                     dict(stage=f"{STAGE} map", cmds=rec, finished=time.strftime("%Y-%m-%d %H:%M:%S %Z")))
        return 0

    # hits
    import pandas as pd
    from . import cluster_pgenome as P
    tmap = TargetMap.load(os.path.join(a.work, "targets_map.npz"))
    rows = []
    for kind, fn, ncap in (("contig", f"contigs{a.tag}.paf.gz", a.contig_n),
                           ("read_pair", f"reads{a.tag}.paf.gz", 50)):
        p = os.path.join(a.work, fn)
        if not os.path.exists(p):
            continue
        t0 = time.time()
        n = 0
        for i, bh, capped, nrow in iter_fragment_hits(p, kind, tmap, ncap):
            n += 1
            if bh is None:
                continue
            rows.append(dict(kind=kind, idx=i, n_top=bh["n_top"], best=bh["best"], score=bh["score"],
                             matches=bh["matches"], cols=bh["cols"], identity=bh["identity"],
                             top=";".join(bh["top"]), capped=capped, n_rows=nrow))
        log(f"{kind}: {n:,} fragments with PAF rows ({time.time() - t0:.0f} s)")
    hits = pd.DataFrame(rows, columns=["kind", "idx", "n_top", "best", "score", "matches", "cols",
                                       "identity", "top", "capped", "n_rows"])
    excl = [P.credited_ordinals(os.path.join(a.run_dir, "recruit", "read_assignments.parquet"))]
    if a.exclude_credited_from:
        excl.append(P.credited_ordinals(a.exclude_credited_from))
    credited = np.unique(np.concatenate(excl))
    frag = classify_fragments(a.run_dir, a.clusters_subdir, a.taxfold_dir, a.cpg_dir, credited)
    summ = C.read_json(os.path.join(a.run_dir, a.clusters_subdir, "summary.json"))["pool"]["reads"]
    scale = summ["n_pool_before_cap"] / summ["n_pool"]
    f, gt, out = report(frag, hits, scale, os.path.join(a.cpg_dir, "genomes.tsv"))
    os.makedirs(a.out, exist_ok=True)
    keep = f[f.hit][["kind", "idx", "fragment", "read_ordinal", "length", "status", "cluster", "dest",
                     "own_key", "credited", "n_top", "best", "score", "matches", "cols", "identity",
                     "top", "capped", "n_rows"]]
    keep.to_parquet(os.path.join(a.out, f"fragment_hits{a.tag}.parquet"), index=False)
    gt.to_csv(os.path.join(a.out, f"genome_hits{a.tag}.tsv"), sep="\t", index=False)
    out.update(stage=f"{STAGE} hits", created=time.strftime("%Y-%m-%d %H:%M:%S %Z"), scale=scale,
               n_fragments=int(len(f)), n_hit=int(f.hit.sum()), run_dir=os.path.abspath(a.run_dir),
               work=os.path.abspath(a.work), taxfold_dir=a.taxfold_dir, cpg_dir=a.cpg_dir,
               exclude_credited_from=a.exclude_credited_from, contig_n=a.contig_n,
               targets=C.read_json(os.path.join(a.work, "targets.json")))
    C.write_json(os.path.join(a.out, f"summary{a.tag}.json"), out)
    log(json.dumps({k: out[k] for k in ("n_fragments", "n_hit")}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
