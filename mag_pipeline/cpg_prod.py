"""The `_c` build on a production run, where step 8 stops at top hits (Andrew 2026-12-10 about 12:15 AM CST: k-means
never runs). RULE.md (analysis/cpg_assign) amendment 8, option (b): nothing is pinned, there is no pooled step-8
genome, every MAG is a fixed target, and F-genus is the only fold.

  targets   <run>/final/bins + the step-1 references the MAGs selected -> <work>/mag_targets.{fa,json}
  map-mags  the run's step-8 queries against mag_targets.fa with step 8's -N 1000 flags -> mags_{reads,contigs}.paf.gz
  hits      step 8's PAFs (source 0) and the MAG-target PAFs (source 1) -> <work>/hits.npz (cpg_assign.build_hits)
  (build)   `cpg_algos run --prod` reads <work>/hits.npz, the run's pool.npz and its step-8 tophits.npz

setup_prod() returns the dict cpg_algos.Ctx takes from cpg_assign.setup() on the pilot, without clusters, taxfold or
cluster_pgenome inputs. Read-only on the run dir; writes only --work. Never calls refdb.manifest*().
"""
import argparse
import collections
import json
import os
import subprocess
import time

import numpy as np
import scipy.sparse as sp

from . import cluster as K
from . import common as C
from . import cpg_assign as A

STAGE = "cpg_prod"
# step 8's flags, from cluster (the greedy stage's code move, 2026-12-15; the values are those this module hard-coded:
# -c -N 1000 -p 0.2, plus --secondary=yes --frag=no for reads, in that order). -N 1000 since 2026-12-10; -p 0.2 for
# reads since 2026-12-10 ~11:10 PM CST (main 62e6975), for contigs since 2026-12-11 ~10:20 AM CST (Andrew after
# lost_mates Result 3; main 2b0ac52)
N_CAP = K.STEP8_N_CAP
STEP8_P = K.STEP8_P
CONTIG_EXTRA = K.CONTIG_MM_EXTRA
READ_EXTRA = K.READ_MM_EXTRA
C0_MIN = 0.99          # C0 passes when the alignments agree on at least this share of shared pairs


def log(msg):
    C.log(msg, STAGE)


def selected_step1_refs(selection):
    return sorted({d["genome_id"] for v in selection.values() for d in v.get("decisions", [])
                   if d.get("disposition") == "selected"})


def cmd_targets(a):
    run_dir = os.path.abspath(a.run_dir)
    os.makedirs(a.work, exist_ok=True)
    sel = C.read_json(os.path.join(run_dir, "final", "selection.json"))
    refs = selected_step1_refs(sel)
    out_fa = os.path.join(a.work, "mag_targets.fa")
    n = 0
    with open(out_fa + ".tmp", "w") as out:
        for fn in sorted(os.listdir(os.path.join(run_dir, "final", "bins"))):
            for line in open(os.path.join(run_dir, "final", "bins", fn)):
                out.write(line)
                n += line.startswith(">")
        for g in refs:
            for line in open(os.path.join(run_dir, "recruit", "db", "inputs", "refs", f"{g}.fna")):
                if line.startswith(">"):
                    line = f">{g}|{line[1:].split()[0]}\n"
                    n += 1
                out.write(line)
    os.replace(out_fa + ".tmp", out_fa)
    C.write_json(os.path.join(a.work, "mag_targets.json"), {"refs": refs, "sequences": n, "mags": sorted(sel)})
    log(f"targets: {n:,} sequences, {len(sel)} MAGs, {len(refs)} step-1 references")


def cmd_map_mags(a):
    run_dir = os.path.abspath(a.run_dir)
    w8 = os.path.join(run_dir, "clusters", "work")
    fa = os.path.join(a.work, "mag_targets.fa")
    for kind, q, preset, extra in (("contig", "queries_contigs.fa", K.CONTIG_PRESET, CONTIG_EXTRA),
                                   ("read_pair", "queries_reads.fa.gz", K.READ_PRESET, READ_EXTRA)):
        out = os.path.join(a.work, "mags_contigs.paf.gz" if kind == "contig" else "mags_reads.paf.gz")
        if os.path.isfile(out):
            # reuse only a map made with today's flags (minimap2 logs its command line); a -p 0.5 read map from
            # before 2026-12-11 is refused rather than silently mixed with step 8's -p 0.2 PAFs
            want = f" -x {preset} {' '.join(extra)} -t "
            cmd_line = next((ln for ln in open(out + ".log") if "[M::main] CMD:" in ln), "") \
                if os.path.isfile(out + ".log") else ""
            if want not in cmd_line:
                raise SystemExit(f"{out} was not mapped with '{want.strip()}' (its log: {cmd_line.strip() or 'none'}); "
                                 "move it and its .log aside, then rerun map-mags")
            log(f"{out} exists with the same flags, skipped")
            continue
        t0 = time.time()
        cmd = (f"{C.MINIMAP2} -x {preset} {' '.join(extra)} -t {a.threads} {fa} {os.path.join(w8, q)} "
               f"2> {out}.log | gzip -1 > {out}.tmp && mv {out}.tmp {out}")
        subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True)
        log(f"{kind} on MAG targets: {time.time() - t0:.0f} s")


def cmd_hits(a):
    run_dir = os.path.abspath(a.run_dir)
    w8 = os.path.join(run_dir, "clusters", "work")
    pool = np.load(os.path.join(w8, "pool.npz"), allow_pickle=False)
    paf8 = a.step8_work or w8
    A.build_hits([(os.path.join(paf8, "contigs.paf.gz"), "contig", 0),
                  (os.path.join(paf8, "reads.paf.gz"), "read_pair", 0),
                  (os.path.join(a.work, "mags_contigs.paf.gz"), "contig", 1),
                  (os.path.join(a.work, "mags_reads.paf.gz"), "read_pair", 1)],
                 len(pool["contig_names"]), os.path.join(a.work, "hits.npz"))


def subsample_mask(nc, read_ordinal, frac):
    """Keep a fragment when a fixed hash of its id (contig index, or read ordinal) falls below frac, so smaller
    shares are subsets of larger ones."""
    key = np.concatenate([np.arange(nc, dtype=np.uint64) * np.uint64(2) + np.uint64(1),
                          np.asarray(read_ordinal).astype(np.uint64) * np.uint64(2)])
    u = ((key * np.uint64(0x9E3779B97F4A7C15)) >> np.uint64(11)).astype(np.float64) / float(1 << 53)
    return u < frac


def tophit_status(path, nfrag):
    z = np.load(path, allow_pickle=True)
    st = np.asarray(z["status"])
    assert len(st) == nfrag, (path, len(st), nfrag)
    return st


def c0_check(h, vocab, ng, refs1, min_share=C0_MIN):
    """C0: step 8's alignment (source 0 of hits.npz) and the MAG-target alignment (source 1) agree on the step-1
    references both contain: of the (fragment, reference) pairs both hold, the share with equal matched bases.
    passed: at least min_share of them (False when there are none). h: cpg_assign.load_hits(work); vocab and ng: the
    gid vocabulary as setup_prod extends it (the MAGs appended) and its length; refs1: mag_targets.json 'refs'.
    Reads nothing: setup_prod passes the hits it loaded, and the greedy stage (greedy.py, hits) refuses its build on
    a C0 that did not pass."""
    import pandas as pd
    s = h["s"]
    r1 = np.isin(vocab[h["g"]], refs1)
    k8, kn = r1 & (s == 0), r1 & (s == 1)
    key8 = pd.Series(h["m"][k8], index=h["f"][k8] * ng + h["g"][k8])
    keyn = pd.Series(h["m"][kn], index=h["f"][kn] * ng + h["g"][kn])
    both = key8.index.intersection(keyn.index)
    eq = int((key8.loc[both].to_numpy() == keyn.loc[both].to_numpy()).sum())
    return dict(pairs_both=int(len(both)), equal=eq, share_equal=eq / max(len(both), 1),
                passed=bool(eq >= min_share * len(both)) if len(both) else False)


def setup_prod(a):
    """The cpg_assign.setup() dict for a run without step-8 clusters (amendment 8). Optional, for the pilot
    regression only: --exclude-credited-from (pairs credited there are out of scope)."""
    import pandas as pd
    from . import cluster_pgenome as P
    run_dir = os.path.abspath(a.run_dir)
    w8 = os.path.join(run_dir, "clusters", "work")
    pool = np.load(os.path.join(w8, "pool.npz"), allow_pickle=False)
    nc = len(pool["contig_names"])
    nfrag = nc + len(pool["read_ordinal"])
    kind = np.array(["contig"] * nc + ["read_pair"] * len(pool["read_ordinal"]), dtype=object)
    bp = np.concatenate([pool["contig_len"], pool["read_len"]]).astype(np.float64)
    ords = np.concatenate([np.full(nc, -1, np.int64), pool["read_ordinal"].astype(np.int64)])
    parity = np.concatenate([np.arange(nc) % 2, pool["read_ordinal"] % 2])
    in_scope = np.ones(nfrag, bool)
    if getattr(a, "exclude_credited_from", None):
        cr = P.credited_ordinals(a.exclude_credited_from)
        pos = np.searchsorted(cr, ords)
        hit = (pos < len(cr)) & (cr[np.minimum(pos, max(len(cr) - 1, 0))] == ords) if len(cr) else False
        in_scope &= ~((kind == "read_pair") & hit)
    labelled = np.zeros(nfrag, bool)               # amendment 9: step-6-credited pairs as test-only labels
    labelled_mag = np.full(nfrag, "", dtype=object)
    if getattr(a, "labelled_from", None):
        import pyarrow.parquet as pq
        ra = pq.read_table(a.labelled_from, columns=["read_ordinal", "mag", "status"]).to_pandas()
        ra = ra[ra.status == "RECRUITED"]
        j = {int(o): nc + i for i, o in enumerate(pool["read_ordinal"].tolist())}
        for o, m in zip(ra.read_ordinal.to_numpy(np.int64), ra.mag.to_numpy()):
            i = j.get(int(o))
            if i is not None:
                labelled[i] = True
                labelled_mag[i] = m
        in_scope |= labelled
    frac = getattr(a, "subsample", None)
    if frac is not None and frac < 1.0:
        in_scope &= subsample_mask(nc, pool["read_ordinal"], frac)
        log(f"subsample {frac}: {int(in_scope.sum()):,} of {nfrag:,} fragments in scope")
    status = tophit_status(a.tophits or os.path.join(w8, "tophits.npz"), nfrag)
    dest = np.array(["tophits:" + K.FRAGMENT_STATUS.get(int(s), str(s)) for s in status], dtype=object)

    h = A.load_hits(a.work)
    vocab = h["vocab"].astype(object)
    gid_of = {g: i for i, g in enumerate(vocab)}
    sel = C.read_json(os.path.join(run_dir, "final", "selection.json"))
    mags = sorted(sel)
    for m in mags:
        if m not in gid_of:
            gid_of[m] = len(vocab)
            vocab = np.append(vocab, m)
    ng = len(vocab)
    is_mag_col = np.isin(vocab, mags)
    s = h["s"]
    keep = (s == 0) | ((s == 1) & is_mag_col[h["g"]])
    Hm = sp.csr_matrix((h["m"][keep], (h["f"][keep], h["g"][keep])), shape=(nfrag, ng))
    Hc = sp.csr_matrix((h["c"][keep], (h["f"][keep], h["g"][keep])), shape=(nfrag, ng))
    Hm.sum_duplicates()
    Hc.sum_duplicates()
    rows = sp.diags(in_scope.astype(np.float32))
    Hm, Hc = (rows @ Hm).tocsr(), (rows @ Hc).tocsr()
    if labelled.any():                              # a label's MAG is reachable only through a fold
        drop = sp.diags(labelled.astype(np.float32)) @ Hm @ sp.diags(is_mag_col.astype(np.float32))
        Hm = (Hm - drop).tocsr()
        dropc = sp.diags(labelled.astype(np.float32)) @ Hc @ sp.diags(is_mag_col.astype(np.float32))
        Hc = (Hc - dropc).tocsr()
    Hm.eliminate_zeros()
    Hc.eliminate_zeros()
    omega = np.asarray(Hm.max(axis=1).todense()).ravel()
    gid_rank = np.argsort(np.argsort(vocab.astype(str)))

    refs1 = C.read_json(os.path.join(a.work, "mag_targets.json"))["refs"]
    c0 = c0_check(h, vocab, ng, refs1)
    log(f"C0: {c0}")

    plan = C.read_json(os.path.join(run_dir, "recruit", "plan.json"))
    group_refs = collections.defaultdict(list)
    for ref, m in plan["groups"].items():
        group_refs[m].append(ref)
    tnames, tclass, members = [], [], []
    for m in mags:
        tnames.append(m)
        tclass.append("mag")
        members.append([gid_of[m]] + [gid_of[r] for r in group_refs.get(m, []) if r in gid_of])
    c0row = nt = len(tnames)
    tclass = np.array(tclass + ["unassigned"], dtype=object)
    excluded = is_mag_col.copy()
    for mm in members:
        excluded[mm] = True
    e = np.zeros(0, np.int64)
    init = (e, e, np.zeros(0))
    log(f"setup_prod: {nfrag:,} fragments ({nc:,} contigs), in scope {int(in_scope.sum()):,}, "
        f"with hits {int((omega > 0).sum()):,}, {len(mags)} MAG targets, {ng:,} genomes")
    return dict(pd=pd, nc=nc, nfrag=nfrag, kind=kind, dest=dest, bp=bp, in_scope=in_scope, Hm=Hm, Hc=Hc,
                omega=omega, gid_rank=gid_rank, vocab=vocab, ng=ng, is_mag_col=is_mag_col, tnames=tnames,
                tclass=tclass, members=members, c0row=c0row, c_rows=np.arange(c0row, nt), nt=nt,
                t_of={n: i for i, n in enumerate(tnames)}, excluded=excluded,
                init_members=[list(x) for x in members], init=init, fid=np.arange(nfrag), mags=mags,
                run_dir=run_dir, parity=parity, c0=c0, status=status, labelled=labelled, labelled_mag=labelled_mag)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("targets", "map-mags", "hits"):
        p = sub.add_parser(name)
        p.add_argument("--run-dir", required=True)
        p.add_argument("--work", required=True, help="output directory (outside runs/)")
        p.add_argument("--threads", type=int, default=8)
        p.add_argument("--step8-work", help="directory of step 8's -N 1000 PAFs (default: <run>/clusters/work)")
    a = ap.parse_args(argv)
    {"targets": cmd_targets, "map-mags": cmd_map_mags, "hits": cmd_hits}[a.cmd](a)


if __name__ == "__main__":
    main()
