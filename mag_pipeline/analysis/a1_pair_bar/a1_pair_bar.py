"""A1 read-pair bar: which coverage / identity bar on a pair's alignment to the MAG the greedy build placed it on
best separates own pairs from foreign pairs (RULE.md in this folder, frozen 2026-12-16 ~1:26 PM CST and ~1:35 PM CST,
before any alignment).

  a1_pair_bar.py arm S ARM      one arm (heldout | leaveA | leaveB) of one read_credit_tiers sample: MAG targets,
                                query FASTA, minimap2 (step 8's read flags), per-pair table -> /mnt/hot/a1_pair_bar/S/ARM
  a1_pair_bar.py all [S ...]    every arm of every sample (default: the 6 primary + ext_samples.txt), resumable
  a1_pair_bar.py score          F1 surface, sensitivities, bootstrap, replication, per-sample -> this folder
  a1_pair_bar.py production     taxfold's placed_on_mag()/evidence() on the 27 production samples, gated on taxfold's
                                totals -> production_credit.tsv

CPU only (minimap2 must stay on step 8's alignment-score scale). FM. Read-only on /mnt/hot/read_credit_tiers,
/mnt/hot/prfba_taxfold_runs and ~/Documents/prFBA-taxfold. No read sequences in any output table. Times are US Central.
"""
import argparse
import collections
import csv
import gzip
import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import time

sys.dont_write_bytecode = True

import numpy as np  # noqa: E402

PRFBA = "/home/freiburger/Documents/prFBA"
sys.path.insert(0, PRFBA)
RCT = os.path.join(PRFBA, "mag_pipeline", "analysis", "read_credit_tiers")
sys.path.insert(0, RCT)
from mag_pipeline import common as C, cpg_hits as H, cpg_assign as CA  # noqa: E402
import credit_rule as CR  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
WORK = "/mnt/hot/a1_pair_bar"
TIERS = "/mnt/hot/read_credit_tiers"
PRIMARY = ["R1_A_D2", "R1_B_D1", "R2_B_D2", "R2_A_D1", "SF2_C_H2O", "SF2_A_H2O"]
ARMS = ("heldout", "leaveA", "leaveB")
T_L = 0.96
THREADS = int(os.environ.get("A1_MM2_THREADS", "1"))   # 4 workers x (minimap2 -t 1 + gzip -1) = 8 threads
INDEX_LIMIT = 8_000_000_000       # minimap2's default -I (8G): the index must not split
COV = [0.0, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 1.0]
IDS = [0.0, 0.80, 0.85, 0.90, 0.92, 0.94, 0.95, 0.96, 0.97, 0.98, 0.99, 0.995]
NAMED = [("cols>=100", "cols", 100.0, 0.0), ("cols>=150", "cols", 150.0, 0.0),
         ("cov>=0.5", "cov", 0.5, 0.0), ("cov>=0.8", "cov", 0.8, 0.0),
         ("cov>=0.5&id>=0.95", "cov", 0.5, 0.95), ("cov>=0.8&id>=0.95", "cov", 0.8, 0.95),
         ("cov>=0.8&id>=0.96", "cov", 0.8, 0.96), ("cov>=0.8&id>=0.97", "cov", 0.8, 0.97)]
TAXFOLD_EVIDENCE = ("/home/freiburger/Documents/prFBA-taxfold/mag_pipeline/analysis/cpg_pool/"
                    "placed_on_mag_evidence.py")
TAXFOLD_SHA = "dfb7647a1cfeb77ca4a59bafe56fdd1a2b705b51ba17484fd8b82d18a4249b60"


def now():
    return time.strftime("%Y-%m-%d %H:%M:%S %Z")


def log(msg):
    print(f"[{now()}] {msg}", flush=True)


def samples_all():
    ext = [l.strip() for l in open(os.path.join(TIERS, "ext_samples.txt")) if l.strip()]
    return PRIMARY + ext


def sets_of(S):
    return json.load(open(os.path.join(TIERS, "sets.json")))[S]


def labels(S):
    """(ordinals, label MAG names, class 0 = positive / 1 = negative) of one arm, per arm."""
    z = np.load(os.path.join(TIERS, S, "labels.npz"), allow_pickle=True)
    mags = np.array([str(x) for x in z["mags"]], dtype=object)
    st = sets_of(S)
    lo, lm = z["leave_ord"], mags[z["leave_mag"]]
    inA = np.isin(lm, st["A"])
    return {"heldout": (z["held_ord"], mags[z["held_mag"]], 0),
            "leaveA": (lo[inA], lm[inA], 1),
            "leaveB": (lo[~inA], lm[~inA], 1)}


# ============================================================================ one arm
def db_genomes(d):
    return list(csv.DictReader(open(os.path.join(d, "recruit", "db", "genomes.tsv")), delimiter="\t"))


def write_targets(rows, out_fa):
    n_seq = n_bp = 0
    mags = []
    with open(out_fa + ".tmp", "w") as out:
        for r in rows:
            if r["kind"] != "mag":
                continue
            mags.append(r["genome"])
            for line in open(r["path"]):
                if line.startswith(">"):
                    name = line[1:].split()[0]
                    if C.SEP not in name or name.split(C.SEP, 1)[0] != r["genome"]:
                        raise RuntimeError(f"{r['path']}: contig {name} is not '<MAG>|<contig>'")
                    n_seq += 1
                else:
                    n_bp += len(line.strip())
                out.write(line)
    os.replace(out_fa + ".tmp", out_fa)
    return mags, n_seq, n_bp


def write_queries(d, want, out_fa_gz):
    """Interleaved '>r<ordinal>/1', '>r<ordinal>/2' records of the arm's FASTQ pairs; returns {ordinal: L}."""
    L = {}
    with gzip.open(os.path.join(d, "reads_1.fq.gz"), "rt") as f1, \
            gzip.open(os.path.join(d, "reads_2.fq.gz"), "rt") as f2, \
            gzip.open(out_fa_gz + ".tmp", "wt", compresslevel=1) as out:
        while True:
            h1 = f1.readline()
            if not h1:
                break
            s1 = f1.readline().rstrip("\n")
            f1.readline()
            f1.readline()
            h2 = f2.readline()
            s2 = f2.readline().rstrip("\n")
            f2.readline()
            f2.readline()
            o1, o2 = h1[1:].split()[0], h2[1:].split()[0]
            if o1 != o2:
                raise RuntimeError(f"{d}: mate ids differ ({o1} / {o2})")
            o = int(o1)
            L[o] = len(s1) + len(s2)
            out.write(f">r{o}/1\n{s1}\n>r{o}/2\n{s2}\n")
    os.replace(out_fa_gz + ".tmp", out_fa_gz)
    miss = set(map(int, want)) - L.keys()
    if miss:
        raise RuntimeError(f"{d}: {len(miss)} label ordinals not in the FASTQ")
    return L


def run_minimap2(targets, query, paf_gz, log_path):
    cmd = [C.MINIMAP2, *H.READ_ARGS, "-t", str(THREADS), targets, query]
    with open(log_path, "w") as lg, open(paf_gz + ".tmp", "wb") as out:
        lg.write(f"[{now()}] {' '.join(cmd)}\n")
        lg.flush()
        p1 = subprocess.Popen(["nice", "-n", "10", *cmd], stdout=subprocess.PIPE, stderr=lg)
        p2 = subprocess.Popen(["nice", "-n", "10", "gzip", "-1"], stdin=p1.stdout, stdout=out)
        p1.stdout.close()
        r2, r1 = p2.wait(), p1.wait()
    if r1 or r2:
        raise RuntimeError(f"minimap2 exit {r1}, gzip exit {r2}; see {log_path}")
    os.replace(paf_gz + ".tmp", paf_gz)
    return cmd


def call_flags(d, rows, pos2ord):
    """{ordinal: (status, refcall)} from calls.reads.tsv.gz (RULE.md condition 2) and the strict set of ordinals
    with any scored candidate on a reference (calls.mappings.parquet, whose read_ordinal is the 0-based position of
    the pair in the arm's FASTQ, not the raw ordinal: pos2ord maps it back)."""
    import pyarrow.parquet as pq
    kind = {r["genome"]: r["kind"] for r in rows}
    out = {}
    with gzip.open(os.path.join(d, "calls.reads.tsv.gz"), "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            o = int(f[1])
            gs = [x for x in f[10].split(",") if x and x != "..."] + [f[14], f[15]]
            ref = f[10].endswith(",...") or any(kind.get(g) == "ref" for g in gs if g)
            unknown = [g for g in gs if g and g not in kind]
            if unknown:
                raise RuntimeError(f"{d}: call genomes not in genomes.tsv: {unknown[:3]}")
            out[o] = (f[0], ref)
    meta = json.load(open(os.path.join(d, "calls.mappings.meta.json")))
    isref = np.array([kind[g] == "ref" for g in meta["genomes"]], bool)
    t = pq.read_table(os.path.join(d, "calls.mappings.parquet"), columns=["read_ordinal", "gid"])
    ro, gid = t.column("read_ordinal").to_numpy(), t.column("gid").to_numpy()
    if ro.max() >= len(pos2ord):
        raise RuntimeError(f"{d}: mappings position {ro.max()} beyond the FASTQ's {len(pos2ord)} pairs")
    strict = np.unique(pos2ord[ro[isref[gid]]])
    return out, strict


def place(h, key):
    """(placed MAG or '', tie, score, m, c, n_targets) by the highest h[g][key] (0 = score, 1 = m)."""
    if not h:
        return "", False, 0.0, 0.0, 0.0, 0
    best = max(v[key] for v in h.values())
    top = [g for g, v in h.items() if v[key] == best]
    if len(top) > 1:
        return "", True, 0.0, 0.0, 0.0, len(h)
    g = top[0]
    s, m, c = h[g]
    return g, False, s, m, c, len(h)


def cmd_arm(a):
    import pandas as pd
    S, arm = a.sample, a.arm
    d = os.path.join(TIERS, S, arm)
    w = os.path.join(WORK, S, arm)
    os.makedirs(w, exist_ok=True)
    done = os.path.join(w, "done.json")
    if os.path.exists(done):
        log(f"{S} {arm}: done; skipping")
        return
    t0 = time.time()
    ords, lab, cls = labels(S)[arm]
    want_n = json.load(open(os.path.join(TIERS, S, "extract.done.json")))["pairs"][arm]
    if len(ords) != want_n:
        raise RuntimeError(f"{S} {arm}: {len(ords)} label pairs, extract wrote {want_n}")
    rows = db_genomes(d)
    tfa = os.path.join(w, "mag_targets.fa")
    mags, n_seq, n_bp = write_targets(rows, tfa)
    if n_bp >= INDEX_LIMIT:
        raise RuntimeError(f"{S} {arm}: {n_bp} target bp would split minimap2's index")
    q = os.path.join(w, "queries.fa.gz")
    Lmap = write_queries(d, ords, q)
    if len(Lmap) != want_n:
        raise RuntimeError(f"{S} {arm}: FASTQ has {len(Lmap)} pairs, expected {want_n}")
    paf = os.path.join(w, "mags_reads.paf.gz")
    t1 = time.time()
    cmd = run_minimap2(tfa, q, paf, paf + ".log")
    t_map = time.time() - t1
    os.remove(q)
    os.remove(tfa)
    # condition 1: the frozen step-6 credit at t_L
    leaf, mol = CR.leaf_maps(os.path.join(d, "recruit", "db"), os.path.join(d, "recruit", "plan.json"))
    co, ci, cm = CR.call_table(os.path.join(d, "calls.reads.tsv.gz"), leaf, mol)
    cred = set(co[ci >= T_L].tolist())
    flags, strict = call_flags(d, rows, np.fromiter(Lmap.keys(), np.int64, len(Lmap)))
    strict = set(strict.tolist())
    # PAF -> per (pair, MAG) (score, m, c), mates summed; m <= 0 dropped (cpg_assign.build_hits)
    t2 = time.time()
    hs, hm = {}, {}
    n_rows_pairs = 0
    for j, h in CA.iter_matches(paf, "read_pair"):
        h = {g: v for g, v in h.items() if v[1] > 0}
        n_rows_pairs += 1
        if not h:
            continue
        hs[j] = place(h, 0)
        hm[j] = place(h, 1)
    t_parse = time.time() - t2
    unknown = set(hs) - set(Lmap)
    if unknown:
        raise RuntimeError(f"{S} {arm}: PAF pairs not in the arm: {list(unknown)[:3]}")
    o = ords.astype(np.int64)
    E = ("", False, 0.0, 0.0, 0.0, 0)
    ps = [hs.get(x, E) for x in o.tolist()]
    pm = [hm.get(x, E) for x in o.tolist()]
    st = [flags.get(x, ("", False)) for x in o.tolist()]
    df = pd.DataFrame(dict(
        ordinal=o, label=pd.Categorical(lab.astype(str)), cls=np.full(len(o), cls, np.int8),
        L=np.array([Lmap[x] for x in o.tolist()], np.int32),
        status=pd.Categorical([s[0] for s in st]), cred=np.array([x in cred for x in o.tolist()]),
        refcall=np.array([s[1] for s in st]), refmap=np.array([x in strict for x in o.tolist()]),
        n_mag=np.array([p[5] for p in ps], np.int32),
        placed=pd.Categorical([p[0] for p in ps]), tie=np.array([p[1] for p in ps]),
        score=np.array([p[2] for p in ps], np.float64), m=np.array([p[3] for p in ps], np.float64),
        c=np.array([p[4] for p in ps], np.float64),
        placed_m=pd.Categorical([p[0] for p in pm]), tie_m=np.array([p[1] for p in pm]),
        m_m=np.array([p[3] for p in pm], np.float64), c_m=np.array([p[4] for p in pm], np.float64)))
    df.to_parquet(os.path.join(w, "pairs.parquet"), index=False)
    rec = dict(sample=S, arm=arm, pairs=int(len(df)), mag_targets=len(mags), target_sequences=n_seq,
               target_bp=n_bp, pairs_with_mag_rows=n_rows_pairs, aligned=int((df.n_mag > 0).sum()),
               ties=int(df.tie.sum()), credited_t_L=int(df.cred.sum()), refcall=int(df.refcall.sum()),
               refmap=int(df.refmap.sum()), status=dict(collections.Counter(df.status.astype(str))),
               minimap2=cmd, minimap2_version=C.tool_version(C.MINIMAP2, "--version"),
               paf_bytes=os.path.getsize(paf), seconds_map=round(t_map, 1), seconds_parse=round(t_parse, 1),
               seconds=round(time.time() - t0, 1), created=now())
    C.write_json(done, rec)
    log(f"{S} {arm}: {rec['pairs']:,} pairs, aligned {rec['aligned']:,}, ties {rec['ties']:,}; map "
        f"{t_map:.0f} s, parse {t_parse:.0f} s")


def _one(task):
    S, arm = task
    cmd_arm(argparse.Namespace(sample=S, arm=arm))
    return task


def cmd_all(a):
    import concurrent.futures as cf
    ss = a.samples or samples_all()
    tasks = [(S, arm) for S in ss for arm in ARMS]
    if a.dry:
        print("\n".join(f"{S} {arm}" for S, arm in tasks))
        return
    log(f"{len(tasks)} arms, {a.workers} workers, minimap2 -t {THREADS}")
    with cf.ProcessPoolExecutor(a.workers) as ex:
        for S, arm in ex.map(_one, tasks):
            pass
    log("all arms done")


# ============================================================================ score
def bar_masks(c, m, L):
    """Boolean matrix (n_bars, n): the 120 grid cells (coverage-major) then the 8 named bars."""
    out = []
    for cv in COV:
        okc = c >= cv * L
        for iv in IDS:
            out.append(okc & (m >= iv * c))
    for _, k, x, y in NAMED:
        ok = (c >= x) if k == "cols" else (c >= x * L)
        out.append(ok & (m >= y * c))
    return np.array(out)


BAR_NAMES = [f"cov>={cv}&id>={iv}" for cv in COV for iv in IDS] + [n for n, *_ in NAMED]
NG = len(COV) * len(IDS)


def unit_counts(pop="primary", placement="score"):
    """Per (sample, test MAG) counts: P, N, TP[bar], FPneg[bar], FPpos[bar]. Returns (keys, P, N, TP, FPn, FPp)."""
    import pandas as pd
    keys, P, N, TP, FPn, FPp = [], [], [], [], [], []
    for S in samples_all():
        st = sets_of(S)
        parts = []
        for arm in ARMS:
            parts.append(pd.read_parquet(os.path.join(WORK, S, arm, "pairs.parquet")))
        df = pd.concat(parts, ignore_index=True)
        df["label"] = df["label"].astype(str)
        if placement == "score":
            pl, tie, m, c = df.placed.astype(str).to_numpy(), df.tie.to_numpy(), df.m.to_numpy(), df.c.to_numpy()
        else:
            pl, tie, m, c = (df.placed_m.astype(str).to_numpy(), df.tie_m.to_numpy(), df.m_m.to_numpy(),
                             df.c_m.to_numpy())
        aligned = df.n_mag.to_numpy() > 0
        if pop == "primary":
            inpop = aligned & ~df.cred.to_numpy() & ~df.refcall.to_numpy()
        elif pop == "strict":
            inpop = aligned & ~df.cred.to_numpy() & ~df.refcall.to_numpy() & ~df.refmap.to_numpy()
        elif pop == "secondary":
            inpop = aligned
        else:
            raise ValueError(pop)
        L = df.L.to_numpy().astype(np.float64)[inpop]
        pl, tie, m, c = pl[inpop], tie[inpop], m[inpop], c[inpop]
        B = bar_masks(c, m, L) & (pl != "")[None, :] & ~tie[None, :]
        lab = df.label.to_numpy()[inpop]
        pos = df.cls.to_numpy()[inpop] == 0
        own = pl == lab
        if not set(lab) <= set(st["M"]):
            raise RuntimeError(f"{S}: labels outside the test MAGs")
        for mag in st["M"]:
            sel = lab == mag
            sp, sn = sel & pos, sel & ~pos
            keys.append((S, mag))
            P.append(int(sp.sum()))
            N.append(int(sn.sum()))
            TP.append(B[:, sp & own].sum(1))
            FPp.append(B[:, sp & ~own].sum(1))
            FPn.append(B[:, sn].sum(1))
    return keys, np.array(P), np.array(N), np.array(TP), np.array(FPn), np.array(FPp)


def pooled(sample_idx, P, N, TP, FPn, FPp, mult=1.0, natural=False):
    """Pooled F1, precision, recall per bar. sample_idx: per unit, the sample number (units already resampled)."""
    ns = int(sample_idx.max()) + 1
    Ps = np.bincount(sample_idx, P, ns)
    Ns = np.bincount(sample_idx, N, ns)
    if natural:
        ws = np.ones(ns) * mult
    else:
        ws = np.divide(Ps, Ns, out=np.zeros(ns), where=Ns > 0) * mult
    wu = ws[sample_idx]
    tp = TP.sum(0).astype(np.float64)
    fp = (FPn * wu[:, None]).sum(0) + FPp.sum(0)
    p = float(P.sum())
    fn = p - tp
    f1 = np.divide(2 * tp, 2 * tp + fp + fn, out=np.zeros_like(tp), where=(2 * tp + fp + fn) > 0)
    prec = np.divide(tp, tp + fp, out=np.zeros_like(tp), where=(tp + fp) > 0)
    rec = tp / p if p else np.zeros_like(tp)
    return f1, prec, rec, tp, fp, fn


def argmax_grid(f1):
    """Index of the best grid cell; ties to the higher identity, then the higher coverage."""
    best, bk = None, None
    for k in range(NG):
        ci, ii = divmod(k, len(IDS))
        key = (round(float(f1[k]), 12), IDS[ii], COV[ci])
        if best is None or key > best:
            best, bk = key, k
    return bk


def cell(k):
    ci, ii = divmod(k, len(IDS))
    return COV[ci], IDS[ii]


def neighbours(k):
    ci, ii = divmod(k, len(IDS))
    return {a * len(IDS) + b for a in range(ci - 1, ci + 2) for b in range(ii - 1, ii + 2)
            if 0 <= a < len(COV) and 0 <= b < len(IDS)}


def cmd_score(_a):
    import pandas as pd
    res = dict(created=now(), rule=os.path.join(HERE, "RULE.md"))
    variants = {}
    for pop in ("primary", "secondary", "strict"):
        for plc in ("score", "matches"):
            if pop != "primary" and plc != "score":
                continue
            log(f"counts: population {pop}, placement {plc}")
            variants[(pop, plc)] = unit_counts(pop, plc)
    keys, P, N, TP, FPn, FPp = variants[("primary", "score")]
    samples = samples_all()
    sidx = np.array([samples.index(s) for s, _ in keys])
    f1, prec, rec, tp, fp, fn = pooled(sidx, P, N, TP, FPn, FPp)
    k0 = argmax_grid(f1)
    tf = BAR_NAMES.index("cov>=0.8&id>=0.96")
    # the surface and all bars
    surf = []
    sens = {"natural": pooled(sidx, P, N, TP, FPn, FPp, natural=True),
            "neg_x0.25": pooled(sidx, P, N, TP, FPn, FPp, mult=0.25),
            "neg_x4": pooled(sidx, P, N, TP, FPn, FPp, mult=4.0)}
    for b, name in enumerate(BAR_NAMES):
        r = dict(bar=name, grid=b < NG)
        if b < NG:
            r["cov"], r["id"] = cell(b)
        r.update(F1=f1[b], precision=prec[b], recall=rec[b], TP=tp[b], FP_weighted=fp[b], FN=fn[b],
                 FP_neg_count=int(FPn[:, b].sum()), FP_pos_wrongmag=int(FPp[:, b].sum()))
        for nm, v in sens.items():
            r[f"F1_{nm}"] = v[0][b]
        surf.append(r)
    pd.DataFrame(surf).to_csv(os.path.join(HERE, "f1_surface.tsv"), sep="\t", index=False, float_format="%.6g")

    def summary(f1_, prec_, rec_, tp_, fp_, fn_, b):
        return dict(bar=BAR_NAMES[b], F1=float(f1_[b]), precision=float(prec_[b]), recall=float(rec_[b]),
                    TP=float(tp_[b]), FP=float(fp_[b]), FN=float(fn_[b]))
    res["argmax"] = summary(f1, prec, rec, tp, fp, fn, k0)
    res["taxfold_bar"] = summary(f1, prec, rec, tp, fp, fn, tf)
    best_named = max(range(NG, len(BAR_NAMES)), key=lambda b: f1[b])
    res["best_named_bar"] = summary(f1, prec, rec, tp, fp, fn, best_named)
    res["named_beats_grid_argmax"] = bool(f1[best_named] > f1[k0] + 1e-12)
    res["population"] = dict(P=int(P.sum()), N=int(N.sum()), samples=len(samples), test_mags=len(keys),
                             samples_without_positives=sorted({s for s in samples
                                                               if P[sidx == samples.index(s)].sum() == 0}),
                             samples_without_negatives=sorted({s for s in samples
                                                               if N[sidx == samples.index(s)].sum() == 0}))
    # sensitivities
    sv = {}
    for nm, v in sens.items():
        k = argmax_grid(v[0])
        sv[nm] = dict(argmax=BAR_NAMES[k], F1=float(v[0][k]), precision=float(v[1][k]), recall=float(v[2][k]),
                      F1_at_primary_argmax=float(v[0][k0]), changes=k != k0)
    for (pop, plc), (kk, P2, N2, TP2, FPn2, FPp2) in variants.items():
        if (pop, plc) == ("primary", "score"):
            continue
        s2 = np.array([samples.index(s) for s, _ in kk])
        v = pooled(s2, P2, N2, TP2, FPn2, FPp2)
        k = argmax_grid(v[0])
        sv[f"population_{pop}_placement_{plc}"] = dict(
            argmax=BAR_NAMES[k], F1=float(v[0][k]), precision=float(v[1][k]), recall=float(v[2][k]),
            F1_at_primary_argmax=float(v[0][k0]), F1_at_taxfold_bar=float(v[0][tf]), changes=k != k0,
            P=int(P2.sum()), N=int(N2.sum()))
    res["sensitivity"] = sv
    # replication
    rep = {}
    for nm, ss in (("primary6", PRIMARY), ("extension31", samples[len(PRIMARY):])):
        sel = np.isin(np.array([s for s, _ in keys]), ss)
        v = pooled(sidx[sel], P[sel], N[sel], TP[sel], FPn[sel], FPp[sel])
        k = argmax_grid(v[0])
        ci0, ii0 = divmod(k0, len(IDS))
        ci1, ii1 = divmod(k, len(IDS))
        rep[nm] = dict(argmax=BAR_NAMES[k], F1=float(v[0][k]), precision=float(v[1][k]), recall=float(v[2][k]),
                       F1_at_pooled_argmax=float(v[0][k0]), F1_at_taxfold_bar=float(v[0][tf]),
                       grid_steps_from_pooled=max(abs(ci1 - ci0), abs(ii1 - ii0)),
                       P=int(P[sel].sum()), N=int(N[sel].sum()))
    res["replication"] = rep
    # per sample at the argmax and at taxfold's bar
    ps = []
    for i, S in enumerate(samples):
        sel = sidx == i
        Ps, Ns = int(P[sel].sum()), int(N[sel].sum())
        w = Ps / Ns if Ns else 0.0
        r = dict(sample=S, set="primary" if S in PRIMARY else "extension", test_mags=int(sel.sum()),
                 positives=Ps, negatives=Ns, neg_weight=w)
        for tag, b in (("argmax", k0), ("taxfold", tf)):
            t_ = float(TP[sel, b].sum())
            f_ = float(FPn[sel, b].sum()) * w + float(FPp[sel, b].sum())
            n_ = Ps - t_
            r[f"TP_{tag}"] = int(t_)
            r[f"FPneg_{tag}"] = int(FPn[sel, b].sum())
            r[f"FPwrongmag_{tag}"] = int(FPp[sel, b].sum())
            r[f"F1_{tag}"] = (2 * t_ / (2 * t_ + f_ + n_)) if (2 * t_ + f_ + n_) > 0 else None
            r[f"precision_{tag}"] = (t_ / (t_ + f_)) if (t_ + f_) > 0 else None
            r[f"recall_{tag}"] = (t_ / Ps) if Ps else None
        for (pop, plc), (kk, P2, N2, *_r) in variants.items():
            if plc != "score" or pop == "primary":
                continue
            s2 = np.array([s_ for s_, _ in kk]) == S
            r[f"positives_{pop}"] = int(P2[s2].sum())
            r[f"negatives_{pop}"] = int(N2[s2].sum())
        ps.append(r)
    pd.DataFrame(ps).to_csv(os.path.join(HERE, "per_sample.tsv"), sep="\t", index=False, float_format="%.6g")
    # bootstrap over test MAGs within samples
    rng = np.random.default_rng(0)
    groups = [np.flatnonzero(sidx == i) for i in range(len(samples))]
    cnt = collections.Counter()
    for _ in range(1000):
        idx = np.concatenate([g[rng.integers(0, len(g), len(g))] for g in groups if len(g)])
        v = pooled(sidx[idx], P[idx], N[idx], TP[idx], FPn[idx], FPp[idx])
        cnt[argmax_grid(v[0])] += 1
    nb = neighbours(k0)
    boot = dict(resamples=1000, seed=0, unit="test MAG within sample", argmax=BAR_NAMES[k0],
                mass_on_argmax=cnt[k0] / 1000, mass_on_argmax_and_neighbours=sum(cnt[k] for k in nb) / 1000,
                neighbours=[BAR_NAMES[k] for k in sorted(nb)],
                distribution={BAR_NAMES[k]: v / 1000 for k, v in cnt.most_common()})
    C.write_json(os.path.join(HERE, "bootstrap.json"), boot)
    res["bootstrap"] = {k: boot[k] for k in ("mass_on_argmax", "mass_on_argmax_and_neighbours")}
    C.write_json(os.path.join(HERE, "result.json"), res)
    log(json.dumps({k: res[k] for k in ("argmax", "taxfold_bar", "bootstrap")}))


# ============================================================================ production
def load_taxfold():
    sha = hashlib.sha256(open(TAXFOLD_EVIDENCE, "rb").read()).hexdigest()
    if sha != TAXFOLD_SHA:
        raise SystemExit(f"taxfold's placed_on_mag_evidence.py changed (sha256 {sha[:12]}); RULE.md names "
                         f"{TAXFOLD_SHA[:12]}")
    spec = importlib.util.spec_from_file_location("taxfold_placed_on_mag_evidence", TAXFOLD_EVIDENCE)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def cmd_production(a):
    import glob
    import pandas as pd
    T = load_taxfold()
    samples = sorted(os.path.basename(os.path.dirname(p))
                     for p in glob.glob(f"{T.POOL}/*/shadow") if os.path.exists(f"{p}/pool/cluster_qc.tsv"))
    samples = [s for s in samples if os.path.exists(f"{T.PROD}/{s}/chain.log")
               and "chain done" in open(f"{T.PROD}/{s}/chain.log").read()]
    bars = [("taxfold cov>=0.8&id>=0.96", 0.8, 0.96)]
    if a.cov is not None:
        bars.insert(0, (f"argmax cov>={a.cov}&id>={a.id}", a.cov, a.id))
    rows = []
    cache = os.path.join(WORK, "production")
    os.makedirs(cache, exist_ok=True)
    for s in samples:
        npz = os.path.join(cache, f"{s}.npz")
        if not os.path.exists(npz):
            j = T.evidence(s, T.placed_on_mag(s))
            k = j[j["kind"] == "read_pair"]
            # dtypes exactly as taxfold's summarise() sees them (c, m float32 from hits.npz; L float64)
            np.savez(npz + ".tmp.npz", fid=k["fid"].to_numpy(), c=k["c"].fillna(0).to_numpy(),
                     m=k["m"].fillna(0).to_numpy(), L=k["length"].to_numpy(),
                     target=k["target"].astype(str).to_numpy())
            os.replace(npz + ".tmp.npz", npz)
            del j, k
        z = np.load(npz)
        c, m, L = z["c"], z["m"], z["L"]
        r = dict(sample=s, placed_read_pairs=len(c), no_alignment=int((c == 0).sum()))
        for name, cv, iv in bars:
            # c > 0: a pair with no alignment to its placed MAG passes no bar (in the arms, placement needs m > 0)
            r[name] = int(((c > 0) & (c >= cv * L) & (m >= iv * c)).sum())
        rows.append(r)
        log(json.dumps(r))
    df = pd.DataFrame(rows)
    tot = dict(sample="TOTAL", placed_read_pairs=int(df.placed_read_pairs.sum()),
               no_alignment=int(df.no_alignment.sum()), **{n: int(df[n].sum()) for n, *_ in bars})
    df = pd.concat([df, pd.DataFrame([tot])], ignore_index=True)
    ok = tot["placed_read_pairs"] == 4_543_048 and tot["taxfold cov>=0.8&id>=0.96"] == 186_652
    df.to_csv(os.path.join(HERE, "production_credit.tsv"), sep="\t", index=False)
    C.write_json(os.path.join(HERE, "production_credit.json"),
                 dict(created=now(), samples=len(samples), totals=tot, gate_reproduces_taxfold=ok,
                      taxfold_script=TAXFOLD_EVIDENCE, taxfold_sha256=TAXFOLD_SHA))
    log(f"production: {json.dumps(tot)}; gate {'PASSED' if ok else 'FAILED'}")
    if not ok:
        raise SystemExit("production totals do not reproduce taxfold's 4,543,048 / 186,652")


def cmd_tables(_a):
    """Markdown tables for RESULT.md from the score and production outputs (printed)."""
    import pandas as pd
    f = pd.read_csv(os.path.join(HERE, "f1_surface.tsv"), sep="\t")
    g = f[f.grid]
    for col, title in (("F1", "primary F1"), ("precision", "precision"), ("recall", "recall")):
        print(f"\n{title} (rows: coverage >=; columns: identity >=)\n")
        print("| cov \\ id | " + " | ".join("any" if i == 0 else f"{i:g}" for i in IDS) + " |")
        print("|---" * (len(IDS) + 1) + "|")
        for cv in COV:
            r = g[g["cov"] == cv].set_index("id")[col]
            print(f"| {'any' if cv == 0 else f'{cv:g}'} | " + " | ".join(f"{r[i]:.3f}" for i in IDS) + " |")
    print("\nnamed bars\n")
    print("| bar | F1 | precision | recall | F1 natural | F1 neg x0.25 | F1 neg x4 |")
    print("|---|---|---|---|---|---|---|")
    for _, r in f[~f.grid].iterrows():
        print(f"| {r.bar} | {r.F1:.3f} | {r.precision:.3f} | {r.recall:.3f} | {r.F1_natural:.3f} | "
              f"{r['F1_neg_x0.25']:.3f} | {r.F1_neg_x4:.3f} |")
    ps = pd.read_csv(os.path.join(HERE, "per_sample.tsv"), sep="\t")
    print("\nper sample\n")
    cols = ["sample", "set", "test_mags", "positives", "negatives", "positives_secondary", "negatives_secondary",
            "F1_argmax", "precision_argmax", "recall_argmax", "F1_taxfold"]
    print("| " + " | ".join(cols) + " |")
    print("|---" * len(cols) + "|")
    for _, r in ps.iterrows():
        print("| " + " | ".join(f"{r[c]:.3f}" if isinstance(r[c], float) else str(r[c]) for c in cols) + " |")
    pc = os.path.join(HERE, "production_credit.tsv")
    if os.path.exists(pc):
        d = pd.read_csv(pc, sep="\t")
        print("\nproduction\n")
        print("| " + " | ".join(d.columns) + " |")
        print("|---" * len(d.columns) + "|")
        for _, r in d.iterrows():
            print("| " + " | ".join(f"{r[c]:,}" if not isinstance(r[c], str) else r[c] for c in d.columns) + " |")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("arm")
    p.add_argument("sample")
    p.add_argument("arm", choices=ARMS)
    p.set_defaults(fn=cmd_arm)
    p = sp.add_parser("all")
    p.add_argument("samples", nargs="*")
    p.add_argument("--dry", action="store_true")
    p.add_argument("--workers", type=int, default=4)
    p.set_defaults(fn=cmd_all)
    sp.add_parser("score").set_defaults(fn=cmd_score)
    sp.add_parser("tables").set_defaults(fn=cmd_tables)
    p = sp.add_parser("production")
    p.add_argument("--cov", type=float, default=None)
    p.add_argument("--id", type=float, default=None)
    p.set_defaults(fn=cmd_production)
    a = ap.parse_args()
    a.fn(a)
