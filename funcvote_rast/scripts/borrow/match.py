#!/usr/bin/env python
"""Gene calls and best-hit tables for the borrowing test (BORROW_PREDECLARE.md, Method and Matching).
calls  : pyrodigal 3.7.1 on each target's contigs                 (CPU)  -> data/calls/<target>.json.gz
match  : protein Smith-Waterman, called x relative, all pairs     (GPU)  -> data/sw/<target>__<donor>.npz
trace  : identity and coverage of every best-hit pair >= 50 bits  (CPU)  -> data/hits/<target>.parquet
"""
import argparse, gzip, json, os, time
import numpy as np
B = os.path.expanduser("~/prfba_funcvote/borrow/data")
LAM, LNK = 0.267, float(np.log(0.041))          # BLOSUM62 11/1 gapped (BLAST)
AA = set("ACDEFGHIKLMNPQRSTVWYBZX")


def bits(s): return (LAM * np.asarray(s, float) - LNK) / np.log(2)
def clean(s): return "".join(c if c in AA else "X" for c in s.rstrip("*").upper())
def jl(p): return json.load(gzip.open(p))
def sample():
    p = os.path.join(B, os.environ.get("BORROW_SAMPLE", "sample.json"))
    return json.load(open(p)) if os.path.exists(p) else []


def donor_proteins(gid):
    r = jl(os.path.join(B, "proteins", f"{gid}.proteins.json.gz"))
    out = [(x["patric_id"], clean(r["seq"][x["aa_sequence_md5"]]), x.get("pgfam_id") or "", (x.get("product") or "").strip())
           for x in r["rows"] if x.get("aa_sequence_md5") in r["seq"]]
    return sorted(out)


def calls(t, table):
    import pyrodigal
    p = os.path.join(B, "calls", f"{t}.json.gz")
    if os.path.exists(p): return jl(p)
    c = jl(os.path.join(B, "contigs", f"{t}.contigs.json.gz"))["contigs"]
    tt = 4 if str(table).split(".")[0] == "4" else 11
    seqs = [(x["accession"], x["sequence"].upper().encode()) for x in c]
    big = sum(len(s) for _, s in seqs) >= 100000
    gf = pyrodigal.GeneFinder(meta=not big)
    if big: gf.train(*[s for _, s in seqs], translation_table=tt)
    out = []
    for acc, s in seqs:
        for g in gf.find_genes(s):
            out.append({"id": f"{acc}_{g.begin}_{g.end}_{'+' if g.strand > 0 else '-'}", "contig": acc, "start": g.begin, "end": g.end,
                        "strand": "+" if g.strand > 0 else "-", "partial": bool(g.partial_begin or g.partial_end), "aa": clean(g.translate())})
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with gzip.open(p, "wt") as fh: json.dump({"target": t, "table": tt, "meta_mode": not big, "genes": out}, fh)
    return jl(p)


MAXQ = 4000        # gpusw's one-thread-per-pair kernel cannot take queries much longer than ~6,000 aa


def sw_all(Aligner, Q, R):
    """All-pairs scores. Sorted by length, 256 queries at a time. SW is symmetric, so queries over MAXQ are scored as
    references instead; pairs where both are over MAXQ go to Biopython on the CPU (same gap convention, checked)."""
    S = np.zeros((len(Q), len(R)), np.int32); srt = lambda X, ix: sorted(ix, key=lambda i: len(X[i]))
    qs, ql = srt(Q, [i for i in range(len(Q)) if len(Q[i]) <= MAXQ]), [i for i in range(len(Q)) if len(Q[i]) > MAXQ]
    rs, rl = srt(R, [j for j in range(len(R)) if len(R[j]) <= MAXQ]), [j for j in range(len(R)) if len(R[j]) > MAXQ]
    def block(X, xi, Y, yi):
        al = Aligner("blosum62", threads=64).index([(str(j), Y[j]) for j in yi])
        return np.vstack([al.score_cross([(str(i), X[i]) for i in xi[b:b + 256]]) for b in range(0, len(xi), 256)])
    ra = rs + rl
    if qs and ra: S[np.ix_(qs, ra)] = block(Q, qs, R, ra)
    if ql and rs: S[np.ix_(ql, rs)] = block(R, rs, Q, ql).T
    if ql and rl:
        A = aligner()
        for i in ql:
            for j in rl: S[i, j] = int(A.score(Q[i], R[j]))
    return S


def stage_match(a):
    import cupy as cp
    from gpusw import Aligner
    cp.get_default_memory_pool().set_limit(size=5 * 1024**3)        # shares the card with the wetland worker
    os.makedirs(os.path.join(B, "sw"), exist_ok=True)
    for r in todo(a):
        G = calls(r["target"], r["table"])["genes"]
        q = [(g["id"], g["aa"]) for g in G if len(g["aa"]) >= 20]
        for cls, ds in r["donors"].items():
            for d in ds:
                p = os.path.join(B, "sw", f"{r['target']}__{d}.npz")
                if os.path.exists(p): continue
                D = donor_proteins(d); t0 = time.time()
                # both sides sorted by length and scored in batches of 256: same scores, half the time
                S = sw_all(Aligner, [x[1] for x in q], [x[1] for x in D])
                fam = np.array([x[2] for x in D])
                best = S.argmax(1); bs = S[np.arange(len(q)), best]
                back = S.max(0)
                rbh = bs >= back[best]                              # ties with the donor's best count as reciprocal
                # best score of a donor protein in ANOTHER PGFam (blank donors count as another family)
                other = np.zeros(len(q), int)
                for i in range(len(q)):
                    m = fam != fam[best[i]] if fam[best[i]] else np.arange(len(D)) != best[i]
                    other[i] = S[i][m].max() if m.any() else 0
                np.savez(p + ".tmp.npz", q=np.array([x[0] for x in q]), d=np.array([D[j][0] for j in best]), score=bs, rbh=rbh, other=other,
                         self_q=np.array(0))
                os.replace(p + ".tmp.npz", p)
                print(time.strftime("%H:%M:%S"), r["target"], cls, d, S.shape, f"{time.time()-t0:.1f}s", f"rbh {int((rbh & (bits(bs) >= 50)).sum())}", flush=True)
                del S; cp.get_default_memory_pool().free_all_blocks()


def aligner():
    from Bio import Align
    from Bio.Align import substitution_matrices
    A = Align.PairwiseAligner(); A.mode = "local"; A.substitution_matrix = substitution_matrices.load("BLOSUM62")
    A.open_gap_score, A.extend_gap_score = OPEN, EXT
    return A


OPEN, EXT = -11, -1        # set by the convention check (stage conv)


def ident(A, a, b):
    al = A.align(a, b)[0]
    qa, da = al.aligned
    m = sum(x == y for (s0, e0), (s1, e1) in zip(qa, da) for x, y in zip(a[s0:e0], b[s1:e1]))
    col = sum(e - s for s, e in qa); gaps = 0
    for k in range(1, len(qa)): gaps += (qa[k][0] - qa[k - 1][1]) + (da[k][0] - da[k - 1][1])
    return al.score, m / (col + gaps), (qa[-1][1] - qa[0][0]) / len(a), (da[-1][1] - da[0][0]) / len(b)


def trace_target(r):
    import pandas as pd
    p = os.path.join(B, "hits", f"{r['target']}.parquet")
    if os.path.exists(p): return r["target"], 0
    A = aligner(); G = {g["id"]: g["aa"] for g in calls(r["target"], r["table"])["genes"]}
    rows = []
    for cls, ds in r["donors"].items():
        for d in ds:
            z = np.load(os.path.join(B, "sw", f"{r['target']}__{d}.npz"))
            D = {x[0]: x for x in donor_proteins(d)}; bt = bits(z["score"])
            for i, qn in enumerate(z["q"]):
                if bt[i] < 50: rows.append((qn, cls, d, "", int(z["score"][i]), bt[i], bool(z["rbh"][i]), int(z["other"][i]), 0., 0., 0., "", "", 0)); continue
                x = D[str(z["d"][i])]; a, b = G[str(qn)], x[1]
                if a == b: s, idn, cq, cd = z["score"][i], 1., 1., 1.
                else: s, idn, cq, cd = ident(A, a, b)
                rows.append((qn, cls, d, x[0], int(z["score"][i]), bt[i], bool(z["rbh"][i]), int(z["other"][i]), idn, cq, cd, x[2], x[3], int(s)))
    df = pd.DataFrame(rows, columns=["gene", "cls", "donor", "donor_gene", "score", "bits", "rbh", "other", "ident", "cov_q", "cov_d", "pgfam", "func", "trace_score"])
    os.makedirs(os.path.dirname(p), exist_ok=True); df.to_parquet(p)
    return r["target"], int((df.trace_score[df.bits >= 50] != df.score[df.bits >= 50]).sum())


def todo(a):
    S = sample() or a.partial          # before sample.json exists: the targets that have passed so far
    if a.targets: S = [r for r in S if r["target"] in a.targets.split(",")]
    return S


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("stage", choices=("calls", "match", "trace")); ap.add_argument("--targets"); ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args(); a.partial = [r for r in json.load(open(os.path.join(B, "fetch_log.json"))) if "fail" not in r] if os.path.exists(os.path.join(B, "fetch_log.json")) else []
    if a.stage == "match": stage_match(a)
    else:
        from multiprocessing import Pool
        with Pool(a.workers) as P:
            if a.stage == "calls": print(sum(len(x["genes"]) for x in P.starmap(calls, [(r["target"], r["table"]) for r in todo(a)])))
            else:
                for t, bad in P.imap_unordered(trace_target, todo(a)): print(time.strftime("%H:%M:%S"), t, "score mismatches", bad, flush=True)
    print("STAGE DONE", a.stage, flush=True)
