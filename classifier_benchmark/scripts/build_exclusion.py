#!/usr/bin/env python
"""build_exclusion.py: per-key exclusion sets E(key, tau) for the masked (exclude_tau) runs.

prFBA's self-exclusion (score_taxacc.exclude_self_selection / score_genecap.exclude_self_record)
drops, from the amplicon's 100-hit record, every hit with
    genome_id == source genome  OR  taxon_id == source taxon  OR  identity >= tau.
A classifier trained on the whole reference sees more than 100 references, so here the
same rule is applied to the whole reference:

    E(key, tau) = { refs in the key's prFBA record with prFBA identity >= tau }
                U { refs NOT in the record with vsearch identity (iddef 2) >= tau }
                U { refs whose representative genome == source genome }
                U { refs whose taxon_id == source taxon_id }

Refs in the record are judged by prFBA's own identity, so prFBA's masked record and E agree
on every in-record hit.  Refs outside the record come from the exclusion search
(excl/cand_R2048.tsv: vsearch --usearch_global --id 0.955 --iddef 2 --maxaccepts 0
--maxrejects 2048, which recovered 99.9% of prFBA's >= 0.987 hits in the pilot).
vsearch prints identity with one decimal, so a printed value equal to the threshold
(98.7 / 99.5) is ambiguous; those pairs are re-aligned by vsearch against a small database
and judged on the exact identity ids / (alnlen - terminal gaps).

Writes OUT/excl_<panel>.npz in query-key order:
  keys; per tau: indptr_<tau>, refs_<tau> (sorted int32 ref indices), and per-key stats
  n_excl_<tau>, n_rec_<tau> (record hits removed by prFBA's rule), n_vs_<tau> (out-of-record
  refs added from vsearch), n_gt_<tau> (added only by the genome/taxon rules),
  emptied_<tau> (prFBA's masked record is empty), miss_<tau> (record hits with prFBA
  identity >= tau that vsearch did not report at >= tau - 0.5 pt: search-recall canary).
Usage: build_exclusion.py --inputs inputs --cand excl/cand_R2048.tsv --out inputs
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
import subprocess
import sys
import tempfile
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench_common as BC  # noqa: E402

TAUS = ["0.987", "0.995"]
VSEARCH = os.path.expanduser("~/opt/vsearch-2.33.0/vsearch-2.33.0-linux-x86_64/bin/vsearch")


def log(*a):
    print(time.strftime("[%H:%M:%S]"), *a, flush=True)


def group_index(codes, n_groups):
    """codes (int, -1 = none) -> (order, starts) so members of g are order[starts[g]:starts[g+1]]."""
    ok = codes >= 0
    idx = np.nonzero(ok)[0]
    order = idx[np.argsort(codes[ok], kind="stable")]
    starts = np.zeros(n_groups + 1, np.int64)
    np.add.at(starts, codes[ok] + 1, 1)
    return order.astype(np.int32), np.cumsum(starts)


def read_candidates(path, uq_index, ref_index, min_pct, max_rows=0):
    """cand tsv (query md5, target md5, id %) -> arrays qi, ri, pid (id >= min_pct only)."""
    qs, rs, ps = [], [], []
    n = 0
    for ch in pd.read_csv(path, sep="\t", header=None, names=["q", "t", "id"],
                          dtype={"q": str, "t": str, "id": np.float32}, chunksize=10_000_000,
                          nrows=max_rows or None, engine="c"):
        n += len(ch)
        ch = ch[ch["id"] >= min_pct - 1e-4]
        qi = uq_index.get_indexer(ch["q"])
        ri = ref_index.get_indexer(ch["t"])
        assert (qi >= 0).all() and (ri >= 0).all(), "unknown md5 in candidate file"
        qs.append(qi.astype(np.int32))
        rs.append(ri.astype(np.int32))
        ps.append(ch["id"].to_numpy(np.float32))
        log(f"  read {n:,} rows, kept {sum(len(x) for x in qs):,}")
    return np.concatenate(qs), np.concatenate(rs), np.concatenate(ps), n


def exact_identity(pairs, uq_ids, uq_seqs, refs_fa_ids, ref_seqs, threads):
    """Re-align (query, ref) pairs with vsearch; return exact iddef-2 identity (fraction) per pair.

    Each query is aligned against a database of only its own boundary references (vsearch
    --maxaccepts 0 --maxrejects 0 aligns the query to every sequence in that small database), one
    single-threaded vsearch per query, `threads` at a time. A pair's global alignment does not depend
    on the other database sequences, so this gives the same identities as one search over all the
    references involved, at the cost of the pairs only.
    """
    if not pairs:
        return {}
    by_q = {}
    for q, r in pairs:
        by_q.setdefault(q, []).append(r)
    qlist = sorted(by_q)
    out = {}
    bad_total = [0]
    with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(__file__)) + "/../excl") as td:
        def one(q):
            rs = by_q[q]
            qf, rf, of = (os.path.join(td, f"{x}{q}") for x in ("q", "r", "o"))
            with open(qf, "w") as fh:
                fh.write(f">q\n{uq_seqs[q]}\n")
            with open(rf, "w") as fh:
                for r in rs:
                    fh.write(f">{r}\n{ref_seqs[r]}\n")
            subprocess.run([VSEARCH, "--usearch_global", qf, "--db", rf, "--id", "0.95", "--iddef", "2",
                            "--maxaccepts", "0", "--maxrejects", "0", "--strand", "plus", "--threads", "1",
                            "--userout", of, "--userfields", "query+target+id+ids+alnlen+qlo+qhi+tlo+thi+ql+tl",
                            "--quiet"], check=True)
            res = []
            with open(of) as fh:
                for line in fh:
                    f = line.rstrip("\n").split("\t")
                    pid, ids, alnlen, qlo, qhi, tlo, thi, ql, tl = (float(f[2]), *map(int, f[3:]))
                    exact = ids / (alnlen - ((qlo - 1) + (ql - qhi) + (tlo - 1) + (tl - thi)))
                    res.append((int(f[1]), exact, abs(round(exact * 1000) / 10 - pid) > 0.051))
            for x in (qf, rf, of):
                os.remove(x)
            return q, res

        with ThreadPoolExecutor(threads) as ex:
            for j, (q, res) in enumerate(ex.map(one, qlist), 1):
                want = set(by_q[q])
                for r, e, b in res:
                    if r in want:
                        out[(q, r)] = float(e)
                        bad_total[0] += b
                if j % 2000 == 0:
                    log(f"  re-aligned {j:,}/{len(qlist):,} queries, {len(out):,} pairs")
    log(f"  boundary re-alignment: {len(out):,} pairs, {bad_total[0]} disagree with printed id")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", required=True)
    ap.add_argument("--cand", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--panels", default="original,kmeans,random")
    ap.add_argument("--max-rows", type=int, default=0, help="read only the first N candidate rows (tests)")
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()
    t0 = time.time()
    refs = BC.Refs(a.inputs)
    ref_index = pd.Index(refs.md5)
    g_codes, g_uni = pd.factorize(pd.Series(refs.genome))
    g_order, g_starts = group_index(np.asarray(g_codes), len(g_uni))
    g_index = pd.Index(g_uni)
    t_codes, t_uni = pd.factorize(pd.Series(refs.taxon))
    t_codes = np.where(refs.taxon >= 0, t_codes, -1)
    t_order, t_starts = group_index(np.asarray(t_codes), len(t_uni))
    t_index = pd.Index(t_uni)
    uq_ids, uq_seqs = BC.read_fasta(os.path.join(a.inputs, "unique_queries.fasta"))
    uq_index = pd.Index(uq_ids)
    log(f"refs {refs.n:,}  genomes {len(g_uni):,}  taxa {len(t_uni):,}  unique queries {len(uq_ids):,}")

    qi, ri, pid, nrows = read_candidates(a.cand, uq_index, ref_index, min_pct=min(float(t) for t in TAUS) * 100 - 0.05,
                                         max_rows=a.max_rows)
    o = np.lexsort((ri, qi))
    qi, ri, pid = qi[o], ri[o], pid[o]
    qptr = np.searchsorted(qi, np.arange(len(uq_ids) + 1)).astype(np.int64)
    log(f"candidates >= 98.65%: {len(qi):,} pairs over {np.count_nonzero(np.diff(qptr)):,} queries")

    panels = a.panels.split(",")
    PQ = {p: BC.Queries(a.inputs, p) for p in panels}
    PH_ = {p: np.load(os.path.join(a.inputs, f"prfba_hits_{p}.npz")) for p in panels}
    HROW = {}  # query row -> row of the prFBA hit record (hit files are in their own key order)
    for p in panels:
        HROW[p] = pd.Index(PH_[p]["keys"]).get_indexer(PQ[p].key)
        assert (HROW[p] >= 0).all(), f"keys without a prFBA hit record ({p})"

    # pass 1: out-of-record vsearch pairs whose printed id sits on a threshold -> exact re-alignment
    boundary = set()
    for p in panels:
        Q, H = PQ[p], PH_[p]
        hrow = HROW[p]
        off, hr = H["offsets"], H["ref_idx"]
        for i, m in enumerate(Q.seq_md5):
            u = uq_index.get_loc(m)
            cr, cp_ = ri[qptr[u]: qptr[u + 1]], pid[qptr[u]: qptr[u + 1]]
            on = np.zeros(len(cr), bool)
            for tau in TAUS:
                on |= np.abs(cp_ - float(tau) * 100) < 0.051
            if on.any():
                rec = hr[off[hrow[i]]: off[hrow[i] + 1]]
                for r in cr[on & ~np.isin(cr, rec)]:
                    boundary.add((u, int(r)))
    log(f"boundary pairs (printed id == threshold, outside the record): {len(boundary):,}")
    exact = {}
    if boundary:
        ref_ids, ref_seqs = BC.read_fasta(os.path.join(a.inputs, "refs.fasta"))
        exact = exact_identity(sorted(boundary), uq_ids, uq_seqs, ref_ids, ref_seqs, a.threads)
        missing = len(boundary) - len(exact)
        log(f"  exact identity for {len(exact):,} pairs; {missing} not re-found (kept on printed id)")

    summary = {"cand_rows": nrows, "cand_pairs_ge_98.65": int(len(qi)), "boundary_pairs": len(boundary),
               "boundary_exact": len(exact)}
    for p in panels:
        Q, H = PQ[p], PH_[p]
        off, hr, hid = H["offsets"], H["ref_idx"], H["identity"]
        hrow = HROW[p]
        out = {"keys": np.array(Q.key)}
        for tau in TAUS:
            tf = float(tau)
            ptr = [0]
            parts = []
            st = {k: np.zeros(Q.n, np.int32) for k in ("n_excl", "n_rec", "n_vs", "n_gt", "miss")}
            emptied = np.zeros(Q.n, bool)
            for i in range(Q.n):
                u = uq_index.get_loc(Q.seq_md5[i])
                h0, h1 = off[hrow[i]], off[hrow[i] + 1]
                rec, rid = hr[h0:h1], hid[h0:h1]
                cr, cp_ = ri[qptr[u]: qptr[u + 1]], pid[qptr[u]: qptr[u + 1]]
                # genome / taxon rules over the whole reference
                gi = g_index.get_indexer([Q.src_genome[i]])[0]
                gt = [g_order[g_starts[gi]: g_starts[gi + 1]]] if gi >= 0 else []
                if Q.src_taxon[i] >= 0:
                    ti = t_index.get_indexer([Q.src_taxon[i]])[0]
                    if ti >= 0:
                        gt.append(t_order[t_starts[ti]: t_starts[ti + 1]])
                gt = np.unique(np.concatenate(gt)) if gt else np.zeros(0, np.int32)
                # record hits removed by prFBA's own rule (identity or genome/taxon)
                rec_id_ex = rec[rid >= tf]
                rec_gt = np.isin(rec, gt)
                emptied[i] = bool(((rid >= tf) | rec_gt).all())
                # out-of-record vsearch refs at >= tau
                outr = ~np.isin(cr, rec)
                keep = outr & (cp_ >= tf * 100 - 1e-4)
                for j in np.nonzero(outr & (np.abs(cp_ - tf * 100) < 0.051))[0]:
                    e = exact.get((u, int(cr[j])))
                    if e is not None:
                        keep[j] = e >= tf
                vs = cr[keep]
                E = np.unique(np.concatenate([rec_id_ex, vs, gt]).astype(np.int32))
                parts.append(E)
                ptr.append(ptr[-1] + len(E))
                st["n_excl"][i] = len(E)
                st["n_rec"][i] = int(((rid >= tf) | rec_gt).sum())
                st["n_vs"][i] = len(np.setdiff1d(vs, np.concatenate([rec_id_ex, gt])))
                st["n_gt"][i] = len(np.setdiff1d(gt, np.concatenate([rec_id_ex, vs])))
                seen = cr[cp_ >= tf * 100 - 0.5]
                st["miss"][i] = int((~np.isin(rec_id_ex, seen)).sum())
            out[f"indptr_{tau}"] = np.array(ptr, np.int64)
            out[f"refs_{tau}"] = np.concatenate(parts) if parts else np.zeros(0, np.int32)
            for k, v in st.items():
                out[f"{k}_{tau}"] = v
            out[f"emptied_{tau}"] = emptied
            n = st["n_excl"]
            summary[f"{p}|{tau}"] = {
                "keys": Q.n, "excl_total": int(n.sum()), "excl_median": float(np.median(n)),
                "excl_p99": float(np.percentile(n, 99)), "excl_max": int(n.max()),
                "keys_with_vsearch_extra": int((st["n_vs"] > 0).sum()),
                "vsearch_extra_refs": int(st["n_vs"].sum()),
                "record_emptied": int(emptied.sum()),
                "canary_missed_record_hits": int(st["miss"].sum()),
                "keys_with_canary_miss": int((st["miss"] > 0).sum()),
            }
            log(f"{p} tau={tau}: " + json.dumps(summary[f"{p}|{tau}"]))
        np.savez(os.path.join(a.out, f"excl_{p}.npz"), **out)
    with open(os.path.join(a.out, "excl_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)
    log(f"done in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
