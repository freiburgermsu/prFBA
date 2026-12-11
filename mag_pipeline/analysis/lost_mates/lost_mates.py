"""Lost mates in the step-8 read map: classify why the 10^4-genome map misses a mate's alignment to a step-1
reference that the small MAG-target map reports, and whether restoring it changes step 8's top hits.
Question, classification and criterion: README.md (declared before output). Read-only on every input.

    python analysis/lost_mates/lost_mates.py extract   # filter both PAFs to the affected pairs' mates
    python analysis/lost_mates/lost_mates.py classify  # -> results/lost_mates.json
"""
from __future__ import annotations

import collections
import gzip
import json
import os
import subprocess
import sys

import numpy as np

sys.path.insert(0, "/home/freiburger/Documents/prFBA")
from mag_pipeline import cluster as CL  # noqa: E402

RUN = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_all/SF2_A_H2O.combined_031"
WORK = os.path.join(RUN, "clusters/work")
TFX = "/mnt/hot/prfba_taxfold_runs/_cpg_prod/SF2_A_H2O"
OUT = "/mnt/hot/lost_mates/SF2_A_H2O"
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
P_RATIO, N_CAP = 0.5, 1000


def affected():
    """(pair ordinal j, reference gid, m_big, m_small) for read pairs with equal-key rows in both sources and a higher
    small-map matched-base count; plus the C0 totals, recomputed as cpg_assign does."""
    z = np.load(os.path.join(TFX, "hits.npz"))
    vocab = z["vocab"].astype(str)
    refs = json.load(open(os.path.join(TFX, "mag_targets.json")))["refs"]
    nc = json.load(open(os.path.join(WORK, "pool.json")))["n_contigs"]
    f, g, m, s = z["f"], z["g"], z["m"], z["s"]
    ng = len(vocab)
    r = np.isin(vocab[g], refs)
    k8, kn = r & (s == 0), r & (s == 1)
    a = dict(zip((f[k8] * ng + g[k8]).tolist(), m[k8].tolist()))
    b = dict(zip((f[kn] * ng + g[kn]).tolist(), m[kn].tolist()))
    both = set(a) & set(b)
    eq = sum(1 for k in both if a[k] == b[k])
    rows = []
    for k in both:
        if b[k] > a[k]:
            fi, gi = divmod(k, ng)
            if fi >= nc:
                rows.append((fi - nc, vocab[gi], a[k], b[k]))
    c0 = dict(pairs_both=len(both), equal=eq, share_equal=eq / max(len(both), 1),
              small_higher=sum(1 for k in both if b[k] > a[k]),
              small_higher_read_pairs=len(rows), nc=nc)
    return sorted(rows), c0


def cmd_extract():
    os.makedirs(OUT, exist_ok=True)
    rows, c0 = affected()
    names = os.path.join(OUT, "queries.txt")
    with open(names, "w") as fh:
        for j in sorted({r[0] for r in rows}):
            fh.write(f"r{j}/1\nr{j}/2\n")
    json.dump(dict(c0=c0, rows=[list(map(lambda x: x if not isinstance(x, np.generic) else x.item(), r))
                               for r in rows]), open(os.path.join(OUT, "affected.json"), "w"))
    print(c0, flush=True)
    for src, dst in ((os.path.join(WORK, "reads.paf.gz"), "big.paf"),
                     (os.path.join(TFX, "mags_reads.paf.gz"), "small.paf")):
        cmd = (f"zcat {src} | awk -F'\\t' 'NR==FNR {{q[$1]=1; next}} ($1 in q)' {names} - "
               f"> {os.path.join(OUT, dst)}")
        subprocess.run(["bash", "-c", "set -o pipefail; " + cmd], check=True)
        print(dst, "done", flush=True)


def load_runs(path):
    out = {}
    for q, qlen, blocks in CL.iter_paf_runs(path):
        out.setdefault(q, []).extend(blocks)
    return out


def cmd_classify():
    os.makedirs(RES, exist_ok=True)
    aff = json.load(open(os.path.join(OUT, "affected.json")))
    rows, c0 = aff["rows"], aff["c0"]
    big, small = load_runs(os.path.join(OUT, "big.paf")), load_runs(os.path.join(OUT, "small.paf"))
    th_status = np.load(os.path.join(WORK, "tophits.npz"))["status"]   # once: an NpzFile reads on every access
    nc = c0["nc"]
    cls = collections.Counter()
    per_pair = collections.Counter()
    decision = collections.Counter()
    sanity = collections.Counter()
    ex = collections.defaultdict(list)
    s1_ratio = []
    as_ratio_lost = []
    for j, R, m8, mn in rows:
        mates = (f"r{j}/1", f"r{j}/2")
        lost_here = []
        for q in mates:
            sb = [b for b in small.get(q, []) if b.genome == R]
            bb = big.get(q, [])
            if not sb or any(b.genome == R for b in bb):
                continue
            n_sec = sum(1 for b in bb if b.tp == "S")
            best_s1 = max((b.s1 for b in bb), default=0)
            r_s1 = max(b.s1 for b in sb)
            if not bb:
                c = "unmapped"
            elif n_sec >= N_CAP:
                c = "capped"
            elif r_s1 < P_RATIO * best_s1:
                c = "p_ratio"
            else:
                c = "other"
            if bb:
                s1_ratio.append(r_s1 / best_s1 if best_s1 else float("nan"))
                best_as = max(b.AS for b in bb)
                as_ratio_lost.append(max(b.AS for b in sb) / best_as if best_as else float("nan"))
            cls[c] += 1
            lost_here.append((q, c))
            if len(ex[c]) < 5:
                ex[c].append(dict(query=q, ref=R, n_big_rows=len(bb), n_sec=n_sec, best_s1_big=best_s1,
                                  r_s1_small=r_s1, r_AS_small=max(b.AS for b in sb),
                                  best_AS_big=max((b.AS for b in bb), default=0),
                                  best_big=sorted({b.genome for b in bb if b.tp == "P"})[:3]))
        if not lost_here:
            per_pair["partial"] += 1
            continue
        per_pair["lost_" + str(len(lost_here))] += 1
        # decision: as mapped (recomputed) vs with the lost mates' R hits restored
        acc = [(CL.genome_hits(big.get(q, [])), big.get(q, [])) for q in mates]
        hits = [h for h, _ in acc]
        capped = any(sum(1 for b in bl if b.tp == "S") >= N_CAP for _, bl in acc)
        qi = [CL._query_info(bl, h, N_CAP) for h, bl in acc]
        d0 = decide(hits, capped, qi)
        row = nc + j
        sanity["status_match" if d0[0] == int(th_status[row]) else "status_mismatch"] += 1
        rest = []
        for (h, bl), q in zip(acc, mates):
            h = dict(h)
            if any(q == x for x, _ in lost_here):
                h.update({k: v for k, v in CL.genome_hits([b for b in small[q] if b.genome == R]).items()})
            rest.append(h)
        qi1 = [(h, c_, lo) for h, (_, c_, lo) in zip(rest, qi)]
        d1 = decide(rest, capped, qi1)
        if d0 == d1:
            decision["unchanged"] += 1
        else:
            kind = ("status " + CL.FRAGMENT_STATUS[d0[0]] + "->" + CL.FRAGMENT_STATUS[d1[0]]
                    if d0[0] != d1[0] else ("R joins set" if R in d1[1] and R not in d0[1] else
                                            "R replaces/other set change"))
            decision["changed"] += 1
            decision["changed: " + kind] += 1
            if len(ex["decision:" + kind]) < 5:
                ex["decision:" + kind].append(dict(pair=j, ref=R, before=[d0[0], sorted(d0[1])[:8]],
                                                   after=[d1[0], sorted(d1[1])[:8]]))
    n_aff = sum(v for k, v in per_pair.items() if k.startswith("lost_"))
    informative = int((th_status[nc:] == CL.TH_OK).sum())
    ch = decision["changed"]
    q = lambda xs: [float(np.nanquantile(xs, p)) for p in (0.05, 0.25, 0.5, 0.75, 0.95)] if xs else None
    out = dict(c0=c0, lost_mates_by_class=dict(cls), pairs=dict(per_pair), decisions=dict(decision),
               sanity_vs_tophits_npz=dict(sanity),
               s1_ratio_small_R_over_big_best_quantiles=q(s1_ratio),
               AS_ratio_small_R_over_big_best_quantiles=q(as_ratio_lost),
               informative_pairs=informative,
               changed_share_of_affected=ch / max(n_aff, 1),
               changed_share_of_informative=ch / max(informative, 1),
               benign=bool(ch <= 0.005 * n_aff or ch <= 0.001 * informative),
               examples=ex)
    json.dump(out, open(os.path.join(RES, "lost_mates.json"), "w"), indent=1, default=str)
    print(json.dumps({k: v for k, v in out.items() if k != "examples"}, indent=1, default=str))


def decide(hits, capped, qi):
    b = CL._TopHitBuilder(1, CL.TOPHIT_RATIO, CL.MAX_TOPHITS, cap_rule=CL.CAP_RULE)
    b.add(0, CL.merge_mates(*hits), capped, qi)
    a = b.arrays()
    return int(a["status"][0]), frozenset(np.asarray(b.vocab)[a["gidx"]].tolist())


if __name__ == "__main__":
    {"extract": cmd_extract, "classify": cmd_classify}[sys.argv[1]]()
