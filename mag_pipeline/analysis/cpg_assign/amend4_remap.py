"""RULE.md amendment 4, part 3: re-map step 8's -N-capped read pairs at -N 1000 and re-score them.

  map    write the capped pairs' mates (pool order, step-8 names r<j>/1|2) and minimap2 them against the step-8
         targets with step 8's read flags, -N 1000 instead of -N 50 (fragsearch.map_fragments, split index 4G).
  score  step 8's own tophits_from_pafs (ratio 0.9, <= 50 genomes, cap rule on) on the new PAF, against the step-8
         top-hit arrays; comparability check on each pair's best merged score.

Read-only on the run dir; writes only --out.
"""
import argparse
import collections
import gzip
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..")))
from mag_pipeline import cluster as K          # noqa: E402
from mag_pipeline import fragsearch as F       # noqa: E402

N_NEW = 1000
EXTRA = ("-c", "-N", str(N_NEW), "-p", "0.5", "--secondary=yes", "--frag=no")


def capped_pairs(work):
    z = np.load(os.path.join(work, "tophits.npz"), allow_pickle=True)
    nc = json.load(open(os.path.join(work, "pool.json")))["n_contigs"]
    rows = np.flatnonzero(z["capped"][nc:])
    return z, nc, rows                                     # rows = pair ordinals j


def cmd_map(a):
    os.makedirs(a.out, exist_ok=True)
    z, nc, js = capped_pairs(a.work)
    keep = set(int(j) for j in js)
    qfa = os.path.join(a.out, "capped_reads.fa")
    n = 0
    with gzip.open(os.path.join(a.work, "queries_reads.fa.gz"), "rt") as fh, open(qfa, "w") as out:
        name, take = None, False
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                take = int(name.split("/")[0][1:]) in keep
                n += take
            if take:
                out.write(line)
    targets = K.read_targets_list(os.path.join(a.work, "targets.tsv"))
    print(f"{len(keep):,} capped pairs, {n:,} mates written; {len(targets):,} targets", flush=True)
    res = F.map_fragments(qfa, targets, os.path.join(a.out, "capped_reads.N1000.paf.gz"), preset=K.READ_PRESET,
                          threads=a.threads, split_index="4G", extra=EXTRA, tmp_dir=os.path.join(a.out, ".mm2split"),
                          log_path=os.path.join(a.out, "capped_reads.N1000.paf.gz.log"))
    json.dump(res, open(os.path.join(a.out, "map.json"), "w"), indent=1, default=str)


def best_scores(paf, keep):
    """{pair j: best merged score} over the pairs in keep, step 8's arithmetic (genome_hits per mate, merge_mates)."""
    out, cur, acc = {}, None, []

    def close():
        if cur is not None and cur in keep:
            h = K.merge_mates(*acc)
            out[cur] = max((v[0] for v in h.values()), default=0.0)

    for q, _qlen, blocks in K.iter_paf_runs(paf):
        j = int(q.rpartition("/")[0][1:])
        if j != cur:
            close()
            cur, acc = j, []
        if j in keep:
            acc.append(K.genome_hits(blocks))
    close()
    return out


def top_sets(th, rows, vocab):
    ip, gx = th["indptr"], th["gidx"]
    return {int(r): set(vocab[gx[ip[r]:ip[r + 1]]].tolist()) for r in rows}


def cmd_score(a):
    z, nc, js = capped_pairs(a.work)
    n_pairs = len(z["status"]) - nc
    new_paf = os.path.join(a.out, "capped_reads.N1000.paf.gz")
    new = K.tophits_from_pafs(0, n_pairs, read_paf=new_paf, cap_read=N_NEW, cap_rule="module")
    keep = set(int(j) for j in js)
    old_best = best_scores(os.path.join(a.work, "reads.paf.gz"), keep)
    new_best = best_scores(new_paf, keep)
    same = sum(1 for j in keep if abs(old_best.get(j, 0.0) - new_best.get(j, 0.0)) < 1e-6)
    old_st, old_trunc = z["status"][nc + js], z["cap_trunc"][nc + js]
    new_st, new_cap, new_trunc, new_ntop = new["status"][js], new["capped"][js], new["cap_trunc"][js], new["n_top"][js]
    name = K.FRAGMENT_STATUS
    rep = dict(n_capped=len(js), n_pairs=int(n_pairs), best_score_equal=same,
               best_score_differs=len(keep) - same, cap=N_NEW)
    groups = {"cap_uninformative": old_trunc, "capped_kept": ~old_trunc & (old_st == K.TH_OK)}
    for g, m in groups.items():
        d = dict(n=int(m.sum()))
        d["new_status"] = {name[int(k)]: int(v) for k, v in zip(*np.unique(new_st[m], return_counts=True))}
        d["still_capped_at_1000"] = int(new_cap[m].sum())
        d["cap_truncated_at_1000"] = int(new_trunc[m].sum())
        ok = m & (new_st == K.TH_OK)
        d["informative_complete_list"] = int((ok & ~new_cap).sum())          # no mate at the new cap
        d["informative_still_capped_kept_by_rule"] = int((ok & new_cap).sum())  # cap rule's proxy kept it
        d["informative_n_top_quantiles"] = (np.percentile(new_ntop[ok], [10, 25, 50, 75, 90]).tolist()
                                            if ok.any() else None)
        big = m & (new_st == K.TH_UNINFORMATIVE) & ~new_trunc
        d["over_50_n_top_quantiles"] = (np.percentile(new_ntop[big], [10, 25, 50, 75, 90]).tolist()
                                        if big.any() else None)
        rep[g] = d
    kept = js[groups["capped_kept"]]
    ov = top_sets(z, nc + kept, z["vocab"])
    nv = top_sets(new, kept, new["vocab"])
    ch = collections.Counter()
    for j in kept:
        o, n_ = ov[nc + int(j)], nv[int(j)]
        if new["status"][j] != K.TH_OK:
            ch["now_uninformative"] += 1
        elif n_ == o:
            ch["same_set"] += 1
        else:
            ch["gains_genome" if n_ - o else "loses_genome_only"] += 1
            if n_ - o and o - n_:
                ch["gains_and_loses"] += 1
    rep["capped_kept"]["top_set_change"] = dict(ch)
    json.dump(rep, open(os.path.join(a.out, "score.json"), "w"), indent=1)
    print(json.dumps(rep, indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("map", "score"))
    ap.add_argument("--work", default=os.path.expanduser(
        "~/Documents/prFBA/mag_pipeline/runs/R2A_B_H2O.v2/clusters/work"))
    ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "amend4_remap"))
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()
    (cmd_map if a.cmd == "map" else cmd_score)(a)


if __name__ == "__main__":
    main()
