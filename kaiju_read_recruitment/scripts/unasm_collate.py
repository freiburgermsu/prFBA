#!/usr/bin/env python3
"""Unassembled reads: who are they, and what do nucleotide LCA and Kaiju do with them?

"Unassembled" = reads with no MAG hit under the 291-MAG nucleotide DB (mag_read_lca.py call U).
Per sample spec NAME:MAG_PREFIX:EXT_PREFIX:KAIJU_OUT this reports
  * read lengths, unassembled vs recovered (median, quartiles, % < 200 bp, % < 1 kb),
  * on the unassembled reads only: nt (+references) leaf / clade / U, Kaiju leaf / clade / U,
    and, where both call a leaf, whether it is the same MAG.

usage: unasm_collate.py --db DB --spec NAME:MAG:EXT:KAIJU [--spec ...] --out JSON
"""
import argparse, json, os, sys
from collections import Counter

import numpy as np

sys.path.insert(0, os.path.expanduser("~/Documents/prFBA"))
from mag_read_lca import Taxonomy  # noqa: E402


def nt(prefix):
    out = {}
    with open(prefix + ".reads.tsv") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            out[f[1]] = (f[0], int(f[2]), int(f[7]), f[13])   # C/U, taxid, read_len, reason
    return out


def kaiju(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) >= 3:
                out[f[1]] = (f[0], int(f[2]))
    return out


def lenstats(x):
    x = np.asarray(x)
    if not len(x):
        return {}
    q1, q2, q3 = np.percentile(x, [25, 50, 75])
    return dict(n=int(len(x)), median=int(q2), q1=int(q1), q3=int(q3), mean=int(x.mean()),
                pct_lt200=round(100 * float((x < 200).mean()), 1),
                pct_lt1000=round(100 * float((x < 1000).mean()), 1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True)
    ap.add_argument("--spec", action="append", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    tax = Taxonomy.from_dmp(a.db)

    def kind(c):
        if c[0] != "C" or c[1] not in tax.rank:
            return "U"
        return "leaf" if tax.rank[c[1]] == "species" else "clade"

    res = {}
    for spec in a.spec:
        name, mp, ep, kp = spec.split(":")
        M, E, K = nt(mp), nt(ep), kaiju(kp)
        unasm = [r for r, v in M.items() if v[0] == "U"]
        rec = [r for r, v in M.items() if v[0] == "C"]
        n = len(M)
        reasons = Counter(M[r][3] for r in unasm)
        ne, nk, both = Counter(), Counter(), Counter()
        for r in unasm:
            ke, kk = kind(E[r]) if r in E else "U", kind(K[r]) if r in K else "U"
            ne[ke] += 1
            nk[kk] += 1
            if ke == kk == "leaf":
                both["same" if E[r][1] == K[r][1] else "different"] += 1
            both[f"nt_{ke}|kaiju_{kk}"] += 1
        u = max(len(unasm), 1)
        res[name] = dict(
            reads=n, unassembled=len(unasm), pct_unassembled=round(100 * len(unasm) / max(n, 1), 2),
            unassembled_reasons=dict(reasons),
            length_unassembled=lenstats([M[r][2] for r in unasm]),
            length_recovered=lenstats([M[r][2] for r in rec]),
            on_unassembled=dict(
                nt_ext={k: round(100 * v / u, 2) for k, v in ne.items()},
                kaiju={k: round(100 * v / u, 2) for k, v in nk.items()},
                both_leaf_reads=both["same"] + both["different"],
                both_leaf_same_mag_pct=round(100 * both["same"] / max(both["same"] + both["different"], 1), 1),
                matrix={k: v for k, v in both.items() if "|" in k}),
            pct_of_all_reads=dict(nt_ext_leaf=round(100 * ne["leaf"] / max(n, 1), 2),
                                  kaiju_leaf=round(100 * nk["leaf"] / max(n, 1), 2),
                                  kaiju_classified=round(100 * (nk["leaf"] + nk["clade"]) / max(n, 1), 2)))
        r_ = res[name]
        print(name, json.dumps(dict(unasm=r_["pct_unassembled"], len_u=r_["length_unassembled"].get("median"),
                                    len_r=r_["length_recovered"].get("median"),
                                    lt1k_u=r_["length_unassembled"].get("pct_lt1000"),
                                    lt1k_r=r_["length_recovered"].get("pct_lt1000"),
                                    nt=r_["on_unassembled"]["nt_ext"], kj=r_["on_unassembled"]["kaiju"],
                                    same=r_["on_unassembled"]["both_leaf_same_mag_pct"])))
    json.dump(res, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
