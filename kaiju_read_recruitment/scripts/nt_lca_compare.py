#!/usr/bin/env python3
"""Read-by-read comparison of two mag_read_lca.py classify runs over the same reads
(e.g. the 291-MAG DB vs the MAG + same-species-reference DB): where does leaf credit move?

usage: nt_lca_compare.py --db DB --a PREFIX_A --b PREFIX_B --out JSON
Categories per read, from run A's call to run B's call:
  same                    identical node
  U->leaf / clade->leaf   new leaf credit in B (gained)
  leaf->leaf(other MAG)   the read moves between MAGs (a reference pulls it across species)
  leaf->clade / leaf->U   leaf credit lost in B (a tie with another MAG's reference)
Also per MAG: leaf reads in A and B, and how many of B's came from A's other categories.
"""
import argparse, json, os, sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.expanduser("~/Documents/prFBA"))
from mag_read_lca import Taxonomy  # noqa: E402


def calls(prefix):
    out = {}
    with open(prefix + ".reads.tsv") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            out[f[1]] = (f[0], int(f[2]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True)
    ap.add_argument("--a", required=True)
    ap.add_argument("--b", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    tax = Taxonomy.from_dmp(a.db)
    A, B = calls(a.a), calls(a.b)
    n = len(A)

    def kind(c):
        if c[0] == "U":
            return "U"
        return "leaf" if tax.rank.get(c[1]) == "species" else "clade"

    trans, per_mag = Counter(), defaultdict(Counter)
    for r, ca in A.items():
        cb = B[r]
        ka, kb = kind(ca), kind(cb)
        if ca == cb:
            t = "same_" + ka
        elif ka == "leaf" and kb == "leaf":
            t = "leaf->leaf(other)"
        else:
            t = f"{ka}->{kb}"
        trans[t] += 1
        if ka == "leaf":
            per_mag[tax.name[ca[1]]]["A"] += 1
        if kb == "leaf":
            per_mag[tax.name[cb[1]]]["B"] += 1
            per_mag[tax.name[cb[1]]]["B_from_" + ("same" if ca == cb else ka if ka != "leaf" else "other_leaf")] += 1
    leaf_a = sum(v["A"] for v in per_mag.values())
    leaf_b = sum(v["B"] for v in per_mag.values())
    ratios = sorted(((m, v["A"], v["B"]) for m, v in per_mag.items() if v["A"] >= 50),
                    key=lambda x: x[2] / x[1])
    res = dict(reads=n, leaf_A=leaf_a, leaf_B=leaf_b,
               leaf_gain_points=round(100 * (leaf_b - leaf_a) / n, 3),
               transitions={k: dict(reads=v, pct=round(100 * v / n, 3)) for k, v in trans.most_common()},
               mags_down_most=[dict(mag=m, A=x, B=y, ratio=round(y / x, 3)) for m, x, y in ratios[:10]],
               mags_up_most=[dict(mag=m, A=x, B=y, ratio=round(y / x, 3)) for m, x, y in ratios[::-1][:10]],
               per_mag={m: dict(v) for m, v in sorted(per_mag.items())})
    json.dump(res, open(a.out, "w"), indent=1)
    print(json.dumps({k: res[k] for k in ("reads", "leaf_A", "leaf_B", "leaf_gain_points", "transitions",
                                          "mags_down_most", "mags_up_most")}, indent=1))


if __name__ == "__main__":
    main()
