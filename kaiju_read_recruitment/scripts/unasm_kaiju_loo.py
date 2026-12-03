#!/usr/bin/env python3
"""Score Kaiju leave-one-MAG-out runs like mag_read_lca.py calibrate does: for reads whose truth
MAG was removed from the DB, the share at another MAG's leaf (false credit), at a correct clade
node, at a wrong clade node, and unclassified. Kaiju's synthetic taxonomy equals the nucleotide
DB's (diff-identical), so the nucleotide DB supplies ranks and lineages.

usage: unasm_kaiju_loo.py --db NT_DB --split SPLIT.tsv --loo A:KAIJU_OUT:@mags.txt [...] --out JSON
"""
import argparse, csv, json, os, sys
from collections import Counter

sys.path.insert(0, os.path.expanduser("~/Documents/prFBA"))
from mag_read_lca import GenomeTable, Taxonomy, _id_list  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True)
    ap.add_argument("--split", required=True)
    ap.add_argument("--loo", action="append", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    tax, gt = Taxonomy.from_dmp(a.db), GenomeTable(a.db)
    leaf = {g: r["leaf_taxid"] for g, r in gt.rows.items()}
    truth = {r["read_id"]: r["best_mag"] for r in csv.DictReader(open(a.split), delimiter="\t")
             if r["status"] == "recovered"}
    res, pooled = {}, Counter()
    for spec in a.loo:
        tag, path, mags = spec.split(":", 2)
        ex = _id_list(mags)
        c = Counter()
        for line in open(path):
            f = line.split("\t")
            t = truth.get(f[1])
            if t not in ex:
                continue
            tl, node = leaf[t], int(f[2])
            if f[0] != "C" or node not in tax.rank:
                c["unclassified"] += 1
            elif node == tl:
                c["right_leaf"] += 1
            elif tax.rank[node] == "species":
                c["wrong_leaf"] += 1
            else:
                c["right_clade" if tax.is_ancestor_or_self(node, tl) else "wrong_clade"] += 1
        n = max(sum(c.values()), 1)
        res[tag] = {k: round(c[k] / n, 4) for k in ("wrong_leaf", "right_clade", "wrong_clade", "unclassified", "right_leaf")}
        res[tag]["n"] = sum(c.values())
        pooled.update(c)
    n = max(sum(pooled.values()), 1)
    res["pooled"] = {k: round(pooled[k] / n, 4) for k in ("wrong_leaf", "right_clade", "wrong_clade", "unclassified", "right_leaf")}
    res["pooled"]["n"] = sum(pooled.values())
    json.dump(res, open(a.out, "w"), indent=1)
    print(json.dumps(res))


if __name__ == "__main__":
    main()
