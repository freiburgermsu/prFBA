#!/usr/bin/env python
"""parse_official.py: official tool outputs (include mode, run on TF) -> per-key prediction files.

Every output becomes OUT/<method>_<panel>_include.npz with
  keys            panel keys, in queries_<panel>.tsv order
  vocab           string table
  name [n, 7]     index into vocab per rank (Kingdom..Species), -1 = no name
  conf [n, 7]     the tool's own per-rank confidence in [0, 1]
Thresholds are applied by the scorer, not here.

  rdp_official     RDP Classifier 2.14 allrank (names are node ids t<id>; tools/rdp/nodes.tsv)
  sintax_official  vsearch 2.33.0 --sintax, cutoff 0 (names sanitized; tools/sintax/names.tsv)
  idtaxa           DECIPHER IdTaxa type=extended threshold 0 (confidence % / 100)
  kraken2          Kraken 2 LCA taxid -> prFBA lineage_for; conf 1 down to the deepest named rank
  emu              Emu read-assignment distributions (FullLength16S keys only): argmax taxid,
                   per-rank conf = summed probability of taxids sharing the call's name at that rank
  emu_per_read     the same from Emu's EM run on one-read samples (scripts/tf/emu_per_read.py)
  q2nb_official    QIIME 2 2026.10 classify-sklearn, confidence 0.7 (labels t<id> as for RDP): the output is
                   already cut at the deepest rank meeting 0.7, so conf = 1 down to that rank
  vsearch_consensus_official  QIIME 2 2026.10 classify-consensus-vsearch (--p-strand plus): conf = 1 down
                   to the consensus rank
Usage: parse_official.py --inputs inputs --tf TF_COPY (with out/ and tools/) --out OUT
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench_common as BC  # noqa: E402

sys.path.insert(0, "/home/freiburger/Documents/prFBA/region_validation_d100/scripts")

RDP_RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]


class Vocab:
    def __init__(self):
        self.ix = {}

    def __call__(self, s):
        if not s:
            return -1
        return self.ix.setdefault(s, len(self.ix))

    def array(self):
        out = [""] * len(self.ix)
        for s, i in self.ix.items():
            out[i] = s
        return np.array(out)


def lineage_names(tid):
    import _common as C
    lin = C.lineage_for(int(tid))
    return [lin.get(r) for r in BC.RANKS]


def parse_rdp(path, nodes_path):
    nodes = pd.read_csv(nodes_path, sep="\t", header=None, names=["t", "depth", "name"], dtype=str,
                        keep_default_na=False)
    tname = dict(zip(nodes.t, nodes.name))
    res = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            names, conf = [None] * 7, np.zeros(7, np.float32)
            for j in range(2, len(f) - 2, 3):
                n, rk, c = f[j], f[j + 1], f[j + 2]
                if rk in RDP_RANKS:
                    r = RDP_RANKS.index(rk)
                    names[r], conf[r] = tname[n], float(c)
            res[f[0]] = (names, conf)
    return res


def parse_sintax(path, names_path):
    nm = pd.read_csv(names_path, sep="\t", header=None, names=["c", "s", "n"], dtype=str, keep_default_na=False)
    back = {(c, s): n for c, s, n in zip(nm.c, nm.s, nm.n)}
    res = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            names, conf = [None] * 7, np.zeros(7, np.float32)
            try:
                if len(f) > 1 and f[1]:
                    for el in f[1].split(","):
                        code, rest = el[0], el[2:]
                        nmv, c = rest.rsplit("(", 1)
                        r = BC.CODES.index(code)
                        names[r], conf[r] = back.get((code, nmv), nmv), float(c.rstrip(")"))
            except ValueError:  # a truncated last line (file still being written)
                print("  sintax: skipped malformed line", f[0], flush=True)
                continue
            res[f[0]] = (names, conf)
    return res


def parse_q2(path, nodes_path):
    """QIIME 2 taxonomy.tsv (Feature ID, Taxon, Confidence); Taxon = t<id> path cut at the called rank."""
    nodes = pd.read_csv(nodes_path, sep="\t", header=None, names=["t", "depth", "name"], dtype=str,
                        keep_default_na=False)
    tname = dict(zip(nodes.t, nodes.name))
    tdepth = dict(zip(nodes.t, nodes.depth.astype(int)))
    d = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    res = {}
    for fid, tax in zip(d.iloc[:, 0], d.iloc[:, 1]):
        names, conf = [None] * 7, np.zeros(7, np.float32)
        if tax and tax != "Unassigned":
            for t in [x.strip() for x in tax.split(";") if x.strip()]:
                r = tdepth[t] - 1
                names[r], conf[r] = tname[t], 1.0
        res[fid] = (names, conf)
    return res


def parse_idtaxa(path):
    res = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            tax, cf = f[1].split(";"), [float(x) for x in f[2].split(";")]
            names, conf = [None] * 7, np.zeros(7, np.float32)
            # taxon[0] = Root; ranks follow in training order (7 levels); "unclassified_..." = IDTAXA no-call
            for r, (n, c) in enumerate(zip(tax[1:8], cf[1:8])):
                names[r], conf[r] = n, c / 100.0
            res[f[0]] = (names, conf)
    return res


def parse_kraken(path):
    res = {}
    cache = {}
    with open(path) as fh:
        for line in fh:
            f = line.split("\t")
            if f[0] != "C":
                res[f[1]] = ([None] * 7, np.zeros(7, np.float32))
                continue
            tid = int(f[2])
            if tid not in cache:
                cache[tid] = lineage_names(tid)
            names = cache[tid]
            deep = max([r for r, n in enumerate(names) if n] or [-1])
            res[f[1]] = (names, np.array([1.0 if r <= deep else 0.0 for r in range(7)], np.float32))
    return res


def parse_emu(path):
    d = pd.read_csv(path, sep="\t", index_col=0)
    tids = [int(float(c)) for c in d.columns]
    lin = [lineage_names(t) for t in tids]
    P = d.to_numpy(np.float64)
    res = {}
    for read, p in zip(d.index, P):
        if not np.isfinite(p).any() or np.nansum(p) <= 0:
            continue
        p = np.nan_to_num(p)
        j = int(np.argmax(p))
        names = lin[j]
        conf = np.zeros(7, np.float32)
        for r in range(7):
            if names[r]:
                conf[r] = sum(p[k] for k in range(len(tids)) if lin[k][r] == names[r])
        res[str(read)] = (names, conf)
    return res


def write(out, method, panel, keys, lookup, by):
    """lookup: dict id -> (names, conf); by: per-key id used to look up (seq md5 or key)."""
    V = Vocab()
    name = np.full((len(keys), 7), -1, np.int32)
    conf = np.zeros((len(keys), 7), np.float32)
    miss = 0
    for i, b in enumerate(by):
        v = lookup.get(b)
        if v is None:
            miss += 1
            continue
        name[i] = [V(n) for n in v[0]]
        conf[i] = v[1]
    np.savez_compressed(os.path.join(out, f"{method}_{panel}_include.npz"), keys=np.array(keys),
                        vocab=V.array(), name=name, conf=conf)
    print(f"{method} {panel}: {len(keys) - miss}/{len(keys)} keys with output; "
          f"named per rank {(name >= 0).sum(0).tolist()}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", required=True)
    ap.add_argument("--tf", required=True, help="copy of TF's ~/tf_runs/clfbench (out/, tools/)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--panels", default="original,kmeans,random")
    ap.add_argument("--methods", default="rdp_official,sintax_official,idtaxa,kraken2,emu,emu_per_read")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    o, t = os.path.join(a.tf, "out"), os.path.join(a.tf, "tools")
    panels = a.panels.split(",")
    Q = {p: BC.Queries(a.inputs, p) for p in panels}
    for m in a.methods.split(","):
        if m in ("emu", "emu_per_read"):
            for p in panels:
                f = os.path.join(o, f"{m}_{p}", f"fl_{p}_read-assignment-distributions.tsv")
                if not os.path.exists(f):
                    print("missing", f)
                    continue
                write(a.out, m, p, Q[p].key, parse_emu(f), Q[p].key)
            continue
        src = {"rdp_official": "rdp_official_unique.tsv", "sintax_official": "sintax_official_unique.tsv",
               "idtaxa": "idtaxa_official_unique.tsv", "kraken2": "kraken2_official_unique.tsv",
               "q2nb_official": "q2nb_official_unique.tsv",
               "vsearch_consensus_official": "vsearch_consensus_official_unique.tsv"}[m]
        f = os.path.join(o, src)
        if not os.path.exists(f):
            print("missing", f)
            continue
        if m == "rdp_official":
            lk = parse_rdp(f, os.path.join(t, "rdp", "nodes.tsv"))
        elif m == "sintax_official":
            lk = parse_sintax(f, os.path.join(t, "sintax", "names.tsv"))
        elif m == "idtaxa":
            lk = parse_idtaxa(f)
        elif m in ("q2nb_official", "vsearch_consensus_official"):
            lk = parse_q2(f, os.path.join(t, "rdp", "nodes.tsv"))
        else:
            lk = parse_kraken(f)
        for p in panels:
            write(a.out, m, p, Q[p].key, lk, Q[p].seq_md5)


if __name__ == "__main__":
    main()
