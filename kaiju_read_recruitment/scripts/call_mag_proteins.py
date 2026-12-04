#!/usr/bin/env python3
"""Call protein-coding genes on every MAG in a directory with pyrodigal (single-genome mode,
trained per MAG; metagenomic mode for MAGs under 100 kb) and write one protein FASTA.

Header: >{MAG}::{contig}_{gene_index}   (gene_index is 1-based within the contig)
The MAG name is the FASTA file's basename without .fa, so it matches dereplicated_genomes/.

usage: call_mag_proteins.py --mag-dir DIR --out OUT.faa [--procs 4]
"""
import argparse, glob, os, sys
from multiprocessing import Pool

import pyrodigal


def read_fasta(path):
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def call_one(path):
    mag = os.path.basename(path)[:-3]
    contigs = list(read_fasta(path))
    total = sum(len(s) for _, s in contigs)
    meta = total < 100_000
    finder = pyrodigal.GeneFinder(meta=meta, closed=False)
    if not meta:
        finder.train(*(s.encode() for _, s in contigs))
    out = []
    for cname, seq in contigs:
        for i, gene in enumerate(finder.find_genes(seq.encode()), 1):
            prot = gene.translate(include_stop=False)
            out.append(f">{mag}::{cname}_{i}\n{prot}\n")
    return mag, total, len(out), "".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mag-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    paths = sorted(glob.glob(os.path.join(a.mag_dir, "*.fa")))
    n_mag = n_gene = 0
    tmp = a.out + ".tmp"
    with open(tmp, "w") as fo, Pool(a.procs) as pool:
        for mag, total, ng, text in pool.imap(call_one, paths):
            fo.write(text)
            n_mag += 1
            n_gene += ng
            print(f"{mag}\t{total}\t{ng}", file=sys.stderr)
    os.replace(tmp, a.out)
    print(f"wrote {a.out}: {n_mag} MAGs, {n_gene} proteins", file=sys.stderr)


if __name__ == "__main__":
    main()
