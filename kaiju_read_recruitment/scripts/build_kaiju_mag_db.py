#!/usr/bin/env python3
"""Build a Kaiju custom database whose "taxa" are MAGs.

Kaiju reads the taxon id of a database protein as the text after the LAST '_' in its FASTA
header, and assigns a read to the LCA (in nodes.dmp) of all equally best-scoring proteins.
Here every MAG is a leaf (rank "species": the catalogue was dereplicated at 95% ANI, so each
MAG is its own species-level population) under its GTDB lineage:

    root(1) -> d__Bacteria -> p__ -> c__ -> o__ -> f__ -> g__ -> MAG

A missing rank name gets a placeholder node unique to that MAG, so two MAGs with no genus name
never share a genus node (no evidence that they do).

Writes into OUTDIR:
  nodes.dmp, names.dmp          synthetic taxonomy (always all MAGs, so truth lineages resolve
                                even for MAGs excluded from the protein set)
  proteins.faa                  >{protein_index}_{mag_taxid}, the 20 standard amino acids only;
                                a protein is split at any other character, pieces < 11 aa dropped
  protein_map.tsv               protein_index, MAG, source protein id
  taxa.tsv                      taxid, parent, rank, name, MAG (leaf only)
  build_info.json               inputs, exclusions, counts

usage: build_kaiju_mag_db.py --faa mags291.faa --taxonomy mag_taxonomy.json --outdir DIR
                             [--exclude MAG1,MAG2,...]
"""
import argparse, json, os, re

RANKS = ["superkingdom", "phylum", "class", "order", "family", "genus"]
PFX = {"superkingdom": "d__", "phylum": "p__", "class": "c__", "order": "o__",
       "family": "f__", "genus": "g__"}
NONSTD = re.compile(r"[^ACDEFGHIKLMNPQRSTVWY]+")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--faa", required=True)
    ap.add_argument("--taxonomy", required=True, help="JSON {MAG: {phylum, class, order, family, genus}}")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--exclude", default="", help="comma-separated MAGs whose proteins are left out")
    ap.add_argument("--min-piece", type=int, default=11)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    tax = json.load(open(a.taxonomy))
    exclude = set(x for x in a.exclude.split(",") if x)
    unknown = exclude - set(tax)
    if unknown:
        raise SystemExit(f"--exclude names not in taxonomy: {sorted(unknown)}")

    # ---- synthetic taxonomy ----
    nodes = {1: (1, "no rank", "root")}
    key2id = {}
    next_id = [2]

    def node(key, parent, rank, name):
        if key not in key2id:
            key2id[key] = next_id[0]
            nodes[next_id[0]] = (parent, rank, name)
            next_id[0] += 1
        return key2id[key]

    mag2taxid = {}
    for mag in sorted(tax):
        lin = dict(tax[mag])
        lin.setdefault("superkingdom", "Bacteria")
        parent, path = 1, []
        for r in RANKS:
            nm = (lin.get(r) or "").strip()
            if nm:
                label = PFX[r] + nm
                path.append(label)
                key = tuple(path)              # path-keyed: same name under different parents stays distinct
            else:
                label = f"{PFX[r]}unnamed[{mag}]"
                path.append(label)
                key = tuple(path)
            parent = node(key, parent, r, label)
        mag2taxid[mag] = node(("MAG", mag), parent, "species", mag)

    with open(os.path.join(a.outdir, "nodes.dmp"), "w") as fn, \
         open(os.path.join(a.outdir, "names.dmp"), "w") as fm, \
         open(os.path.join(a.outdir, "taxa.tsv"), "w") as ft:
        ft.write("taxid\tparent\trank\tname\tMAG\n")
        for tid in sorted(nodes):
            parent, rank, name = nodes[tid]
            fn.write(f"{tid}\t|\t{parent}\t|\t{rank}\t|\n")
            fm.write(f"{tid}\t|\t{name}\t|\t\t|\tscientific name\t|\n")
            ft.write(f"{tid}\t{parent}\t{rank}\t{name}\t{name if rank == 'species' else ''}\n")

    # ---- proteins ----
    n_in = n_out = n_split = n_excl = 0
    residues = 0
    seen_mags = set()
    idx = 0

    def emit(fo, fmap, mag, pid, seq):
        nonlocal idx, n_out, n_split, residues
        pieces = [p for p in NONSTD.split(seq.upper().rstrip("*")) if len(p) >= a.min_piece]
        if len(pieces) > 1:
            n_split += 1
        for p in pieces:
            idx += 1
            fo.write(f">{idx}_{mag2taxid[mag]}\n{p}\n")
            fmap.write(f"{idx}\t{mag}\t{pid}\n")
            n_out += 1
            residues += len(p)

    with open(a.faa) as fi, open(os.path.join(a.outdir, "proteins.faa"), "w") as fo, \
         open(os.path.join(a.outdir, "protein_map.tsv"), "w") as fmap:
        fmap.write("protein_index\tMAG\tprotein_id\n")
        pid, chunks = None, []

        def flush():
            nonlocal n_in, n_excl
            if pid is None:
                return
            n_in += 1
            mag = pid.split("::", 1)[0]
            if mag not in mag2taxid:
                raise SystemExit(f"protein {pid}: MAG {mag} not in taxonomy")
            seen_mags.add(mag)
            if mag in exclude:
                n_excl += 1
                return
            emit(fo, fmap, mag, pid, "".join(chunks))

        for line in fi:
            if line.startswith(">"):
                flush()
                pid, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
        flush()

    missing = sorted(set(tax) - seen_mags)
    info = {"faa": os.path.abspath(a.faa), "taxonomy": os.path.abspath(a.taxonomy),
            "excluded_mags": sorted(exclude), "proteins_in": n_in, "proteins_excluded": n_excl,
            "db_sequences": n_out, "proteins_split_at_nonstandard": n_split,
            "db_residues": residues, "mags_with_proteins": len(seen_mags),
            "mags_without_proteins": missing, "taxonomy_nodes": len(nodes)}
    json.dump(info, open(os.path.join(a.outdir, "build_info.json"), "w"), indent=1)
    print(json.dumps(info, indent=1))


if __name__ == "__main__":
    main()
