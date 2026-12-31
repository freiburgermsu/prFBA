#!/usr/bin/env python
"""GTDB genus and family of BV-BRC genomes, for the panel's masks (PANEL10K_DESIGN.md, "Masks by GTDB names as well").

GTDB r232's taxonomy files list every genome of the release under its assembly accession (RS_GCF_... or GB_GCA_...); BV-BRC's
genome table gives each genome's assembly accession. A genome is matched by the accession itself, else by the assembly number
(GCA and GCF copies and versions of one assembly); no number carries two lineages in r232.
  python p10k_gtdb_names.py TABLE.tsv OUT.json      -> {genome id: [genus, family, "accession" | "assembly number"]}"""
import csv
import gzip
import json
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TAX = os.path.join(REPO, "reference_maps", "raw", "clearinghouse_r232_twins", "gtdb232dir_r232_{}_taxonomy.tsv.gz")


def number(acc):
    return acc.split("_")[1].split(".")[0]


def main():
    table, out = sys.argv[1:3]
    full, by_number = {}, {}
    for f in ("bac120", "ar53"):
        with gzip.open(TAX.format(f), "rt") as fh:
            for line in fh:
                acc, lin = line.rstrip("\n").split("\t")
                d = dict(x.split("__", 1) for x in lin.split(";"))
                assert d["g"] and d["f"], line
                acc = acc[3:]
                full[acc] = (d["g"], d["f"])
                assert by_number.setdefault(number(acc), full[acc]) == full[acc], (acc, "one assembly, two lineages")
    names, n = {}, 0
    with open(table) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            n += 1
            a = r["assembly_accession"]
            if not a or "_" not in a:
                continue
            hit = full.get(a)
            how = "accession" if hit else "assembly number"
            hit = hit or by_number.get(number(a))
            if hit:
                names[r["genome_id"]] = [*hit, how]
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out + ".tmp", "w") as fh:
        json.dump(names, fh)
    os.replace(out + ".tmp", out)
    print(len(full), "GTDB genomes;", len(names), "of", n, "BV-BRC genomes named;", sum(v[2] == "accession" for v in names.values()), "by accession")


if __name__ == "__main__":
    main()
