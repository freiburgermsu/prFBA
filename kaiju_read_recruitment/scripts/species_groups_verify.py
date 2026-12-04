#!/usr/bin/env python
"""Check that each grouped DB (db_*G*) holds exactly the contigs and taxonomy of its ungrouped twin, so the
saved PAFs can be rescored against it. Prints one JSON line per pair; exits 1 on any mismatch.
  usage: species_groups_verify.py W   (W = work/nt_lca)"""
import csv, hashlib, json, os, sys

W = sys.argv[1]
PAIRS = [("db_mag", "db_magG"), ("db_mag_looA", "db_magG_looA"), ("db_mag_looB", "db_magG_looB"),
         ("db_ext", "db_extG"), ("db_ext_looA", "db_extG_looA"), ("db_ext_looB", "db_extG_looB")]
COLS = ("kind", "included", "n_contigs", "length", "path")


def rows(d):
    with open(os.path.join(W, d, "genomes.tsv")) as fh:
        return {r["genome"]: r for r in csv.DictReader(fh, delimiter="\t")}


def md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def headers(path, keep=None):
    out = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                h = line[1:].split()[0]
                if keep is None or h.split("::", 1)[0] in keep:
                    out.append(h)
    return out


bad = 0
full_headers = {}
for old, new in PAIRS:
    ro, rn = rows(old), rows(new)
    res = dict(old=old, new=new, genomes=len(rn), same_genome_set=set(ro) == set(rn))
    res["genomes_tsv_mismatch"] = sorted(g for g in ro if g in rn and any(ro[g][c] != rn[g][c] for c in COLS))
    res["included"] = sum(r["included"] == "1" for r in rn.values())
    for f in ("nodes.dmp", "names.dmp"):
        res[f + "_identical"] = md5(os.path.join(W, old, f)) == md5(os.path.join(W, new, f))
    res["nodes_md5"] = md5(os.path.join(W, new, "nodes.dmp"))
    bo, bn = (json.load(open(os.path.join(W, d, "build_info.json"))) for d in (old, new))
    res["db_contigs"] = (bo["db_contigs"], bn["db_contigs"])
    res["db_bases"] = (bo["db_bases"], bn["db_bases"])
    res["excluded_same"] = bo["excluded"] == bn["excluded"]
    res["argv"] = bn["argv"]
    res["mags_grouped"] = bn.get("mags_grouped")
    # contig headers: the new db.fna against the old full db.fna (restricted to the included genomes for leave-outs)
    fna_new = os.path.join(W, new, "db.fna")
    full_old = os.path.join(W, old.split("_loo")[0], "db.fna")
    if os.path.exists(fna_new) and os.path.exists(full_old):
        inc = {g for g, r in rn.items() if r["included"] == "1"}
        if full_old not in full_headers:
            full_headers[full_old] = headers(full_old)
        ho = [h for h in full_headers[full_old] if h.split("::", 1)[0] in inc]
        hn = headers(fna_new)
        res["contig_headers"] = len(hn)
        res["contig_headers_equal"] = ho == hn
    else:
        res["contig_headers_equal"] = None
    ok = (res["same_genome_set"] and not res["genomes_tsv_mismatch"] and res["nodes.dmp_identical"]
          and res["names.dmp_identical"] and res["db_contigs"][0] == res["db_contigs"][1]
          and res["db_bases"][0] == res["db_bases"][1] and res["excluded_same"]
          and res["contig_headers_equal"] is not False)
    res["ok"] = ok
    bad += not ok
    print(json.dumps(res))
sys.exit(1 if bad else 0)
