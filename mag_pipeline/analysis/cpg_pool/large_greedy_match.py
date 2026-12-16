"""Greedy genomes with more than 1,000 read pairs against the QC-passing genomes (Andrew 2026-12-15, decision 3):
does any match a QC-passing MAG (or pooled greedy genome) closely enough to justify aggregating? Read-only.

Taxonomy on each side:
- greedy genome: its top reference's GTDB species/genus/family from cache/refdb/lineages.tsv (the fold's own
  names), cut to the genome's tier (a genus-tier genome is another species of the genus, so no species name);
- QC-passing MAG: every lineage known for it, and a match on any counts: its step-1 references' GTDB names cut to
  its tier (the fold's own MAG lineage), its GTDB-Tk r232 label (~/gtdbtk_kbase/salterns_reassembly_2026; exact
  bin name, else the parent bin without "_sub"), and the novel-MAG DB's GTDB-Tk r232 label (runs/novel_mag_db/gtdbtk,
  genome nmag_<first 16 hex of the final bin's sha256>). KEEP = final/refine_summary.tsv keep_final (CheckM2 >= 50 / < 10,
  GUNC pass).
- pooled greedy genome: as a greedy genome.
Names are compared with GTDB's alphabetic suffixes removed ("Halomonas_A" = "Halomonas"), so renames between the
lineages.tsv and r232 releases count as matches only when the base name is kept.

Finest shared rank is reported (species, genus, family, or none at family), within the genome's own sample and in
any of the 39 samples, by genomes and by read pairs. Nothing is merged: QC-passing MAGs stay unique (Andrew,
2026-12-15: "as a first pass, keep all QC-passing MAGs unique and then later I can decide if I want to merge
similar organisms").

  python -m mag_pipeline.analysis.cpg_pool.large_greedy_match [--min-pairs 1000]
"""
import argparse
import csv
import glob
import json
import os
import re
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
PROD = "/mnt/hot/prfba_taxfold_runs/_cpg_prod"
POOL = "/mnt/hot/prfba_taxfold_runs/_cpg_pool"
RUNS = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_all"
LIN = "/home/freiburger/Documents/prFBA/mag_pipeline/cache/refdb/lineages.tsv"
GTDBTK = "/home/freiburger/gtdbtk_kbase/salterns_reassembly_2026/gtdbtk_out"
NOVEL_GTDBTK = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/novel_mag_db/gtdbtk"   # nmag_<sha256[:16] of the final bin>
RANKS = ("species", "genus", "family")
TIER_RANKS = {"species": ("species", "genus", "family"), "genus": ("genus", "family"), "family": ("family",)}


def base(name):
    """GTDB name without rank prefix or alphabetic suffixes: 'g__Halomonas_A' -> 'Halomonas'."""
    if not name:
        return None
    name = re.sub(r"^[a-z]__", "", name.strip())
    if not name:
        return None
    if " " in name:            # species: genus part and epithet both lose suffixes
        g, e = name.split(" ", 1)
        return f"{re.sub(r'_[A-Z]+$', '', g)} {re.sub(r'_[A-Z]+$', '', e)}"
    return re.sub(r"_[A-Z]+$", "", name)


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def label_of(classification):
    ranks = dict(x.split("__", 1) for x in classification.split(";") if "__" in x)
    return {"species": base(ranks.get("s")), "genus": base(ranks.get("g")), "family": base(ranks.get("f")),
            "phylum": ranks.get("p") or None, "domain": ranks.get("d") or None}


def novel_labels():
    out = {}
    for f in glob.glob(os.path.join(NOVEL_GTDBTK, "gtdbtk.*.summary.tsv")):
        for r in read_tsv(f):
            out[r["user_genome"]] = label_of(r["classification"])
    return out


def sha16(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()[:16]


def gtdbtk_labels():
    out = {}
    for f in glob.glob(os.path.join(GTDBTK, "gtdbtk.*.summary.tsv")):
        for r in read_tsv(f):
            ranks = dict(x.split("__", 1) for x in r["classification"].split(";") if "__" in x)
            bin_, sample = r["user_genome"].rsplit("__", 1)
            bin_ = re.sub(r"\.fasta$", "", bin_)
            out[(sample, bin_)] = {"species": base(ranks.get("s")), "genus": base(ranks.get("g")),
                                   "family": base(ranks.get("f")), "phylum": ranks.get("p") or None,
                                   "domain": ranks.get("d") or None}
    return out


def qc_passing_mags(labels, lin, novel):
    """KEEP MAGs of all 39 runs; each carries every lineage known for it: its step-1 references' GTDB names cut to
    its tier (the fold's own MAG lineage), and its GTDB-Tk r232 label (exact bin name, else without "_sub")."""
    mags = []
    for d in sorted(glob.glob(os.path.join(RUNS, "*.combined_031"))):
        s = os.path.basename(d).replace(".combined_031", "")
        rs = os.path.join(d, "final", "refine_summary.tsv")
        if not os.path.isfile(rs):
            continue
        sel = json.load(open(os.path.join(d, "final", "selection.json")))
        for r in read_tsv(rs):
            if r.get("keep_final") not in ("1", "True"):
                continue
            m = r["mag"]
            b = m.split("__", 1)[1]
            lins, src = [], []
            v = sel.get(m) or {}
            caps = TIER_RANKS.get(v.get("tier"), ())
            for d_ in v.get("decisions", []):
                if d_.get("disposition") != "selected":
                    continue
                L = lin.get(d_["genome_id"]) or {}
                one = {"species": base(L.get("gtdb_Species")), "genus": base(L.get("gtdb_Genus")),
                       "family": base(L.get("gtdb_Family"))}
                one = {k: (x if k in caps else None) for k, x in one.items()}
                if any(one.values()):
                    lins.append(one)
                    src.append("refs")
            lab = labels.get((s, b)) or labels.get((s, re.sub(r"_sub$", "", b)))
            if lab:
                lins.append(lab)
                src.append("gtdbtk")
            fa = os.path.join(d, "final", "bins", f"{m}.fa")
            nl = novel.get(f"nmag_{sha16(fa)}") if os.path.isfile(fa) else None
            if nl:
                lins.append(nl)
                src.append("novel_gtdbtk")
            mags.append({"name": m, "sample": s, "kind": "mag", "hq": r.get("hq_final") in ("1", "True"),
                         "lins": lins, "src": sorted(set(src))})
    return mags


def finest(lin, others):
    """(rank, [names]) of the finest rank lin shares with any of others (each {'lins': [{...}], 'name': ...})."""
    for rk in RANKS:
        v = lin.get(rk)
        if not v:
            continue
        hit = [o["name"] for o in others if any(L.get(rk) == v for L in o["lins"])]
        if hit:
            return rk, hit
    return "none", []


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-pairs", type=int, default=1000, help="strictly more than this many read pairs")
    ap.add_argument("--out", default=os.path.join(HERE, "production"))
    a = ap.parse_args()
    summ = json.load(open(os.path.join(a.out, "summary.json")))
    samples = summ["_meta"]["samples"]
    lin = {r["gid"]: r for r in read_tsv(LIN)}
    labels = gtdbtk_labels()
    qc = qc_passing_mags(labels, lin, novel_labels())
    rows = read_tsv(os.path.join(a.out, "greedy_qc.tsv"))
    pooled = []
    big = [r for r in rows if int(r["n_read_pairs"]) > a.min_pairs]
    fold_rows, gmap = {}, {}
    for s in samples:
        for r in read_tsv(os.path.join(PROD, s, "build", "amend1_G1m_all", "fold_genus.tsv")):
            fold_rows[(s, r["genome"])] = r
        for r in read_tsv(os.path.join(POOL, s, "shadow", "clusters", "greedy_map.tsv")):
            gmap[r["genome_key"]] = r["greedy_genome"]

    def greedy_lin(s, key):
        fr = fold_rows.get((s, gmap.get(key)))
        if not fr:
            return None, None
        L = lin.get(fr["top"]) or {}
        tier = fr["tier"]
        out = {"species": base(L.get("gtdb_Species")) if tier == "species" else None,
               "genus": base(L.get("gtdb_Genus")), "family": base(L.get("gtdb_Family")),
               "phylum_ncbi": L.get("Phylum") or None, "kingdom_ncbi": L.get("Kingdom") or None}
        return out, fr

    for r in rows:
        if r["outcome"].startswith("POOLED"):
            L, _ = greedy_lin(r["sample"], r["genome_key"])
            pooled.append({"name": r["genome_key"], "sample": r["sample"], "kind": "pooled_greedy", "lins": [L or {}]})
    targets = qc + pooled
    by_sample = defaultdict(list)
    for t in targets:
        by_sample[t["sample"]].append(t)
    out_rows = []
    for r in big:
        s = r["sample"]
        L, fr = greedy_lin(s, r["genome_key"])
        L = L or {}
        same = [t for t in by_sample[s] if t["name"] != r["genome_key"]]
        rk_s, hit_s = finest(L, same)
        rk_a, hit_a = finest(L, [t for t in targets if t["name"] != r["genome_key"]])
        out_rows.append({
            "sample": s, "genome_key": r["genome_key"], "n_read_pairs": int(r["n_read_pairs"]),
            "n_contigs": int(r["n_contigs"]), "tier": (fr or {}).get("tier"), "top": (fr or {}).get("top"),
            "identity": (fr or {}).get("identity"), "gtdb_species": L.get("species"), "gtdb_genus": L.get("genus"),
            "gtdb_family": L.get("family"), "kingdom_ncbi": L.get("kingdom_ncbi"),
            "fold_outcome": (fr or {}).get("outcome"), "fold_targets": (fr or {}).get("fold_targets"),
            "qc_outcome": r["outcome"], "completeness": r["completeness"], "contamination": r["contamination"],
            "match_same_sample": rk_s, "match_same_sample_n": len(hit_s),
            "match_same_sample_examples": ";".join(hit_s[:5]),
            "match_any_sample": rk_a, "match_any_sample_n": len(hit_a),
            "match_any_sample_samples": len({h.split("__", 1)[0] for h in hit_a}),
            "match_any_sample_examples": ";".join(hit_a[:5]),
        })
    tot = sum(x["n_read_pairs"] for x in out_rows)

    def tab(col, filt=lambda x: True):
        # "none" is split by whether the genome's top reference has a GTDB family at all: without one,
        # no match is possible (unlabelled), which is not the same as a labelled genome sharing no family
        c, p = Counter(), Counter()
        for x in out_rows:
            if filt(x):
                keys = [x[col]]
                if x[col] == "none":
                    keys.append("none_labelled" if x["gtdb_family"] else "none_no_gtdb_family")
                for k in keys:
                    c[k] += 1
                    p[k] += x["n_read_pairs"]
        return {k: {"genomes": c[k], "read_pairs": p[k], "pair_share": round(p[k] / tot, 4)} for k in
                ("species", "genus", "family", "none", "none_labelled", "none_no_gtdb_family")}

    res = {
        "_meta": {"script": "mag_pipeline/analysis/cpg_pool/large_greedy_match.py", "min_pairs_exclusive": a.min_pairs,
                  "samples": samples, "qc_passing_mags_39": len(qc),
                  "qc_passing_mags_lineage_sources": dict(Counter("+".join(m["src"]) or "none" for m in qc)), "pooled_greedy": len(pooled)},
        "large_genomes": len(out_rows), "large_read_pairs": tot,
        "large_share_of_greedy_pairs": round(tot / summ["totals"]["read_pairs_in_genomes"], 4),
        "distinct_tops": len({x["top"] for x in out_rows}),
        "tier": dict(Counter(x["tier"] for x in out_rows)),
        "fold_outcome": dict(Counter(x["fold_outcome"] for x in out_rows)),
        "qc_outcome": dict(Counter(x["qc_outcome"] for x in out_rows)),
        "no_gtdb_genus": sum(1 for x in out_rows if not x["gtdb_genus"]),
        "archaea_ncbi": sum(1 for x in out_rows if (x["kingdom_ncbi"] or "").startswith("Methanobacteriati")),
        "match_same_sample": tab("match_same_sample"),
        "match_any_sample": tab("match_any_sample"),
        "match_any_sample_not_folded": tab("match_any_sample", lambda x: x["fold_outcome"] != "fold"),
        "species_matches_any_sample": sorted(
            ({k: x[k] for k in ("sample", "genome_key", "n_read_pairs", "gtdb_species", "fold_outcome",
                                "match_same_sample", "match_any_sample_n", "match_any_sample_samples",
                                "match_any_sample_examples")}
             for x in out_rows if x["match_any_sample"] == "species"), key=lambda d: -d["n_read_pairs"]),
    }
    json.dump(res, open(os.path.join(a.out, "large_greedy_match.json"), "w"), indent=1)
    with open(os.path.join(a.out, "large_greedy_match.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)
    print(json.dumps({k: v for k, v in res.items() if k != "species_matches_any_sample"}, indent=1))
    print("species matches (any sample):", len(res["species_matches_any_sample"]))
    for d in res["species_matches_any_sample"][:15]:
        print(d)


if __name__ == "__main__":
    main()
