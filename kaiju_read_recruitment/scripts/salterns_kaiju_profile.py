#!/usr/bin/env python3
"""What Kaiju (greedy, UniRef90 2026_03) says about every salterns read pair, split by what the nucleotide campaign did
with that pair.

Kaiju ran on ALL pairs of the 39 salterns samples (poplar, 2026-12-04/05, run_salterns_kaiju.sh). The unassembled
campaign (unassembled_campaign/README.md) first maps each pair to the sample's own assembly ("pass 0"); the pairs that
do not map go through the own-MAG and dataset-MAG tiers, and <S>.final.parquet holds each such pair's final call.
Each Kaiju pair is joined on read_id to that file and put in one class:
  assembled        pair not in final.parquet (it mapped to the sample's own assembly in pass 0)
  nt_leaf          unassembled, placed on a MAG species leaf (depth 7) by the own or dataset tier
  nt_above_leaf    unassembled, placed only at genus/family/higher (depth 1-6): tier-3 input
  nt_unclassified  unassembled, no reliable MAG hit (final_tier -1): tier-3 input
The tier-3 input (nt_above_leaf + nt_unclassified) is the salterns counterpart of the CAN 'leftover' in
NUCLEOTIDE_LCA.md section 10, except that CAN subtracted MAG-aligned reads while salterns subtracts pairs that map to
the sample's assembly or reach a MAG species leaf.

Per class it reports the rank Kaiju reached, the domain, and for genus-level calls whether the NCBI genus is one of the
catalogue's GTDB genera (1,455 salterns MAGs). Names are compared with norm() (rank prefix, 'Candidatus ', GTDB '_A'
suffix removed, casefolded), so catalogue membership is UNDERCOUNTED wherever GTDB and NCBI name a genus differently.

usage: salterns_kaiju_profile.py join   --kaiju-dir DIR --runs-dir DIR --out-dir DIR [--samples ...]
       salterns_kaiju_profile.py report --joined-dir DIR --taxonomy DIR --lineages TSV --tables-dir DIR --out JSON
"""
import argparse, glob, json, os, sys, time
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.expanduser("~/Documents/prFBA"))
from uniref90_leftover_profile import norm, scientific_names  # noqa: E402
from mag_read_lca import Taxonomy  # noqa: E402

CLASSES = ["assembled", "nt_leaf", "nt_above_leaf", "nt_unclassified"]
DOMAINS = {"Bacteria", "Archaea", "Eukaryota", "Viruses"}
RANKS = ["species", "genus", "family"]


def cmd_join(a):
    import pyarrow as pa, pyarrow.csv as pcsv, pyarrow.parquet as pq, pyarrow.compute as pc
    pa.set_cpu_count(a.threads)
    os.makedirs(a.out_dir, exist_ok=True)
    samples = a.samples or sorted(os.path.basename(p)[:-len(".kaiju.out.gz")]
                                  for p in glob.glob(os.path.join(a.kaiju_dir, "*.kaiju.out.gz")))
    for s in samples:
        out = os.path.join(a.out_dir, f"{s}.class_taxid.tsv")
        if os.path.exists(out) and not a.force:
            continue
        t0 = time.time()
        k = pcsv.read_csv(os.path.join(a.kaiju_dir, f"{s}.kaiju.out.gz"),
                          read_options=pcsv.ReadOptions(column_names=["st", "read_id", "taxid"], block_size=1 << 26),
                          parse_options=pcsv.ParseOptions(delimiter="\t"),
                          convert_options=pcsv.ConvertOptions(column_types={"st": pa.string(), "read_id": pa.string(),
                                                                            "taxid": pa.int64()}))
        f = pq.read_table(os.path.join(a.runs_dir, s, f"{s}.final.parquet"), columns=["read_id", "final_tier", "depth"])
        n_k, n_f = k.num_rows, f.num_rows
        j = k.join(f, keys="read_id", join_type="left outer")
        if j.num_rows != n_k:
            sys.exit(f"{s}: join changed the row count ({n_k} -> {j.num_rows}); duplicate read_id in final.parquet?")
        tier, depth = j["final_tier"], j["depth"]
        matched = n_k - pc.sum(pc.is_null(tier).cast(pa.int64())).as_py()
        cls = pc.if_else(pc.is_null(tier), "assembled",
                         pc.if_else(pc.equal(tier, -1), "nt_unclassified",
                                    pc.if_else(pc.equal(depth, 7), "nt_leaf", "nt_above_leaf")))
        taxid = pc.if_else(pc.equal(j["st"], "C"), j["taxid"], 0)
        g = pa.table({"cls": cls, "taxid": taxid}).group_by(["cls", "taxid"]).aggregate([("taxid", "count")])
        rows = sorted(zip(g["cls"].to_pylist(), g["taxid"].to_pylist(), g["taxid_count"].to_pylist()),
                      key=lambda r: (r[0], -r[2]))
        meta = dict(sample=s, kaiju_pairs=n_k, final_pairs=n_f, final_matched=matched,
                    seconds=round(time.time() - t0, 1))
        if matched != n_f:
            meta["WARNING"] = f"{n_f - matched} final.parquet pairs missing from the Kaiju output"
        with open(out + ".tmp", "w") as fh:
            fh.write("# " + json.dumps(meta) + "\n")
            for c, t, n in rows:
                fh.write(f"{c}\t{t}\t{n}\n")
        os.replace(out + ".tmp", out)
        print(json.dumps(meta), flush=True)


def load_joined(path):
    meta, rows = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith("# "):
                meta = json.loads(line[2:])
                continue
            c, t, n = line.rstrip("\n").split("\t")
            rows.append((c, int(t), int(n)))
    return meta, rows


def kaiju2table_genus(path):
    """taxid -> reads from a kaiju2table genus table (named genus rows only)."""
    out = {}
    with open(path) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[3] != "NA":
                out[int(f[3])] = int(f[2])
    return out


def cmd_report(a):
    t0 = time.time()
    tax = Taxonomy.from_dmp(a.taxonomy)
    tax.name.update(scientific_names(a.taxonomy))
    print(f"taxonomy loaded in {time.time() - t0:.0f} s", flush=True)
    cat = {"genus": set(), "family": set()}
    with open(a.lineages) as fh:
        next(fh)
        for line in fh:
            for fld in line.rstrip("\n").split("\t")[1].split(";"):
                if fld[:3] == "g__" and fld[3:]:
                    cat["genus"].add(norm(fld))
                elif fld[:3] == "f__" and fld[3:]:
                    cat["family"].add(norm(fld))

    info = {}

    def describe(t):
        """(rank reached, domain, genus taxid, genus name, family name) for a Kaiju taxid; 0 = unclassified."""
        if t in info:
            return info[t]
        if t == 0 or t not in tax.parent:
            r = ("unclassified", "", None, "", "")
        else:
            lin = tax.lineage(t)
            ranks = {tax.rank.get(x) for x in lin}
            reached = next((rk for rk in RANKS if rk in ranks), "above_family")
            dom = next((tax.name[x] for x in lin if tax.name.get(x) in DOMAINS), "other")
            g = next((x for x in lin if tax.rank.get(x) == "genus"), None)
            fam = next((x for x in lin if tax.rank.get(x) == "family"), None)
            r = (reached, dom, g, tax.name.get(g, "") if g else "", tax.name.get(fam, "") if fam else "")
        info[t] = r
        return r

    res = {"catalogue_genera": len(cat["genus"]), "catalogue_families": len(cat["family"]), "samples": {},
           "classes": CLASSES}
    pooled = {c: Counter() for c in CLASSES + ["tier3_input", "all"]}
    pooled_genus = {c: Counter() for c in ["all", "tier3_input", "nt_unclassified"]}
    xcheck = {"samples_checked": 0, "genus_rows_compared": 0, "mismatched_rows": 0, "examples": []}
    for path in sorted(glob.glob(os.path.join(a.joined_dir, "*.class_taxid.tsv"))):
        meta, rows = load_joined(path)
        s = meta["sample"]
        per = {c: Counter() for c in CLASSES}
        genus_reads_all = Counter()
        for c, t, n in rows:
            reached, dom, g, gname, fname = describe(t)
            P = per[c]
            P["pairs"] += n
            P["rank_" + reached] += n
            if reached != "unclassified":
                P["classified"] += n
                P["dom_" + dom] += n
            if dom != "Viruses" and g is not None:
                genus_reads_all[g] += n
            if gname and dom != "Viruses":
                inside = norm(gname) in cat["genus"]
                P["genus_catalogue" if inside else "genus_other"] += n
                key = (gname, dom, inside)
                pooled_genus["all"][key] += n
                if c in ("nt_above_leaf", "nt_unclassified"):
                    pooled_genus["tier3_input"][key] += n
                if c == "nt_unclassified":
                    pooled_genus["nt_unclassified"][key] += n
            if fname and dom != "Viruses":
                P["family_catalogue" if norm(fname) in cat["family"] else "family_other"] += n
        # cross-check the genus roll-up against kaiju2table's own genus table for this sample
        kt = os.path.join(a.tables_dir, f"{s}.genus.tsv")
        if os.path.exists(kt):
            ref = kaiju2table_genus(kt)
            xcheck["samples_checked"] += 1
            for g in set(ref) | set(genus_reads_all):
                if g == 10239:
                    continue
                xcheck["genus_rows_compared"] += 1
                if ref.get(g, 0) != genus_reads_all.get(g, 0):
                    xcheck["mismatched_rows"] += 1
                    if len(xcheck["examples"]) < 5:
                        xcheck["examples"].append([s, g, ref.get(g, 0), genus_reads_all.get(g, 0)])
        row = {"kaiju_pairs": meta["kaiju_pairs"], "unassembled_pairs": meta["final_pairs"],
               "join_warning": meta.get("WARNING")}
        tot = sum(per[c]["pairs"] for c in CLASSES)
        for c in CLASSES:
            P = per[c]
            pooled[c].update(P)
            pooled["all"].update(P)
            if c in ("nt_above_leaf", "nt_unclassified"):
                pooled["tier3_input"].update(P)
            row[c] = summarize(P, tot)
        t3 = per["nt_above_leaf"] + per["nt_unclassified"]
        row["tier3_input"] = summarize(t3, tot)
        res["samples"][s] = row
    allp = pooled["all"]["pairs"]
    res["pooled"] = {c: summarize(P, allp) for c, P in pooled.items()}
    for c, C in pooled_genus.items():
        res[f"top_genera_{c}"] = [dict(genus=g, domain=d, in_catalogue=i, pairs=n) for (g, d, i), n in C.most_common(a.top)]
        new = Counter({(g, d): n for (g, d, i), n in C.items() if not i})
        res[f"top_genera_not_in_catalogue_{c}"] = [dict(genus=g, domain=d, pairs=n) for (g, d), n in new.most_common(a.top)]
    res["kaiju2table_crosscheck"] = xcheck
    json.dump(res, open(a.out, "w"), indent=1)
    print(json.dumps(res["pooled"], indent=1))
    print("crosscheck", json.dumps(xcheck))


def summarize(P, total):
    n = P["pairs"]
    gs = P["genus_catalogue"] + P["genus_other"]
    fs = P["family_catalogue"] + P["family_other"]
    return dict(pairs=n, pct_of_all_pairs=round(100 * n / max(total, 1), 2),
                kaiju_classified=P["classified"], pct_kaiju_classified=round(100 * P["classified"] / max(n, 1), 1),
                rank_reached={k: P["rank_" + k] for k in RANKS + ["above_family", "unclassified"]},
                domain={k[4:]: v for k, v in sorted(P.items(), key=lambda kv: -kv[1]) if k.startswith("dom_")},
                genus_calls=gs, pct_genus_calls_in_catalogue=round(100 * P["genus_catalogue"] / max(gs, 1), 1),
                family_calls=fs, pct_family_calls_in_catalogue=round(100 * P["family_catalogue"] / max(fs, 1), 1))


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    j = sub.add_parser("join")
    j.add_argument("--kaiju-dir", required=True)
    j.add_argument("--runs-dir", required=True)
    j.add_argument("--out-dir", required=True)
    j.add_argument("--samples", nargs="*")
    j.add_argument("--threads", type=int, default=8)
    j.add_argument("--force", action="store_true")
    r = sub.add_parser("report")
    r.add_argument("--joined-dir", required=True)
    r.add_argument("--taxonomy", required=True)
    r.add_argument("--lineages", required=True)
    r.add_argument("--tables-dir", required=True)
    r.add_argument("--top", type=int, default=25)
    r.add_argument("--out", required=True)
    a = ap.parse_args()
    cmd_join(a) if a.cmd == "join" else cmd_report(a)


if __name__ == "__main__":
    main()
