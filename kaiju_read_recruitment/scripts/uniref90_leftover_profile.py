#!/usr/bin/env python3
"""What the full UniRef90 Kaiju survey says about the reads the 291 MAGs do not explain.

The survey (KBDLReadProteinSurvey on poplar, 2026-12-04) first subtracts every read that aligns to a
MAG (minimap2 map-ont, >= 80% identity over >= 200 bp), then runs Kaiju (greedy, defaults) against
UniRef90 2026_03 on the rest. Its per-read output therefore covers only the leftover.

Per sample this reports:
* the rank Kaiju reached (species / genus / family / above family / unclassified) and the domain;
* for reads placed at genus or below: is that genus one of the catalogue's GTDB genera, and for
  reads placed at family or below, is that family one of the catalogue's families? NCBI names are
  compared with GTDB names after stripping the rank prefix and the GTDB '_A'-style suffix, so this
  UNDERCOUNTS catalogue membership wherever GTDB and NCBI name a taxon differently (GTDB placeholder
  genera such as 'UBA5532' have no NCBI counterpart at all);
* the same leftover reads under the MAG-protein Kaiju DB (pilot, 291 MAGs' pyrodigal proteins): how
  many each database classifies, so UniRef90's added reach can be read off directly;
* the top genera pooled over the samples.

usage: uniref90_leftover_profile.py --survey-dir DIR --taxonomy DIR --mag-taxonomy mag_taxonomy.json
                                    --mag-kaiju CAN_1=FILE ... --out JSON [--md MD]
"""
import argparse, json, os, re, sys
from collections import Counter

sys.path.insert(0, os.path.expanduser("~/Documents/prFBA"))
from mag_read_lca import Taxonomy  # noqa: E402

RANKS = ["species", "genus", "family", "order", "class", "phylum"]
DOMAINS = {"Bacteria", "Archaea", "Eukaryota", "Viruses"}


def norm(name):
    """Rank prefix, quotes and 'Candidatus ' removed, GTDB '_A' suffix stripped, casefolded."""
    n = re.sub(r"^[a-z]__", "", name or "").replace('"', "").strip()
    n = re.sub(r"^Candidatus\s+", "", n)
    return re.sub(r"_[A-Z]+$", "", n).casefold()


def scientific_names(db):
    """taxid -> scientific name from DB/names.dmp. mag_read_lca.Taxonomy.from_dmp keeps the LAST name line per taxid,
    which for NCBI's names.dmp is an authority, synonym or common name ('Hydrogenophaga Willems et al. 1989',
    'bacteria'), not the scientific name. MAG-DB names.dmp files have one line per taxid, so they are unaffected."""
    out = {}
    with open(os.path.join(db, "names.dmp")) as fh:
        for line in fh:
            f = [x.strip() for x in line.split("|")]
            if len(f) < 4 or f[3] in ("", "scientific name"):
                out[int(f[0])] = f[1]
    return out


def kaiju(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 3:
                out[f[1]] = int(f[2]) if f[0] == "C" else 0
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--survey-dir", required=True)
    ap.add_argument("--taxonomy", required=True, help="dir with the UniRef90 build's nodes.dmp/names.dmp")
    ap.add_argument("--mag-taxonomy", required=True)
    ap.add_argument("--mag-kaiju", nargs="*", default=[], help="SAMPLE=kaiju.out of the MAG-protein DB")
    ap.add_argument("--mag-kaiju-taxonomy", help="dir with the MAG-protein DB's nodes.dmp/names.dmp")
    ap.add_argument("--samples", nargs="+", default=["CAN_1", "CAN_2", "CAN_3", "CAN_4", "CAN_5"])
    ap.add_argument("--top", type=int, default=20)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    tax = Taxonomy.from_dmp(a.taxonomy)
    tax.name.update(scientific_names(a.taxonomy))
    mt = json.load(open(a.mag_taxonomy))
    cat = {rk: {norm(v.get(rk) or v.get(rk.capitalize()) or "") for v in mt.values()} - {""}
           for rk in ("genus", "family")}
    mk_tax = Taxonomy.from_dmp(a.mag_kaiju_taxonomy) if a.mag_kaiju_taxonomy else None
    mag_k = dict(s.split("=", 1) for s in a.mag_kaiju)

    def at(t, taxid, rk):
        anc = t.ancestor_at_rank(taxid, rk)
        return t.name.get(anc, "") if anc else ""

    res, pooled = {"catalogue_genera": len(cat["genus"]), "catalogue_families": len(cat["family"]),
                   "samples": {}}, Counter()
    pooled_new = Counter()
    for s in a.samples:
        K = kaiju(os.path.join(a.survey_dir, f"{s}_sub100k.kaiju.out"))
        n = len(K)
        reached, domain, gstat, fstat = Counter(), Counter(), Counter(), Counter()
        for rid, t in K.items():
            if not t or t not in tax.rank:
                reached["unclassified"] += 1
                continue
            lin = tax.lineage(t)
            ranks = {tax.rank[x] for x in lin}
            r = next((rk for rk in RANKS[:3] if rk in ranks), "above_family")
            reached[r] += 1
            dom = next((tax.name[x] for x in lin if tax.name.get(x) in DOMAINS), "other")
            domain[dom] += 1
            g, f = at(tax, t, "genus"), at(tax, t, "family")
            if g:
                inside = norm(g) in cat["genus"]
                gstat["catalogue_genus" if inside else "other_genus"] += 1
                pooled[(g, dom, inside)] += 1
                if not inside:
                    pooled_new[(g, dom)] += 1
            if f:
                fstat["catalogue_family" if norm(f) in cat["family"] else "other_family"] += 1
        row = dict(leftover_reads=n,
                   classified=n - reached["unclassified"],
                   pct_classified=round(100 * (n - reached["unclassified"]) / max(n, 1), 1),
                   rank_reached={k: reached[k] for k in ["species", "genus", "family", "above_family", "unclassified"]},
                   domain=dict(domain.most_common()),
                   genus_level=dict(gstat), family_level=dict(fstat),
                   pct_of_genus_calls_in_catalogue=round(100 * gstat["catalogue_genus"] / max(sum(gstat.values()), 1), 1),
                   pct_of_family_calls_in_catalogue=round(100 * fstat["catalogue_family"] / max(sum(fstat.values()), 1), 1))
        if s in mag_k:
            M = kaiju(mag_k[s])
            both = [r for r in K if r in M]
            mc = sum(1 for r in both if M[r] and (mk_tax is None or M[r] in mk_tax.rank))
            uc = sum(1 for r in both if K[r] and K[r] in tax.rank)
            only_u = sum(1 for r in both if K[r] and K[r] in tax.rank and not M[r])
            only_m = sum(1 for r in both if M[r] and not (K[r] and K[r] in tax.rank))
            row["vs_mag_protein_db"] = dict(reads_in_both=len(both), mag_protein_classified=mc,
                                            uniref90_classified=uc, only_uniref90=only_u, only_mag_protein=only_m,
                                            pct_mag_protein=round(100 * mc / max(len(both), 1), 1),
                                            pct_uniref90=round(100 * uc / max(len(both), 1), 1))
        res["samples"][s] = row
        print(s, json.dumps(row), flush=True)
    res["top_genera_pooled"] = [dict(genus=g, domain=d, in_catalogue=i, reads=c)
                                for (g, d, i), c in pooled.most_common(a.top)]
    res["top_genera_not_in_catalogue_pooled"] = [dict(genus=g, domain=d, reads=c)
                                                 for (g, d), c in pooled_new.most_common(a.top)]
    json.dump(res, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
