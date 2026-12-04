#!/usr/bin/env python3
"""Score the Kaiju MAG-leaf pilot.

Three read populations, one Kaiju DB family (MAG leaves under GTDB lineages):
  RECOVERED  nucleotide-mapped (minimap2, >=80% id, >=200 bp); best MAG = truth.  Kaiju vs truth
             says how often protein search names the right MAG, climbs to a clade (LCA), or errs.
  LOO        recovered reads of MAGs whose proteins were removed from the DB (one species per
             genus removed, so the nearest remaining MAG is another species): any leaf call is a
             false species-level credit. This is the novel-organism analogue of prFBA's
             self-exclusion regime (and of Kaiju's own genome-exclusion benchmark).
  LEFTOVER   not nucleotide-mapped. What Kaiju would add, by score band, and what that does to
             MAG abundance.

Gating rule evaluated: a leaf call counts for the MAG only if score >= tau; otherwise it is
demoted to the MAG's genus node ("clade mass"). Internal-node calls are clade mass as they are.

usage: analyze_pilot.py --split reads_split.tsv --kaiju kaiju_full.out --taxa taxa.tsv
          --loo TAG:kaiju_loo_TAG.out:MAG1,MAG2 [...] --mag-meta mag_percell_abundance.csv --out DIR
"""
import argparse, csv, json, math, os, collections

SCORE_BINS = [65, 80, 100, 125, 150, 200, 300, 500, 10**9]
RANK_ORDER = ["species", "genus", "family", "order", "class", "phylum", "superkingdom", "no rank"]


def load_taxa(path):
    parent, rank, name, mag2tid = {}, {}, {}, {}
    for r in csv.DictReader(open(path), delimiter="\t"):
        t = int(r["taxid"])
        parent[t], rank[t], name[t] = int(r["parent"]), r["rank"], r["name"]
        if r["MAG"]:
            mag2tid[r["MAG"]] = t
    return parent, rank, name, mag2tid


def ancestors(t, parent):
    out = [t]
    while parent.get(t, 1) != t:
        t = parent[t]
        out.append(t)
    return out


def load_kaiju(path):
    """read_id -> (classified, taxid, score, n_best_taxa, match_len)"""
    d = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] == "U":
                d[f[1]] = (False, 0, 0, 0, 0)
                continue
            score = int(f[3]) if len(f) > 3 and f[3] else 0
            ntax = len([x for x in f[4].split(",") if x]) if len(f) > 4 else 0
            frags = [x for x in f[6].split(",") if x] if len(f) > 6 else []
            mlen = max((len(x) for x in frags), default=0)
            d[f[1]] = (True, int(f[2]), score, ntax, mlen)
    return d


def sbin(s):
    for lo, hi in zip(SCORE_BINS, SCORE_BINS[1:]):
        if lo <= s < hi:
            return f"{lo}-{hi - 1}" if hi < 10**9 else f">={lo}"
    return "<65"


def lbin(L):
    for lo, hi in [(0, 200), (200, 500), (500, 1000), (1000, 3000), (3000, 10**9)]:
        if lo <= L < hi:
            return f"{lo}-{hi}" if hi < 10**9 else f">={lo}"


def relation(assigned, truth_leaf, parent, rank):
    """How a Kaiju call relates to the truth MAG leaf."""
    if assigned == truth_leaf:
        return "own_leaf"
    anc_truth = ancestors(truth_leaf, parent)
    if rank[assigned] == "species":
        # other MAG: at which rank do the two lineages meet?
        anc_a = ancestors(assigned, parent)
        meet = next(x for x in anc_truth if x in set(anc_a))
        return f"other_leaf(shared:{rank[meet]})"
    if assigned in anc_truth:
        return f"ancestor:{rank[assigned]}"
    return f"off_lineage:{rank[assigned]}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--split", required=True)
    ap.add_argument("--kaiju", required=True)
    ap.add_argument("--taxa", required=True)
    ap.add_argument("--loo", action="append", default=[])
    ap.add_argument("--mag-meta", required=True)
    ap.add_argument("--taus", default="65,80,100,125,150,200,300")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    parent, rank, name, mag2tid = load_taxa(a.taxa)
    tid2mag = {t: m for m, t in mag2tid.items()}
    genus_of = {t: next(x for x in ancestors(t, parent) if rank[x] == "genus") for t in tid2mag}
    split = list(csv.DictReader(open(a.split), delimiter="\t"))
    kj = load_kaiju(a.kaiju)
    taus = [int(x) for x in a.taus.split(",")]
    res = {"n_reads": len(split)}

    # ---------- population sizes ----------
    rec = [r for r in split if r["status"] == "recovered"]
    left = [r for r in split if r["status"] == "leftover"]
    res["recovered"] = len(rec)
    res["leftover"] = len(left)
    res["leftover_with_subthreshold_mag_aln"] = sum(1 for r in left if r["sub_mag"])

    # ---------- RECOVERED: Kaiju vs nucleotide truth ----------
    rel_by_bin = collections.defaultdict(collections.Counter)
    rel_all = collections.Counter()
    for r in rec:
        c, t, s, nt, ml = kj.get(r["read_id"], (False, 0, 0, 0, 0))
        tl = mag2tid[r["best_mag"]]
        rl = relation(t, tl, parent, rank) if c else "unclassified"
        rel_all[rl] += 1
        rel_by_bin[sbin(s) if c else "U"][rl] += 1
    res["recovered_relation"] = dict(rel_all.most_common())
    res["recovered_relation_by_score"] = {b: dict(v.most_common()) for b, v in sorted(rel_by_bin.items())}

    # ---------- LOO: novel-species analogue ----------
    loo_rel_by_bin = collections.defaultdict(collections.Counter)
    loo_rel_all = collections.Counter()
    loo_runs = {}
    for spec in a.loo:
        tag, path, mags = spec.split(":", 2)
        excl = set(mags.split(","))
        kl = load_kaiju(path)
        per = collections.Counter()
        for r in rec:
            if r["best_mag"] not in excl:
                continue
            c, t, s, nt, ml = kl.get(r["read_id"], (False, 0, 0, 0, 0))
            tl = mag2tid[r["best_mag"]]
            rl = relation(t, tl, parent, rank) if c else "unclassified"
            loo_rel_all[rl] += 1
            per[rl] += 1
            loo_rel_by_bin[sbin(s) if c else "U"][rl] += 1
        loo_runs[tag] = {"excluded": sorted(excl), "relation": dict(per.most_common())}
    res["loo_runs"] = loo_runs
    res["loo_relation"] = dict(loo_rel_all.most_common())
    res["loo_relation_by_score"] = {b: dict(v.most_common()) for b, v in sorted(loo_rel_by_bin.items())}

    # ---------- tau curve: leaf credit kept only at score >= tau ----------
    def leaf_at(kd, rid, tau):
        c, t, s, nt, ml = kd.get(rid, (False, 0, 0, 0, 0))
        return c and rank.get(t) == "species" and s >= tau, t, s

    curve = []
    loo_reads = []
    for spec in a.loo:
        tag, path, mags = spec.split(":", 2)
        excl = set(mags.split(","))
        kl = load_kaiju(path)
        loo_reads += [(kl, r) for r in rec if r["best_mag"] in excl]
    for tau in taus:
        own = sum(1 for r in rec if (lambda x: x[0] and x[1] == mag2tid[r["best_mag"]])(leaf_at(kj, r["read_id"], tau)))
        wrong = sum(1 for r in rec if (lambda x: x[0] and x[1] != mag2tid[r["best_mag"]])(leaf_at(kj, r["read_id"], tau)))
        loo_leaf = sum(1 for kl, r in loo_reads if leaf_at(kl, r["read_id"], tau)[0])
        left_leaf = sum(1 for r in left if leaf_at(kj, r["read_id"], tau)[0])
        curve.append({"tau": tau,
                      "recovered_own_leaf_frac": own / max(len(rec), 1),
                      "recovered_leaf_precision": own / max(own + wrong, 1),
                      "loo_false_leaf_frac": loo_leaf / max(len(loo_reads), 1),
                      "leftover_leaf_frac": left_leaf / max(len(left), 1),
                      "leftover_leaf_reads": left_leaf})
    res["tau_curve"] = curve
    res["loo_reads"] = len(loo_reads)

    # ---------- LEFTOVER: what Kaiju adds ----------
    lc = collections.Counter()
    lc_len = collections.defaultdict(collections.Counter)
    sub_agree = collections.Counter()
    for r in left:
        c, t, s, nt, ml = kj.get(r["read_id"], (False, 0, 0, 0, 0))
        k = "unclassified" if not c else (f"leaf {sbin(s)}" if rank[t] == "species" else f"node:{rank[t]}")
        lc[k] += 1
        lc_len[lbin(int(r["read_len"]))]["classified" if c else "unclassified"] += 1
        if c and rank[t] == "species":
            m = tid2mag[t]
            sub_agree["leaf_with_subthreshold_aln_same_mag" if r["sub_mag"] == m else
                      ("leaf_with_subthreshold_aln_other_mag" if r["sub_mag"] else "leaf_no_nt_aln")] += 1
    res["leftover_kaiju"] = dict(sorted(lc.items()))
    res["leftover_by_length"] = {k: dict(v) for k, v in sorted(lc_len.items())}
    res["leftover_leaf_vs_nt_subthreshold"] = dict(sub_agree)

    # ---------- abundance effect ----------
    meta = {r["MAG"]: r for r in csv.DictReader(open(a.mag_meta))}
    R_nt = collections.Counter(r["best_mag"] for r in rec)
    ab = {}
    N = len(split)
    for tau in taus:
        dR = collections.Counter()
        clade = collections.Counter()
        for r in left:
            c, t, s, nt, ml = kj.get(r["read_id"], (False, 0, 0, 0, 0))
            if not c:
                continue
            if rank[t] == "species" and s >= tau:
                dR[tid2mag[t]] += 1
            elif rank[t] == "species":
                clade[f"genus:{name[genus_of[t]]}"] += 1
            else:
                clade[f"{rank[t]}:{name[t]}"] += 1
        mags = sorted(set(R_nt) | set(dR))
        tot0 = sum(R_nt.values()); tot1 = tot0 + sum(dR.values())
        p0 = {m: R_nt[m] / tot0 for m in mags}
        p1 = {m: (R_nt[m] + dR[m]) / tot1 for m in mags}
        # per-genome-length shares (assembled MAG length; same denominator before/after)
        def pc(R):
            v = {m: R.get(m, 0) / float(meta[m]["genome_size_bp"]) for m in mags if m in meta}
            z = sum(v.values()); return {m: x / z for m, x in v.items()}
        q0 = pc(R_nt); q1 = pc(R_nt + dR)
        l1 = sum(abs(p1[m] - p0[m]) for m in mags)
        l1q = sum(abs(q1[m] - q0[m]) for m in q0)
        top = sorted(mags, key=lambda m: -p0[m])[:30]
        gains = sorted(((dR[m] / max(R_nt[m], 1), m) for m in mags if R_nt[m] >= 50), reverse=True)[:10]
        ab[str(tau)] = {
            "reads_added_to_mags": sum(dR.values()),
            "reads_added_frac_of_all": sum(dR.values()) / N,
            "clade_mass_reads": sum(clade.values()),
            "clade_mass_frac_of_all": sum(clade.values()) / N,
            "mag_read_share_before": tot0 / N, "mag_read_share_after": tot1 / N,
            "L1_shift_renormalized_read_share": l1,
            "L1_shift_renormalized_per_length_share": l1q,
            "max_abs_shift_top30_pts": max(abs(p1[m] - p0[m]) for m in top) * 100,
            "largest_relative_gain_mags(R_nt>=50)": [(m, round(g, 3), R_nt[m], dR[m],
                                                      meta.get(m, {}).get("completeness_pct", "")) for g, m in gains],
            "top_clade_nodes": clade.most_common(12),
        }
    res["abundance_effect"] = ab
    # ---------- per-MAG table ----------
    dR_t = {}
    for tau in taus:
        c = collections.Counter()
        for r in left:
            ok, t, sc, nt, ml = kj.get(r["read_id"], (False, 0, 0, 0, 0))
            if ok and rank[t] == "species" and sc >= tau:
                c[tid2mag[t]] += 1
        dR_t[tau] = c
    with open(os.path.join(a.out, "per_mag_recruitment.tsv"), "w") as fo:
        fo.write("MAG\tgenus\tfamily\tcompleteness_pct\tgenome_size_bp\tR_nt\t" +
                 "\t".join(f"dR_tau{t}" for t in taus) + "\n")
        for m in sorted(mag2tid, key=lambda m: -R_nt[m]):
            g = name[genus_of[mag2tid[m]]]
            fam = name[parent[genus_of[mag2tid[m]]]]
            md = meta.get(m, {})
            fo.write(f"{m}\t{g}\t{fam}\t{md.get('completeness_pct','')}\t{md.get('genome_size_bp','')}\t{R_nt[m]}\t" +
                     "\t".join(str(dR_t[t][m]) for t in taus) + "\n")

    # ---------- LOO: where each excluded MAG's reads land ----------
    loo_detail = {}
    for spec in a.loo:
        tag, path, mags = spec.split(":", 2)
        excl = set(mags.split(","))
        kl = load_kaiju(path)
        for m in sorted(excl):
            land = collections.Counter(); hi = collections.Counter()
            n = 0
            for r in rec:
                if r["best_mag"] != m:
                    continue
                n += 1
                ok, t, sc, nt, ml = kl.get(r["read_id"], (False, 0, 0, 0, 0))
                if ok and rank[t] == "species":
                    land[tid2mag[t]] += 1
                    if sc >= 200:
                        hi[tid2mag[t]] += 1
            loo_detail[m] = {"set": tag, "genus": name[genus_of[mag2tid[m]]], "reads": n,
                             "leaf_calls": sum(land.values()), "leaf_calls_score>=200": sum(hi.values()),
                             "top_recipients": [(x, c, name[genus_of[mag2tid[x]]]) for x, c in land.most_common(4)]}
    res["loo_per_excluded_mag"] = loo_detail

    # ---------- mixture: does the leftover leaf-call score profile look like own reads or absent relatives? ----------
    # Within each read-length stratum, fit leftover_leaf_hist = alpha*own_leaf_hist + (1-alpha)*loo_false_leaf_hist
    # (histograms over score bins, each normalized). Rough: own-population reads that nt mapping missed are
    # not a random sample of recovered reads, so alpha is indicative, not an estimate with a known bias.
    def hist(items):
        h = collections.Counter(sbin(sc) for sc in items)
        z = sum(h.values()); return {k: v / z for k, v in h.items()} if z else {}
    mix = {}
    if loo_reads:
        for lb in ["0-200", "200-500", "500-1000", "1000-3000", ">=3000"]:
            own = [kj[r["read_id"]][2] for r in rec if lbin(int(r["read_len"])) == lb and r["read_id"] in kj
                   and kj[r["read_id"]][0] and kj[r["read_id"]][1] == mag2tid[r["best_mag"]]]
            fal = [kl[r["read_id"]][2] for kl, r in loo_reads if lbin(int(r["read_len"])) == lb and r["read_id"] in kl
                   and kl[r["read_id"]][0] and rank[kl[r["read_id"]][1]] == "species"]
            lef = [kj[r["read_id"]][2] for r in left if lbin(int(r["read_len"])) == lb and r["read_id"] in kj
                   and kj[r["read_id"]][0] and rank[kj[r["read_id"]][1]] == "species"]
            O, F, L = hist(own), hist(fal), hist(lef)
            keys = set(O) | set(F) | set(L)
            num = sum((L.get(k, 0) - F.get(k, 0)) * (O.get(k, 0) - F.get(k, 0)) for k in keys)
            den = sum((O.get(k, 0) - F.get(k, 0)) ** 2 for k in keys)
            al = min(1.0, max(0.0, num / den)) if den > 0 else None
            mix[lb] = {"n_own": len(own), "n_loo_false": len(fal), "n_leftover_leaf": len(lef),
                       "alpha_own_like": al,
                       "median_score_own": sorted(own)[len(own)//2] if own else None,
                       "median_score_loo_false": sorted(fal)[len(fal)//2] if fal else None,
                       "median_score_leftover_leaf": sorted(lef)[len(lef)//2] if lef else None}
        tot = sum(v["n_leftover_leaf"] for v in mix.values() if v["alpha_own_like"] is not None)
        res["mixture_overall_alpha"] = (sum(v["alpha_own_like"] * v["n_leftover_leaf"] for v in mix.values()
                                            if v["alpha_own_like"] is not None) / tot) if tot else None
    res["mixture_by_length"] = mix
    json.dump(res, open(os.path.join(a.out, "pilot_results.json"), "w"), indent=1)
    print(json.dumps({k: res[k] for k in ["n_reads", "recovered", "leftover", "recovered_relation",
                                          "loo_relation", "tau_curve", "leftover_kaiju"]}, indent=1))


if __name__ == "__main__":
    main()
