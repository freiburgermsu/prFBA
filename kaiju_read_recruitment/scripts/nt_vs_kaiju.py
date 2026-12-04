#!/usr/bin/env python3
"""Compare mag_read_lca.py (nucleotide LCA) with Kaiju (protein LCA) on the same reads.

Per read, each method gives a leaf (a MAG), an internal clade node, or unclassified (U).
Reports the agreement matrix, leaf agreement, lineage consistency of disagreements, per-MAG
leaf counts with the L1 shift of renormalized shares, the MAGs Kaiju inflates most, and,
when a truth split is given, the same matrix by the read's nucleotide status (recovered /
leftover).

Kaiju's taxonomy: with --kaiju-taxonomy omitted, the Kaiju DB must share the nucleotide DB's
nodes.dmp/names.dmp (true for the pilot's MAG-protein DB: build_kaiju_mag_db.py and
mag_read_lca.py build the same tree; checked with diff). For a Kaiju DB on another taxonomy
(e.g. the UniRef90 survey, NCBI taxa), pass --kaiju-taxonomy DIR (with nodes.dmp, names.dmp):
reads are then compared only at genus and family, by normalized name (rank prefix and GTDB
'_X' suffix stripped). GTDB and NCBI names often differ, so that mode undercounts agreement.

usage: nt_vs_kaiju.py --db NT_DB --nt PREFIX --kaiju kaiju.out [--nt-ext PREFIX]
                      [--split reads_split.tsv] [--kaiju-taxonomy DIR] --out JSON
"""
import argparse, csv, json, os, re, sys
from collections import Counter

sys.path.insert(0, os.path.expanduser("~/Documents/prFBA"))
from mag_read_lca import Taxonomy  # noqa: E402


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


def nt_calls(prefix):
    out = {}
    with open(prefix + ".reads.tsv") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            out[f[1]] = (f[0], int(f[2]), f[13])        # C/U, taxid, reason
    return out


def kaiju_calls(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 3:
                out[f[1]] = (f[0], int(f[2]))
    return out


def norm(name):
    """Rank prefix, quotes and 'Candidatus ' removed, GTDB '_A' suffix stripped, casefolded."""
    n = re.sub(r"^[a-z]__", "", name or "").replace('"', "").strip()
    n = re.sub(r"^Candidatus\s+", "", n)
    return re.sub(r"_[A-Z]+$", "", n).casefold()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True, help="nucleotide DB (taxonomy)")
    ap.add_argument("--nt", required=True, help="classify prefix (MAG-only DB)")
    ap.add_argument("--nt-ext", help="classify prefix with the reference-extended DB")
    ap.add_argument("--kaiju", required=True, help="Kaiju output (C/U, read, taxid, ...)")
    ap.add_argument("--kaiju-taxonomy", help="dir with Kaiju's nodes.dmp/names.dmp if not the DB's")
    ap.add_argument("--split", help="truth split (read_id, status, best_mag)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    tax = Taxonomy.from_dmp(a.db)
    ktax = Taxonomy.from_dmp(a.kaiju_taxonomy) if a.kaiju_taxonomy else tax
    if a.kaiju_taxonomy:
        ktax.name.update(scientific_names(a.kaiju_taxonomy))
    same_tax = not a.kaiju_taxonomy
    NT, K = nt_calls(a.nt), kaiju_calls(a.kaiju)
    EXT = nt_calls(a.nt_ext) if a.nt_ext else None
    status = {}
    if a.split:
        with open(a.split) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                status[r["read_id"]] = r["status"]
    reads = [r for r in NT if r in K]

    def kind(t, c):
        if c[0] != "C" or c[1] not in t.rank:
            return "U"
        return "leaf" if t.rank[c[1]] == "species" else "clade"

    def rank_name(t, taxid, rk):
        anc = t.ancestor_at_rank(taxid, rk)
        return norm(t.name.get(anc)) if anc else None

    def compare(nt, rs):
        m, leaf_n, leaf_k = Counter(), Counter(), Counter()
        for r in rs:
            a_, b_ = nt[r], K[r]
            ka, kb = kind(tax, a_), kind(ktax, b_)
            if same_tax:
                if ka == kb == "leaf":
                    cell = "both_leaf_same" if a_[1] == b_[1] else "both_leaf_different"
                elif ka == "U" or kb == "U":
                    cell = f"nt_{ka}|kaiju_{kb}"
                else:   # at least one clade, both classified: lineage-consistent if nested
                    nest = tax.is_ancestor_or_self(a_[1], b_[1]) or tax.is_ancestor_or_self(b_[1], a_[1])
                    cell = f"nt_{ka}|kaiju_{kb}|{'consistent' if nest else 'conflict'}"
            else:
                if ka == "U" or kb == "U":
                    cell = f"nt_{ka}|kaiju_{kb}"
                else:
                    gs = [rank_name(tax, a_[1], "genus"), rank_name(ktax, b_[1], "genus")]
                    fs = [rank_name(tax, a_[1], "family"), rank_name(ktax, b_[1], "family")]
                    if None not in gs:
                        cell = "genus_" + ("same" if gs[0] == gs[1] else "different")
                    elif None not in fs:
                        cell = "family_" + ("same" if fs[0] == fs[1] else "different")
                    else:
                        cell = "both_classified_above_family"
            m[cell] += 1
            if same_tax and ka == "leaf":
                leaf_n[tax.name[a_[1]]] += 1
            if same_tax and kb == "leaf":
                leaf_k[tax.name[b_[1]]] += 1
        n = max(len(rs), 1)
        out = dict(reads=len(rs), matrix={k: dict(reads=v, pct=round(100 * v / n, 2)) for k, v in m.most_common()})
        if same_tax:
            sn, sk = sum(leaf_n.values()), sum(leaf_k.values())
            mags = set(leaf_n) | set(leaf_k)
            l1 = sum(abs(leaf_n[x] / max(sn, 1) - leaf_k[x] / max(sk, 1)) for x in mags)
            ratios = sorted(((x, leaf_n[x], leaf_k[x]) for x in mags if leaf_n[x] >= 50),
                            key=lambda t: -t[2] / t[1])
            bl = m["both_leaf_same"] + m["both_leaf_different"]
            out.update(leaf_reads_nt=sn, leaf_reads_kaiju=sk,
                       leaf_pct_nt=round(100 * sn / n, 2), leaf_pct_kaiju=round(100 * sk / n, 2),
                       both_leaf_same_mag=round(m["both_leaf_same"] / bl, 4) if bl else None,
                       l1_renormalized_leaf_shares=round(l1, 4),
                       kaiju_inflated_most=[dict(mag=x, nt=p, kaiju=q, ratio=round(q / p, 2)) for x, p, q in ratios[:8]],
                       kaiju_deflated_most=[dict(mag=x, nt=p, kaiju=q, ratio=round(q / p, 2)) for x, p, q in ratios[::-1][:5]])
        return out

    res = dict(nt=a.nt, kaiju=a.kaiju, same_taxonomy=same_tax, all=compare(NT, reads))
    # by the read's nucleotide status: a truth split if given, else the MAG-only nt call itself
    groups = {}
    for r in reads:
        s = status.get(r) if status else ("nt_hit" if NT[r][0] == "C" else NT[r][2])
        groups.setdefault(s or "unknown", []).append(r)
    res["by_status"] = {s: compare(NT, rs) for s, rs in sorted(groups.items())}
    if EXT:
        res["ext_all"] = compare(EXT, [r for r in reads if r in EXT])
        res["ext_by_status"] = {s: compare(EXT, [r for r in rs if r in EXT]) for s, rs in sorted(groups.items())}
    json.dump(res, open(a.out, "w"), indent=1)
    a_ = res["all"]
    print(json.dumps({k: a_.get(k) for k in ("reads", "leaf_pct_nt", "leaf_pct_kaiju", "both_leaf_same_mag",
                                             "l1_renormalized_leaf_shares")}))


if __name__ == "__main__":
    main()
