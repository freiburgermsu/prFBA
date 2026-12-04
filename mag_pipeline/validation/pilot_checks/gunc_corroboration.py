"""Independent corroboration of contamination calls by GUNC's protein-level taxonomy.

The `competitive` rule uses nucleotide placement only, so GUNC's per-contig clade is an
independent witness: for each contig group (flagged, KEEP_OWN, ...) report the share of contigs
with >= 3 GUNC genes whose plurality clade differs from the MAG's anchor-consistent clade, at
the MAG's GUNC maxCSS level, overall and by the competitor's shared GTDB rank with the anchor.

Usage: ~/Documents/py_venv/bin/python -m mag_pipeline.validation.pilot_checks.gunc_corroboration \
           <run>/iter<k>/audit/contig_evidence.tsv   (from the prFBA directory)
"""
import collections
import sys

from mag_pipeline import common as C


def _f(r, k):
    v = r.get(k)
    try:
        return float(v) if v not in ("", None) else None
    except ValueError:
        return None


def summarize(rows, min_genes=3):
    def stat(sel):
        ok = [r for r in sel if (_f(r, "gunc_n_genes") or 0) >= min_genes and r["gunc_mag_clade"]]
        disc = [r for r in ok if r["gunc_contig_clade"] != r["gunc_mag_clade"]]
        strong = [r for r in disc if (_f(r, "gunc_frac_mag_clade") or 0) <= 1 / 3
                  and (_f(r, "gunc_frac_contig_clade") or 0) >= 0.5]
        return {"n": len(ok), "clade_differs": len(disc) / len(ok) if ok else None,
                "strong_alternative": len(strong) / len(ok) if ok else None,
                "bp": sum(_f(r, "length") for r in ok)}
    flagged = [r for r in rows if r["decision"].startswith("REMOVE") or r["decision"] == "KEEP_CAPPED"]
    out = collections.OrderedDict()
    out["flagged"] = stat(flagged)
    for d in ("KEEP_OWN", "KEEP_NO_EVIDENCE", "KEEP_AMBIGUOUS"):
        out[d] = stat([r for r in rows if r["decision"] == d])
    for rk in ("species", "genus", "family", "order", "class", "phylum", "domain", "none"):
        out[f"flagged, competitor shares {rk}"] = stat([r for r in flagged
                                                        if r["comp_shared_rank"] == rk])
    return out


if __name__ == "__main__":
    res = summarize(C.read_tsv(sys.argv[1]))
    for k, v in res.items():
        if v["n"]:
            print(f"{k:40s} n={v['n']:5d}  clade differs {v['clade_differs']:6.1%}  "
                  f"strong alternative {v['strong_alternative']:6.1%}  ({v['bp'] / 1e6:.2f} Mbp)")
