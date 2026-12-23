#!/usr/bin/env python
"""Planted-benchmark table of the variants scored so far, with the precision of what each one removes beyond production's rule (marginal precision).
usage: planted_table.py [VARIANT ...]"""
from planted import *


def main(vs):
    m = manifest(); R = []
    for st in ("planted", "planted_noref", "planted_hard"):
        b = pd.read_csv(f"{OUT}/planted/{st}.prod.tsv", sep="\t"); b = b[b.dose > 0]; T0, F0 = b.tp_bp.sum(), b.fp_bp.sum() + b.base_bp.sum()
        for v in vs or sorted({os.path.basename(p).split(".")[1] for p in glob.glob(f"{OUT}/planted/{st}.*.tsv")}):
            p = f"{OUT}/planted/{st}.{v}.tsv"
            if not os.path.exists(p): continue
            x = pd.read_csv(p, sep="\t"); y = x[x.dose > 0]; s = score(x.join(m[["relation", "recipient", "sample"]], on="chimera")); dt, df = y.tp_bp.sum() - T0, y.fp_bp.sum() + y.base_bp.sum() - F0
            R.append(dict(set=st, variant=v, bp_prec=s["bp_prec"], bp_rec=s["bp_rec"], prec=s["prec"], rec=s["rec"], rec_same_genus=s.get("rec_same_genus"), min_class_prec=min([z for k, z in s.items() if k.startswith("prec_")]), dose0_lost=s["dose0_bp_removed"], marg_mbp=(dt + df) / 1e6, marg_prec=dt / (dt + df) if dt + df > 0 else None))
    pd.set_option("display.width", 220); d = pd.DataFrame(R); d.to_csv(f"{OUT}/planted_table.tsv", sep="\t", index=False); print(d.round(3).to_string(index=False))


if __name__ == "__main__": main(sys.argv[1:])
