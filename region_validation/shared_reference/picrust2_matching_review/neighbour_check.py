"""Post hoc, descriptive: does PICRUSt2's placement pick a different / better nearest
neighbour than prFBA's identity ranking?  Controlled shared-reference benchmark,
leave-genus-out, density 1.0, EC space.  Read-only on the benchmark artefacts.

Gate: recompute base_nn1 (rank1_genome copy) and picrust2 F1 per cell from the panel
EC cache and require agreement with cells.csv.gz before trusting the new column.
"""
import json, gzip, os, sys
import numpy as np, pandas as pd

D = os.path.expanduser("~/Documents/prFBA/region_validation/shared_reference/data")


def norm_ec(e):
    e = str(e).strip()
    if e.upper().startswith("EC:"):
        e = e[3:].strip()
    return None if ("-" in e or not e) else e


uni = json.load(open(f"{D}/panel_ec_universe.json"))
U = set(norm_ec(e) for e in uni["ec"]) - {None}
cache = json.load(open(f"{D}/_cache_panel_ec.json"))
EC = {g: frozenset(x for x in (norm_ec(e) for e in v["ec"]) if x in U) for g, v in cache.items()}


def prf(t, p):
    if not t:
        return None
    if not p:
        return (0.0, 0.0, 0.0)
    tp = len(t & p)
    r = tp / len(t); pr = tp / len(p)
    f = 0.0 if tp == 0 else 2 * pr * r / (pr + r)
    return (pr, r, f)


cols = ["amplicon", "md5", "domain", "src_genome_id", "fold", "density", "arm", "space",
        "outcome", "abstained", "f1", "precision", "recall", "n_pred", "f1_accessory", "n_reps",
        "rank1_identity"]
c = pd.read_csv(f"{D}/cells.csv.gz", usecols=cols, low_memory=False,
                dtype={"src_genome_id": str, "md5": str})
c = c[(c.space == "ec") & (c.density == 1.0)]
arms = ["picrust2", "base_nn1", "base_constant", "prfba_legacy", "prfba_legacy_forced",
        "prfba_exact_tie"]
c = c[c.arm.isin(arms)]
scored = c[c.arm == "picrust2"]
scored = scored[~scored.outcome.str.startswith("unscoreable")]
keys = scored[["amplicon", "md5", "domain", "src_genome_id", "fold"]].copy()
print("scoreable cells (picrust2 row):", len(keys))

# PICRUSt2 closest tip + EC prediction per (md5, domain), prFBA rank1 per md5
p2 = {}
pf = {}
for fold in sorted(keys.fold.unique()):
    for dom in ("bac", "arc"):
        fn = f"{D}/picrust2/f{int(fold):02d}_{dom}_d100/predictions.json"
        pr = json.load(open(fn))["pred"]
        for md5, r in pr.items():
            p2[(int(fold), md5, dom)] = (r.get("closest_reference_genome", "")[2:],
                                         frozenset(x for x in (norm_ec(e) for e in r["ec"]) if x in U),
                                         r.get("nsti"))
    fn = f"{D}/prfba/f{int(fold):02d}_d100_forced/predictions.json"
    pr = json.load(open(fn))["pred"]["legacy_forced"]
    for md5, r in pr.items():
        pf[(int(fold), md5)] = (r.get("rank1_genome") or "", r.get("rank1_identity"))

dmap = {"Bacteria": "bac", "Archaea": "arc"}
rows = []
for k in keys.itertuples(index=False):
    t = EC.get(k.src_genome_id, frozenset())
    fold = int(k.fold)
    clo, p2ec, nsti = p2.get((fold, k.md5, dmap.get(k.domain, "")), ("", None, None))
    r1, r1id = pf.get((fold, k.md5), ("", None))
    rows.append(dict(amplicon=k.amplicon, closest=clo, rank1=r1, rank1_id=r1id, nsti=nsti,
                     f_place=(prf(t, EC.get(clo, frozenset())) or (None,) * 3)[2] if clo else 0.0,
                     pr_place=(prf(t, EC.get(clo, frozenset())) or (None,) * 3)[0] if clo else None,
                     f_nn1_re=(prf(t, EC.get(r1, frozenset())) or (None,) * 3)[2] if r1 else 0.0,
                     f_p2_re=(prf(t, p2ec) or (None,) * 3)[2] if p2ec is not None else None,
                     n_truth=len(t)))
R = pd.DataFrame(rows).set_index("amplicon")

W = c.pivot_table(index="amplicon", columns="arm", values="f1", aggfunc="first")
A = c.pivot_table(index="amplicon", columns="arm", values="abstained", aggfunc="first")
Pp = c.pivot_table(index="amplicon", columns="arm", values="precision", aggfunc="first")
Fa = c.pivot_table(index="amplicon", columns="arm", values="f1_accessory", aggfunc="first")
R = R.join(W.add_prefix("f1_")).join(A.add_prefix("abs_")).join(Pp.add_prefix("P_")).join(Fa.add_prefix("acc_"))

# ---- gate
d_nn1 = (R.f_nn1_re - R.f1_base_nn1.fillna(0)).abs()
d_p2 = (R.f_p2_re - R.f1_picrust2.fillna(0)).abs()
print("GATE nn1 recompute: max |diff| %.2e, cells >1e-4: %d / %d" % (d_nn1.max(), (d_nn1 > 1e-4).sum(), len(R)))
print("GATE picrust2 recompute: max |diff| %.2e, cells >1e-4: %d / %d" % (d_p2.max(), (d_p2 > 1e-4).sum(), len(R)))
print("     mean F1: nn1 cells %.4f recompute %.4f | picrust2 cells %.4f recompute %.4f" % (
    R.f1_base_nn1.fillna(0).mean(), R.f_nn1_re.mean(), R.f1_picrust2.fillna(0).mean(), R.f_p2_re.mean()))

# ---- neighbour agreement and placement-copy score
same = R.closest == R.rank1
print("\nclosest tip == prFBA rank1 genome: %.3f of %d cells" % (same.mean(), len(R)))
print("missing closest tip: %d" % (R.closest == "").sum())
print("population F1 (all scoreable cells):")
print("  picrust2 (HSP)          %.4f" % R.f1_picrust2.fillna(0).mean())
print("  copy PICRUSt2 closest   %.4f  (precision on answered %.4f)" % (R.f_place.fillna(0).mean(), R.pr_place.mean()))
print("  copy prFBA rank1 (nn1)  %.4f" % R.f1_base_nn1.fillna(0).mean())
print("  prfba_legacy_forced     %.4f" % R.f1_prfba_legacy_forced.fillna(0).mean())
dis = ~same
print("on the %d cells where the neighbours differ: closest-copy %.4f  nn1 %.4f  picrust2 %.4f" % (
    dis.sum(), R.f_place[dis].fillna(0).mean(), R.f1_base_nn1[dis].fillna(0).mean(), R.f1_picrust2[dis].fillna(0).mean()))
print("on the %d cells where they agree: copy %.4f  picrust2 %.4f" % (
    same.sum(), R.f1_base_nn1[same].fillna(0).mean(), R.f1_picrust2[same].fillna(0).mean()))

# ---- below the family floor: what beats a forced copy?
ab = R.abs_prfba_legacy == 1
print("\nprfba_legacy abstained cells: %d" % ab.sum())
for nm in ["f1_picrust2", "f1_base_constant", "f1_prfba_legacy_forced", "f1_base_nn1", "f_place"]:
    print("  %-24s %.4f" % (nm, R[nm][ab].fillna(0).mean()))

# ---- accessory-EC F1 on the matched answered cells (training-panel prevalence 0.05-0.95)
m = (R.abs_prfba_legacy == 0)
print("\nmatched answered cells %d; mean f1_accessory: picrust2 %.4f legacy %.4f nn1 %.4f; precision picrust2 %.4f legacy %.4f nn1 %.4f" % (
    m.sum(), R.acc_picrust2[m].mean(), R.acc_prfba_legacy[m].mean(), R.acc_base_nn1[m].mean(),
    R.P_picrust2[m].mean(), R.P_prfba_legacy[m].mean(), R.P_base_nn1[m].mean()))

# ---- gap by rank1 identity (prFBA's own confidence axis)
bins = [0, 0.865, 0.90, 0.93, 0.945, 0.96, 0.975, 0.987, 1.01]
R["idbin"] = pd.cut(R.rank1_id.astype(float), bins, right=False)
g = R.groupby("idbin", observed=True).agg(n=("f1_picrust2", "size"),
                                          picrust2=("f1_picrust2", lambda s: s.fillna(0).mean()),
                                          legacy_forced=("f1_prfba_legacy_forced", lambda s: s.fillna(0).mean()),
                                          nn1=("f1_base_nn1", lambda s: s.fillna(0).mean()),
                                          constant=("f1_base_constant", lambda s: s.fillna(0).mean()),
                                          same_nb=("closest", lambda s: 0))
g["same_nb"] = R.assign(s=same).groupby("idbin", observed=True).s.mean()
print("\nby prFBA rank1 identity:\n", g.round(4).to_string())
R.to_csv(sys.argv[1] if len(sys.argv) > 1 else "neighbour_check_cells.csv.gz")  # per-cell table (3.4 MB); not kept in the repo

# ---- density slopes (population, coverage, conditional) per log10 reference tips
d = pd.read_csv(f"{D}/cells.csv.gz", usecols=["amplicon", "density", "arm", "space", "outcome", "f1", "abstained"],
                low_memory=False)
d = d[(d.space == "ec") & d.arm.isin(["picrust2", "base_nn1", "prfba_legacy", "prfba_exact_tie", "base_clade_max"])
      & ~d.outcome.str.startswith("unscoreable")]
tips = {0.25: 1774, 0.5: 3548.6, 1.0: 7097.6}   # summary_genus.json arms.*.ec.by_density n_tips
g = d.assign(f=d.f1.fillna(0)).groupby(["arm", "density"]).agg(
    pop=("f", "mean"), cov=("abstained", lambda s: 1 - s.mean()), cond=("f1", "mean"), n=("f", "size")).reset_index()
print("\n", g.round(4).to_string())
for arm, s in g.groupby("arm"):
    x = np.log10([tips[v] for v in s.density])
    print(arm, "slope pop %.4f cond %.4f cov %.4f per log10 tips" % (
        np.polyfit(x, s["pop"], 1)[0], np.polyfit(x, s["cond"], 1)[0], np.polyfit(x, s["cov"], 1)[0]))
