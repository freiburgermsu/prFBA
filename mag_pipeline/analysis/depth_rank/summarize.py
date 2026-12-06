#!/usr/bin/env python3
"""Summarise results/*.json from depth_rank.py into tables, a figure and SUMMARY.md (PLAN.md readouts)."""
import glob, json, os
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); R = HERE + "/results"
RANKS = ["Genus", "Family", "Order", "Class", "Phylum"]
rows, rk = [], []
for p in sorted(glob.glob(R + "/*.json")):
    r = json.load(open(p)); sp = r["spec"]; name = sp["name"]
    base = dict(job=name, type=sp["type"], f=sp.get("f"), rows_kept=r["rows_kept"], read_pairs_kept=r["read_pairs_kept"],
                informative=r["informative"])
    v0 = r["variants"]["V0"]
    for v, d in r["variants"].items():
        if "same_as" in d:
            d = dict(v0, k0_min_best=d["k0_min_best"]); same = d.get("same_as", "V0")
        rows.append(dict(base, variant=v, **{k: d[k] for k in ("k0", "k", "k0_min_best", "purity", "completeness", "ari", "n_clusters",
                                                                  "n_eligible", "organisms_present", "organisms_leading",
                                                                  "eligible_per_organism", "N_read_pairs_clustered")},
                         **{k: d[k] for k in d if k.startswith("cover90")}))
        for rank in RANKS:
            x = d["ranks"][rank]
            rk.append(dict(base, variant=v, rank=rank, method="clusters", units=x["top_units"], tp=x["top_tp"], na=x["top_na"],
                           n_true=x["n_true_named"]))
            if v == "V0":
                for tag, b in x["besthit"].items():
                    rk.append(dict(base, variant="besthit", rank=rank, method=f"besthit_{tag}", units=b["units"], tp=b["tp"],
                                   na=None, n_true=x["n_true_named"], min_pairs=b["min_pairs"]))
        # organism level (clusters: eligible clusters vs organisms present; best hit not defined at organism level)
        rk.append(dict(base, variant=v, rank="Organism", method="clusters", units=d["n_eligible"], tp=d["organisms_leading"],
                       na=None, n_true=d["organisms_present"]))
S = pd.DataFrame(rows); K = pd.DataFrame(rk)
K["ratio"] = K.units / K.n_true; K["recall"] = K.tp / K.n_true; K["precision"] = K.tp / K.units.where(K.units > 0)
S.to_csv(R + "/summary.tsv", sep="\t", index=False); K.to_csv(R + "/ranks.tsv", sep="\t", index=False)

# ---- figure: units per true taxon vs informative fragments, one panel per level ----
D = K[K.type == "depth"].copy()
levels = ["Organism"] + RANKS
series = [("clusters", "V0", "#257de0", "clusters, production rule (k0 from neighbourhoods with ≥ 10 best hits)"),
          ("besthit_ge10", "besthit", "#f47230", "best hit, taxa with ≥ 10 read pairs"),
          ("besthit_ge0.1pct", "besthit", "#00b894", "best hit, taxa with ≥ 0.1% of the read pairs in eligible clusters"),
          ("clusters", "V1", "#f2a600", "clusters, k0 threshold scaled with depth (V1)")]
fig, axs = plt.subplots(1, len(levels), figsize=(16, 4.3), sharey=True)
for ax, lev in zip(axs, levels):
    for meth, var, col, lab in series:
        q = D[(D["rank"] == lev) & (D.method == meth) & (D.variant == var)]
        if q.empty: continue
        g = q.groupby("informative").ratio.mean().sort_index()
        agg = q.groupby("f").agg(x=("informative", "mean"), y=("ratio", "mean"), lo=("ratio", "min"), hi=("ratio", "max")).sort_values("x")
        ax.plot(agg.x, agg.y, "-o", color=col, ms=4, lw=2, label=lab)
        ax.fill_between(agg.x, agg.lo, agg.hi, color=col, alpha=0.15, lw=0)
    ax.axhline(1, color="#10131a", lw=1, ls=":")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_title(lev if lev != "Organism" else "Organism (clusters only)", fontsize=10)
    ax.set_xlabel("informative fragments", fontsize=8.5); ax.tick_params(labelsize=8)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
axs[0].set_ylabel("units counted per true taxon present", fontsize=9)
axs[-1].legend(fontsize=8, frameon=False, loc="upper left", bbox_to_anchor=(1.02, 1.0))
fig.suptitle("Depth, not rank, sets how many units the data yields: count ÷ truth across subsampled depths (FULL design; mean of 2 draws, band = range)",
             fontsize=10.5, x=0.01, ha="left")
plt.tight_layout(rect=(0, 0, 1, 0.94)); fig.savefig(HERE + "/depth_rank.png", dpi=150); plt.close(fig)

# ---- SUMMARY.md ----
def tab(df, cols, fmt=None):
    fmt = fmt or {}
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in df.iterrows():
        out.append("| " + " | ".join((fmt[c](r[c]) if c in fmt else str(r[c])) for c in cols) + " |")
    return "\n".join(out)
v0 = S[S.variant == "V0"].sort_values(["type", "informative"], ascending=[True, False])
lines = ["# Depth versus rank: results", "", f"Jobs: {S.job.nunique()} ({', '.join(sorted(S.job.unique()))}).", ""]
lines += ["## V0 (production rule) by job", "", tab(v0, ["job", "informative", "k0", "k", "n_eligible", "organisms_present", "organisms_leading",
                                                         "eligible_per_organism", "purity", "ari"]), ""]
for var in ("V0", "V1", "V2", "V3"):
    piv = K[(K.method == "clusters") & (K.variant == var)].pivot_table(index=["job", "informative"], columns="rank", values="ratio").reset_index()
    piv = piv.sort_values("informative", ascending=False)
    lines += [f"## Clusters ({var}): units per true taxon (Organism = eligible clusters / organisms present)", "",
              tab(piv, ["job", "informative"] + levels, {c: (lambda x: f"{x:.2f}") for c in levels}), ""]
for meth in ("besthit_t0", "besthit_ge10", "besthit_ge0.1pct"):
    pv = K[K.method == meth].pivot_table(index=["job", "informative"], columns="rank", values="ratio").reset_index().sort_values("informative", ascending=False)
    lines += [f"## {meth}: units per true taxon", "", tab(pv, ["job", "informative"] + RANKS, {c: (lambda x: f"{x:.2f}") for c in RANKS}), ""]
    pr = K[K.method == meth].copy(); pr["pr"] = pr.apply(lambda r: f"{int(r.tp)}/{int(r.units)}/{int(r.n_true)}", axis=1)
    pv2 = pr.pivot_table(index=["job", "informative"], columns="rank", values="pr", aggfunc="first").reset_index().sort_values("informative", ascending=False)
    lines += [f"{meth}: right / counted / true named taxa", "", tab(pv2, ["job", "informative"] + RANKS), ""]
vv = S.sort_values(["job", "variant"])
lines += ["## Variants", "", tab(vv, ["job", "variant", "k0_min_best", "k0", "k", "n_eligible", "eligible_per_organism", "organisms_leading", "purity", "ari"]), ""]
# PLAN readouts not in the tables above: completeness and the 90% cover of each group's clustered read pairs (V0)
CV = S[S.variant == "V0"].sort_values("informative", ascending=False)
lines += ["", "## V0: completeness and 90% cover by job (medians over organisms; with a relative / without one)", "",
          "| job | informative | purity | completeness | ari | organisms leading / present | clusters holding 90% | best-hit genomes holding 90% |",
          "|---|---|---|---|---|---|---|---|"]
for _, r in CV.iterrows():
    lines.append(f"| {r.job} | {int(r.informative)} | {r.purity:.4f} | {r.completeness:.4f} | {r.ari:.4f} | {int(r.organisms_leading)} / {int(r.organisms_present)} | "
                 f"{r.cover90_clusters_related_median:g} / {r.cover90_clusters_norelative_median:g} | {r.cover90_best_genomes_related_median:g} / {r.cover90_best_genomes_norelative_median:g} |")
open(HERE + "/results/SUMMARY.md", "w").write("\n".join(lines) + "\n")
print("wrote", R + "/summary.tsv", R + "/ranks.tsv", HERE + "/depth_rank.png", R + "/SUMMARY.md", "jobs", S.job.nunique())

# ---- page export: depth series per level, richness control, variants at full depth ----
SITE = os.path.join(os.path.dirname(HERE), "hitspace", "site")
out = {"levels": levels, "series": [], "richness": [], "variants_full": [], "cover": []}
for meth, var, col, lab in series:
    for lev in levels:
        q = D[(D["rank"] == lev) & (D.method == meth) & (D.variant == var)]
        if q.empty: continue
        agg = q.groupby("f").agg(x=("informative", "mean"), y=("ratio", "mean"), lo=("ratio", "min"), hi=("ratio", "max"),
                                 units=("units", "mean"), tp=("tp", "mean"), n_true=("n_true", "mean"), n=("job", "count")).reset_index().sort_values("x")
        out["series"].append(dict(method=meth, variant=var, label=lab, level=lev,
                                  pts=[{k: (round(float(v), 4) if isinstance(v, (float, np.floating)) else int(v)) for k, v in r.items()} for r in agg.to_dict("records")]))
for _, r in S[S.type.isin(["richness40", "richness_match"]) & (S.variant == "V0")].sort_values("job").iterrows():
    kk = K[(K.job == r.job) & (K.variant == "V0") & (K.method == "clusters")].set_index("rank")
    bh = K[(K.job == r.job) & (K.method == "besthit_ge0.1pct")].set_index("rank")
    out["richness"].append(dict(job=r.job, type=r.type, rows=int(r.rows_kept), informative=int(r.informative), organisms=int(r.organisms_present),
                                eligible=int(r.n_eligible), per_org=float(r.eligible_per_organism), purity=float(r.purity), ari=float(r.ari),
                                genus_ratio=float(kk.loc["Genus", "ratio"]), family_ratio=float(kk.loc["Family", "ratio"]),
                                genus_true=int(kk.loc["Genus", "n_true"]), family_true=int(kk.loc["Family", "n_true"]),
                                bh_family=f'{int(bh.loc["Family", "tp"])}/{int(bh.loc["Family", "units"])}/{int(bh.loc["Family", "n_true"])}'))
for _, r in S[(S.job == "depth_f1_r0")].sort_values("variant").iterrows():
    kk = K[(K.job == r.job) & (K.variant == r.variant) & (K.method == "clusters")].set_index("rank")
    out["variants_full"].append(dict(variant=r.variant, k0_min_best=int(r.k0_min_best), k0=int(r.k0), k=int(r.k), eligible=int(r.n_eligible),
                                     leading=int(r.organisms_leading), purity=float(r.purity), ari=float(r.ari),
                                     genus=f'{int(kk.loc["Genus", "units"])}', family=f'{int(kk.loc["Family", "units"])}',
                                     genus_ratio=float(kk.loc["Genus", "ratio"]), family_ratio=float(kk.loc["Family", "ratio"])))
for _, r in S[(S.variant == "V0") & (S.type == "depth")].sort_values("informative", ascending=False).iterrows():
    out["cover"].append(dict(job=r.job, f=float(r.f), informative=int(r.informative), eligible=int(r.n_eligible),
                             per_org=float(r.eligible_per_organism), purity=float(r.purity), completeness=float(r.completeness),
                             ari=float(r.ari), leading=int(r.organisms_leading), present=int(r.organisms_present),
                             cl_rel=float(r.cover90_clusters_related_median), cl_no=float(r.cover90_clusters_norelative_median),
                             g_rel=float(r.cover90_best_genomes_related_median), g_no=float(r.cover90_best_genomes_norelative_median)))
json.dump(out, open(SITE + "/depth.json", "w"), indent=0)
print("wrote", SITE + "/depth.json")
