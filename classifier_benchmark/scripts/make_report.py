#!/usr/bin/env python
"""make_report.py: tables and figures for the classifier benchmark from score_all.py's outputs.

Reads RESULTS/counts.csv, paired.csv, equivalence.json; writes RESULTS/tables/*.md|csv and
RESULTS/figures/*.png.  Panel results are averaged with equal weight (the three panels share
genomes, so they are not pooled); the min and max over panels are shown beside the mean.
Usage: make_report.py --results results
"""
from __future__ import annotations

import argparse
import json
import os

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

RANKS = ["Phylum", "Class", "Order", "Family", "Genus", "Species"]
MODES = ["include", "exclude_0.995", "exclude_0.987"]
MODE_LABEL = {"include": "include (self in reference)", "exclude_0.995": "exclude 0.995",
              "exclude_0.987": "exclude 0.987 (novel organism)"}
# method label in counts.csv -> display name; order = table order
METHODS = [
    ("prFBA_consensus_exacttie", "prFBA consensus (exact-tie, shipped)"),
    ("prFBA_anchor_exacttie", "prFBA anchor (exact-tie)"),
    ("prFBA_consensus_legacy", "prFBA consensus (legacy tree)"),
    ("prFBA_anchor_legacy", "prFBA anchor (legacy tree)"),
    ("rdp@0.8", "RDP naive Bayes, conf 0.8"),
    ("rdp@0.5", "RDP naive Bayes, conf 0.5"),
    ("q2nb@0.7", "QIIME 2 sklearn NB, conf 0.7"),
    ("q2nb_region@0.7", "QIIME 2 sklearn NB, region-trained, conf 0.7"),
    ("sintax@0.8", "SINTAX, cutoff 0.8"),
    ("sintax@0.5", "SINTAX, cutoff 0.5"),
    ("vsearch_consensus", "QIIME 2 VSEARCH consensus (0.51)"),
    ("vsearch_tophit", "VSEARCH top hit"),
    ("vsearch_consensus_noN", "  same, N-run references dropped"),
    ("vsearch_tophit_noN", "  top hit, N-run references dropped"),
    ("idtaxa@0.6", "IDTAXA, threshold 60"),
    ("idtaxa@0.5", "IDTAXA, threshold 50"),
    ("kraken2", "Kraken 2 (confidence 0)"),
    ("emu", "Emu, panel as one sample (FL only)"),
    ("emu_per_read", "Emu, one-read samples (FL only)"),
]
VALIDATION = [("rdp_official@0.8", "RDP 2.14 official, conf 0.8"), ("rdp_official@0.5", "RDP 2.14 official, conf 0.5"),
              ("sintax_official@0.8", "vsearch SINTAX official, 0.8"), ("sintax_official@0.5", "vsearch SINTAX official, 0.5"),
              ("q2nb_official@0.7", "QIIME 2 classify-sklearn official, conf 0.7"),
              ("vsearch_consensus_official", "QIIME 2 classify-consensus-vsearch official"),
              ("vsearch_consensus[emulated]", "VSEARCH consensus, masking emulation, E empty"),
              ("vsearch_tophit[emulated]", "VSEARCH top hit, masking emulation, E empty")]
# the QIIME 2 head-to-head section
QIIME = [("prFBA_consensus_exacttie", "prFBA consensus (exact-tie, shipped)"),
         ("prFBA_anchor_exacttie", "prFBA anchor (exact-tie)"),
         ("q2nb@0.7", "q2 classify-sklearn, full-reference trained"),
         ("q2nb_region@0.7", "q2 classify-sklearn, region-trained"),
         ("vsearch_consensus", "q2 classify-consensus-vsearch")]
PRFBA_COLOR, OTHER_COLOR = "#f47230", "#257de0"  # reference palette slots 2 and 1
OUTCOME_COLORS = ["#257de0", "#f47230", "#ec4647", "#f2a600", "#00b894"]  # TP MC OC UC TN


def rates(d):
    d = d.copy()
    called = d.TP + d.MC + d.OC
    d["pop_acc"] = d.TP / d.n
    d["acc_called"] = np.where(called > 0, d.TP / called.where(called > 0, 1), np.nan)
    d["coverage"] = called / d.n
    d["novel_aware"] = (d.TP + d.TN) / d.n
    for k in ("MC", "OC", "UC", "TN"):
        d[k + "_rate"] = d[k] / d.n
    return d


def panel_mean(d, keys):
    g = d.groupby(keys + ["panel"], as_index=False).sum(numeric_only=True)
    g = rates(g)
    cols = ["pop_acc", "acc_called", "coverage", "novel_aware", "MC_rate", "OC_rate", "UC_rate", "TN_rate", "n"]
    m = g.groupby(keys)[cols].agg(["mean", "min", "max"])
    m.columns = [f"{a}_{b}" for a, b in m.columns]
    return m.reset_index()


def fmt(mean, lo, hi, pct=True):
    if pd.isna(mean):
        return "–"
    f = (lambda x: f"{100 * x:.1f}") if pct else (lambda x: f"{x:.3f}")
    return f"{f(mean)} ({f(lo)}–{f(hi)})"


def md_table(df):
    cols = list(df.columns)
    out = ["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for _, r in df.iterrows():
        out.append("| " + " | ".join(str(r[c]) for c in cols) + " |")
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True)
    ap.add_argument("--region-summary", default=None, help="inputs/region_hash/summary.tsv")
    a = ap.parse_args()
    R = a.results
    os.makedirs(os.path.join(R, "tables"), exist_ok=True)
    os.makedirs(os.path.join(R, "figures"), exist_ok=True)
    c = pd.read_csv(os.path.join(R, "counts.csv"))
    md = []

    # ---- 1 headline: ALL regions, subset all, per mode x rank x method
    allr = c[(c.region == "ALL") & (c.subset == "all")]
    pm = panel_mean(allr, ["mode", "method", "rank"])
    pm.to_csv(os.path.join(R, "tables", "panel_means_all.csv"), index=False)
    for rank in ("Genus", "Species", "Family"):
        rows = []
        for lab, disp in METHODS:
            row = {"method": disp}
            for mode in MODES:
                x = pm[(pm.method == lab) & (pm["rank"] == rank) & (pm["mode"] == mode)]
                if len(x):
                    x = x.iloc[0]
                    row[f"{mode} pop. acc."] = fmt(x.pop_acc_mean, x.pop_acc_min, x.pop_acc_max)
                    row[f"{mode} acc. when called"] = fmt(x.acc_called_mean, x.acc_called_min, x.acc_called_max)
                else:
                    row[f"{mode} pop. acc."] = row[f"{mode} acc. when called"] = "not run"
            rows.append(row)
        md.append(f"### {rank}: population accuracy and accuracy when called, % (mean over 3 panels, min–max)\n\n"
                  + md_table(pd.DataFrame(rows)))

    # ---- 2 error decomposition (mean over panels), genus and species, each mode
    for rank in ("Genus", "Species"):
        rows = []
        for mode in MODES:
            for lab, disp in METHODS:
                x = pm[(pm.method == lab) & (pm["rank"] == rank) & (pm["mode"] == mode)]
                if not len(x):
                    continue
                x = x.iloc[0]
                rows.append({"mode": mode, "method": disp, "correct": f"{100 * x.pop_acc_mean:.1f}",
                             "misclassified (truth present)": f"{100 * x.MC_rate_mean:.1f}",
                             "overclassified (truth absent)": f"{100 * x.OC_rate_mean:.1f}",
                             "no call, truth present": f"{100 * x.UC_rate_mean:.1f}",
                             "no call, truth absent": f"{100 * x.TN_rate_mean:.1f}"})
        md.append(f"### {rank}: outcome shares, % of keys with a defined truth (mean over panels)\n\n"
                  + md_table(pd.DataFrame(rows)))

    # ---- 3 every rank, default configs, population accuracy (mean over panels)
    for mode in MODES:
        rows = []
        for lab, disp in METHODS:
            row = {"method": disp}
            for rank in RANKS:
                x = pm[(pm.method == lab) & (pm["rank"] == rank) & (pm["mode"] == mode)]
                row[rank] = f"{100 * x.iloc[0].pop_acc_mean:.1f}" if len(x) else "–"
            rows.append(row)
        md.append(f"### Population accuracy by rank, % — {mode}\n\n" + md_table(pd.DataFrame(rows)))

    # ---- 4 common support (keys whose prFBA masked record is not empty)
    com = c[(c.region == "ALL") & (c.subset == "common")]
    pmc = panel_mean(com, ["mode", "method", "rank"])
    rows = []
    for lab, disp in METHODS:
        row = {"method": disp}
        for mode in ("exclude_0.995", "exclude_0.987"):
            for rank in ("Genus", "Species"):
                x = pmc[(pmc.method == lab) & (pmc["rank"] == rank) & (pmc["mode"] == mode)]
                row[f"{mode} {rank}"] = f"{100 * x.iloc[0].pop_acc_mean:.1f}" if len(x) else "–"
        rows.append(row)
    md.append("### Common support: keys whose prFBA masked record keeps at least one hit, population accuracy %\n\n"
              + md_table(pd.DataFrame(rows)))
    rows = []
    for lab, disp in METHODS:
        row = {"method": disp}
        for mode in ("exclude_0.995", "exclude_0.987"):
            for rank in ("Genus", "Species"):
                x = pm[(pm.method == lab) & (pm["rank"] == rank) & (pm["mode"] == mode)]
                if len(x):
                    x = x.iloc[0]
                    row[f"{mode} {rank}: correct + correct no-call"] = f"{100 * x.novel_aware_mean:.1f}"
                    row[f"{mode} {rank}: over-classified"] = f"{100 * x.OC_rate_mean:.1f}"
                else:
                    row[f"{mode} {rank}: correct + correct no-call"] = row[f"{mode} {rank}: over-classified"] = "–"
        rows.append(row)
    md.append("### Novelty awareness, all keys: correct call or no call where the masked reference lacks the true "
              "taxon (TP + TN), and over-classification (a call where the true taxon is absent), % mean over panels"
              "\n\n" + md_table(pd.DataFrame(rows)))
    cln = c[(c.region == "ALL") & (c.subset == "clean")]
    if len(cln):
        pmk = panel_mean(cln, ["mode", "method", "rank"])
        rows = []
        for lab, disp in METHODS:
            row = {"method": disp}
            for mode in ("exclude_0.995", "exclude_0.987"):
                for rank in ("Genus", "Species"):
                    x = pmk[(pmk.method == lab) & (pmk["rank"] == rank) & (pmk["mode"] == mode)]
                    row[f"{mode} {rank}"] = f"{100 * x.iloc[0].pop_acc_mean:.1f}" if len(x) else "–"
            rows.append(row)
        md.append("### Sensitivity: keys with no exclusion-search canary miss (every prFBA record hit at >= tau "
                  "also found by vsearch), population accuracy %\n\n" + md_table(pd.DataFrame(rows)))

    # ---- 5 regions: genus population accuracy per region (mean over panels)
    reg = c[(c.region != "ALL") & (c.subset == "all") & (c["rank"] == "Genus")]
    pr = panel_mean(reg, ["mode", "method", "region"])
    regions = sorted(reg.region.unique(), key=lambda r: (r != "FullLength16S", r))
    for mode in ("include", "exclude_0.987"):
        rows = []
        for lab, disp in METHODS:
            row = {"method": disp}
            for rg in regions:
                x = pr[(pr.method == lab) & (pr.region == rg) & (pr["mode"] == mode)]
                row[rg] = f"{100 * x.iloc[0].pop_acc_mean:.1f}" if len(x) and x.iloc[0].n_mean > 0 else "–"
            rows.append(row)
        md.append(f"### Genus population accuracy by region, % — {mode}\n\n" + md_table(pd.DataFrame(rows)))

    # ---- 6 paired differences vs prFBA consensus (exact-tie), clustered CIs
    pf = os.path.join(R, "paired.csv")
    if os.path.exists(pf):
        p = pd.read_csv(pf)
        p = p[(p.reference == "prFBA_consensus_exacttie") & p["rank"].isin(["Genus", "Species"])]
        rows = []
        for lab, disp in METHODS[1:]:
            for mode in MODES:
                for rank in ("Genus", "Species"):
                    row = {"method": disp, "mode": mode, "rank": rank}
                    for sub, col in (("all", "all keys"), ("common", "common support")):
                        x = p[(p.method == lab) & (p["mode"] == mode) & (p["rank"] == rank) & (p.subset == sub)]
                        if sub == "common" and mode == "include":
                            row[col] = "= all keys"
                            continue
                        row[col] = " / ".join(f"{100 * e:+.1f} [{100 * lo:+.1f}, {100 * hi:+.1f}]"
                                              for e, lo, hi in zip(x.diff_pop_acc, x.ci_lo, x.ci_hi)) if len(x) else ""
                    if row["all keys"]:
                        rows.append(row)
        md.append("### Paired difference from prFBA consensus (exact-tie) in population accuracy, percentage "
                  "points [95% CI, bootstrap over source genomes], per panel (original / kmeans / random); "
                  "common support = keys whose prFBA masked record keeps at least one hit\n\n"
                  + md_table(pd.DataFrame(rows)))

    # ---- 7 validation rows
    rows = []
    for lab, disp in VALIDATION:
        for rank in ("Genus", "Species"):
            x = pm[(pm.method == lab) & (pm["rank"] == rank) & (pm["mode"] == "include")]
            if len(x):
                x = x.iloc[0]
                rows.append({"run": disp, "rank": rank, "pop. acc.": fmt(x.pop_acc_mean, x.pop_acc_min, x.pop_acc_max),
                             "acc. when called": fmt(x.acc_called_mean, x.acc_called_min, x.acc_called_max)})
    if rows:
        md.append("### Validation runs (include mode)\n\n" + md_table(pd.DataFrame(rows)))
    eq = os.path.join(R, "equivalence.json")
    if os.path.exists(eq):
        rows = []
        for k, rec in json.load(open(eq)).items():
            panel, m = k.split("|")
            for kk, v in rec.items():
                if kk.startswith("same_call_at_"):
                    rows.append({"port": m, "panel": panel, "threshold": kk[len("same_call_at_"):-len("_per_rank")],
                                 **{r: f"{100 * x:.2f}" for r, x in zip(["Kingdom"] + RANKS, v)}})
        md.append("### Port or emulation vs the official tool (include mode): % of keys with the same call\n\n"
                  + md_table(pd.DataFrame(rows)))

    # ---- 8 QIIME 2 head-to-head
    md.append("## QIIME 2 classifiers vs prFBA")
    for mode in MODES:
        rows = []
        for lab, disp in QIIME:
            row = {"method": disp}
            for rank in ("Family", "Genus", "Species"):
                x = pm[(pm.method == lab) & (pm["rank"] == rank) & (pm["mode"] == mode)]
                row[f"{rank} pop. acc."] = fmt(x.iloc[0].pop_acc_mean, x.iloc[0].pop_acc_min,
                                               x.iloc[0].pop_acc_max) if len(x) else "not run"
                row[f"{rank} when called"] = fmt(x.iloc[0].acc_called_mean, x.iloc[0].acc_called_min,
                                                 x.iloc[0].acc_called_max) if len(x) else "not run"
            rows.append(row)
        md.append(f"### QIIME 2 vs prFBA, {MODE_LABEL[mode]}: %, mean over panels (min–max)\n\n"
                  + md_table(pd.DataFrame(rows)))
    for mode in ("exclude_0.995", "exclude_0.987"):
        rows = []
        for lab, disp in QIIME:
            row = {"method": disp}
            for rank in ("Family", "Genus", "Species"):
                x = pmc[(pmc.method == lab) & (pmc["rank"] == rank) & (pmc["mode"] == mode)]
                row[f"{rank} pop. acc."] = f"{100 * x.iloc[0].pop_acc_mean:.1f}" if len(x) else "–"
                row[f"{rank} when called"] = f"{100 * x.iloc[0].acc_called_mean:.1f}" if len(x) else "–"
            rows.append(row)
        md.append(f"### QIIME 2 vs prFBA, {MODE_LABEL[mode]}, common support (prFBA record not emptied): "
                  f"%, mean over panels\n\n" + md_table(pd.DataFrame(rows)))
    if os.path.exists(pf):
        p = pd.read_csv(pf)
        p = p[p.reference == "prFBA_consensus_exacttie"]
        rows = []
        for lab, disp in QIIME[2:]:
            for mode in MODES:
                for sub in (("all",) if mode == "include" else ("all", "common")):
                    row = {"QIIME 2 method": disp, "mode": mode, "keys": {"all": "all", "common": "common support"}[sub]}
                    for rank in RANKS:
                        x = p[(p.method == lab) & (p["mode"] == mode) & (p["rank"] == rank) & (p.subset == sub)]
                        row[rank] = (" / ".join(f"{100 * e:+.1f}" + ("*" if lo > 0 or hi < 0 else "")
                                                for e, lo, hi in zip(x.diff_pop_acc, x.ci_lo, x.ci_hi))
                                     if len(x) else "–")
                    rows.append(row)
        md.append("### QIIME 2 minus prFBA consensus, population accuracy, percentage points per panel "
                  "(original / kmeans / random; * = 95% CI over source genomes excludes 0)\n\n"
                  + md_table(pd.DataFrame(rows)))
    for mode in MODES:
        rows = []
        for lab, disp in QIIME:
            row = {"method": disp}
            for rg in regions:
                x = pr[(pr.method == lab) & (pr.region == rg) & (pr["mode"] == mode)]
                row[rg] = f"{100 * x.iloc[0].pop_acc_mean:.1f}" if len(x) and x.iloc[0].n_mean > 0 else "–"
            rows.append(row)
        md.append(f"### QIIME 2 vs prFBA, genus population accuracy by region, % — {MODE_LABEL[mode]}\n\n"
                  + md_table(pd.DataFrame(rows)))
    if a.region_summary and os.path.exists(a.region_summary):
        rs = pd.read_csv(a.region_summary, sep="\t")
        md.append("### References kept by q2 extract-reads per region (region-trained classifier)\n\n"
                  + md_table(rs))
    with open(os.path.join(R, "tables", "report_tables.md"), "w") as fh:
        fh.write("\n\n".join(md) + "\n")

    # ---- figures
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": "#888888", "axes.labelcolor": "#191919", "xtick.color": "#444444",
                         "ytick.color": "#444444"})
    # figures leave out the N-run variants (identical to their parents) and Emu run on the panel as one sample
    # (an abundance estimator used as a per-sequence classifier; in the tables); Emu is full-length only
    skip = {"vsearch_consensus_noN", "vsearch_tophit_noN", "emu", "emu_per_read"}  # Emu: full-length table
    show = [m for m in METHODS if m[0] in set(pm.method) and m[0] not in skip]
    for rank in ("Genus", "Species"):
        fig, axes = plt.subplots(1, 3, figsize=(11, 0.32 * len(show) + 1.6), sharey=True)
        for ax, mode in zip(axes, MODES):
            for j, (lab, disp) in enumerate(show):
                g = allr[(allr.method == lab) & (allr["rank"] == rank) & (allr["mode"] == mode)]
                if not len(g):
                    continue
                g = rates(g.groupby("panel", as_index=False).sum(numeric_only=True))
                col = PRFBA_COLOR if lab.startswith("prFBA") else OTHER_COLOR
                y = len(show) - 1 - j
                ax.plot([g.pop_acc.min(), g.pop_acc.max()], [y, y], color=col, lw=2, alpha=0.5,
                        solid_capstyle="round")
                if mode != "include":
                    h = com[(com.method == lab) & (com["rank"] == rank) & (com["mode"] == mode)]
                    if len(h):
                        h = rates(h.groupby("panel", as_index=False).sum(numeric_only=True))
                        ax.plot(h.pop_acc.mean(), y, "o", ms=7, mfc="white", mec=col, mew=1.5, zorder=3)
                ax.plot(g.pop_acc.mean(), y, "o", color=col, ms=6, mec="white", mew=1, zorder=4)
            ax.set_title(MODE_LABEL[mode], fontsize=9)
            ax.set_xlim(0, 1)
            ax.grid(axis="x", color="#e5e5e5", lw=0.8)
            ax.set_axisbelow(True)
            ax.set_xlabel(f"{rank} population accuracy")
        axes[0].set_yticks(range(len(show)))
        axes[0].set_yticklabels([d for _, d in show][::-1])
        fig.suptitle(f"{rank}: share of keys with the correct {rank.lower()} called. Filled dot = mean of 3 panels, "
                     "bar = panel range, orange = prFBA.\nOpen circle = keys whose prFBA masked record keeps a hit "
                     "(common support). VSEARCH rows in the exclude panels are the masking emulation.",
                     fontsize=9, x=0.01, ha="left")
        fig.tight_layout()
        fig.savefig(os.path.join(R, "figures", f"pop_acc_{rank.lower()}.png"), dpi=200)
        plt.close(fig)
    # outcome decomposition, genus, novel-organism mode
    for rank in ("Genus", "Species"):
        mode = "exclude_0.987"
        rows = [(d, pm[(pm.method == lab) & (pm["rank"] == rank) & (pm["mode"] == mode)]) for lab, d in show]
        rows = [(d, x.iloc[0]) for d, x in rows if len(x)]
        if not rows:
            continue
        fig, ax = plt.subplots(figsize=(9, 0.32 * len(rows) + 1.3))
        parts = [("correct", "pop_acc_mean"), ("misclassified", "MC_rate_mean"), ("overclassified", "OC_rate_mean"),
                 ("no call, truth present", "UC_rate_mean"), ("no call, truth absent", "TN_rate_mean")]
        for j, (d, x) in enumerate(rows):
            left = 0.0
            y = len(rows) - 1 - j
            for (name, k), colr in zip(parts, OUTCOME_COLORS):
                ax.barh(y, x[k], left=left, color=colr, edgecolor="white", linewidth=1.5, height=0.7,
                        label=name if j == 0 else None)
                left += x[k]
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels([d for d, _ in rows][::-1])
        ax.set_xlim(0, 1)
        ax.set_xlabel(f"share of keys ({rank.lower()} truth defined)")
        ax.legend(ncol=5, fontsize=8, frameon=False, loc="lower center", bbox_to_anchor=(0.4, 1.0))
        fig.tight_layout()
        fig.savefig(os.path.join(R, "figures", f"outcomes_{rank.lower()}_exclude_0.987.png"), dpi=200)
        plt.close(fig)
    print("wrote", os.path.join(R, "tables", "report_tables.md"))


if __name__ == "__main__":
    main()
