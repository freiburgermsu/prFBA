"""Figure: CheckM2 completeness and contamination of every assessable greedy genome in the finished production
chains, with the pool cut-offs dashed (KEEP: completeness >= 50 and contamination < 10, plus a GUNC pass; HQ 90 / 5
dotted). Reads production/greedy_qc.tsv and production/summary.json (production_summary.py); writes
production/greedy_qc_distribution.png in the salterns brief deck's figure style.

  python -m mag_pipeline.analysis.cpg_pool.greedy_qc_figure
"""
import csv
import glob
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import font_manager  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "production")
for _f in glob.glob("/usr/share/fonts/truetype/crosextra/Carlito-*.ttf"):
    font_manager.fontManager.addfont(_f)
TEAL, ORANGE, DARK, SLATE, GRID, PAPER = "#028090", "#E8871A", "#10292E", "#5B7179", "#DCE6E6", "#FAFCFC"
plt.rcParams.update({
    "font.family": "Carlito", "font.size": 22, "axes.labelsize": 22, "xtick.labelsize": 20, "ytick.labelsize": 20,
    "legend.fontsize": 19, "axes.edgecolor": SLATE, "axes.labelcolor": DARK, "xtick.color": DARK, "ytick.color": DARK,
    "text.color": DARK, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 1.0, "axes.axisbelow": True, "figure.dpi": 120, "savefig.dpi": 120, "savefig.facecolor": PAPER,
    "figure.facecolor": PAPER, "axes.facecolor": PAPER,
})


def main():
    s = json.load(open(os.path.join(OUT, "summary.json")))
    rows = list(csv.DictReader(open(os.path.join(OUT, "greedy_qc.tsv")), delimiter="\t"))
    a = [r for r in rows if r["completeness"] not in ("", "None") and r["contamination"] not in ("", "None")]
    comp = np.array([float(r["completeness"]) for r in a])
    cont = np.array([float(r["contamination"]) for r in a])
    pooled = [r for r in a if r["outcome"].startswith("POOLED")]
    n_all, n_na = len(rows), sum(r["outcome"] == "NOT_ASSESSABLE" for r in rows)
    assert len(a) + n_na == n_all - (len(rows) - len(a) - n_na)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6.6), sharey=True,
                                   gridspec_kw={"width_ratios": [1.25, 1], "wspace": 0.08})
    bins = np.arange(0, 102, 2)
    ax1.hist(comp, bins=bins, color=TEAL, edgecolor=PAPER, linewidth=1.0)
    ax1.set_yscale("log")
    ax1.axvline(50, color=DARK, ls=(0, (6, 4)), lw=2.2)
    ax1.axvline(90, color=SLATE, ls=(0, (1.5, 3)), lw=2.0)
    ax1.set_xlim(0, 100)
    ax1.set_xlabel("CheckM2 completeness (%)")
    ax1.set_ylabel("greedy genomes")
    n50 = int((comp >= 50).sum())
    ax1.text(51.5, 3.5e4, "KEEP ≥ 50 %", va="top", fontsize=19)
    ax1.text(91, 2.2e4, "HQ\n≥ 90 %", va="top", fontsize=17, color=SLATE)

    cbins = np.arange(0, 62, 2)
    ax2.hist(np.clip(cont, 0, 60.9), bins=cbins, color=TEAL, edgecolor=PAPER, linewidth=1.0)
    ax2.axvline(10, color=DARK, ls=(0, (6, 4)), lw=2.2)
    ax2.axvline(5, color=SLATE, ls=(0, (1.5, 3)), lw=2.0)
    ax2.set_xlim(0, 62)
    ax2.set_xticks([0, 10, 20, 30, 40, 50, 60])
    ax2.set_xticklabels(["0", "10", "20", "30", "40", "50", "≥60"])
    ax2.set_xlabel("CheckM2 contamination (%)")
    n10 = int((cont < 10).sum())
    ax2.text(11.5, 3.5e4, "KEEP < 10 %", va="top", fontsize=19)
    for ax in (ax1, ax2):
        ax.set_ylim(0.8, 6e4)
        ax.grid(axis="x", visible=False)
    # the pooled genomes: ticks on the completeness axis, the one place they stand out
    for r in pooled:
        ax1.plot(float(r["completeness"]), 1.0, marker="v", ms=11, color=ORANGE, mec=PAPER, mew=1.5, clip_on=False,
                 zorder=5)
    ax1.plot(53.5, 1.2e3, marker="v", ms=11, color=ORANGE, mec=PAPER, mew=1.5, zorder=5)
    ax1.text(55.5, 1.2e3, f"{len(pooled)} pooled genomes", fontsize=18, color=DARK, va="center")
    fig.savefig(os.path.join(OUT, "greedy_qc_distribution.png"), bbox_inches="tight", pad_inches=0.15)
    print("assessable", len(a), "not assessable", n_na, "comp>=50", n50, "cont<10", n10, "pooled", len(pooled),
          "samples", s["_meta"]["n_samples"])


if __name__ == "__main__":
    main()
