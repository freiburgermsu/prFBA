"""F17: metabolic models from the true genome vs the probabilistic genome (sec:gemflux).

Reads gem_flux_validation/data/main/{cells.csv,summary.json} (score.py) and writes
out/F17_gem_flux.pdf (+ .png). Three panels, one y-axis each:
  (A) growth phenotype: Jaccard of the growth-positive Biolog media sets, per arm
  (B) flux: signed Ruzicka similarity of the glucose pFBA internal fluxes, per arm
  (C) gene capture against growth phenotype: PGFam F1 vs Biolog Jaccard per cell
Palette: the validated manuscript triple (#0072B2 / #B07600 / #009E73; see
mag/plot_results_d100.py) plus neutral grey for the null baselines. Marker shape carries
the arm family as well as hue.
"""
import argparse
import csv
import json
import os
import statistics

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RUN = os.path.join(HERE, "..", "..", "gem_flux_validation", "data", "main")
OUT_DIR = os.path.join(HERE, "..", "out")
BLUE, ORANGE, GREEN = "#0072B2", "#B07600", "#009E73"
INK, MUTED, GRID, NULLC = "#1a1a1a", "#555555", "#d8d8d8", "#8a8a8a"

# (arm, label, colour, marker); self-included arms are the near-ceiling reference
ARMS = [("s16_fl_incl", "FL\nincl.", BLUE, "o"), ("s16_v4_incl", "V4\nincl.", ORANGE, "s"),
        ("s16_fl_excl", "FL\nexcl.", BLUE, "o"), ("s16_v4_excl", "V4\nexcl.", ORANGE, "s"),
        ("mag_c100_excl", "MAG\n100%", GREEN, "D"), ("mag_c50_excl", "MAG\n50%", GREEN, "D"),
        ("null_family", "same\nfamily", NULLC, "v"), ("null_template", "same\ntemplate", NULLC, "^")]


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def style(ax, title, ylab):
    ax.set_title(title, fontsize=9.5, color=INK, loc="left", pad=8)
    ax.set_ylabel(ylab, fontsize=8.5)
    ax.set_ylim(-0.03, 1.05)
    ax.grid(True, color=GRID, lw=0.6, axis="y")
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_linewidth(0.8)


def strip(ax, cells, metric, summ):
    xs = list(range(len(ARMS)))
    for x, (arm, lab, col, mk) in zip(xs, ARMS):
        ys = [fnum(c[metric]) for c in cells if c["arm"] == arm and c["status"] == "ok"]
        ys = [y for y in ys if y is not None]
        if not ys:
            continue
        # deterministic jitter by rank, so the figure is reproducible
        n = len(ys)
        jit = [((i * 0.618034) % 1.0 - 0.5) * 0.46 for i in range(n)]
        ax.scatter([x + j for j in jit], ys, s=7, color=col, alpha=0.28, lw=0, zorder=2)
        q = statistics.quantiles(ys, n=4) if n >= 4 else [min(ys), statistics.median(ys), max(ys)]
        med = statistics.median(ys)
        ax.plot([x, x], [q[0], q[2]], color=INK, lw=2.2, zorder=3, solid_capstyle="butt")
        ax.scatter([x], [med], s=46, marker=mk, color="white", edgecolor=col, lw=1.8, zorder=4)
        ax.text(x, 1.035, "%.2f" % med, ha="center", va="bottom", fontsize=7.0, color=INK)
    ns = [sum(1 for c in cells if c["arm"] == a[0] and c["status"] == "ok"
              and fnum(c[metric]) is not None) for a in ARMS]
    ax.set_xticks(xs)
    ax.set_xticklabels(["%s\nn=%d" % (a[1], n) for a, n in zip(ARMS, ns)], fontsize=7.2)
    ax.set_xlim(-0.6, len(ARMS) - 0.4)
    ax.axvline(1.5, color=GRID, lw=0.8, zorder=1)
    ax.axvline(5.5, color=GRID, lw=0.8, zorder=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", default=RUN)
    ap.add_argument("--out", default=OUT_DIR)
    args = ap.parse_args()
    cells = list(csv.DictReader(open(os.path.join(args.run, "cells.csv"))))
    summ = json.load(open(os.path.join(args.run, "summary.json")))
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                         "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                         "figure.facecolor": "white", "axes.facecolor": "white",
                         "svg.fonttype": "none", "pdf.fonttype": 42})
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1),
                             gridspec_kw={"width_ratios": [1.15, 1.15, 0.9]})
    ax = axes[0]
    strip(ax, cells, "biolog_jaccard", summ)
    style(ax, "A  Growth phenotype on %d Biolog media" % summ["meta"]["n_biolog_scored_media"],
          "Jaccard of growth-positive media (vs truth model)")
    ax = axes[1]
    strip(ax, cells, "flux_glc_internal", summ)
    style(ax, "B  Internal fluxes on glucose (pFBA)",
          "signed Ruzicka similarity (vs truth model)")
    ax = axes[2]
    rho = summ["f1_spearman"]
    for arm, lab, col, mk in ARMS:
        if arm.endswith("_incl") or arm == "mag_c50_excl":
            continue
        pts = [(fnum(c["pgfam_f1"]), fnum(c["biolog_jaccard"])) for c in cells
               if c["arm"] == arm and c["status"] == "ok"]
        pts = [(a, b) for a, b in pts if a is not None and b is not None]
        if not pts:
            continue
        r = (rho.get(arm) or {}).get("biolog_jaccard") or {}
        rtxt = ("  $\\rho$=%.2f" % r["rho"]) if r.get("rho") is not None else ""
        ax.scatter([a for a, _ in pts], [b for _, b in pts], s=11, marker=mk, color=col,
                   alpha=0.45, lw=0, label=lab.replace("\n", " ") + rtxt + " (n=%d)" % len(pts),
                   zorder=2)
    style(ax, "C  Gene capture vs growth phenotype", "Biolog Jaccard (vs truth model)")
    ax.set_xlabel("PGFam F1 of the selected references", fontsize=8.5)
    ax.set_xlim(-0.03, 1.03)
    pr = summ["f1_spearman_pooled_excl_and_nulls"]["biolog_jaccard"]
    # headroom above 1.0 holds the legend, so it never covers a point
    ax.set_ylim(-0.03, 1.42)
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    leg = ax.legend(frameon=False, fontsize=6.4, loc="upper left", ncol=2, handletextpad=0.2,
                    columnspacing=0.8, borderaxespad=0.15,
                    title="Spearman, all plotted: $\\rho$=%.2f (n=%d)"
                    % (pr["rho"], pr["n"]) if pr.get("rho") is not None else None,
                    title_fontsize=6.8, alignment="left")
    leg.get_title().set_color(MUTED)
    meta = summ["meta"]
    fig.suptitle("Metabolic models from each organism's true genome and from the probabilistic "
                 "genome prFBA builds for it (%d scoreable organisms)"
                 % meta["org_status"].get("ok", 0), fontsize=10.5, y=1.0, x=0.008, ha="left",
                 color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    os.makedirs(args.out, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(args.out, "F17_gem_flux." + ext), dpi=200,
                    bbox_inches="tight")
    print("wrote", os.path.join(args.out, "F17_gem_flux.pdf"))


if __name__ == "__main__":
    main()
