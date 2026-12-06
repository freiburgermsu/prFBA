#!/usr/bin/env python3
"""Static figure of the hit-space map (reads from site/*, written by hitspace_prep.py)."""
import json, os, sys
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__)); S = HERE + "/site"
BLUE, ORANGE, INK, MUTED, BG_DOT = "#257de0", "#f47230", "#10131a", "#5b6170", "#d9dce1"
P = pd.read_csv(f"{S}/points.csv"); M = json.load(open(f"{S}/meta.json"))
O = pd.DataFrame(json.load(open(f"{S}/organisms.json"))).set_index("i")
P["rel"] = P.o.map(O.relative)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": "#c9ccd2",
                     "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK})
fig = plt.figure(figsize=(13.5, 8.6))
gs = fig.add_gridspec(3, 2, width_ratios=[1.55, 1], height_ratios=[1, 1, 0.62], left=0.02, right=0.985,
                      top=0.9, bottom=0.15, wspace=0.04, hspace=0.3)
axA = fig.add_subplot(gs[:, 0])
gB = gs[0, 1].subgridspec(1, 2, width_ratios=[1.7, 1], wspace=0.0); gC = gs[1, 1].subgridspec(1, 2, width_ratios=[1.7, 1], wspace=0.0)
axB = fig.add_subplot(gB[0]); axBt = fig.add_subplot(gB[1]); axC = fig.add_subplot(gC[0]); axCt = fig.add_subplot(gC[1])
for t in (axBt, axCt): t.axis("off")
gsD = gs[2, 1].subgridspec(1, 2, wspace=0.12); axD1 = fig.add_subplot(gsD[0]); axD2 = fig.add_subplot(gsD[1])
lim = (P.x.min() - 15, P.x.max() + 15), (P.y.min() - 15, P.y.max() + 15)
def frame(ax):
    ax.set_xlim(*lim[0]); ax.set_ylim(*lim[1]); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)
nrel = int((O.relative == 1).sum()); nno = int((O.relative == 0).sum())
for r, col in ((1, BLUE), (0, ORANGE)):
    q = P[P.rel == r]; axA.scatter(q.x, q.y, s=0.7, c=col, lw=0, alpha=0.55, rasterized=True)
frame(axA)
axA.set_title("A   Clustered read pairs and contigs, placed among the genomes they hit",
              loc="left", fontsize=11, fontweight="bold", color=INK, pad=4)
axA.legend(handles=[Line2D([], [], marker="o", ls="", color=BLUE, ms=6,
                           label=f"organism has a relative in the reference set ({nrel})"),
                    Line2D([], [], marker="o", ls="", color=ORANGE, ms=6,
                           label=f"no relative in the reference set ({nno})")],
           loc="upper left", bbox_to_anchor=(0.0, 0.925), frameon=False, fontsize=9, handletextpad=0.3, borderaxespad=0.2)
mc = M["median_cover90"]
axA.text(0.01, 0.985, "Organisms with a relative pile up in tight spots;\norganisms without one are spread over many genomes.",
         transform=axA.transAxes, fontsize=9.5, color=INK, va="top")
def exemplar(ax, axt, key, col, label):
    oi = M["exemplars"][key]; o = O.loc[oi]; sub = P[P.o == oi]
    ax.scatter(P.x, P.y, s=0.35, c=BG_DOT, lw=0, rasterized=True)
    big = o.top_clusters[0][0]
    oth = sub[sub.c != big]; mine = sub[sub.c == big]
    ax.scatter(oth.x, oth.y, s=2.2, c=INK, lw=0, alpha=0.75, rasterized=True)
    ax.scatter(mine.x, mine.y, s=2.2, c=col, lw=0, alpha=0.85, rasterized=True)
    frame(ax)
    sp_ = o.species if len(o.species) < 34 else o.species.split(" ")[0] + " sp."
    share = o.top_clusters[0][1] / o.pairs_clustered
    ax.set_title(f"{label}   {sp_} ({'has a relative' if key == 'relative' else 'no relative'})", loc="left",
                 fontsize=10.5, fontweight="bold")
    nohit = o.pairs_nohit / (o.pairs_nohit + o.pairs_clustered + o.pairs_uninf)
    txt = (f"{o.pairs_clustered:,} read pairs clustered\n({nohit:.0%} of its pooled\nread pairs had no hit)\n"
           f"90% of them: {o.cover90_genomes} genomes,\n{o.cover90_clusters} clusters\n"
           f"largest cluster (colour): {share:.0%}\nother clusters: black")
    axt.text(0.02, 0.5, txt, transform=axt.transAxes, fontsize=8.4, color=INK, va="center", linespacing=1.4)
    if key == "relative":
        cx, cy = np.median(mine.x), np.median(mine.y)
        ax.add_patch(plt.Circle((cx, cy), 38, fill=False, ec=INK, lw=0.9))
        ax.annotate("here", (cx - 30, cy - 28), (cx - 150, cy - 140), fontsize=8.2, color=INK,
                    arrowprops=dict(arrowstyle="-", color=INK, lw=0.8))
exemplar(axB, axBt, "relative", BLUE, "B"); exemplar(axC, axCt, "norelative", ORANGE, "C")
def strip(ax, col_name, title, show_y):
    rng = np.random.default_rng(7)
    for yv, r, col in ((1, 1, BLUE), (0, 0, ORANGE)):
        v = O[O.relative == r][col_name].astype(float).values
        ax.scatter(v, yv + rng.uniform(-0.18, 0.18, len(v)), s=10, c=col, lw=0, alpha=0.8)
        med = np.median(v); ax.plot([med, med], [yv - 0.3, yv + 0.3], color=INK, lw=1.6)
        ax.text(med, yv + 0.33, f"median {med:g}", ha="center", va="bottom", fontsize=7.8, color=INK)
    ax.set_xscale("log"); ax.set_ylim(-0.5, 1.75); ax.set_yticks([1, 0] if show_y else [])
    if show_y: ax.set_yticklabels(["has a\nrelative", "no\nrelative"], fontsize=8)
    ax.set_title(title, loc="left", fontsize=9, fontweight="bold"); ax.tick_params(axis="x", labelsize=7.5)
    ax.set_xlabel("per organism, log scale", fontsize=7.5, color=MUTED, labelpad=1)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
strip(axD1, "cover90_genomes", "D   Genomes holding 90%", True)
strip(axD2, "cover90_clusters", "Clusters holding 90%", False)
fig.text(0.012, 0.965, "Where reads land in reference-genome space: why step 8 can gather some organisms but not others",
         fontsize=14, fontweight="bold", color=INK)
fig.text(0.012, 0.935, "cluster_sim FULL design: 120 simulated organisms, 2,000,000 read pairs and 20,000 contigs, "
         "mapped to 9,633 references with each organism's own species removed", fontsize=9.5, color=MUTED)
note = ("How the map is made. Each dot is one clustered read pair or contig. It sits at the score-weighted centre of its top-hit set "
        "(the genomes scoring at least 0.9 x its best hit), jittered more where many fragments share the same set.\n"
        f"The {M['layout_nodes']:,} hit reference genomes are laid out (UMAP) from how often reads hit them together and from skani ANI >= 85% links, "
        f"the information step 8 clusters on; {M['isolated_nodes']} references with neither are placed only beside their NCBI relatives,\n"
        "so the distance between separate islands means nothing. "
        f"Not drawn: {M['pairs_nohit']:,} of {M['pairs_total']:,} read pairs with no hit and {M['pairs_uninf']:,} uninformative (more than 50 hit genomes, or a mate at minimap2's 50-alignment cap). "
        f"Drawn: all {M['contigs_clustered']:,} clustered contigs and {M['drawn'] - M['contigs_clustered']:,} of {M['pairs_clustered']:,} clustered read pairs\n"
        f"(a proportional sample with at least {M['floor']} per organism, or all of them when it has fewer). D: one dot per organism, all of its clustered read pairs. "
        f"Clustering here: rule nbhd-pre-85, {M['n_clusters']:,} clusters ({M['n_eligible']:,} eligible), purity {M['purity']}, ARI {M['ari']}. "
        "B and C: the median organism of each group (by clusters holding 90%) among those with at least 1,000 clustered read pairs.")
import textwrap
note = "\n".join(textwrap.wrap(note.replace("\n", " "), 235))
fig.text(0.012, 0.012, note, fontsize=7.6, color=MUTED, va="bottom", linespacing=1.45)
out = HERE + "/hitspace_map.png"
fig.savefig(out, dpi=170, facecolor="white"); print("wrote", out)
