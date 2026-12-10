#!/usr/bin/env python
"""logic_tree.py -- the decision tree a read pair and a contig follow through the mag_pipeline,
taxfold and the `_c` cluster genomes, drawn in the deck style (Carlito, PAPER).

Every threshold is the one in force in code (2026-12-09), with its source:
  steps 1-5   unassembled test: no mate covered >= 0.9 at >= 0.9 identity by a contig >= 1,000 bp
              (unassembled_campaign/gpu_campaign.py:26-28); binned = a candidate row on a final-MAG
              contig (recruit.py); audit rule `combined` (tools/refine_lane.sh:27-28, DESIGN 4.4);
              QC delta gate (qc.py:617-643), max 5 iterations (refine.py)
  step 6      reads: one target-MAG leaf, best identity >= t_L 0.96, tier P >= 0.98 (recruit.py:210,
              1483-1504, main checkout, adopted 2026-12-08); contigs: species call >= 0.95, aln_frac
              >= 0.50, runner-up margin 0.01, TNF/coverage outliers, recruit-qc gate (recruit.py:926-1000)
  step 7      contigs only (pipeline.py passes --skip-reads); E1 minimap2 map-ont below 2,000 bp, E2 skani
              at >= 2,000 bp (L* from the length study); own genome iff n_selected >= 1 (fragsearch.py)
  step 8      top-hit set = genomes scoring >= 0.9 x best (cluster.py TOPHIT_RATIO); > 50 genomes ->
              uninformative (MAX_TOPHITS); nothing scoring -> no_hit (clearinghouse records it)
  step 9      eligible iff >= 20 members or >= 5,000 bp (MIN_MEMBERS, MIN_BP); abstained below 0.80 mean
              identity to the top genome (abstained clusters are not folded: taxfold.FOLD_OUTCOMES is
              too_small, FAILED_QC, NOT_ASSESSABLE; build_failed likewise); pool QC on the member-contig bin: HQ >= 90 / < 5, MQ (KEEP)
              >= 50 / < 10 and GUNC pass; no member contig -> NOT_ASSESSABLE (cluster_pool.py:66-75)
  taxfold     analysis/taxfold/RULE.md (pool targets first, then failed-QC MAGs: amendment 6)
  _c genome   analysis/cluster_pgenome/RULE.md (S floor 0.01: amendment 1, post hoc, provisional)

  ~/Documents/py_venv/bin/python logic_tree.py --out logic_tree.png
"""
import argparse
import glob

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

for _f in glob.glob("/usr/share/fonts/truetype/crosextra/Carlito-*.ttf"):
    font_manager.fontManager.addfont(_f)

TEAL, VIOLET, ORANGE, GREY = "#028090", "#6A4CE2", "#E8871A", "#9AA6AB"
DEEP, DARK, MUTED, PAPER, LINE = "#05343D", "#10292E", "#5B7179", "#FAFCFC", "#7C8C92"
TINT = {"mag": "#D3EAEC", "fail": "#E3DCFA", "genome": "#FBE4CB", "none": "#E7EBEC"}
EDGE = {"mag": TEAL, "fail": VIOLET, "genome": ORANGE, "none": GREY}
plt.rcParams.update({"font.family": "Carlito", "text.color": DARK, "figure.facecolor": PAPER,
                     "savefig.facecolor": PAPER, "axes.facecolor": PAPER})

W, H = 19.6, 9.25
Y_R, Y_M, Y_C = 6.0, 4.1, 2.2              # read lane, merged lane, contig lane
Y_TOP, Y_BOT = 8.2, 0.56                   # outcome rows
DW, DH = 2.22, 1.18                        # decision box
LW, LH = 1.66, 0.82                        # leaf
FS_T, FS_Q, FS_L, FS_E = 17, 15, 15.5, 13.8   # box title, question, leaf, edge label (x 0.62 on the slide)


def decision(ax, x, y, title, lines, w=DW, h=DH):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=0.12",
                                facecolor="white", edgecolor=DARK, lw=1.3, zorder=3))
    n = len(lines) + 1
    step = h / (n + 0.35)
    ax.text(x, y + h / 2 - 0.62 * step, title, ha="center", va="center", fontsize=FS_T, fontweight="bold",
            color=DARK, zorder=4)
    for i, t in enumerate(lines):
        ax.text(x, y + h / 2 - (1.55 + i) * step, t, ha="center", va="center", fontsize=FS_Q, color=DARK,
                zorder=4)
    return dict(x=x, y=y, w=w, h=h)


def leaf(ax, x, y, cls, title, sub=None, w=LW, h=LH):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=0.3",
                                facecolor=TINT[cls], edgecolor=EDGE[cls], lw=2.2, zorder=3))
    if sub:
        ax.text(x, y + 0.16, title, ha="center", va="center", fontsize=FS_L, fontweight="bold", color=DARK,
                zorder=4)
        ax.text(x, y - 0.19, sub, ha="center", va="center", fontsize=FS_L - 1.5, color=MUTED, zorder=4)
    else:
        ax.text(x, y, title, ha="center", va="center", fontsize=FS_L, fontweight="bold", color=DARK, zorder=4)
    return dict(x=x, y=y, w=w, h=h)


def arrow(ax, pts, label=None, at=0, dx=0.0, dy=0.13, ha="center", color=LINE):
    """Polyline through pts with an arrowhead at the end; label at the midpoint of segment `at`."""
    xs, ys = zip(*pts)
    ax.plot(xs[:-1] + (xs[-1],), ys[:-1] + (ys[-1],), color=color, lw=1.6, zorder=2, solid_capstyle="round")
    ax.annotate("", xy=pts[-1], xytext=pts[-2],
                arrowprops=dict(arrowstyle="-|>,head_length=0.55,head_width=0.28", color=color, lw=1.6,
                                shrinkA=0, shrinkB=0), zorder=2)
    if label:
        (x0, y0), (x1, y1) = pts[at], pts[at + 1]
        ax.text((x0 + x1) / 2 + dx, (y0 + y1) / 2 + dy, label, ha=ha, va="center", fontsize=FS_E, color=MUTED,
                zorder=5, bbox=dict(boxstyle="square,pad=0.08", facecolor=PAPER, edgecolor="none", alpha=0.95))


def R(b):
    return b["x"] + b["w"] / 2


def Lf(b):
    return b["x"] - b["w"] / 2


def T(b):
    return b["y"] + b["h"] / 2


def B(b):
    return b["y"] - b["h"] / 2


def draw(out):
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.axis("off")
    # the analysis branch (not in pipeline.py yet)
    x0, x1 = 14.42, 19.52
    ax.add_patch(FancyBboxPatch((x0, 0.06), x1 - x0, H - 0.14, boxstyle="round,pad=0,rounding_size=0.2",
                                facecolor="#F4F1FD", edgecolor=VIOLET, lw=1.3, ls=(0, (5, 4)), zorder=0))
    ax.text((x0 + x1) / 2, H - 0.26, "analysis branch · not in pipeline.py yet", ha="center", va="center",
            fontsize=FS_E, color=VIOLET, style="italic", zorder=1)
    # entries
    for y, t in ((Y_R, "Read pair"), (Y_C, "Contig ≥ 1 kb")):
        ax.add_patch(FancyBboxPatch((0.1, y - 0.38), 1.5, 0.76, boxstyle="round,pad=0,rounding_size=0.3",
                                    facecolor=DEEP, edgecolor="none", zorder=3))
        ax.text(0.85, y, t, ha="center", va="center", fontsize=FS_T - 0.5, fontweight="bold", color="white",
                zorder=4)
    # decisions
    d1r = decision(ax, 3.0, Y_R, "Steps 1–5", ["a mate on a contig?", "(≥ 90 % cover and id.)"])
    d2r = decision(ax, 5.55, Y_R, "Step 6 · reads", ["one MAG's leaf,", "identity ≥ 0.96?"])
    d1c = decision(ax, 3.0, Y_C, "Steps 2–5", ["kept in a final MAG?", "(audit, QC gate)"])
    d2c = decision(ax, 5.55, Y_C, "Step 6 · contigs", ["≥ 0.95 on a MAG,", "≥ 50 % aligned, gate?"])
    d3c = decision(ax, 8.1, Y_C, "Step 7", ["own references", "resolve?"])
    d4 = decision(ax, 10.85, Y_M, "Step 8 · top hits", ["12,424 references,", "hits ≥ 0.9 × best"])
    d5 = decision(ax, 13.2, Y_M, "Step 9 · cluster", ["≥ 20 members or 5 kb,", "identity ≥ 0.80?"])
    d6 = decision(ax, 13.2, Y_R + 0.1, "Pool QC", ["≥ 50 % complete,", "< 10 % contaminated?"])
    d7 = decision(ax, 15.7, Y_M, "taxfold", ["top hit's lineage", "matches a MAG?"], w=2.04)
    d8 = decision(ax, 18.4, Y_M, "_c genome", ["S(top) ≥ 0.01", "and ≥ family?"], w=2.04)
    # outcomes
    l_bin = leaf(ax, 3.0, Y_TOP, "mag", "In a MAG", "binned")
    l_cred = leaf(ax, 5.55, Y_TOP, "mag", "In a MAG", "credited P or L")
    l_pool = leaf(ax, 13.2, Y_TOP, "genome", "Pooled", "cluster genome")
    l_fold = leaf(ax, 15.7, Y_TOP, "mag", "Folded onto", "a QC-passed MAG", w=1.86)
    l_c = leaf(ax, 18.4, Y_TOP, "genome", "_c genome", "≤ 5 references", w=1.86)
    l_mag = leaf(ax, 3.0, Y_BOT, "mag", "In a MAG", "final bins")
    l_rec = leaf(ax, 5.55, Y_BOT, "mag", "In a MAG", "recruited")
    l_own = leaf(ax, 8.1, Y_BOT, "genome", "Own genome", "step 7")
    l_nh = leaf(ax, 9.95, Y_BOT, "none", "No hit", "clearinghouse")
    l_un = leaf(ax, 11.7, Y_BOT, "none", "Too many hits", "> 50 genomes", w=1.72)
    l_ab = leaf(ax, 13.45, Y_BOT, "none", "Abstained", "not placed")
    l_ff = leaf(ax, 15.7, Y_BOT, "fail", "Folded onto", "a failed-QC MAG", w=1.86)
    l_na = leaf(ax, 18.4, Y_BOT, "none", "Unassigned", "not placed", w=1.86)
    # reads
    xm = 9.45
    arrow(ax, [(1.6, Y_R), (Lf(d1r), Y_R)])
    arrow(ax, [(d1r["x"], T(d1r)), (d1r["x"], B(l_bin))], "on a MAG contig")
    arrow(ax, [(R(d1r), Y_R), (Lf(d2r), Y_R)], "else", dy=0.78)
    arrow(ax, [(d2r["x"], T(d2r)), (d2r["x"], B(l_cred))], "P ≥ 0.98 · L ≥ 0.96")
    arrow(ax, [(R(d2r), Y_R), (xm, Y_R), (xm, Y_M + 0.25), (Lf(d4), Y_M + 0.25)],
          "else · reads skip step 7", at=0, dy=0.2)
    # contigs
    arrow(ax, [(1.6, Y_C), (Lf(d1c), Y_C)])
    arrow(ax, [(d1c["x"], B(d1c)), (d1c["x"], T(l_mag))], "yes")
    arrow(ax, [(R(d1c), Y_C), (Lf(d2c), Y_C)], "no", dy=0.2)
    arrow(ax, [(d2c["x"], B(d2c)), (d2c["x"], T(l_rec))], "yes")
    arrow(ax, [(R(d2c), Y_C), (Lf(d3c), Y_C)], "no", dy=0.2)
    arrow(ax, [(d3c["x"], B(d3c)), (d3c["x"], T(l_own))], "yes")
    arrow(ax, [(R(d3c), Y_C), (xm, Y_C), (xm, Y_M - 0.25), (Lf(d4), Y_M - 0.25)], "no", dy=0.2)
    # step 8
    arrow(ax, [(10.2, B(d4)), (10.2, T(l_nh))], "nothing", dx=-0.05, ha="right", dy=-0.1)
    arrow(ax, [(11.45, B(d4)), (11.45, T(l_un))], "> 50", dx=0.05, ha="left", dy=-0.1)
    arrow(ax, [(R(d4), Y_M), (Lf(d5), Y_M)])
    # step 9 and pool QC
    arrow(ax, [(d5["x"], T(d5)), (d5["x"], B(d6))], "built", dx=0.06, ha="left")
    arrow(ax, [(d6["x"], T(d6)), (d6["x"], B(l_pool))], "HQ / MQ")
    arrow(ax, [(13.45, B(d5)), (13.45, T(l_ab))], "id. < 0.80", dx=0.06, ha="left", dy=-0.1)
    arrow(ax, [(R(d5), Y_M - 0.3), (Lf(d7), Y_M - 0.3)])
    ax.text(14.5, Y_M - 0.85, "too small", ha="left", va="center", fontsize=FS_E, color=MUTED, zorder=5)
    arrow(ax, [(R(d6), d6["y"]), (14.32, d6["y"]), (14.32, Y_M + 0.3), (Lf(d7), Y_M + 0.3)])
    ax.text(14.5, (d6["y"] + T(d7)) / 2 + 0.05, "failed QC,\nreads only", ha="left", va="center", fontsize=FS_E,
            color=MUTED, linespacing=1.05, zorder=5)
    # taxfold and _c
    arrow(ax, [(d7["x"], T(d7)), (d7["x"], B(l_fold))], "a QC-passed MAG", dx=0.06, ha="left", dy=0.2)
    arrow(ax, [(d7["x"], B(d7)), (d7["x"], T(l_ff))], "only a failed-QC MAG", dx=0.06, ha="left", dy=-0.1)
    arrow(ax, [(R(d7), Y_M), (Lf(d8), Y_M)])
    ax.text((R(d7) + Lf(d8)) / 2, Y_M + 0.82, "no match, or no lineage", ha="center", va="center", fontsize=FS_E,
            color=MUTED, zorder=5)
    arrow(ax, [(d8["x"], T(d8)), (d8["x"], B(l_c))], "yes")
    arrow(ax, [(d8["x"], B(d8)), (d8["x"], T(l_na))], "no")
    # legend (every outcome is also labelled; colours match the read-routes Sankey)
    for i, (cls, t) in enumerate((("mag", "a final MAG"), ("fail", "failed-QC MAG"), ("genome", "genome from refs"),
                                  ("none", "not placed"))):
        y = 4.62 - i * 0.4
        ax.add_patch(FancyBboxPatch((0.12, y - 0.13), 0.44, 0.26, boxstyle="round,pad=0,rounding_size=0.1",
                                    facecolor=TINT[cls], edgecolor=EDGE[cls], lw=1.8, zorder=3))
        ax.text(0.68, y, t, ha="left", va="center", fontsize=FS_E, color=DARK)
    fig.savefig(out, dpi=120)
    plt.close(fig)
    print(f"wrote {out}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    draw(ap.parse_args().out)
