"""read_flow_plot.py -- draw read_flow.json as a Sankey in the salterns/prFBA deck style (Carlito,
PAPER background, TEAL for reads that end in a MAG, ORANGE for reads in clusters, greys for reads not
placed). Each node is labelled with its name, read pairs and share of all pairs, so identity never
rests on colour; values from the step-8 subsample are marked with '≈'."""
import glob

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.patches import PathPatch, Rectangle  # noqa: E402
from matplotlib.path import Path  # noqa: E402

for _f in glob.glob("/usr/share/fonts/truetype/crosextra/Carlito-*.ttf"):
    font_manager.fontManager.addfont(_f)

TEAL, ORANGE, ORANGE_LT, GREY, SLATE = "#028090", "#E8871A", "#F4C38C", "#9AA6AB", "#5B7179"
DEEP, DARK, MUTED, PAPER = "#05343D", "#10292E", "#5B7179", "#FAFCFC"
FILL = {"mag": TEAL, "transit": GREY, "end": SLATE, "cluster": ORANGE, "small": ORANGE_LT, "all": DEEP}
plt.rcParams.update({"font.family": "Carlito", "text.color": DARK, "figure.facecolor": PAPER,
                     "savefig.facecolor": PAPER, "axes.facecolor": PAPER})


def fmt_n(v, approx=False):
    a = "≈ " if approx else ""
    if v >= 1e6:
        return f"{a}{v / 1e6:.2f} M"
    if v >= 1e4:
        return f"{a}{v / 1e3:.0f} k"
    return f"{a}{v:,.0f}"


def fmt_p(v, total):
    p = 100 * v / total
    return f"{p:.1f} %" if p >= 0.1 else f"{p:.2f} %"


def build(d):
    """Nodes (column, key, value, label lines, kind, approx) and links (src, dst, value, kind)."""
    T = d["totals"]
    N = T["pairs"]
    s6 = d["step6"]["by_origin"]
    rec = sum(s6[o]["RECRUITED"] for o in s6)
    oth = sum(s6[o]["OTHER_SPECIES"] for o in s6)
    gfam = sum(s6[o]["GENUS_FAMILY"] for o in s6)
    nh = sum(s6[o]["NO_HIT"] for o in s6)
    s8, s9 = d["step8"], d.get("step9") or {}
    est = s8["est"]
    fate = {f: sum(est[o][s][f] for o in est for s in est[o]) for f in ("clustered", "unclustered", "uninformative",
                                                                          "no_hit")}
    pc = s9["pairs_by_cluster_status"]
    clustered_sub = sum(pc.values())
    built_share = pc.get("built", 0) / clustered_sub if clustered_sub else 0.0
    cl_all = fate["clustered"]
    gen, nogen = cl_all * built_share, cl_all * (1 - built_share)     # pairs in a cluster with / without a genome
    unclustered = fate["unclustered"]
    cs = s9["cluster_status"]
    why = [f"{cs.get('too_small', 0):,} clusters too small"]
    if cs.get("abstained"):
        why.append(f"{cs['abstained']:,} too distant")       # eligible, but < 80 % identity to the top genome
    if cs.get("build_failed"):
        why.append(f"{cs['build_failed']:,} failed")
    mag = T["binned"] + rec
    sub_frac = s8["subsample"] / s8["pool"]
    nodes = [
        (0, "all", N, ["All read pairs", fmt_n(N)], "all", False),
        (1, "binned", T["binned"], [f"On binned contigs", f"{fmt_n(T['binned'])} · {fmt_p(T['binned'], N)}"],
         "mag", False),
        (1, "ubc", T["unbinned_contig"], ["Only on unbinned contigs",
                                          f"{fmt_n(T['unbinned_contig'])} · {fmt_p(T['unbinned_contig'], N)}"],
         "transit", False),
        (1, "unasm", T["unassembled"], ["Unassembled", f"{fmt_n(T['unassembled'])} · {fmt_p(T['unassembled'], N)}"],
         "transit", False),
        (2, "rec", rec, [f"Recruited to a MAG · {fmt_n(rec)} · {fmt_p(rec, N)}"], "mag", False),
        (2, "hit", oth + gfam, ["Hit, but not credited", f"{fmt_n(oth + gfam)} · {fmt_p(oth + gfam, N)}"],
         "transit", False),
        (2, "nh6", nh, [f"No reliable hit in the {d['db_genomes']} genomes", f"{fmt_n(nh)} · {fmt_p(nh, N)}"], "transit",
         False),
        (3, "clu", cl_all + unclustered, ["Clustered", f"{fmt_n(cl_all + unclustered, True)} · "
                                                         f"{fmt_p(cl_all + unclustered, N)}"], "cluster", True),
        (3, "uninf", fate["uninformative"], ["Too many hits to place", f"{fmt_n(fate['uninformative'], True)} · "
                                                                   f"{fmt_p(fate['uninformative'], N)}"], "end", True),
        (3, "nh8", fate["no_hit"], [f"No hit in {s8['refdb_genomes']:,} references",
                                    f"{fmt_n(fate['no_hit'], True)} · {fmt_p(fate['no_hit'], N)}"], "end", True),
        (4, "mag", mag, ["In a MAG", f"{fmt_n(mag)} · {fmt_p(mag, N)}",
                         f"binned + {fmt_n(rec)} recruited"], "mag", False),
        (4, "gen", gen, ["In a cluster genome", f"{fmt_n(gen, True)} · {fmt_p(gen, N)}",
                         f"{s9['n_built']:,} genomes from the {s8['subsample'] / 1e6:.0f} M run"], "cluster", True),
        (4, "nogen", nogen + unclustered, ["In a cluster with no genome", f"{fmt_n(nogen + unclustered, True)} · "
                                           f"{fmt_p(nogen + unclustered, N)}", " · ".join(why)],
         "small", True),
    ]
    links = [("all", "binned", T["binned"], "mag"), ("all", "ubc", T["unbinned_contig"], "transit"),
             ("all", "unasm", T["unassembled"], "transit")]
    for o, src in (("unbinned_contig", "ubc"), ("unassembled", "unasm")):
        links += [(src, "rec", s6[o]["RECRUITED"], "mag"),
                  (src, "hit", s6[o]["OTHER_SPECIES"] + s6[o]["GENUS_FAMILY"], "transit"),
                  (src, "nh6", s6[o]["NO_HIT"], "transit")]
    for ss, src in ((("OTHER_SPECIES", "GENUS_FAMILY"), "hit"), (("NO_HIT",), "nh6")):
        e = {f: sum(est[o][s][f] for o in est for s in ss) for f in ("clustered", "unclustered", "uninformative",
                                                                      "no_hit")}
        links += [(src, "clu", e["clustered"] + e["unclustered"], "cluster"),
                  (src, "uninf", e["uninformative"], "end"), (src, "nh8", e["no_hit"], "end")]
    links += [("binned", "mag", T["binned"], "mag"), ("rec", "mag", rec, "mag"),
              ("clu", "gen", gen, "cluster"), ("clu", "nogen", nogen + unclustered, "small")]
    return nodes, links, dict(N=N, sub_frac=sub_frac, built_share=built_share)


def plot(d, out, *, figsize=(20.2, 8.6)):
    nodes, links, meta = build(d)
    N = meta["N"]
    gap = 0.036 * N
    X = {0: 0.03, 1: 0.19, 2: 0.39, 3: 0.60, 4: 0.79}
    NW = 0.011                                          # node width, axes fraction
    byc = {}
    for c, k, v, lab, kind, approx in nodes:
        byc.setdefault(c, []).append(k)
    val = {k: v for c, k, v, *_ in nodes}
    col = {k: c for c, k, *_ in nodes}
    # vertical layout, top-aligned at 0 and growing downwards (negative y); pass-through bands reserve
    # their rows in the columns they cross
    top = {}
    y = 0.0
    top["all"] = 0.0
    y = 0.0
    for k in byc[1]:
        top[k] = y
        y -= val[k] + gap
    y = -(val["binned"] + gap)                         # col 2: below the binned band
    for k in byc[2]:
        top[k] = y
        y -= val[k] + gap
    y = -(val["binned"] + gap + val["rec"] + gap)     # col 3: below the binned and recruited bands
    for k in byc[3]:
        top[k] = y
        y -= val[k] + gap
    y = 0.0
    for k in byc[4]:
        top[k] = y
        y -= val[k] + gap
    bottom = min(top[k] - val[k] for k in top)
    fig = plt.figure(figsize=figsize)
    ax = fig.add_axes([0.0, 0.0, 1.0, 0.86])
    ax.set_xlim(0, 1)
    ax.set_ylim(bottom - 0.01 * N, 0.012 * N)
    ax.axis("off")
    # links: allocate source and target slots in the order of the other end's position
    out_used = {k: 0.0 for k in val}
    in_used = {k: 0.0 for k in val}
    order = sorted(links, key=lambda l: (col[l[0]], -top[l[0]], -top[l[1]]))
    src_slot, dst_slot = {}, {}
    for l in sorted(links, key=lambda l: (l[0], -top[l[1]])):
        src_slot[l] = top[l[0]] - out_used[l[0]]
        out_used[l[0]] += l[2]
    for l in sorted(links, key=lambda l: (l[1], -top[l[0]], -src_slot[l])):
        dst_slot[l] = top[l[1]] - in_used[l[1]]
        in_used[l[1]] += l[2]
    for l in order:
        s, t, v, kind = l
        if v <= 0:
            continue
        x0, x1 = X[col[s]] + NW, X[col[t]]
        y0a, y1a = src_slot[l], dst_slot[l]
        y0b, y1b = y0a - v, y1a - v
        xm = (x0 + x1) / 2
        verts = [(x0, y0a), (xm, y0a), (xm, y1a), (x1, y1a), (x1, y1b), (xm, y1b), (xm, y0b), (x0, y0b), (x0, y0a)]
        codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.LINETO, Path.CURVE4, Path.CURVE4,
                 Path.CURVE4, Path.CLOSEPOLY]
        alpha = {"mag": 0.42, "transit": 0.32, "end": 0.22, "cluster": 0.55, "small": 0.55}[kind]
        ax.add_patch(PathPatch(Path(verts, codes), facecolor=FILL[kind], edgecolor="none", alpha=alpha, zorder=1))
    # nodes and labels
    line_h = 0.047 * (0.012 * N - bottom)               # one 19-pt line, in data units
    labs = []
    for c, k, v, lab, kind, approx in nodes:
        ax.add_patch(Rectangle((X[c], top[k] - v), NW, max(v, 0.0015 * N), facecolor=FILL[kind],
                               edgecolor="none", zorder=3))
        labs.append((c, k, v, lab))
    for c in sorted(byc):
        items = [(top[k] - val[k] / 2, k, lab) for cc, k, v, lab in labs if cc == c]
        items.sort(key=lambda t: -t[0])
        placed = []
        for yc, k, lab in items:                      # push down so stacked labels do not overlap
            h = line_h * len(lab)
            yt = yc + h / 2
            if placed and yt > placed[-1][1] - 0.15 * line_h:
                yt = placed[-1][1] - 0.15 * line_h
            placed.append((yt, yt - h, yc, k, lab))
        for yt, yb, yc, k, lab in placed:
            if c == 0:
                xl, ha = X[c] + NW + 0.006, "left"
            else:
                xl, ha = X[c] + NW + 0.006, "left"
            ymid = (yt + yb) / 2
            if abs(ymid - yc) > 0.3 * line_h:
                ax.plot([X[c] + NW, xl - 0.002], [yc, ymid], color=MUTED, lw=1.0, zorder=4)
            for i, txt in enumerate(lab):
                ax.text(xl, yt - (i + 0.5) * line_h, txt, ha=ha, va="center", zorder=5,
                        fontsize=19 if i == 0 else 17.5, fontweight="bold" if i == 0 else "normal",
                        color=DARK if i == 0 else MUTED,
                        bbox=dict(boxstyle="square,pad=0.08", facecolor=PAPER, edgecolor="none", alpha=0.82))
    # column heads
    s8 = d["step8"]
    heads = {0: (d["sample"], "QC read pairs"), 1: ("Assembly and binning", f"steps 1–5 · {d['mags']} MAGs"),
             2: ("Step 6 · recruit", f"vs the MAGs and their {d['refs']} references"),
             3: ("Step 8 · top hits", f"≈ a random {s8['subsample'] / 1e6:.0f} M of {s8['pool'] / 1e6:.2f} M pairs"),
             4: ("Step 9 · genomes", "≥ 20 members or ≥ 5 kb · not organisms")}
    for c, (h1, h2) in heads.items():
        fig.text(X[c], 0.955, h1, ha="left", va="center", fontsize=20, fontweight="bold", color=DARK)
        if h2:
            fig.text(X[c], 0.905, h2, ha="left", va="center", fontsize=16.5, color=MUTED)
    fig.savefig(out, dpi=120)
    plt.close(fig)
    print(f"wrote {out}")
