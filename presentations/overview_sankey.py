"""Sankey slides for the overview deck: one per genomic input (16S ASVs, MAGs, unbinned contigs,
read pairs), showing every processing step and how the input is filtered and consolidated into
probabilistic genomes (Andrew, 2026-12-17).

Each Sankey conserves one unit (ASVs, MAGs, contigs or read pairs), and every unit is carried to
the last column, so that column is the final fate of the whole input. A ribbon's colour is the final
fate of the units in it (indigo: in a MAG; teal: a probabilistic genome; amber: named only by the
clearinghouse; grey: no genome), so each column shows how much of a node ends where. The palette
passed the dataviz validator (validate_palette.py, light mode, all pairs) except amber's contrast,
which every node's direct label relieves. Ribbons are native freeform shapes, so they stay editable.

Counts come from presentations/sankey_counts.json (sankey_counts.py, which reads the pipelines'
own outputs and records each input's sha256). Nothing here computes on data: CPU only, no GPU path
needed.
"""
import json
import os

from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.oxml.ns import qn
from pptx.util import Inches, Pt

from make_deck import (M, W, H, INK, MUTED, WHITE, LIGHT, blank, title, footer, notes, para, rect,
                       textbox, takeaway)

COUNTS_JSON = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sankey_counts.json")
TITLE_MAX = 55

# final fates (validated: #5E4BB0, #008C9E, #E8871A; grey is the neutral "no genome")
FATE = {"mag": RGBColor(0x5E, 0x4B, 0xB0), "genome": RGBColor(0x00, 0x8C, 0x9E),
        "ch": RGBColor(0xE8, 0x87, 0x1A), "none": RGBColor(0x9A, 0xA8, 0xAC)}
FATE_ORDER = ("mag", "genome", "ch", "none")
# MAG QC classes after refinement (the MAG slide): the same validated teal / indigo / neutral grey
FATE.update(hq=FATE["genome"], mq=FATE["mag"], fail=FATE["none"])
MID = RGBColor(0x4F, 0x62, 0x68)          # intermediate node bars
RIBBON_ALPHA = 0.5

TOP, BOTTOM = 2.12, 5.98                  # diagram band (inches)
HDR_Y = 1.5
BAR_W = 0.13
GAP = 0.12
MIN_BAR = 0.025                           # thinnest node drawn
MIN_RIB = 0.012                           # thinnest ribbon drawn
LAST_LABEL_W = 2.3
LEGEND_Y = 6.6
FATE_NAMES = ("In or credited to a MAG", "In a probabilistic genome", "Named only by the clearinghouse",
              "No genome")


def load_counts():
    with open(COUNTS_JSON) as fh:
        return json.load(fh)


def _check_title(text):
    if len(text) > TITLE_MAX:
        raise SystemExit(f"title over {TITLE_MAX} characters: {text!r}")
    return text


def _alpha(shape, frac_opaque):
    """Translucent solid fill: <a:alpha> on the srgbClr, in thousandths of a percent."""
    clr = shape._element.spPr.find(qn("a:solidFill")).find(qn("a:srgbClr"))
    clr.append(clr.makeelement(qn("a:alpha"), {"val": str(int(round(frac_opaque * 100000)))}))


def _bez(x0, y0, x1, y1, n=28):
    xm = (x0 + x1) / 2
    pts = []
    for i in range(n + 1):
        t = i / n
        a, b, c, d = (1 - t) ** 3, 3 * (1 - t) ** 2 * t, 3 * (1 - t) * t ** 2, t ** 3
        pts.append((a * x0 + b * xm + c * xm + d * x1, a * y0 + b * y0 + c * y1 + d * y1))
    return pts


def ribbon(s, x0, y0a, y0b, x1, y1a, y1b, color, outline=False):
    """A band from the right edge of one node (y0a..y0b) to the left edge of the next (y1a..y1b)."""
    U = 1000
    top = _bez(x0, y0a, x1, y1a)
    bot = _bez(x1, y1b, x0, y0b)
    fb = s.shapes.build_freeform(int(round(top[0][0] * U)), int(round(top[0][1] * U)),
                                 scale=Inches(1) / U)
    fb.add_line_segments([(int(round(x * U)), int(round(y * U))) for x, y in top[1:] + bot],
                         close=True)
    shp = fb.convert_to_shape()
    shp.fill.solid()
    shp.fill.fore_color.rgb = color
    _alpha(shp, RIBBON_ALPHA)
    if outline:                           # a thin white edge separates same-colour bands that cross
        shp.line.color.rgb = WHITE
        shp.line.width = Pt(0.5)
    else:                                 # where bands do not cross, an edge reads as a gap
        shp.line.fill.background()
    shp.shadow.inherit = False
    return shp


def _label(s, x, yc, w, name, value, sub, *, back=True, align=PP_ALIGN.LEFT):
    """Name (bold) and value on one line, an optional detail line below. On a non-final column the
    text box carries its own translucent white fill (a text box has no theme shadow style)."""
    lines = 1 + (1 if sub else 0)
    h = 0.2 * lines + 0.02
    tb = s.shapes.add_textbox(Inches(x), Inches(yc - h / 2), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = Inches(0.04)
    tf.margin_top = tf.margin_bottom = 0
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    if back:
        tb.fill.solid()
        tb.fill.fore_color.rgb = WHITE
        _alpha(tb, 0.8)
    p = para(tf, name, size=11, bold=True, color=INK, first=True, space_after=0, align=align)
    if value:
        r = p.add_run()
        r.text = "  " + value
        r.font.size, r.font.bold, r.font.color.rgb = Pt(11), False, MUTED
    if sub:
        para(tf, sub, size=9.5, color=MUTED, space_after=0, align=align)
    return h


def _text_w(name, value, sub):
    """Rough width of a label: bold 11 pt name + 11 pt value, or the 9.5 pt detail, in inches."""
    w1 = 0.078 * len(name) + (0.07 * (len(value) + 2) if value else 0)
    w2 = 0.058 * len(sub) if sub else 0
    return max(w1, w2) + 0.12


def _fate_ranks(cols, colnodes, links, pos):
    """Each node's fate order: the order its outgoing bands leave it (by target position, then
    the target's own order), computed right to left. Bands of one link are stacked in the target's
    order at both ends, so a band leaves a node at the height it entered and bands do not cross
    inside a node or between columns when the layout allows it."""
    rank = {}
    for c in range(cols - 1, -1, -1):
        for n in colnodes[c]:
            if c == cols - 1:
                rank[n["id"]] = [n["fate"]]
                continue
            seq = []
            for _, tgt, fv in sorted((l for l in links if l[0] == n["id"]), key=lambda l: pos[l[1]]):
                for f in sorted((f for f in fv if fv[f]), key=lambda f: _ri(rank[tgt], f)):
                    if f not in seq:
                        seq.append(f)
            rank[n["id"]] = seq
    return rank


def _ri(order, f):
    """Position of fate f in a node's order; a fate that changes colour at the node (the
    clearinghouse's amber out of a grey no-hit band) goes after the node's own fates."""
    return order.index(f) if f in order else len(order) + list(FATE).index(f)


def sankey(s, cols, nodes, links, headers, *, x_left=M, x_right=W - M, top=TOP, bottom=BOTTOM,
           outline=False):
    """cols: number of columns. nodes: list of dicts with id, col, value, name, value_txt, sub,
    visible (False for a pass-through), fate (end nodes) or None (intermediate). Order in the list
    is the top-to-bottom order within a column. links: (src, tgt, {fate: value}) between adjacent
    columns. headers: one (name, detail) per column. top/bottom: the diagram band, in inches."""
    by_id = {n["id"]: n for n in nodes}
    colnodes = [[n for n in nodes if n["col"] == c] for c in range(cols)]
    total = sum(n["value"] for n in colnodes[0])
    for c, cn in enumerate(colnodes):
        got = sum(n["value"] for n in cn)
        if got != total:
            raise ValueError(f"column {c} holds {got:,}, column 0 {total:,}")
    for src, tgt, fv in links:
        if set(fv) - set(FATE):
            raise ValueError(f"link {src}->{tgt}: fates {set(fv) - set(FATE)} have no colour")
        if by_id[tgt]["col"] != by_id[src]["col"] + 1:
            raise ValueError(f"link {src}->{tgt} skips a column")
    for n in nodes:
        out = sum(sum(fv.values()) for a, _, fv in links if a == n["id"])
        inn = sum(sum(fv.values()) for _, b, fv in links if b == n["id"])
        if n["col"] < cols - 1 and out != n["value"]:
            raise ValueError(f"{n['id']}: {n['value']:,} in the node, {out:,} leaving it")
        if n["col"] > 0 and inn != n["value"]:
            raise ValueError(f"{n['id']}: {n['value']:,} in the node, {inn:,} entering it")
    maxn = max(len(cn) for cn in colnodes)
    scale = (bottom - top - GAP * (maxn - 1)) / total
    step = (x_right - LAST_LABEL_W - x_left - BAR_W) / (cols - 1)
    xs = [x_left + c * step for c in range(cols)]
    for c, cn in enumerate(colnodes):
        y = top
        for n in cn:
            n["h"] = max(n["value"] * scale, MIN_BAR if n.get("visible", True) else 0)
            n["y"] = y
            y += n["h"] + GAP
    # ports: outgoing sorted by target position, incoming by source position; within one link the
    # bands follow the target's fate order (_fate_ranks)
    pos = {n["id"]: i for cn in colnodes for i, n in enumerate(cn)}
    rank = _fate_ranks(cols, colnodes, links, pos)
    subs = []
    for src, tgt, fv in links:
        for f in FATE:                       # every fate the palette knows (the MAG slide adds QC classes)
            if fv.get(f):
                subs.append(dict(src=src, tgt=tgt, fate=f, w=max(fv[f] * scale, MIN_RIB)))
    out_off = {n["id"]: n["y"] for n in nodes}
    in_off = dict(out_off)
    for sub in sorted(subs, key=lambda d: (pos[d["src"]], pos[d["tgt"]], _ri(rank[d["tgt"]], d["fate"]))):
        sub["y0"] = out_off[sub["src"]]
        out_off[sub["src"]] += sub["w"]
    for sub in sorted(subs, key=lambda d: (pos[d["tgt"]], pos[d["src"]], _ri(rank[d["tgt"]], d["fate"]))):
        sub["y1"] = in_off[sub["tgt"]]
        in_off[sub["tgt"]] += sub["w"]
    for sub in subs:
        a, b = by_id[sub["src"]], by_id[sub["tgt"]]
        # a pass-through (invisible) node has no bar: its bands meet at the column's x
        x0 = xs[a["col"]] + (BAR_W if a.get("visible", True) else 0)
        x1 = xs[b["col"]]
        ribbon(s, x0, sub["y0"], sub["y0"] + sub["w"], x1, sub["y1"], sub["y1"] + sub["w"],
               FATE[sub["fate"]], outline)
    for n in nodes:
        if not n.get("visible", True):
            continue
        bar = rect(s, xs[n["col"]], n["y"], BAR_W, n["h"], FATE[n["fate"]] if n.get("fate") else MID,
                   adj=0.0)
        bar.line.fill.background()
    # headers
    for c, (hn, hd) in enumerate(headers):
        w = (step - 0.12) if c < cols - 1 else LAST_LABEL_W + BAR_W
        tf = textbox(s, xs[c], HDR_Y, w, 0.55)
        para(tf, hn, size=12, bold=True, color=INK, first=True, space_after=0)
        if hd:
            para(tf, hd, size=9.5, color=MUTED, space_after=0, line=0.95)
    # labels, right of each bar, pushed apart within a column; a leader line when moved
    for c, cn in enumerate(colnodes):
        lab = [n for n in cn if n.get("visible", True)]
        items = []
        for n in lab:
            hh = 0.2 * (1 + (1 if n.get("sub") else 0)) + 0.02
            items.append([n, n["y"] + n["h"] / 2, hh])
        for i in range(1, len(items)):
            need = items[i - 1][1] + (items[i - 1][2] + items[i][2]) / 2 + 0.04
            if items[i][1] < need:
                items[i][1] = need
        over = items[-1][1] + items[-1][2] / 2 - (bottom + 0.12) if items else 0
        if over > 0:
            items[-1][1] -= over
            for i in range(len(items) - 2, -1, -1):
                need = items[i + 1][1] - (items[i + 1][2] + items[i][2]) / 2 - 0.04
                if items[i][1] > need:
                    items[i][1] = need
        for n, yc, hh in items:
            x = xs[c] + BAR_W + 0.05
            w = (LAST_LABEL_W - 0.1) if c == cols - 1 else min(_text_w(n["name"], n.get("value_txt", ""),
                                                                      n.get("sub", "")), step - 0.25)
            if abs(yc - (n["y"] + n["h"] / 2)) > 0.06:
                ln = s.shapes.add_connector(1, Inches(xs[c] + BAR_W), Inches(n["y"] + n["h"] / 2),
                                            Inches(x - 0.02), Inches(yc))
                ln.line.color.rgb = MUTED
                ln.line.width = Pt(0.75)
            _label(s, x, yc, w, n["name"], n.get("value_txt", ""), n.get("sub", ""),
                   back=c < cols - 1)
    return xs


def legend(s, x, y, fates, names):
    """One row of swatches and names; the names are text inks, the swatch carries the colour."""
    for f, nm in zip(fates, names):
        sw = rect(s, x, y + 0.04, 0.22, 0.14, FATE[f], adj=0.2)
        _alpha(sw, 0.75)
        tf = textbox(s, x + 0.28, y, 0.1 + 0.075 * len(nm), 0.22, anchor=MSO_ANCHOR.MIDDLE)
        para(tf, nm, size=10.5, color=INK, first=True, space_after=0)
        x += 0.28 + 0.1 + 0.075 * len(nm) + 0.25
    return x


def _n(v):
    return f"{v:,}"


def _m(v, approx=False):
    a = "≈" if approx else ""
    if v >= 1e6:
        return f"{a}{v / 1e6:.2f} M"
    if v >= 1e4:
        return f"{a}{v / 1e3:.0f} k"
    return f"{a}{v:,}"


def _pct(a, b, d=0):
    return f"{100 * a / b:.{d}f}%"


# ----------------------------------------------------------------------------------- 16S
def s_sankey_16s(prs, D=None):
    C = load_counts()["s16"]
    t, o, x = C["tiers"], C["outcomes"], C["tier_to_outcome"]
    n_ab = o["abstain_below_family"] + o["abstain_reliability"]
    s = blank(prs)
    title(s, _check_title(f"16S: {_n(C['asvs'])} ASVs become {_n(C['answered'])} probabilistic genomes"),
          sub="Two studies' ASVs, aligned to every BV-BRC 16S copy · the released exact-tie rule")
    tiers = (("species", "Species tier", "≥ 98.7% identity"), ("genus", "Genus tier", "≥ 94.5%"),
             ("family", "Family tier", "≥ 86.5%"), ("below", "Below family", "< 86.5%"))
    nodes = [dict(id="asv", col=0, value=C["asvs"], name="ASVs", value_txt=_n(C["asvs"]),
                  sub=f"codiffusion {_n(C['asvs_by_deployment']['codiffusion'])} · "
                      f"EmilyKin {_n(C['asvs_by_deployment']['emilykin'])}")]
    for k, nm, sub in tiers:
        nodes.append(dict(id=k, col=1, value=t[k], name=nm, value_txt=_n(t[k]), sub=sub))
    outs = (("n1", "1 reference", None), ("n2", "2 references", None),
            ("n3plus", "3 or more", None))
    for k, nm, _ in outs:
        nodes.append(dict(id=k, col=2, value=o[k], name=nm, value_txt=_n(o[k]), sub=""))
    nodes.append(dict(id="abst", col=2, value=n_ab, name="Abstain", value_txt=_n(n_ab),
                      sub=f"{_n(o['abstain_below_family'])} below family · "
                          f"{_n(o['abstain_reliability'])} unreliable"))
    nodes += [dict(id="gen", col=3, value=C["answered"], name="Probabilistic genomes",
                   value_txt=_n(C["answered"]), fate="genome",
                   sub=f"merged from {_n(C['references_kept'])} references"),
              dict(id="nog", col=3, value=n_ab, name="No genome", value_txt=_n(n_ab), fate="none",
                   sub="the ASV abstains")]
    links = []
    for k, _, _ in tiers:
        fg = sum(x.get(f"{k}|{q}", 0) for q in ("n1", "n2", "n3plus"))
        fn = x.get(f"{k}|abstain_below_family", 0) + x.get(f"{k}|abstain_reliability", 0)
        links.append(("asv", k, {"genome": fg, "none": fn}))
        for q, _, _ in outs:
            if x.get(f"{k}|{q}"):
                links.append((k, q, {"genome": x[f"{k}|{q}"]}))
        if fn:
            links.append((k, "abst", {"none": fn}))
    for q, _, _ in outs:
        links.append((q, "gen", {"genome": o[q]}))
    links.append(("abst", "nog", {"none": n_ab}))
    sankey(s, 4, nodes, links,
           [("Your ASVs", "16S V4–V5 amplicons"),
            ("Best 16S hit", "top 100 of 459,301 BV-BRC copies"),
            ("Tied top references", "exact-tie union, merged per ASV"),
            ("Result", "")], outline=True)
    multi = o["n2"] + o["n3plus"]
    legend(s, M, LEGEND_Y, ("genome", "none"), ("Probabilistic genome", "No genome"))
    takeaway(s, f"{_pct(C['answered'], C['asvs'])} of ASVs get a genome; "
                f"{_pct(multi, C['answered'])} of those merge several references", M, 6.2, W - 2 * M)
    footer(s, "Depth-100 deployments, BV-BRC rebuilds · asv_reference_selection_d100.json ·  "
              "presentations/sankey_counts.json")
    notes(s, (
        "This Sankey follows the 16S input of the two depth-100 deployments, codiffusion "
        f"({_n(C['asvs_by_deployment']['codiffusion'])} ASVs) and EmilyKin "
        f"({_n(C['asvs_by_deployment']['emilykin'])}), {_n(C['asvs'])} ASVs in all, to the "
        f"{_n(C['answered'])} probabilistic genomes now in KBase. Each band is a number of ASVs, and "
        "its colour is where those ASVs end: teal, a probabilistic genome; grey, no genome. "
        "Each ASV is aligned to all 459,301 unique BV-BRC 16S copies (an edlib prefilter on CPU, "
        "then Smith-Waterman on the GPU, checked by Biopython on CPU), and its top 100 hits are "
        f"kept: {_n(C['candidate_hits'])} candidate hits. The best hit's identity sets the tier: "
        "species at 98.7% or more, genus at 94.5%, family at 86.5%. Below 86.5% the ASV abstains "
        f"({_n(o['abstain_below_family'])} ASVs), as do {_n(o['abstain_reliability'])} whose "
        "best hit fails the reliability gate. "
        "The released selection rule, exact-tie union, then takes every reference genome tied at "
        "the top identity, one per species, and merges them into one probabilistic genome whose "
        "gene probabilities come from how many of the references carry each gene (E3 when two or "
        f"more). {_n(o['n1'])} ASVs have a single tied reference and {_n(multi)} merge two or more; "
        f"in all, {_n(C['references_kept'])} references are kept out of the "
        f"{_n(C['candidate_hits'])} candidates, so the selection is where most of the "
        "consolidation happens. The consensus vote, PrGR's default gene content since 20 December "
        "(both deployments rebuilt with it on 18 December), keeps these selections and abstentions "
        "and changes only which genes each genome carries: the relatives above the family floor "
        "vote on each gene family, weighted by identity, instead of the tied references alone. "
        "These counts are the selection audits', which the vote does not change. "
        "Source: the per-ASV selection audits of the BV-BRC rebuilds "
        "(synthetic_genomes_bvbrc_d100/asv_reference_selection_d100.json in each project), counted "
        "by presentations/sankey_counts.py into sankey_counts.json, with each input's sha256. "
        "Bands under 0.012 inch are drawn at that width so they stay visible. Every tier feeds every "
        "count of references, so these bands must cross; a thin white edge keeps them apart."))
    return s


# ----------------------------------------------------------------------------------- MAGs
QC_FATES = ("hq", "mq", "fail")
QC_NAMES = ("High quality", "Medium quality (passes QC)", "Fails QC")


def _tile(s, x, y, w, h, label, before, after, note):
    """A before → after stat tile: its own LIGHT fill (a text box, so no theme shadow), text inks."""
    tb = s.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tb.fill.solid()
    tb.fill.fore_color.rgb = LIGHT
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = Inches(0.1)
    tf.margin_top = tf.margin_bottom = Inches(0.05)
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    para(tf, label, size=10.5, bold=True, color=MUTED, first=True, space_after=1)
    p = para(tf, before, size=17, bold=False, color=MUTED, space_after=1)
    for text, size, bold, color in (("  →  ", 15, False, MUTED), (after, 19, True, INK)):
        r = p.add_run()
        r.text = text
        r.font.size, r.font.bold, r.font.color.rgb, r.font.name = Pt(size), bold, color, "Calibri"
    para(tf, note, size=9.5, color=MUTED, space_after=0)


def s_sankey_mags(prs, D=None):
    """MAG refinement only (Andrew, 2026-12-17: "only show the MAG refinement curation and not the
    own-annotation content"): the same MAGs' QC class before and after steps 2-5."""
    C = load_counts()["mags"]
    R = C["refinement"]
    T, P = R["transitions"], R["pruned_by_class_before"]
    key = {"hq": "HQ", "mq": "MQ", "fail": "fail"}
    before = {f: sum(T[f"{key[f]}|{key[g]}"] for g in QC_FATES) for f in QC_FATES}
    after = {g: sum(T[f"{key[f]}|{key[g]}"] for f in QC_FATES) for g in QC_FATES}
    assert after["hq"] == R["hq"]["after"] and after["hq"] + after["mq"] == R["keep"]["after"]
    s = blank(prs)
    title(s, _check_title(f"Refinement: QC passes rise from {_n(R['keep']['before'])} to "
                          f"{_n(R['keep']['after'])}"),
          sub=f"The same {_n(C['mags'])} MAGs of {C['samples']} salterns samples, before and after "
              "contaminant contigs are removed")
    subs0 = {"hq": "≥ 90% complete, < 5% contam.", "mq": "≥ 50% complete, < 10% contam.",
             "fail": "below either bar, or GUNC fail"}
    nodes = [dict(id=f"b_{f}", col=0, value=before[f], name=nm, value_txt=_n(before[f]),
                  sub=subs0[f]) for f, nm in zip(QC_FATES, ("High quality", "Medium quality",
                                                             "Fails QC"))]
    subs1 = {"hq": f"{T['MQ|HQ'] + T['fail|HQ']} moved up, {T['HQ|MQ']} down",
             "mq": f"{T['fail|MQ']} rescued from fail",
             "fail": f"{_n(before['fail'] - after['fail'])} fewer"}
    nodes += [dict(id=f"a_{g}", col=1, value=after[g], name=nm, value_txt=_n(after[g]), fate=g,
                   sub=subs1[g]) for g, nm in zip(QC_FATES, ("High quality", "Medium quality",
                                                            "Fails QC"))]
    links = [(f"b_{f}", f"a_{g}", {g: T[f"{key[f]}|{key[g]}"]})
             for f in QC_FATES for g in QC_FATES if T[f"{key[f]}|{key[g]}"]]
    xr = 6.9
    sankey(s, 2, nodes, links, [("Before refinement", "iteration-0 bins"),
                                ("After refinement", "final bins")],
           x_right=xr, bottom=5.75, outline=True)
    # right: the before → after tiles (the loop itself is the slide before, s_mag_loop)
    x0 = xr + 0.35
    tf = textbox(s, x0, 1.5, W - M - x0, 0.5)
    para(tf, "What the loop on the previous slide changed", size=12, bold=True, color=INK,
         first=True, space_after=0)
    tiles = (("Pass QC", R["keep"], f"+{R['keep_gained']} MAGs, none lost"),
             ("High quality", R["hq"], "≥ 90% compl., < 5% contam."),
             ("GUNC pass", R["gunc_pass"],
              f"not chimeric · +{R['gunc_pass']['after'] - R['gunc_pass']['before']}"),
             ("≥ 10% contamination", R["contam_ge10"],
              f"median {R['contam_median']['before']:.1f}% → {R['contam_median']['after']:.1f}%"))
    tw, th, tg = (W - M - x0 - 0.12) / 2, 1.0, 0.12
    for k, (lab, v, note) in enumerate(tiles):
        _tile(s, x0 + (k % 2) * (tw + tg), 2.0 + (k // 2) * (th + tg), tw, th, lab,
              _n(v["before"]), _n(v["after"]), note)
    tf = textbox(s, x0, 4.35, W - M - x0, 0.6)
    para(tf, f"Cost: {_n(R['contigs_removed'])} contigs removed from {_n(R['mags_pruned'])} MAGs, "
             f"{100 * R['bp_removed'] / R['bp_before']:.1f}% of the sequence; median completeness "
             f"{R['compl_median']['before']:.1f}% → {R['compl_median']['after']:.1f}%",
         size=11.5, color=MUTED, first=True, space_after=0)
    legend(s, M, LEGEND_Y, QC_FATES, QC_NAMES)
    takeaway(s, f"{T['fail|HQ'] + T['fail|MQ']} failing MAGs pass QC after refinement; none fall out",
             M, 6.2, W - 2 * M)
    footer(s, f"Final vs iteration-0 bins, {C['samples']} samples (combined_031 runs) · "
              "final/refine_summary.tsv ·  presentations/sankey_counts.json")
    st = R["status"]
    notes(s, (
        f"This slide shows MAG refinement only: the same {_n(C['mags'])} MAGs of the {C['samples']} "
        "salterns samples, classed by CheckM2 and GUNC before refinement (the iteration-0 bins) and "
        "after it (the final bins). Each band is a number of MAGs; its colour is the class after "
        "refinement: dark teal, high quality (at least 90% complete, under 5% contaminated, GUNC "
        "pass); light teal, medium quality (passes QC: at least 50% complete, under 10% "
        "contaminated, GUNC pass); grey, fails QC. "
        f"Flows: {T['HQ|HQ']} stay high quality and {T['HQ|MQ']} drop to medium; {T['MQ|HQ']} medium "
        f"MAGs become high quality and {T['MQ|MQ']} stay medium; of the {before['fail']} that failed, "
        f"{T['fail|HQ']} become high quality, {T['fail|MQ']} medium and {T['fail|fail']} still fail. "
        "No MAG that passed QC fails afterwards. "
        "How refinement works (steps 2 to 5). Step 2 aligns each contig with minimap2 (asm20) to a "
        "panel: the MAG's own selected references, plus competitors, the best hit of each other GTDB "
        "genus in the MAG's hit list (up to 8) and every other MAG's references. Step 3 calls "
        "contamination with the combined rule: a contig is removed when a competitor explains it "
        "clearly better than the MAG's own reference (at least 30% aligned, 3 points more identity), "
        "when GUNC puts it in another clade in a MAG that fails GUNC, or when both its tetranucleotide "
        "composition and its coverage are outliers (z of 3 or more, contigs of 2.5 kb or more); these "
        "last two only when the contig does not align to the MAG's own reference. On 1,679 planted "
        "chimeras this rule removed planted contigs at 98.2% base-pair precision and 65% recall. "
        "Steps 4 and 5 prune those contigs, rebuild the MAG, re-run CheckM2 and GUNC, and apply a QC "
        "gate: a change is undone, and the MAG frozen, if contamination rises by more than 1 point, "
        "GUNC flips from pass to fail, or completeness falls by more than 2 points and by more than "
        "five times the contamination removed. The loop repeats until nothing is flagged, at most 5 "
        "rounds. Refinement only removes contigs; it never adds one. "
        f"Before and after: QC passes {_n(R['keep']['before'])} to {_n(R['keep']['after'])} "
        f"({R['keep_gained']} gained, {R['keep_lost']} lost); high quality {_n(R['hq']['before'])} to "
        f"{_n(R['hq']['after'])}; GUNC passes {_n(R['gunc_pass']['before'])} to "
        f"{_n(R['gunc_pass']['after'])}; MAGs at 10% contamination or more {R['contam_ge10']['before']} "
        f"to {R['contam_ge10']['after']}; median contamination {R['contam_median']['before']:.2f}% to "
        f"{R['contam_median']['after']:.2f}%. The cost: {_n(R['contigs_removed'])} contigs "
        f"({R['bp_removed'] / 1e6:.0f} Mbp, {100 * R['bp_removed'] / R['bp_before']:.1f}% of the bins' "
        f"sequence) removed from {_n(R['mags_pruned'])} MAGs ({P['HQ']} of the high-quality, "
        f"{P['MQ']} of the medium and {P['fail']} of the failing ones), and median completeness "
        f"{R['compl_median']['before']:.1f}% to {R['compl_median']['after']:.1f}%. "
        f"Loop outcomes: {_n(st['CONVERGED'])} converged, {st['FROZEN_QC']} frozen by the gate, "
        f"{st['ABSTAINED_NO_CHANGE']} with no reference and nothing to remove, "
        f"{st['MINORITY_ANCHOR'] + st['IDENTITY_CONFLICT'] + st['FLOOR']} left unpruned by a guard "
        f"({st['MINORITY_ANCHOR']} minority anchor, {st['IDENTITY_CONFLICT']} identity conflict, "
        f"{st['FLOOR']} size floor), {st['MAX_ITER']} stopped at 5 rounds. "
        "At Andrew's request (17 December) this slide no longer shows reference matching or the "
        "novel-organism genomes; those counts are in mag_pipeline/analysis/novel_mags/RESULT.md. "
        "minimap2, CheckM2 and GUNC have no GPU path in our stack; refinement ran on CPU. "
        "Source: final/refine_summary.tsv of the 39 combined_031 runs (the _0 and _final columns), "
        "counted by presentations/sankey_counts.py. Bands cross because MAGs move up between classes; "
        "a thin white edge keeps crossing bands apart."))
    return s



# ----------------------------------------------------------------------------------- contigs
def s_sankey_contigs(prs, D=None):
    C = load_counts()["contigs"]
    st, ch, res = C["step8_status"], C["clearinghouse"], C["clearinghouse_residual"]
    o7, t7, kn = C["step7_outcomes"], C["step7_tiers"], C["step7_knobs"]
    a1 = C["a1_credited"]
    mag_all = C["binned_refine"] + C["step6_recruited_kept"]
    hit_ng = st["unclustered"] + st["uninformative"]
    named = res["gtdb_only"] + res["novel_only"] + res["both"]
    unk = res["neither"]
    no7 = o7["e1:no_hit"] + o7["e2:no_hit"]
    weak7 = C["step7_to_step8"] - no7
    floor_e2 = C["step7_floors_bp"]["e2_skani_gtdb_r226"] // 1000
    # A1 is a separate, flagged credit, never added to the MAG: not in the headline share
    reach = mag_all + C["step7_own_genome"] + st["clustered"]
    s = blank(prs)
    title(s, _check_title(f"Contigs: {_pct(reach, C['assembly_contigs'])} reach a MAG or a genome"),
          sub=f"One salterns sample, {C['sample']}: every assembly contig of 1 kb or more")
    nodes = [dict(id="all", col=0, value=C["assembly_contigs"], name="Contigs",
                  value_txt=_n(C["assembly_contigs"]), sub="≥ 1 kb"),
             dict(id="binned", col=1, value=C["binned_refine"], name="In a MAG",
                  value_txt=_n(C["binned_refine"]), sub="42 MAGs"),
             dict(id="unb", col=1, value=C["unbinned_step6_pool"], name="Unbinned",
                  value_txt=_n(C["unbinned_step6_pool"])),
             dict(id="p2_mag", col=2, value=C["binned_refine"], name="", visible=False),
             dict(id="rec", col=2, value=C["step6_recruited_kept"], name="Recruited",
                  value_txt=_n(C["step6_recruited_kept"]),
                  sub=f"{_n(C['step6_gate_reverted'])} reverted by gate"),
             dict(id="norec", col=2, value=C["step7_pool"], name="Not recruited",
                  value_txt=_n(C["step7_pool"])),
             dict(id="p3_mag", col=3, value=mag_all, name="", visible=False),
             dict(id="own", col=3, value=C["step7_own_genome"], name="Own reference",
                  value_txt=_n(C["step7_own_genome"]), sub=f"→ {_n(C['step7_genomes'])} genomes"),
             dict(id="to8", col=3, value=C["step7_to_step8"], name="None of its own",
                  value_txt=_n(C["step7_to_step8"]),
                  sub=f"no hit {_n(no7)} · weak {_n(weak7)}"),
             dict(id="p4_mag", col=4, value=mag_all, name="", visible=False),
             dict(id="p4_own", col=4, value=C["step7_own_genome"], name="", visible=False),
             dict(id="greedy", col=4, value=st["clustered"], name="Greedy genome",
                  value_txt=_n(st["clustered"])),
             dict(id="nohit", col=4, value=st["no_hit"], name="No hit", value_txt=_n(st["no_hit"])),
             dict(id="hit", col=4, value=hit_ng, name="Hit, no genome", value_txt=_n(hit_ng)),
             dict(id="e_mag", col=5, value=mag_all, name="In a MAG", value_txt=_n(mag_all),
                  fate="mag", sub=f"{_n(C['step6_recruited_kept'])} of them by step 6"),
             dict(id="e_own", col=5, value=C["step7_own_genome"], name="Own-reference genome",
                  value_txt=_n(C["step7_own_genome"]), fate="genome",
                  sub=f"in {_n(C['step7_genomes'])} probabilistic genomes"),
             dict(id="e_greedy", col=5, value=st["clustered"], name="Greedy genome",
                  value_txt=_n(st["clustered"]), fate="genome",
                  sub=f"in {_n(C['greedy_genomes_with_contigs'])} of {_n(C['greedy_genomes'])} genomes"),
             dict(id="e_a1", col=5, value=a1, name="A1 credit to a MAG", value_txt=_n(a1),
                  fate="mag", sub="no hit, on a passing MAG · flagged"),
             dict(id="e_ch", col=5, value=named, name="Named by clearinghouse", value_txt=_n(named),
                  fate="ch", sub=f"GTDB {_n(res['gtdb_only'])} · novel {_n(res['novel_only'])} · "
                                 f"both {_n(res['both'])}"),
             dict(id="e_unk", col=5, value=unk, name="Unknown", value_txt=_n(unk),
                  fate="none", sub="no reference anywhere"),
             dict(id="e_hit", col=5, value=hit_ng, name="Hit, no genome", value_txt=_n(hit_ng),
                  fate="none")]
    gen = C["step7_own_genome"] + st["clustered"]
    links = [("all", "binned", {"mag": C["binned_refine"]}),
             ("all", "unb", {"mag": C["step6_recruited_kept"] + a1, "genome": gen, "ch": named,
                             "none": hit_ng + unk}),
             ("binned", "p2_mag", {"mag": C["binned_refine"]}),
             ("unb", "rec", {"mag": C["step6_recruited_kept"]}),
             ("unb", "norec", {"mag": a1, "genome": gen, "ch": named, "none": hit_ng + unk}),
             ("p2_mag", "p3_mag", {"mag": C["binned_refine"]}),
             ("rec", "p3_mag", {"mag": C["step6_recruited_kept"]}),
             ("norec", "own", {"genome": C["step7_own_genome"]}),
             ("norec", "to8", {"mag": a1, "genome": st["clustered"], "ch": named, "none": hit_ng + unk}),
             ("p3_mag", "p4_mag", {"mag": mag_all}), ("own", "p4_own", {"genome": C["step7_own_genome"]}),
             ("to8", "greedy", {"genome": st["clustered"]}),
             ("to8", "nohit", {"mag": a1, "ch": named, "none": unk}),
             ("to8", "hit", {"none": hit_ng}),
             ("p4_mag", "e_mag", {"mag": mag_all}), ("p4_own", "e_own", {"genome": C["step7_own_genome"]}),
             ("greedy", "e_greedy", {"genome": st["clustered"]}),
             ("nohit", "e_a1", {"mag": a1}), ("nohit", "e_ch", {"ch": named}),
             ("nohit", "e_unk", {"none": unk}), ("hit", "e_hit", {"none": hit_ng})]
    bottom = 5.2
    sankey(s, 6, nodes, links,
           [("Assembly", "this sample's contigs"),
            ("Binning", "steps 1–5"),
            ("Step 6 · recruit", "to the MAGs, then a QC gate"),
            ("Step 7 · own reference", "each contig searched alone"),
            ("Step 8 · top hits", "REFDB, greedy cover"),
            ("Result", "no hit: A1, then clearinghouse")], bottom=bottom)
    # what "own reference" means, on the slide
    tb = s.shapes.add_textbox(Inches(M), Inches(bottom + 0.3), Inches(W - 2 * M), Inches(0.62))
    tb.fill.solid()
    tb.fill.fore_color.rgb = LIGHT
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = Inches(0.12)
    tf.margin_top = tf.margin_bottom = Inches(0.04)
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    p = para(tf, "Own reference: ", size=11, bold=True, color=INK, first=True, space_after=0)
    r = p.add_run()
    r.text = (f"the contig is searched by itself, not through a MAG: minimap2 against 12,844 BV-BRC "
              f"genomes if under {floor_e2} kb, skani against GTDB r226 (mapped to BV-BRC) if longer. "
              f"If its best hits cover ≥ {kn['cov_min']:.0%} of it at ≥ {kn['t_family']:.0%} identity, "
              f"its tied best references become its own probabilistic genome. Contigs with the same "
              f"references share one: {_n(C['step7_own_genome'])} contigs → "
              f"{_n(C['step7_genomes'])} genomes.")
    r.font.size, r.font.bold, r.font.color.rgb = Pt(11), False, INK
    unb = C["unbinned_step6_pool"]
    legend(s, M, LEGEND_Y, FATE_ORDER, FATE_NAMES)
    takeaway(s, f"{_pct(gen, unb)} of unbinned contigs get a probabilistic genome; "
                f"{_pct(unk, unb)} stay unknown", M, 6.2, W - 2 * M)
    footer(s, f"{C['sample']}.combined_031: recruit, fragments, greedy v3 (A1 rule of 20 Dec) · clearinghouse "
              "skani rows of 12-16 ·  presentations/sankey_counts.json")
    notes(s, (
        f"This Sankey follows every assembly contig of 1 kb or more in one salterns sample, "
        f"{C['sample']} ({_n(C['assembly_contigs'])} contigs), through the MAG pipeline. Each band is "
        "a number of contigs; its colour is where they end: indigo, in a MAG or credited to one; "
        "teal, in a probabilistic genome; amber, named only by the clearinghouse; grey, no genome. "
        f"Binning and refinement (steps 1–5) put {_n(C['binned_refine'])} contigs into the 42 MAGs. "
        "Step 6 maps the unbinned contigs to the MAGs and their same-species references "
        f"(minimap2, then mag_read_lca): {_n(C['step6_recruited_pregate'])} are recruited, but the QC gate "
        f"reverts {_n(C['step6_gate_reverted'])} of them, the additions to MAGs whose CheckM2 "
        "completeness fell by more than 2 points or contamination rose by more than 1, so "
        f"{_n(C['step6_recruited_kept'])} join a MAG. "
        "Step 7, own reference: each remaining contig is searched by itself, not through a MAG, for "
        "references of its own. Contigs under "
        f"{floor_e2} kb ({_n(C['step7_bands']['e1'])}) go to minimap2 against REFDB, 12,844 BV-BRC "
        f"genomes (engine E1, floor {C['step7_floors_bp']['e1_minimap2_refdb']} bp); contigs of "
        f"{floor_e2} kb or more ({_n(C['step7_bands']['e2'])}) go to skani against GTDB r226, mapped "
        "to BV-BRC genome ids (engine E2; the floors come from the length study). A contig resolves "
        f"when its best hits cover at least {kn['cov_min']:.0%} of it at {kn['t_family']:.0%} identity "
        f"or more; the tier is species at {kn['t_species']:.0%}, genus at {kn['t_genus']:.0%}, family "
        f"at {kn['t_family']:.0%}. Every reference tied at the top score is kept, one per species, so "
        "a contig's reference set is usually one genome and sometimes several. "
        f"{_n(C['step7_own_genome'])} contigs resolve (minimap2 {_n(o7['e1:resolved'])}: species "
        f"{_n(t7['e1:species'])}, genus {_n(t7['e1:genus'])}, family {_n(t7['e1:family'])}; skani "
        f"{_n(o7['e2:resolved'])}: species {_n(t7['e2:species'])}, genus {_n(t7['e2:genus'])}). "
        "Contigs that resolve to the same reference set share one probabilistic genome: "
        f"{_n(C['step7_genomes'])} genomes, {_n(C['step7_genome_sizes']['single_contig'])} of them from a "
        f"single contig and the largest from {_n(C['step7_genome_sizes']['largest'])}. "
        f"The other {_n(C['step7_to_step8'])} have no reference of their own: {_n(no7)} hit nothing, "
        f"{_n(o7['e1:low_coverage'] + o7['e2:low_coverage'])} hit too little of their length and "
        f"{_n(o7['e1:low_identity'])} hit below {kn['t_family']:.0%} identity. They go to step 8 with "
        "the uncredited read pairs: minimap2 top hits against REFDB (-N 1000 -p 0.2), then the greedy "
        "cover, which groups fragments into genomes each defined by the references its fragments hit. "
        f"{_n(st['clustered'])} contigs land in {_n(C['greedy_genomes_with_contigs'])} of the sample's "
        f"{_n(C['greedy_genomes'])} greedy genomes (most hold only read pairs; each genome is its "
        "reference set, and its genome object is built later); "
        f"{_n(hit_ng)} hit references but join no greedy genome (most are placed on a MAG target by the "
        f"cover, {st['uninformative']} have too many hits); {_n(st['no_hit'])} hit nothing in REFDB. "
        "Greedy format 3 (the A1 rule Andrew set on 20 December; this sample redone on 21 December at "
        "1:50 AM CST, and all 39 samples pass their gate) routes those no-hit contigs. "
        f"{_n(a1)} sit on a QC-passing MAG with at least 500 aligned columns (no identity floor), "
        "directly or moved there from a MAG that fails QC (to the passing MAG with the most matched "
        "bases that clears the same bar), and are credited to that MAG (A1; "
        f"{_n(C['nohit_route'].get('residual_mag_below_bar', 0))} more sit on a MAG below the bar and "
        f"{_n(C['nohit_route'].get('residual_mag_failed_qc', 0))} only on MAGs that fail QC, and stay "
        "residual): a separate, flagged count that is never added to the MAG's "
        "sequence, so the title's share leaves them out; counting them it would be "
        f"{_pct(reach + a1, C['assembly_contigs'])}. "
        f"The other {_n(res['n'])} stay residual and go to the clearinghouse: skani against GTDB r232 "
        "(199,923 species representatives) and the 78,132 novel representatives, credited at 80% ANI "
        f"over 50% of the contig. {_n(named)} are named ({_n(res['gtdb_only'])} by GTDB alone, "
        f"{_n(res['novel_only'])} by the novel set alone, {_n(res['both'])} by both); {_n(unk)} stay "
        f"unknown. ({C['a1_named_by_clearinghouse']} of the A1 contigs would also have been named by "
        "the clearinghouse; the skani rows are those of 16 December, over all no-hit contigs, split "
        "here by each contig's route.) Greedy genomes are not QC-filtered here (pool QC has not run "
        "on the new pipeline's outputs yet). "
        "Compute: step 6 and every later step ran on CPU (minimap2, skani and the greedy build have "
        "no GPU path in our stack). Sources: recruit/summary.json, fragments/summary.json, "
        "greedy/summary.json and greedy/fragment_clusters.parquet (its nohit_route column) of the run, "
        "and the taxfold shadow's clearinghouse skani rows for this sample (hits_gtdb_r232 and "
        "hits_novel_reps, which reproduce q234/C/contig_shadow.json exactly); counted by "
        "presentations/sankey_counts.py. Bands under 0.012 inch are drawn at that width so they stay "
        "visible."))
    return s


# ----------------------------------------------------------------------------------- reads
def s_sankey_reads(prs, D=None):
    C = load_counts()["reads"]
    og, c6, st = C["origin"], C["origin_to_step6"], C["step8_status"]
    syl = C["sylph_joint_pct_of_no_hit"]
    nohit, a1 = st["no_hit"], C["a1_credited"]
    resid = nohit - a1
    named = round(resid * syl["total"] / 100)
    unk = resid - named
    n_g, n_n = round(resid * syl["gtdb_r232"] / 100), round(resid * syl["novel_reps"] / 100)
    credit = sum(c6[f"{o}|{t}"] for o in ("unbinned_contig", "unassembled") for t in ("P", "L"))
    mag_all = og["binned"] + credit
    hit_ng = st["unclustered"] + st["uninformative"]
    notmag = og["unbinned_contig"] + og["unassembled"]
    ncred = notmag - credit
    s = blank(prs)
    reach = mag_all + st["clustered"]          # A1 credit is flagged, not counted in the headline
    title(s, _check_title(f"Read pairs: {_pct(reach, C['pairs'])} reach a MAG or a genome"),
          sub=f"One salterns sample, {C['sample']}: {C['pairs'] / 1e6:.2f} M read pairs")
    nodes = [dict(id="all", col=0, value=C["pairs"], name="Read pairs", value_txt=_m(C["pairs"])),
             dict(id="binned", col=1, value=og["binned"], name="On MAG contigs",
                  value_txt=_m(og["binned"])),
             dict(id="notmag", col=1, value=notmag, name="Not on a MAG", value_txt=_m(notmag),
                  sub=f"{og['unassembled'] / 1e6:.1f} M unassembled · {og['unbinned_contig'] / 1e6:.1f} M unbinned"),
             dict(id="p2_mag", col=2, value=og["binned"], name="", visible=False),
             dict(id="cred", col=2, value=credit, name="Credited to a MAG", value_txt=_m(credit),
                  sub="≥ 96% identity to it"),
             dict(id="ncred", col=2, value=ncred, name="Not credited", value_txt=_m(ncred)),
             dict(id="p3_mag", col=3, value=mag_all, name="", visible=False),
             dict(id="greedy", col=3, value=st["clustered"], name="Greedy genome",
                  value_txt=_m(st["clustered"])),
             dict(id="nohit", col=3, value=nohit, name="No hit", value_txt=_m(nohit)),
             dict(id="hit", col=3, value=hit_ng, name="Hit, no genome", value_txt=_m(hit_ng)),
             dict(id="e_mag", col=4, value=mag_all, name="In a MAG", value_txt=_m(mag_all),
                  fate="mag", sub=f"{_m(credit)} of them by step 6"),
             dict(id="e_greedy", col=4, value=st["clustered"], name="Greedy genome",
                  value_txt=_m(st["clustered"]), fate="genome",
                  sub=f"in {_n(C['greedy_genomes'])} probabilistic genomes"),
             dict(id="e_a1", col=4, value=a1, name="A1 credit to a MAG", value_txt=_n(a1),
                  fate="mag", sub="no hit, on a passing MAG · flagged"),
             dict(id="e_ch", col=4, value=named, name="Named by sylph", value_txt=_m(named, True),
                  fate="ch", sub=f"GTDB {_m(n_g, True)} · novel {_m(n_n, True)}"),
             dict(id="e_unk", col=4, value=unk, name="Unknown", value_txt=_m(unk, True),
                  fate="none", sub="no hit in BV-BRC or the clearinghouse"),
             dict(id="e_hit", col=4, value=hit_ng, name="Hit, no genome", value_txt=_m(hit_ng),
                  fate="none")]
    links = [("all", "binned", {"mag": og["binned"]}),
             ("all", "notmag", {"mag": credit + a1, "genome": st["clustered"], "none": hit_ng + resid}),
             ("binned", "p2_mag", {"mag": og["binned"]}),
             ("notmag", "cred", {"mag": credit}),
             ("notmag", "ncred", {"mag": a1, "genome": st["clustered"], "none": hit_ng + resid}),
             ("p2_mag", "p3_mag", {"mag": og["binned"]}), ("cred", "p3_mag", {"mag": credit}),
             ("ncred", "greedy", {"genome": st["clustered"]}),
             ("ncred", "nohit", {"mag": a1, "none": resid}), ("ncred", "hit", {"none": hit_ng}),
             ("p3_mag", "e_mag", {"mag": mag_all}), ("greedy", "e_greedy", {"genome": st["clustered"]}),
             ("nohit", "e_a1", {"mag": a1}), ("nohit", "e_ch", {"ch": named}),
             ("nohit", "e_unk", {"none": unk}), ("hit", "e_hit", {"none": hit_ng})]
    sankey(s, 5, nodes, links,
           [("Your read pairs", "after QC"),
            ("Assembly + binning", "steps 1–5, 42 MAGs"),
            ("Step 6 · recruit", "credit to the MAGs, on the GPU"),
            ("Step 8 · top hits", "REFDB, greedy cover"),
            ("Result", "no hit: A1, then sylph")])
    legend(s, M, LEGEND_Y, FATE_ORDER, FATE_NAMES)
    takeaway(s, f"{_pct(nohit, C['pairs'])} of read pairs hit no BV-BRC genome; sylph names "
                f"≈{syl['total']:.0f}% of those", M, 6.2, W - 2 * M)
    footer(s, f"{C['sample']}.combined_031: read_assignments + greedy v3 fragment table (A1 rule of 20 Dec); "
              "sylph joint profile of 12-16 ·  presentations/sankey_counts.json")
    notes(s, (
        f"This Sankey follows every read pair of one salterns sample, {C['sample']} "
        f"({C['pairs']:,} pairs), through the MAG pipeline. Each band is a number of read pairs; its "
        "colour is where they end: indigo, in a MAG or credited to one; teal, in a probabilistic "
        "genome; amber, named only by the clearinghouse; grey, no genome. Read pairs never change a "
        "genome's sequence: they are abundance credit. "
        f"{_m(og['binned'])} pairs map to contigs binned into the 42 MAGs. The other {_m(notmag)} are "
        f"not on a MAG: {_m(og['unassembled'])} were never assembled and {_m(og['unbinned_contig'])} "
        "map only to unbinned contigs. Both groups take the same path from here, so the Sankey "
        "carries them as one band (drawn apart, their bands had to cross on the way to step 6). "
        "Step 6 (mag_read_lca, run on FM's GPU for this sample) credits a pair to a MAG when its best "
        "hit is that MAG or its same-species reference at 96% identity or more (tier L), 98% for the "
        f"precise tier P: {_n(credit)} pairs ({_n(c6['unassembled|P'] + c6['unassembled|L'])} "
        f"unassembled, {_n(c6['unbinned_contig|P'] + c6['unbinned_contig|L'])} on unbinned contigs). "
        "Reads skip step 7 (routing reads is not implemented). The uncredited pairs go to step 8: "
        "minimap2 top hits against REFDB (12,844 BV-BRC genomes, -N 1000 -p 0.2), then the greedy "
        f"cover. {_m(st['clustered'])} pairs land in the sample's {_n(C['greedy_genomes'])} greedy "
        "genomes, the probabilistic genomes for unbinned sequence (each is its reference set; the "
        f"genome objects are built later); {_n(hit_ng)} hit references but join no greedy genome "
        f"(about three in four placed on a MAG target by the cover, {_n(st['uninformative'])} with "
        f"too many hits); {_m(nohit)} hit nothing. "
        "Greedy format 3 (the A1 rule Andrew set on 20 December; this sample redone on 21 December at "
        "1:50 AM CST, and all 39 samples pass their gate) credits "
        f"{_n(a1)} of the no-hit pairs to the QC-passing MAG they sit on (A1: identity 0.92 or more at "
        "any coverage; a pair on a MAG that fails QC moves to the passing MAG with the most matched "
        "bases that clears the same bar; a separate, flagged count, left out of the title's share; "
        f"{_n(C['nohit_route'].get('residual_mag_below_bar', 0))} more sit on a MAG below the bar and "
        f"{_n(C['nohit_route'].get('residual_mag_failed_qc', 0))} only on MAGs that fail QC). "
        "The rest stay residual and go to the "
        "clearinghouse: one joint sylph profile against GTDB r232 and the 78,132 novel "
        f"representatives detects genomes holding about {syl['total']:.1f}% of them (GTDB "
        f"{syl['gtdb_r232']:.2f}%, novel {syl['novel_reps']:.2f}%). sylph estimates shares; it does not "
        "assign single pairs, so the amber band is an estimate (≈) and is not traced back to the "
        "earlier columns, whose no-hit bands are grey. The shares come from the 12-16 profile of all "
        f"no-hit pairs and are applied here to the {_m(resid)} residual ones. The rest, "
        f"≈{unk / 1e6:.2f} M pairs ({_pct(unk, C['pairs'])} of the sample), have no reference "
        "anywhere we can reach. Pool QC of the greedy genomes is not in these numbers yet. "
        "Compute: step 6 on the GPU; minimap2, the greedy build and sylph on CPU (no GPU path in our "
        "stack). Sources: recruit/read_assignments.parquet, the campaign's unassembled mask and "
        "greedy/fragment_clusters.parquet (status and nohit_route) of the run, counted by "
        "presentations/sankey_counts.py; the sylph shares are the 12-16 joint trial "
        "(overview_clearinghouse.py, ORCHESTRATOR_TODO 12-16 12:34 PM). Bands under 0.012 inch are "
        "drawn at that width so they stay visible."))
    return s


SANKEY_SLIDES = (s_sankey_16s, s_sankey_mags, s_sankey_contigs, s_sankey_reads)
