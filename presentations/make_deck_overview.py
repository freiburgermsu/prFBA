#!/usr/bin/env python
"""Build the simplified PrGR and prFBA overview deck: what was done, the results, why it matters (the
salterns), how users would use it, and the infrastructure it needs, after a title.

A short companion to the full update deck (make_deck.py); the method gets two slides (how a
probabilistic genome is built, and the old against the new genome selection), then one Sankey per
genomic input (16S, MAGs, contigs, read pairs; overview_sankey.py, counts from sankey_counts.json). It shares that deck's palette,
helpers and data loader: the GEM flux validation and the KBase build counts are loaded through it.
A few headline numbers are copied by hand from the full deck's slides (16S gene capture, the
controlled-test F1 values, the GPU throughput), and numbers the full deck does not carry (the
salterns read survey, the MAG pipeline, the clearinghouse) are read from their files or set as
constants; each constant below names its source. The diagrams are new, drawn as native shapes so
they stay editable.

    ~/Documents/py_venv/bin/python presentations/make_deck_overview.py
    # -> presentations/prFBA_overview_2026-12.pptx

Read-only on every input; writes only the output deck.
"""
import argparse
import json
import os

from pptx import Presentation
from pptx.chart.data import CategoryChartData
from pptx.dml.color import RGBColor
from pptx.enum.chart import XL_CHART_TYPE, XL_LABEL_POSITION
from pptx.enum.dml import MSO_LINE_DASH_STYLE
from pptx.enum.shapes import MSO_CONNECTOR, MSO_SHAPE
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.oxml.ns import qn
from pptx.util import Inches, Pt

import make_deck as MD
from overview_clearinghouse import s_clearinghouse
from overview_sankey import SANKEY_SLIDES
from make_deck import (M, W, H, BODY_TOP, DEEP, INK, TEAL, SEAFOAM, MINT, AMBER, AMBER_TXT, SEA_TXT,
                       WHITE, MUTED, LIGHT, HEAD, blank, background, title, footer, notes,
                       para, rect, textbox, stat, takeaway, flow, hbar, chart_title, style_chart)

OUT = os.path.join(MD.REPO, "presentations", "prFBA_overview_2026-12.pptx")
TITLE_MAX = 55                       # the brevity rule's title length (deck-brevity-style)
AMBER_LT = RGBColor(0xF5, 0xC4, 0x8A)
DOCS = os.path.dirname(MD.REPO)

# --- numbers the full deck does not carry, with their sources ------------------------------
# Salterns read survey v2 (MicrobiomeNotebooks/salterns/reassembly_2026/read_markers_v2/results/
# split_per_gene_by_habitat.tsv, group all_sediment_24): share of classified reads on kept-MAG
# contigs / other DAS Tool bins / unbinned contigs >= 1 kb / unassembled. Markers = the 8
# ribosomal-protein families (uL2, uL4, uL11, uL16, uS3, uS9, uS11, uS12) pooled by read count.
SALT_SPLIT_TSV = os.path.join(DOCS, "MicrobiomeNotebooks", "salterns", "reassembly_2026",
                              "read_markers_v2", "results", "split_per_gene_by_habitat.tsv")
SALT_MARKERS = ("uL2", "uL4", "uL11", "uL16", "uS3", "uS9", "uS11", "uS12")
# modelling_2026/synthesis/mcrA_genus_placement.tsv (v2, 12 unrestored cores, ANME excluded)
SALT_GENUS_TSV = os.path.join(DOCS, "MicrobiomeNotebooks", "salterns", "reassembly_2026",
                              "modelling_2026", "synthesis", "mcrA_genus_placement.tsv")
SALT_SPECIES_MAGS = 585              # read_markers/README.md "Why"; one methanogen (Methanolobus)
# mag_pipeline: the planted-contaminant benchmark of steps 2-5, the rule adopted for all 39
# samples (combined:031): pooled bp-precision and bp-recall over 1,679 real chimeras
# (mag_pipeline/REPORT_2026-12-03.md, "Planted-contaminant benchmark")
PLANTED = {"rule": "combined:031", "chimeras": 1679, "precision": 0.982, "recall": 0.650}
SALT_FINAL_MAGS = 1394               # runs/novel_mag_db/kbdl/NOTE_TO_CHRIS_DRAFT.md: 39 samples
SALT_NOVEL = 335                     # same note: classes C + B-self, staged in KBDL for review
# Clearinghouse (KBDL / BERDL kbaseincubator.genome_clearhouse): genomes searched in full
# (ORCHESTRATOR_TODO 12-06: 5,824,533) and its representatives (analysis/clearinghouse_capture)
CH_GENOMES = 5824533
CH_REPS_GTDB = 199923                # GTDB r232 species representatives
CH_REPS_NOVEL = 78132                # novel_all_representatives (SPIRE, MGnify, ATB, BV-BRC)
# The novel reps dereplicate genomes outside GTDB r220; about 29% now fall inside GTDB r232 species
# (mag_pipeline session, 12-16: 1,500-rep sample, 95% CI 26.6-31.4; an ANI-only count gives 22,718), so the
# 278,055 representatives are about 255,000 distinct species (199,923 + ~55,500; an estimate)
CH_SPECIES_EST = 255000
# 16S validation, original panel, source genome removed, among answered amplicons
# (full deck s07_validation: gene_capture_by_region.json, taxacc_region_summary.json)
GENECAP_NOVEL = "0.66–0.70"
FAMILY_NOVEL = "0.76–0.85"
# Controlled shared-reference benchmark, leave-genus-out, population EC F1 (full deck
# s16_kfold_result: shared_reference/data/summary_genus.json)
KFOLD = {"prfba": 0.687, "picrust2": 0.779, "vote": 0.709}
GPU_GCUPS = 57.3                     # full deck s04_alignment (one RTX 5070 Ti)


def check_title(text):
    if len(text) > TITLE_MAX:
        raise SystemExit(f"title over {TITLE_MAX} characters: {text!r}")
    return text


def chip(s, x, y, w, text, fill, color, *, h=0.3, size=11, line=None):
    c = rect(s, x, y, w, h, fill, line=line, adj=0.5)
    tf = c.text_frame
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    para(tf, text, size=size, bold=True, color=color, align=PP_ALIGN.CENTER, first=True,
         space_after=0)
    return c


STATUS = {"shipped": (DEEP, MINT, None), "validated": (TEAL, WHITE, None),
          "in production": (SEAFOAM, INK, None), "in progress": (AMBER, INK, None),
          "exists": (MINT, INK, None), "prototyped": (SEAFOAM, INK, None),
          "to build": (WHITE, AMBER_TXT, AMBER)}


def status_chip(s, x, y, w, key, *, h=0.3):
    fill, color, line = STATUS[key]
    return chip(s, x, y, w, key, fill, color, h=h, line=line)


def line(s, x1, y1, x2, y2, *, color=TEAL, width=1.75, head=False):
    c = s.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(x1), Inches(y1), Inches(x2),
                               Inches(y2))
    c.line.color.rgb = color
    c.line.width = Pt(width)
    if head:
        ln = c.line._get_or_add_ln()
        ln.append(ln.makeelement(qn("a:tailEnd"), {"type": "triangle", "w": "med", "len": "med"}))
    return c


def arrow(s, x, y, w, h, *, color=TEAL, shape=MSO_SHAPE.RIGHT_ARROW):
    a = s.shapes.add_shape(shape, Inches(x), Inches(y), Inches(w), Inches(h))
    a.fill.solid()
    a.fill.fore_color.rgb = color
    a.line.fill.background()
    a.shadow.inherit = False
    return a


def card(s, x, y, w, h, head, sub, *, fill=LIGHT, hcolor=INK, scolor=MUTED, hsize=16,
         ssize=12, align=PP_ALIGN.LEFT, anchor=MSO_ANCHOR.MIDDLE, right_pad=0.14):
    b = rect(s, x, y, w, h, fill)
    tf = b.text_frame
    tf.margin_left = Inches(0.16)
    tf.margin_right = Inches(right_pad)
    tf.margin_top = tf.margin_bottom = Inches(0.06)
    tf.vertical_anchor = anchor
    para(tf, head, size=hsize, bold=True, color=hcolor, font=HEAD, align=align, first=True,
         space_after=1)
    if sub:
        para(tf, sub, size=ssize, color=scolor, align=align, space_after=0, line=0.95)
    return b


def finish_stats():
    """As make_deck.main(): one value size for all of a slide's auto-sized stat cards."""
    if MD._STATS:
        size = min(v for _, v in MD._STATS)
        for run, _ in MD._STATS:
            run.font.size = Pt(size)
    MD._STATS.clear()


def read_tsv(path):
    import csv
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def salterns_inputs():
    rows = read_tsv(SALT_SPLIT_TSV)
    keys = ("frac_kept_mag", "frac_other_bin", "frac_unbinned", "frac_unassembled")

    def pooled(group, labels):
        rs = [r for r in rows if r["group"] == group and r["label"] in labels]
        if len(rs) != len(labels):
            raise SystemExit(f"{SALT_SPLIT_TSV}: {group} lacks some of {labels}")
        n = sum(int(r["reads"]) for r in rs)
        return n, [sum(int(r["reads"]) * float(r[k]) for r in rs) / n for k in keys]

    mcr = pooled("all_sediment_24", ("mcrA",))
    mk = pooled("all_sediment_24", SALT_MARKERS)
    water = pooled("water_15", ("mcrA",))
    cores = pooled("unrestored_cores_12", ("mcrA",))
    g = read_tsv(SALT_GENUS_TSV)
    tot = sum(int(r["reads"]) for r in g)
    other = [r for r in g if r["genus"] != "Methanolobus"]
    n_other = sum(int(r["reads"]) for r in other)
    mhp = next(r for r in g if r["genus"] == "Methanohalophilus")
    return {"mcrA": mcr, "markers": mk, "water": water, "cores": cores, "genus_total": tot,
            "other": n_other, "other_genera": len(other),
            "other_in_mag": sum(int(r["kept_mag"]) for r in other),
            "other_unasm": sum(int(r["unassembled"]) for r in other),
            "methanolobus_in_mag": int(next(r for r in g if r["genus"] == "Methanolobus")
                                       ["kept_mag"]),
            "mhp": (int(mhp["reads"]), int(mhp["kept_mag"]), int(mhp["unassembled"]))}


def pct(x, d=0):
    return f"{100 * x:.{d}f}"


# ------------------------------------------------------------------------------ slides
def s1_title(prs, D):
    s = blank(prs)
    background(s, DEEP)
    tf = textbox(s, M, 1.35, W - 2 * M, 2.2)
    para(tf, "PrGR and prFBA", size=60, bold=True, color=WHITE, font=HEAD, first=True, space_after=2)
    para(tf, "Probabilistic genomes from any sequence, and the metabolic models they make",
         size=22, color=MINT, font=HEAD, space_after=0)
    chips = ("What we did", "Results", "Why: the salterns", "How users use it", "Infrastructure")
    gap = 0.25
    cw = (W - 2 * M - gap * (len(chips) - 1)) / len(chips)
    for i, t in enumerate(chips):
        c = rect(s, M + i * (cw + gap), 4.0, cw, 0.7, RGBColor(0x0A, 0x4A, 0x55), line=SEAFOAM)
        ctf = c.text_frame
        ctf.margin_left = ctf.margin_right = Inches(0.1)
        ctf.margin_top = ctf.margin_bottom = 0
        ctf.vertical_anchor = MSO_ANCHOR.MIDDLE
        para(ctf, t, size=16, bold=True, color=WHITE, align=PP_ALIGN.CENTER, first=True,
             space_after=0)
    tf2 = textbox(s, M, 5.9, W - 2 * M, 0.4)
    para(tf2, "Andrew Freiburger  ·  Tyo & Henry labs  ·  Overview, December 2026", size=13,
         color=MINT, first=True, space_after=0)
    notes(s, "A short overview of PrGR (probabilistic genome reconstruction) and prFBA (probabilistic "
             "flux balance analysis) in five slides: what was built, what the validation shows, "
             "why it matters in a real system (the salterns), how users would use it, and the "
             "infrastructure needed to offer it as a service. The full detail, every caveat and "
             "every source is in the project update deck, prFBA_updates_2026-12.pptx, from which "
             "this deck's numbers are drawn; numbers that deck does not carry (the salterns read "
             "survey, the MAG pipeline and the clearinghouse) cite their own files in the notes.")
    return s


def s2_what(prs, D):
    s = blank(prs)
    title(s, check_title("One probabilistic genome from any sequence"),
          sub="Hit the input against reference genomes and MAGs; its closest relatives vote "
              "on each function")
    inputs = [("16S amplicon", "alignment, on GPU", "shipped"),
              ("Genome", "isolate, by ANI", "validated"),
              ("Your MAG", "ANI + contig audit", "validated"),
              ("Contigs", "past a length floor", "in production"),
              ("Reads", "then a greedy cover", "in progress")]
    y0, ch, gap = 1.74, 0.76, 0.11
    x0, cw = M, 3.0                                    # inputs
    rx, rw = x0 + cw + 0.42, 3.05                      # what they are hit against
    cx, bw = rx + rw + 0.5, 2.85                       # the probabilistic genome
    ox = cx + bw + 0.42                                # what it gives
    ow = W - M - ox
    yc = [y0 + i * (ch + gap) + ch / 2 for i in range(len(inputs))]
    ybot = y0 + len(inputs) * (ch + gap) - gap
    ymid = (y0 + ybot) / 2
    for hx, hw, txt in ((x0, cw, "Your sequence"), (rx, rw, "Hit against"),
                        (cx, bw, "Merged into"), (ox, ow, "Gives")):
        label(s, hx, y0 - 0.3, hw, 0.24, txt, size=10.5, color=MUTED, bold=True,
              align=PP_ALIGN.LEFT)
    for i, (head, sub, st) in enumerate(inputs):
        y = y0 + i * (ch + gap)
        card(s, x0, y, cw, ch, head, sub, hsize=15, ssize=11.5, right_pad=1.4)
        status_chip(s, x0 + cw - 1.36, y + (ch - 0.3) / 2, 1.24, st)
        line(s, x0 + cw, yc[i], rx - 0.03, yc[i], color=RGBColor(0x9F, 0xB4, 0xB8), head=True)
    # the targets: reference genomes (16S, genome and MAG inputs) and MAGs (contigs and reads)
    pgap = 0.2                                         # pools stop this far past their last input
    pools = [("Reference genomes", RGBColor(0xD9, 0xEE, 0xEC), y0, yc[2] + pgap,
              [("459,301 BV-BRC 16S copies", "16S"),
               ("GTDB r226 by ANI, built from BV-BRC", "genomes, MAGs"),
               ("BV-BRC genomes, by read mapping", "unplaced contigs, reads")]),
             ("MAGs", RGBColor(0xE3, 0xF5, 0xF1), yc[3] - pgap, ybot,
              [("this sample's own MAGs", "first stop"),
               ("public MAGs + GTDB r232", "the clearinghouse: last stop")])]
    for head, fill, py0, py1, rows in pools:
        b = rect(s, rx, py0, rw, py1 - py0, fill)
        tf = b.text_frame
        tf.margin_left = tf.margin_right = Inches(0.16)
        tf.margin_top = tf.margin_bottom = Inches(0.08)
        tf.vertical_anchor = MSO_ANCHOR.MIDDLE
        para(tf, head, size=15, bold=True, color=INK, font=HEAD, first=True, space_after=3)
        for main_, who in rows:
            para(tf, main_, size=11.5, color=INK, space_after=0, line=0.95)
            para(tf, who, size=10, color=SEA_TXT, bold=True, space_after=4, line=0.95)
    # what no MAG takes goes on to the reference genomes
    ug0, ug1 = yc[2] + pgap, yc[3] - pgap
    arrow(s, rx + rw / 2 - 0.13, ug0 + 0.04, 0.26, ug1 - ug0 - 0.08, color=MUTED,
          shape=MSO_SHAPE.UP_ARROW)
    label(s, rx + rw / 2 + 0.2, ug0, rw / 2 - 0.2, ug1 - ug0, "unplaced", size=10.5,
          color=MUTED, italic=True, align=PP_ALIGN.LEFT)
    for py in ((y0 + ug0) / 2, (ug1 + ybot) / 2):
        line(s, rx + rw, py, cx - 0.04, ymid, color=TEAL, width=1.75, head=True)
    # the probabilistic genome: three related references, merged by function
    by, bh = ymid - 1.75, 3.5
    rect(s, cx, by, bw, bh, DEEP)
    tf = textbox(s, cx + 0.15, by + 0.15, bw - 0.3, 0.45)
    para(tf, "Probabilistic genome", size=17, bold=True, color=WHITE, font=HEAD,
         align=PP_ALIGN.CENTER, first=True, space_after=0)
    sq, sg_ = 0.36, 0.07
    lx = cx + 0.17
    gx = cx + 1.02
    present = [(1, 1, 1, 0), (1, 1, 0, 0), (1, 0, 1, 1)]
    letters = "ABCD"
    w3 = vote_weights(VOTE3_IDS)
    for r, row in enumerate(present):
        ry = by + 0.78 + r * (sq + 0.09)
        t = textbox(s, lx, ry, 0.85, sq, anchor=MSO_ANCHOR.MIDDLE)
        para(t, f"relative {r + 1}", size=10.5, color=MINT, first=True, space_after=0, line=0.9)
        para(t, f"weight {w3[r]:.2f}", size=9.5, color=WHITE, bold=True, space_after=0, line=0.9)
        for j, on in enumerate(row):
            c = rect(s, gx + j * (sq + sg_), ry, sq, sq, TEAL if on else DEEP,
                     line=None if on else RGBColor(0x2E, 0x5F, 0x68), adj=0.12)
            if on:
                alpha(c, round(35 + 65 * w3[r]))         # a farther relative is drawn fainter
                ctf = c.text_frame
                ctf.margin_left = ctf.margin_right = ctf.margin_top = ctf.margin_bottom = 0
                ctf.vertical_anchor = MSO_ANCHOR.MIDDLE
                para(ctf, letters[j], size=11, bold=True, color=WHITE, align=PP_ALIGN.CENTER,
                     first=True, space_after=0)
    py = by + 0.78 + 3 * (sq + 0.09) + 0.12
    line(s, lx, py - 0.07, gx + 4 * sq + 3 * sg_, py - 0.07, color=SEAFOAM, width=1)
    t = textbox(s, lx, py, 0.85, sq, anchor=MSO_ANCHOR.MIDDLE)
    para(t, "share q", size=10.5, bold=True, color=MINT, first=True, space_after=0, line=0.9)
    para(t, f"keep ≥ {SEL_Q}", size=9.5, bold=True, color=WHITE, space_after=0, line=0.9)
    for j in range(4):
        qj = vote_q(w3, [row[j] for row in present])
        v, kept = dec(qj), qj >= SEL_Q
        c = rect(s, gx + j * (sq + sg_), py, sq, sq, MINT if kept else DEEP,
                 line=None if kept else MINT, adj=0.12)
        if not kept:
            c.line.dash_style = MSO_LINE_DASH_STYLE.DASH
        ctf = c.text_frame
        ctf.margin_left = ctf.margin_right = ctf.margin_top = ctf.margin_bottom = 0
        ctf.vertical_anchor = MSO_ANCHOR.MIDDLE
        para(ctf, v, size=11, bold=True, color=INK if kept else MINT, align=PP_ALIGN.CENTER,
             first=True, space_after=0)
    t = textbox(s, cx + 0.15, by + bh - 0.62, bw - 0.3, 0.5)
    para(t, "abstains when no relative is close", size=11.5, italic=True, color=MINT,
         align=PP_ALIGN.CENTER, first=True, space_after=0)
    # what it gives
    outs = [("Pangenome", "of the input's organism"),
            ("Refined MAG", "contaminant contigs removed"),
            ("Metabolic model", "prFBA, community FBA")]
    oh, og = 1.0, 0.25
    oy0 = ymid - (3 * oh + 2 * og) / 2
    for i, (head, sub) in enumerate(outs):
        oy = oy0 + i * (oh + og)
        card(s, ox, oy, ow, oh, head, sub, hsize=15, ssize=11.5)
        line(s, cx + bw, ymid, ox - 0.03, oy + oh / 2, head=True)
    takeaway(s, "Every input becomes the same object: a probabilistic genome", M, 6.22,
             W - 2 * M)
    footer(s, "shipped: in KBase  ·  validated: 10,000-genome benchmarks  ·  in production: "
              "salterns pipeline  ·  in progress: read-cluster genomes")
    notes(s, "PrGR started as a way to turn a 16S amplicon into a probabilistic genome, and so, "
             "through prFBA, into a metabolic model; the same idea now covers every kind of sequence. Whatever comes in is hit against a set of "
             "reference genomes or MAGs, and which set depends on the input. A 16S amplicon is "
             "aligned against the 459,301 unique 16S sequences that BV-BRC annotates in its "
             "reference genomes (1,428,909 records from about 315,000 genomes; edlib prefilter, "
             "GPU Smith-Waterman, Biopython for the top 100 hits). An isolate genome or a MAG is "
             "searched by whole-genome average nucleotide identity (skani) against the GTDB r226 "
             "sketch (732,475 genomes); its hits are mapped to BV-BRC genome ids, because the "
             "probabilistic genome is built from BV-BRC's own annotation. Contigs and reads that "
             "no MAG took (the salterns MAG pipeline) go first to the sample's own MAGs: step 6 "
             "maps them against those MAGs and their references (mag_read_lca, on CPU in the "
             "pipeline), and a contig that fits joins the best MAG. What stays unplaced is "
             "mapped with minimap2 against the pipeline's local collection of BV-BRC genomes "
             "(REFDB, which grows as the pipeline fetches references): fragments past the length "
             "floor get their own probabilistic genome (step 7), and shorter fragments and reads "
             "are grouped by their shared top hits in a greedy cover (steps 8 and 9). What still "
             "has no hit is searched last against the clearinghouse's representatives, GTDB "
             "r232's species representatives plus 78,132 novel representatives that are mostly "
             "public MAGs (SPIRE and MGnify); those hits credit the reads to a public genome, "
             "while the probabilistic genomes themselves are built from BV-BRC references. The "
             "relatives then vote. Each is weighted by its distance to the input, "
             "exp(−(best identity − its identity)/0.02), and a function's share q is the weight "
             "of the relatives that carry it over the weight of all of them; functions with q of "
             f"0.5 or more are kept. In the drawing the three relatives (identity {VOTE3_IDS[0]}, "
             f"{VOTE3_IDS[1]} and {VOTE3_IDS[2]}) weigh {w3[0]:.2f}, {w3[1]:.2f} and {w3[2]:.2f}: "
             "A is in all three (q = 1), B in the two closest "
             f"({vote_q(w3, (1, 1, 0)):.2f}), C in the first and third "
             f"({vote_q(w3, (1, 0, 1)):.2f}), and D only in the farthest "
             f"({vote_q(w3, (0, 0, 1)):.2f}), so D is left out. The vote has been the default gene "
             "content of the 16S path since 20 December, by gene family at first and by single function since 30 December; the MAG, contig and read paths of the "
             "MAG pipeline still take the merged relatives until its port is adopted. Each kept "
             "function carries a weight p (E3: the same identity weighting over the 100-hit "
             "neighborhood, shrunk toward a family prior). When no relative is close enough (below the family floor of 0.865 16S "
             "identity, or ANI 83 with 15% aligned fraction for genomes) it abstains instead of "
             "guessing. Because the probabilistic genome is voted by related "
             "genomes, it is a pangenome of the input's organism, built from the input "
             "sequence. A caveat on that word: a short amplicon resolves only a genus or a "
             "family, so its pangenome is that of the genus or family; genome, MAG and contig inputs resolve to species "
             "far more often. For a MAG it also serves as a yardstick: each contig is aligned to the "
             "MAG's own references and to competitors, contigs that belong elsewhere are "
             "removed, and the loop repeats until nothing is flagged. Status: the 16S path is "
             f"shipped, with {D_kbase_total(D):,} probabilistic genomes in KBase from two "
             "real-ASV studies; the genome and MAG paths are validated on 10,000-genome "
             "benchmarks; contigs and MAG refinement run in production on the 39 salterns "
             "samples; for reads, clusters are built in 27 of 39 samples (interim), and their "
             "genome objects are the next step (decision of 15 Dec: only the 13,508 clusters "
             "above 1,000 read pairs). Sources: the update deck's pipeline, selection and "
             "synthetic-genome slides; mag_pipeline/README.md (steps 1, 6-9), refdb.py, "
             "fragsearch.py; mag_validation/DESIGN_v1.md (the GTDB r226 sketch).")
    return s


def alpha(shape, pct_opaque):
    """Translucent solid fill (python-pptx has no API for it): <a:alpha> on the srgbClr."""
    clr = shape._element.spPr.find(qn("a:solidFill")).find(qn("a:srgbClr"))
    clr.append(clr.makeelement(qn("a:alpha"), {"val": str(int(pct_opaque * 1000))}))


def oval(s, cx, cy, r, fill, *, line_color=None, line_w=1.5):
    o = s.shapes.add_shape(MSO_SHAPE.OVAL, Inches(cx - r), Inches(cy - r), Inches(2 * r),
                           Inches(2 * r))
    o.fill.solid()
    o.fill.fore_color.rgb = fill
    if line_color is None:
        o.line.fill.background()
    else:
        o.line.color.rgb = line_color
        o.line.width = Pt(line_w)
    o.shadow.inherit = False
    return o


def label(s, x, y, w, h, text, *, size=11, color=MUTED, bold=False, align=PP_ALIGN.CENTER,
          italic=False):
    tf = textbox(s, x, y, w, h, anchor=MSO_ANCHOR.MIDDLE)
    para(tf, text, size=size, bold=bold, color=color, align=align, italic=italic, first=True,
         space_after=0)
    return tf


GRAY = RGBColor(0xC9, 0xD6, 0xD8)


def s2b_method(prs, D):
    """The probabilistic-genome method in four panels, condensed from the Aim I method slides of
    the Tyo-lab research deck (NWU/tyo/Research VI.pptx slides 6-8, panels a-d: genome database ->
    primer-cut gene database -> best-matched genomes -> union with gene frequencies -> GEM with
    probability-weighted reactions), redrawn with the current pipeline's rules and numbers."""
    s = blank(prs)
    title(s, check_title("How a probabilistic genome is built"),
          sub="16S shown · genomes, MAGs and contigs swap steps 1–2 for whole-genome ANI")
    n, gap = 4, 0.38
    pw = (W - 2 * M - gap * (n - 1)) / n
    py, ph = BODY_TOP + 0.1, 4.45
    vy, vh = py + 0.72, 2.35                    # each panel's drawing area
    heads = ["Mirror the database", "Find the relatives", "Merge by function",
             "Model with p"]
    caps = [("Each reference genome's 16S genes form a mirror database",
             "1.43 M copies → 459,301 unique"),
            ("Align the ASV; weight each close relative by its identity",
             ("one genome per species", "abstain below 0.865 identity")),
            ("Relatives vote on each function, weighted by closeness",
             ("q = its carriers' share of the weight", f"kept when q ≥ {SEL_Q}")),
            ("Reactions inherit their genes' p; prFBA prefers high-p routes",
             "p never removes a reaction")]
    xs = [M + i * (pw + gap) for i in range(n)]
    for i, x in enumerate(xs):
        rect(s, x, py, pw, ph, LIGHT)
        num = oval(s, x + 0.36, py + 0.36, 0.2, TEAL)
        ntf = num.text_frame
        ntf.margin_left = ntf.margin_right = ntf.margin_top = ntf.margin_bottom = 0
        ntf.vertical_anchor = MSO_ANCHOR.MIDDLE
        para(ntf, str(i + 1), size=13, bold=True, color=WHITE, align=PP_ALIGN.CENTER, first=True,
             space_after=0)
        label(s, x + 0.66, py + 0.16, pw - 0.76, 0.4, heads[i], size=16, color=INK, bold=True,
              align=PP_ALIGN.LEFT)
        tf = textbox(s, x + 0.2, vy + vh + 0.15, pw - 0.4, 1.15)
        para(tf, caps[i][0], size=13, color=INK, first=True, space_after=4, line=0.95)
        data = caps[i][1] if isinstance(caps[i][1], tuple) else (caps[i][1],)
        for dl in data:
            para(tf, dl, size=11.5, color=TEAL, bold=True, space_after=0)
        if i < n - 1:
            arrow(s, x + pw + (gap - 0.24) / 2, py + ph / 2 - 0.15, 0.24, 0.3)

    # 1: reference genomes, each with its 16S locus, pulled out into a full-length mirror database
    x = xs[0]
    gx, gw = x + 0.3, pw - 0.6
    label(s, gx, vy - 0.05, gw, 0.25, "reference genomes", size=11)
    for j, off in enumerate((0.25, 0.95, 1.5)):
        gy = vy + 0.27 + j * 0.3
        rect(s, gx, gy, gw, 0.17, GRAY, adj=0.5)
        rect(s, gx + off, gy, 0.34, 0.17, MINT, adj=0.5)
    arrow(s, x + pw / 2 - 0.15, vy + 1.2, 0.3, 0.42, color=MUTED, shape=MSO_SHAPE.DOWN_ARROW)
    label(s, x + pw / 2 + 0.2, vy + 1.2, pw / 2 - 0.3, 0.42, "pull out\nthe 16S", size=10.5,
          align=PP_ALIGN.LEFT)
    for j in range(3):
        rect(s, x + pw / 2 - 0.88 + j * 0.62, vy + 1.78, 0.5, 0.17, MINT, adj=0.5)
    label(s, gx, vy + 2.0, gw, 0.25, "16S mirror database", size=11, color=SEA_TXT, bold=True)

    # 2: the query against the mirror; every hit above the family floor votes, by identity
    x = xs[1]
    w3 = vote_weights(VOTE3_IDS)
    rect(s, x + 0.3, vy + 0.02, 0.95, 0.2, AMBER, adj=0.5)
    label(s, x + 1.32, vy - 0.02, 0.8, 0.28, "your ASV", size=11, color=AMBER_TXT,
          bold=True, align=PP_ALIGN.LEFT)
    label(s, x + 0.2, vy + 0.26, 0.6, 0.22, "identity", size=9.5, align=PP_ALIGN.LEFT)
    label(s, x + pw - 0.85, vy + 0.26, 0.65, 0.22, "weight", size=9.5, align=PP_ALIGN.RIGHT)
    far = (0.861, 0.842)                               # below the family floor: no vote
    assert max(far) < 0.865 <= min(VOTE3_IDS)
    for j, idv in enumerate((*VOTE3_IDS, *far)):
        ry = vy + 0.55 + j * 0.31
        votes = j < len(VOTE3_IDS)
        label(s, x + 0.2, ry - 0.04, 0.55, 0.27, f"{idv:.3f}", size=10.5,
              color=INK if votes else MUTED, bold=votes, align=PP_ALIGN.LEFT)
        bar = rect(s, x + 0.78, ry, 1.05 * (idv - 0.80) / 0.19, 0.19, TEAL if votes else GRAY,
                   adj=0.5)
        if votes:
            alpha(bar, round(35 + 65 * w3[j]))
        label(s, x + pw - 0.85, ry - 0.04, 0.65, 0.27, f"{w3[j]:.2f}" if votes else "no vote",
              size=10.5, color=SEA_TXT if votes else MUTED, bold=votes, align=PP_ALIGN.RIGHT)
    label(s, x + 0.1, vy + 2.13, pw - 0.2, 0.24, f"weight = exp(−Δidentity / {SEL_TAU})", size=11,
          color=SEA_TXT, bold=True)

    # 3: the relatives' functions as a Venn diagram; each region shows its weighted share q
    x = xs[2]
    cx, cy, r, d = x + pw / 2, vy + 1.12, 0.6, 0.34
    centers = [(cx - d, cy - 0.2), (cx + d, cy - 0.2), (cx, cy + 0.38)]
    for (ox, oy), wt in zip(centers, w3):
        o = oval(s, ox, oy, r, TEAL, line_color=TEAL, line_w=0.75 + 2.25 * wt)
        alpha(o, round(8 + 30 * wt))                   # the closer the relative, the stronger
    for (lx, ly), k in (((cx - 0.82, cy - 0.98), 0), ((cx + 0.82, cy - 0.98), 1),
                        ((cx, cy + 1.12), 2)):
        label(s, lx - 0.62, ly - 0.12, 1.24, 0.24, f"relative {k + 1}: {w3[k]:.2f}", size=10.5,
              color=INK, bold=True)
    regions = [((cx - 0.55, cy - 0.33), (1, 0, 0)), ((cx + 0.55, cy - 0.33), (0, 1, 0)),
               ((cx, cy + 0.68), (0, 0, 1)), ((cx, cy - 0.45), (1, 1, 0)),
               ((cx - 0.38, cy + 0.27), (1, 0, 1)), ((cx + 0.38, cy + 0.27), (0, 1, 1)),
               ((cx, cy + 0.02), (1, 1, 1))]
    for (lx, ly), inn in regions:
        qv = vote_q(w3, inn)
        if qv >= SEL_Q:                                # kept: a filled pill
            pill = rect(s, lx - 0.19, ly - 0.115, 0.38, 0.23, DEEP, adj=0.5)
            ptf = pill.text_frame
            ptf.margin_left = ptf.margin_right = ptf.margin_top = ptf.margin_bottom = 0
            ptf.vertical_anchor = MSO_ANCHOR.MIDDLE
            para(ptf, dec(qv), size=11, bold=True, color=WHITE, align=PP_ALIGN.CENTER, first=True,
                 space_after=0)
        else:
            label(s, lx - 0.22, ly - 0.15, 0.44, 0.3, dec(qv), size=11, color=MUTED)

    # 4: a small network; flux prefers the high-p route (a translucent band under A→B→D)
    x = xs[3]
    nx0, nx1 = x + 0.85, x + pw - 0.85
    # nodes are metabolites m1-m4 (slide 2 already uses A-D for functions)
    nodes = {"m1": (nx0, vy + 0.35), "m2": (nx1, vy + 0.35), "m3": (nx0, vy + 1.6),
             "m4": (nx1, vy + 1.6)}
    for (ax, ay), (bx, by) in ((nodes["m1"], nodes["m2"]), (nodes["m2"], nodes["m4"])):
        band = line(s, ax, ay, bx, by, color=MINT, width=16)
        ln = band.line._get_or_add_ln()
        clr = ln.find(qn("a:solidFill")).find(qn("a:srgbClr"))
        clr.append(clr.makeelement(qn("a:alpha"), {"val": "45000"}))
        ln.set("cap", "rnd")
    p_hi, p_lo = dec(vote_q(w3, (1, 1, 0))), dec(vote_q(w3, (0, 1, 1)))   # from panel 3
    edges = [("m1", "m2", "1", TEAL, 3.0), ("m2", "m4", p_hi, TEAL, 2.25),
             ("m1", "m3", p_lo, AMBER, 1.25), ("m3", "m4", p_lo, AMBER, 1.25)]
    rr = 0.17
    for a, b, ptxt, col, wid in edges:
        (x1, y1), (x2, y2) = nodes[a], nodes[b]
        if y1 == y2:
            line(s, x1 + rr, y1, x2 - rr - 0.03, y2, color=col, width=wid, head=True)
            ly = y1 - 0.36 if y1 < vy + 1 else y1 + 0.12      # top edge above, bottom edge below
            label(s, (x1 + x2) / 2 - 0.25, ly, 0.5, 0.26, f"p {ptxt}", size=11, color=INK,
                  bold=True)
        else:
            line(s, x1, y1 + rr, x2, y2 - rr - 0.03, color=col, width=wid, head=True)
            side = -0.62 if x1 < x + pw / 2 else 0.12
            label(s, x1 + side, (y1 + y2) / 2 - 0.13, 0.5, 0.26, f"p {ptxt}", size=11, color=INK,
                  bold=True)
    for k, (nx, ny) in nodes.items():
        o = oval(s, nx, ny, rr, WHITE, line_color=INK, line_w=1.25)
        otf = o.text_frame
        otf.margin_left = otf.margin_right = otf.margin_top = otf.margin_bottom = 0
        otf.vertical_anchor = MSO_ANCHOR.MIDDLE
        para(otf, k, size=10, bold=True, color=INK, align=PP_ALIGN.CENTER, first=True,
             space_after=0)
    label(s, x + 0.2, vy + 2.1, pw - 0.4, 0.3, "flux takes the high-p route", size=11,
          color=SEA_TXT, bold=True)

    takeaway(s, "Every close relative votes; the closest count most", M, 6.22, W - 2 * M)
    footer(s, "Condensed from the Aim I method slides (Research VI, slides 6–8: panels a–d) · "
              "current rules: 100-hit records, consensus-vote gene content, E3, "
              "tuned prFBA objective")
    notes(s, "The method in four steps, condensed from the three method slides of the research "
             "presentation (panels a to d) and brought up to the current pipeline. Step 1, mirror "
             "the database: the 16S genes of every BV-BRC reference genome (about 315,000) form a "
             "database that is a 16S copy of the genome database: 1,428,909 BV-BRC 16S records, "
             "collapsed to 459,301 unique sequences of at least 200 bp. The original design cut each "
             "genome at the experiment's primers; the shipped aligner keeps the full-length copies "
             "and places the ASV anywhere inside them (infix alignment), so one database serves "
             "every primer pair and region. Step 2, find the relatives: "
             "the ASV is aligned against every copy (an edlib infix prefilter keeps the 500 closest, the "
             "GPU Smith-Waterman kernel ranks them, Biopython aligns the top 100 for identity and "
             "coordinates), and the hits are mapped back to their genomes. Every hit at or above the "
             "family floor (0.865 identity) that passes the reliability checks votes, one genome "
             "per species, with weight exp(−(best identity − its identity)/0.02); below the floor "
             "the method abstains rather than guess. The taxonomic call still comes from the "
             "references tied at the best identity, through the identity bands (species 0.987, "
             "genus 0.945, family 0.865). For a genome, a MAG or a long contig there is no "
             "mirror database: step 2 is a whole-genome ANI search with skani (95 ANI the species "
             "boundary, 83 ANI and 15% aligned fraction the floor). Step 3, vote: for every BV-BRC "
             "gene family (PGFam), q is the weight of the relatives that carry it over the weight "
             "of all of them, and families with q of 0.5 or more enter the synthetic KBase "
             "genome, the probabilistic genome. This consensus vote has been the launched "
             "standard since 20 December; it replaced counting how many of the tied genomes carry "
             "a function (p = k/n). Since 30 December the default vote counts single annotated functions "
             "instead of gene families, in the same way. The drawing uses three relatives of identity "
             f"{VOTE3_IDS[0]}, {VOTE3_IDS[1]} and {VOTE3_IDS[2]}, with weights "
             f"{w3[0]:.2f}, {w3[1]:.2f} and {w3[2]:.2f} (total {sum(w3):.2f}). A function carried "
             f"by the first two gets ({w3[0]:.2f} + {w3[1]:.2f})/{sum(w3):.2f} = "
             f"{vote_q(w3, (1, 1, 0)):.2f} and is kept; one carried by the closest relative alone "
             f"gets {vote_q(w3, (1, 0, 0)):.2f} and is not. In the Venn diagram, dark pills are the "
             "kept regions and gray numbers the dropped ones. The next slide works one example "
             "through in full. A kept function starts at p = q, and the shipped p is then E3, the "
             "identity-weighted share over the 100-hit neighborhood shrunk toward the family's "
             "prior, which is better calibrated (for two or more selected references; a single one gives p = 1). "
             "Step 4, model with p: the probabilistic genome is reconstructed into a "
             "ModelSEED genome-scale model; each gene-associated reaction takes the largest p of "
             "its genes, and the prFBA objective makes flux through low-p reactions cost more, so "
             "among equally good solutions the model routes flux through the reactions the "
             "relatives agree on (in the drawing, m1 to m2 to m4 rather than through m3). The weight "
             "never gates or removes a reaction. The shipped call (prfba_objective.run_prfba) uses "
             "E3's p, exchange weight 1 and p = 0 for gapfilled reactions, which cut truth-absent "
             "flux past the effect size fixed in advance for selections of two or more genomes. "
             "The weighting moves little flux overall: the exchange term dominates the objective, "
             "and the weights mostly choose among ties. Sources: the update deck's pipeline, "
             "alignment, selection, synthetic-genome, Stage E and Stage O slides; "
             "NWU/tyo/Research VI.pptx slides 6 to 8 for the original drawing.")
    return s


# The worked example of the selection slide: six relatives of one ASV (16S identity to it) and
# five gene families (columns A-E; 1 = the relative's genome carries the family). The vote's
# weights and q are computed from these, as the consensus rule does (CONSENSUS_RUN_RULE.md).
# The identities are chosen so that every rounded number on the slide can be checked by hand: the
# weights add to the total shown, and each gene's votes add to its q (selection_example asserts it).
SEL_IDS = (0.986, 0.981, 0.978, 0.974, 0.955, 0.940)
SEL_FAMS = "ABCDE"
SEL_HAS = ((1, 1, 0, 0, 1),          # relative 1, the nearest: the old rule copies it
           (1, 0, 1, 0, 1),
           (1, 0, 1, 0, 1),
           (1, 0, 1, 0, 0),
           (1, 0, 1, 1, 0),
           (1, 0, 0, 1, 0))
SEL_TAU = 0.02                       # the vote's identity kernel width
SEL_Q = 0.5                          # a family enters at q >= 0.5
EX_REL, EX_GENE = 1, 2               # the worked example: relative 2's vote for gene C


# slides 2 and 3 draw three of the same relatives
VOTE3_IDS = (0.986, 0.981, 0.974)


def vote_weights(ids):
    """The consensus vote's weight of each relative: exp(-(best identity - its identity) / tau)."""
    import math
    return [math.exp(-(max(ids) - i) / SEL_TAU) for i in ids]


def vote_q(w, present):
    """q of one function: the weight of the relatives that carry it, over all the weight."""
    return sum(wi for wi, on in zip(w, present) if on) / sum(w)


def dec(v):
    """0.76 as .76, and 1 as 1."""
    return "1" if v > 0.995 else f"{v:.2f}"[1:]


def selection_example():
    id1 = max(SEL_IDS)
    assert min(SEL_IDS) >= 0.865, "every drawn relative must clear the family floor"
    w = vote_weights(SEL_IDS)
    q = [vote_q(w, [row[j] for row in SEL_HAS]) for j in range(len(SEL_FAMS))]
    r2 = lambda v: round(v, 2)  # noqa: E731
    assert r2(sum(map(r2, w))) == r2(sum(w)), "the weights shown must add to the total shown"
    for j, qj in enumerate(q):
        shown = [r2(wi / sum(w)) for wi, row in zip(w, SEL_HAS) if row[j]]
        assert r2(sum(shown)) == r2(qj), "a gene's votes shown must add to its q shown"
    tied = [i for i, v in enumerate(SEL_IDS) if v == id1]
    old = [max(SEL_HAS[i][j] for i in tied) for j in range(len(SEL_FAMS))]   # union of the ties
    new = [int(v >= SEL_Q) for v in q]
    flips = {"out": [SEL_FAMS[j] for j in range(len(old)) if old[j] and not new[j]],
             "in": [SEL_FAMS[j] for j in range(len(old)) if new[j] and not old[j]]}
    assert flips["out"] and flips["in"], "the example must show one family leaving and one entering"
    return w, q, tied, old, new, flips


def sg(x, d=3):
    """Signed number with a typographic minus, as the full deck writes them."""
    return f"{x:+.{d}f}".replace("-", "−")


def ci(b, d=3):
    lo, hi = b["ci95"]
    return f"{sg(lo, d)} to {sg(hi, d)}"


def s2c_selection(prs, D):
    cons = D["cons"]
    if cons is None:
        raise SystemExit("consensus_constants.json absent: the selection slide needs it")
    fp, allc, tr = cons["fp"]["all"], cons["all"], cons["trees"]
    p1, p2, gap = fp["P1"], fp["P2"], fp["CV_minus_picrust2_pop"]
    below = tr["primary"]["by_tier"]["<0.865"]["T_minus_I"]
    inside = tr["secondary"]["S_minus_CV"]
    tmain = tr["primary"]["T_minus_I"]
    ans = allc["answered_f1"]
    w, q, tied, old, new, flips = selection_example()

    s = blank(prs)
    title(s, check_title("Old vs new: copy the nearest, or let relatives vote"),
          sub="Borrowed from PICRUSt2: every relative counts, weighted by its distance to "
              "your sequence")
    gap_x = 0.5
    pw = (W - 2 * M - gap_x) / 2
    y0, ph = BODY_TOP - 0.08, 3.45
    rowh = 0.27
    ry0 = y0 + 1.07
    nrow = len(SEL_IDS) + 1                          # the ASV, then its relatives
    yc = [ry0 + (i + 0.5) * rowh for i in range(nrow)]
    # a rectangular cladogram: ((((ASV, r1), (r2, r3)), r4), (r5, r6)); nodes as (level, children)
    lvx = (0.2, 0.55, 0.95, 1.35, 1.75)
    tree = {"a": (3, [0, 1]), "b": (3, [2, 3]), "c": (2, ["a", "b"]), "d": (1, ["c", 4]),
            "e": (2, [5, 6]), "root": (0, ["d", "e"])}

    def node_y(k):
        if isinstance(k, int):
            return yc[k]
        return sum(node_y(c) for c in tree[k][1]) / 2

    def node_x(k, x):
        return x + (lvx[-1] if isinstance(k, int) else lvx[tree[k][0]])

    grid_x0, grid_dx = 3.45, 0.44
    halves = [("Old: copy the nearest", "until 20 Dec",
               "exact-tie union: only the relative(s) tied at the best identity count"),
              ("New: a weighted vote", "evaluated",
               f"each number: that relative's vote for the gene, weight / {sum(w):.2f}")]
    for h, (head, status, sub) in enumerate(halves):
        x = M + h * (pw + gap_x)
        is_new = h == 1
        rect(s, x, y0, pw, ph, LIGHT)
        label(s, x + 0.2, y0 + 0.1, pw - 2.2, 0.4, head, size=16, color=INK, bold=True,
              align=PP_ALIGN.LEFT)
        if is_new:
            # Andrew, 2026-12-20 9:34 PM CST: the vote is the default gene content (the builder's
            # CONTENT_DEFAULT = "vote" since merge 558282e, ~10:14 PM CST; wording agreed with the
            # port owner)
            chip(s, x + pw - 2.2, y0 + 0.15, 2.0, "default gene content", WHITE, SEA_TXT,
                 line=TEAL, size=10)
        else:
            chip(s, x + pw - 1.4, y0 + 0.15, 1.2, status, WHITE, MUTED, line=MUTED, size=10)
        label(s, x + 0.2, y0 + 0.5, pw - 0.4, 0.28, sub, size=11, color=MUTED,
              align=PP_ALIGN.LEFT)
        # column heads
        label(s, x + 2.0, y0 + 0.8, 0.75, 0.24, "16S id", size=10, color=MUTED,
              align=PP_ALIGN.LEFT)
        label(s, x + 2.65, y0 + 0.8, 0.62, 0.24, "weight", size=10, color=MUTED,
              align=PP_ALIGN.RIGHT)
        for j, f in enumerate(SEL_FAMS):
            label(s, x + grid_x0 + j * grid_dx, y0 + 0.8, grid_dx, 0.24, f, size=11,
                  color=INK, bold=True)
        # the tree (same in both halves)
        for k, (lv, kids) in tree.items():
            nx_, ys = node_x(k, x), [node_y(c) for c in kids]
            line(s, nx_, min(ys), nx_, max(ys), color=MUTED, width=1.25)
            for c in kids:
                line(s, nx_, node_y(c), node_x(c, x), node_y(c), color=MUTED, width=1.25)
        line(s, x + 0.08, node_y("root"), x + lvx[0], node_y("root"), color=MUTED, width=1.25)
        # tips: the ASV, then each relative with its identity, weight and gene families
        tx = x + lvx[-1] + 0.1
        oval(s, tx, yc[0], 0.08, AMBER)
        label(s, x + 2.0, yc[0] - 0.13, 0.95, 0.26, "your ASV", size=10.5, color=AMBER_TXT,
              bold=True, align=PP_ALIGN.LEFT)
        for i, idv in enumerate(SEL_IDS):
            y = yc[i + 1]
            wt = w[i] if is_new else (1.0 if i in tied else 0.0)
            on = wt > 0
            if on:
                oval(s, tx, y, 0.035 + 0.065 * wt, TEAL)
            else:
                oval(s, tx, y, 0.05, WHITE, line_color=GRAY, line_w=1.25)
            label(s, x + 2.0, y - 0.13, 0.62, 0.26, f"{idv:.3f}", size=10.5,
                  color=INK if on else MUTED, align=PP_ALIGN.LEFT)
            label(s, x + 2.65, y - 0.13, 0.62, 0.26, f"{wt:.2f}" if is_new else f"{wt:.0f}",
                  size=10.5, color=SEA_TXT if on else MUTED, bold=on, align=PP_ALIGN.RIGHT)
            for j in range(len(SEL_FAMS)):
                if not SEL_HAS[i][j]:
                    continue
                cx = x + grid_x0 + (j + 0.5) * grid_dx
                if not is_new:
                    oval(s, cx, y, 0.075, TEAL if on else GRAY)
                    continue
                ex = (i, j) == (EX_REL, EX_GENE)       # the vote the worked example computes
                d = rect(s, cx - 0.18, y - 0.105, 0.36, 0.21, TEAL, line=INK if ex else None,
                         adj=0.2)
                if ex:
                    d.line.width = Pt(1.75)
                alpha(d, max(15, round(100 * wt)))
                dtf = d.text_frame
                dtf.margin_left = dtf.margin_right = dtf.margin_top = dtf.margin_bottom = 0
                dtf.vertical_anchor = MSO_ANCHOR.MIDDLE
                para(dtf, dec(wt / sum(w)), size=9, bold=True, color=WHITE if wt > 0.6 else INK,
                     align=PP_ALIGN.CENTER, first=True, space_after=0)
        # the predicted genome
        ly = ry0 + nrow * rowh + 0.1
        line(s, x + 2.0, ly - 0.05, x + grid_x0 + len(SEL_FAMS) * grid_dx, ly - 0.05,
             color=GRAY, width=1)
        # amber stays the ASV's color only; a dashed outline marks families old and new disagree on
        ltf = textbox(s, x + 0.2, ly - 0.03, grid_x0 - 0.3, 0.42, anchor=MSO_ANCHOR.MIDDLE)
        para(ltf, "total q (kept at ≥ 0.5)" if is_new else "predicted genome (p)",
             size=10.5, color=INK, bold=True, align=PP_ALIGN.RIGHT, first=True, space_after=0)
        para(ltf, "dashed: old and new differ", size=9, color=MUTED, align=PP_ALIGN.RIGHT,
             space_after=0)
        for j, f in enumerate(SEL_FAMS):
            keep = new[j] if is_new else old[j]
            cx = x + grid_x0 + j * grid_dx + 0.04
            changed = f in flips["in"] or f in flips["out"]
            box = rect(s, cx, ly + 0.01, grid_dx - 0.08, 0.34, TEAL if keep else WHITE,
                       line=INK if changed else (None if keep else GRAY), adj=0.15)
            if changed:
                box.line.width = Pt(1.75)
                box.line.dash_style = MSO_LINE_DASH_STYLE.DASH
            btf = box.text_frame
            btf.margin_left = btf.margin_right = btf.margin_top = btf.margin_bottom = 0
            btf.vertical_anchor = MSO_ANCHOR.MIDDLE
            txt = f"{q[j]:.2f}".replace("0.", ".") if is_new else ("1" if keep else "–")
            para(btf, txt, size=9.5 if is_new else 11, bold=True,
                 color=WHITE if keep else MUTED, align=PP_ALIGN.CENTER, first=True, space_after=0)
    arrow(s, M + pw + (gap_x - 0.3) / 2, y0 + ph / 2 - 0.16, 0.3, 0.32)

    # the worked example: one weight, one vote, one total (the outlined cell and its column)
    tot, fam = sum(w), SEL_FAMS[EX_GENE]
    votes = [wi / tot if row[EX_GENE] else 0 for wi, row in zip(w, SEL_HAS)]
    zero = lambda v: "0" if v == 0 else f"{v:.2f}"  # noqa: E731
    single = SEL_FAMS.index(flips["out"][0])
    cy_, cg = y0 + ph + 0.1, 0.32
    cws = (3.45, 3.2, W - 2 * M - 3.45 - 3.2 - 2 * cg)
    steps = [(f"1  Weight of relative {EX_REL + 1}",
              f"exp(−({SEL_IDS[0]} − {SEL_IDS[EX_REL]}) / {SEL_TAU}) = {w[EX_REL]:.2f}",
              "the farther from the best identity, the less it counts"),
             (f"2  Its vote for gene {fam}",
              f"{w[EX_REL]:.2f} / {tot:.2f} = {votes[EX_REL]:.2f}",
              f"{tot:.2f} is all six weights added; 0 if it lacks the gene"),
             (f"3  Total q of gene {fam}: all six votes added",
              " + ".join(map(zero, votes)) + f" = {q[EX_GENE]:.2f}",
              f"above {SEL_Q}, so {fam} is kept; {SEL_FAMS[single]} gets only {q[single]:.2f} "
              "and is dropped")]
    cx_ = M
    for k, ((hd, calc, sb), cw) in enumerate(zip(steps, cws)):
        b = rect(s, cx_, cy_, cw, 1.0, LIGHT)
        btf = b.text_frame
        btf.margin_left = btf.margin_right = Inches(0.14)
        btf.margin_top = btf.margin_bottom = Inches(0.05)
        btf.vertical_anchor = MSO_ANCHOR.MIDDLE
        para(btf, hd, size=11.5, bold=True, color=MUTED, first=True, space_after=2, line=0.95)
        para(btf, calc, size=15, bold=True, color=SEA_TXT, space_after=2, line=0.95)
        para(btf, sb, size=10.5, color=MUTED, space_after=0, line=0.95)
        if k < 2:
            arrow(s, cx_ + cw + (cg - 0.2) / 2, cy_ + 0.38, 0.2, 0.24)
        cx_ += cw + cg
    takeaway(s, "A weighted vote closes most of the gap to PICRUSt2 where we answer", M, 6.12,
             W - 2 * M)
    label(s, M, 6.55, W - 2 * M, 0.26,
          f"EC F1 {sg(p1['est'])} over the old rule (95% CI {ci(p1)}); where we answer, "
          f"{ans['CV']:.3f} against PICRUSt2's {ans['picrust2']:.3f}; overall PICRUSt2 leads by "
          f"{-gap['est']:.2f}, mostly the {cons['abstained_share']:.0%} we decline", size=11.5,
          color=INK, align=PP_ALIGN.LEFT)
    footer(s, "New: the consensus vote, default gene content since 20 Dec; leave-genus-out, 63,871 "
              "cells; picrust2_matching_review/CONSENSUS_RESULTS.md")
    so = cons["stage_o"]["Q1_two_tier_taf_mid"]["B"]
    notes(s, "Old against new genome selection, on one invented example drawn to scale: the "
             "weights and q values on the slide are computed by the deck script from the drawn "
             "identities and gene-family pattern with the consensus rule's kernel. "
             "Old, the rule shipped until 20 December: the exact-tie union keeps only the references tied at the "
             "best 16S identity, one per species, and merges their functions; here one relative is "
             "nearest, so its genome is copied and every function gets p = 1, the commonest case "
             "(86.8% of answered benchmark amplicons select a single genome). Every other relative "
             "gets weight 0, however close. E3 already weights relatives by identity, but only to "
             "price p for functions already in a union of two or more genomes; it never decides "
             "which genes are there. "
             "New, the consensus vote: the idea is borrowed from PICRUSt2, which places a sequence "
             "in a reference tree (EPA-ng) and infers its genes from its neighbors by ancestral-"
             "state reconstruction, with NSTI as its distance to the nearest sequenced genome. The "
             "vote uses the first 100 hits of the record that pass the reliability gate and the "
             "0.865 family floor, one per species, each weighted by exp(−(id₁ − id)/0.02), and "
             "votes per BV-BRC gene family (PGFam): q is the weighted share of relatives that carry "
             "it, and families with q ≥ 0.5 enter. The worked example: relative "
             f"{EX_REL + 1} is {SEL_IDS[EX_REL]} identical to the amplicon against "
             f"{SEL_IDS[0]} for the closest, so its weight is exp(−{SEL_IDS[0] - SEL_IDS[EX_REL]:.3f}"
             f"/{SEL_TAU}) = {w[EX_REL]:.2f}. The six weights add to {tot:.2f}, so its vote for any "
             f"gene it carries is {w[EX_REL]:.2f}/{tot:.2f} = {votes[EX_REL]:.2f} (the outlined "
             f"cell). Adding the six votes for gene {fam} gives q = {q[EX_GENE]:.2f}. Each number in "
             "the right-hand grid is one relative's vote for one gene, and each column adds to the "
             "q below it. In the example family "
             f"{', '.join(flips['out'])} leaves (only the nearest relative carries it) and family "
             f"{', '.join(flips['in'])} enters (most close relatives carry it, the nearest does "
             "not). Abstention is unchanged, so old and new answer exactly the same cells. "
             f"Results on the leave-genus-out benchmark (63,871 cells, cluster bootstrap): "
             f"population EC F1 {allc['pop_f1']['CV']:.3f} against {allc['pop_f1']['prfba_exact_tie']:.3f}, "
             f"{sg(p1['est'])} (95% CI {ci(p1)}), clearing the 0.02 smallest effect of interest. On "
             f"the cells both answer the vote scores {ans['CV']:.3f}, the old rule "
             f"{ans['prfba_exact_tie']:.3f} and PICRUSt2 {ans['picrust2']:.3f}: a difference of "
             f"{sg(p2['est'], 4)} (CI {ci(p2, 4)}), within the margin but slightly below PICRUSt2, "
             "not a tie (outside the pilot's groups the interval excludes zero). PICRUSt2 still "
             f"leads in population F1 by {-gap['est']:.3f} because the vote declines the same "
             f"{cons['abstained_share']:.1%} of cells as the selector. "
             "The tree: a PICRUSt2-style variant replaces the identity distance by path length in "
             "a local FastTree tree built per query from its first 100 gated hits (patristic "
             f"weights exp(−(d − d_min)/{tr['tau_d']}), the query's true domain only, no family "
             "floor, EC numbers as the unit), tested after Andrew's go-ahead on 32,092 cells "
             f"outside the pilot: {sg(tmain['est'], 4)} over identity weights (CI {ci(tmain, 4)}), "
             f"confirmed, but most of it below the floor ({sg(below['est'], 4)}, CI "
             f"{ci(below, 4)}), where the vote abstains; inside the vote's own neighborhood it adds "
             f"nothing ({sg(inside['est'], 4)}, CI {ci(inside, 4)}). So the tree matters only if "
             "the cells below the floor are to be answered. "
             "In models the picture is mixed: in Stage O the vote's models carry less truth-absent "
             f"flux ({sg(so['est'])}, CI {ci(so)}), but in the GEM flux harness none of the four "
             "primary readouts improves. Andrew adopted the vote as the official PrGR method on "
             "16 Dec (about 2:30 PM CST) and made it the default gene content on 20 Dec (9:34 PM "
             "CST: 'use the consensus as the default for probabilistic genome reconstruction, "
             "given its matched performance compared with PICRUSt'): the builder's default is "
             "now the vote (consensus vote, default gene content), and both real-amplicon "
             "deployments were rebuilt with it and uploaded to KBase on 18 Dec. 'Matched' is on "
             "the cells both answer, within the 0.02 effect size fixed in advance and slightly "
             "below PICRUSt2; PICRUSt2 still leads in population F1, mostly because the vote "
             "abstains where the old rule did. Answering below the floor and the tree kernel "
             "remain open decisions (CONSENSUS_RESULTS.md, Decisions for Andrew). Since 30 December the "
             "default vote counts single functions instead of gene families (decided on 23 December, after a "
             "full comparison: slightly better gene content and models); this example and the benchmark "
             "numbers are the family vote's. "
             + domain_filter_sentence(D))


def domain_filter_sentence(D):
    """The species-count domain filter as one notes paragraph (the full deck's s16o_domain_filter
    has the slide): a right domain adds no gene content overall, which is the vote's point."""
    f = D["dfv"]
    B, A = f["domain"]["Bacteria"]["wrong"], f["domain"]["Archaea"]["wrong"]
    pa = f["population"]["all"]["pgfam"]
    fix = f["posthoc_split"]["Bacteria"]["fixed_answered_right"]
    abst = f["posthoc_split"]["Bacteria"]["fixed_by_abstention"]
    if not (B["with"] < B["without"] and A["with"] >= A["without"] and pa["ci"][0] < 0 < pa["ci"][1]
            and f["outcome"] == "harm" and fix["wrong_vote_weight"]["mean"] < 0.5):
        raise SystemExit("s2c_selection: the domain filter's result changed")
    return ("If asked whether a wrong-domain relative spoils the vote: the species-count domain "
            "filter drops each 16S's hits of the domain with fewer species among them. On the same "
            f"benchmark the answers that hold a genome of the wrong domain go from "
            f"{f['wrong_all']['without']} to {f['wrong_all']['with']} (Bacteria {B['without']} to "
            f"{B['with']}, Archaea {A['without']} to {A['with']}, where some panel genomes' 16S "
            f"contradicts their domain label), yet EC F1 does not change measurably ({sg(pa['mean'], 5)}, "
            f"CI {sg(pa['ci'][0], 5)} to {sg(pa['ci'][1], 5)}). Computed after the verdict: of the "
            f"bacterial answers whose wrong-domain genome it removes, the {fix['cells']} that now answer "
            f"in the right domain gain {sg(fix['pgfam']['with'] - fix['pgfam']['without'])} on average, "
            f"the vote having already given them mostly relatives of the right domain (the wrong one "
            f"held {MD.rd(fix['wrong_vote_weight']['mean'], 2)} of the weight), and the {abst['cells']} "
            f"that newly abstain lose {MD.rd(abst['pgfam']['without'])}. A right domain adds no gene "
            "content overall. By the rule fixed in advance the outcome is harm, because archaeal "
            "wrong-domain answers do not fall. On 28 December Andrew decided to keep the filter on in both "
            "deployments, and on 30 December to make it the package's default (not in the main code yet; "
            f"{f['source']}).")


def s_mag_loop(prs, D):
    """The MAG pipeline's refinement loop (mag_pipeline steps 2-5: refine.py, contig_audit.py,
    qc.gate), so the before/after slide that follows can be read. Counts: mag_loop_counts.py."""
    L = json.load(open(os.path.join(MD.REPO, "presentations", "mag_loop_counts.json")))
    n, st, rd = L["mags"], L["status"], L["rounds"]
    done1 = n - rd[2]["audited"]                       # finished by the end of round 1
    s = blank(prs)
    title(s, check_title("A MAG is cleaned in rounds until nothing is flagged"),
          sub="Each round removes contigs that belong to another organism, then checks the MAG "
              "got better")
    # the loop: four steps clockwise, the MAG enters at 1 and leaves from 2
    cw, chh = 2.75, 1.12
    x1, x2, y1, y2 = M, M + cw + 1.35, BODY_TOP + 0.68, BODY_TOP + 3.05
    steps = [(x1, y1, "1", "Build the reference", "its closest relatives, merged into one "
              "probabilistic genome"),
             (x2, y1, "2", "Test every contig", "does it fit its own relatives, or a "
              "competitor genome better?"),
             (x2, y2, "3", "Remove misfits", "contigs only leave; none is ever added"),
             (x1, y2, "4", "Check quality", "CheckM2 and GUNC; a removal that lowers quality "
              "is undone")]
    for x, y, num, head, sub in steps:
        rect(s, x, y, cw, chh, LIGHT)
        o = oval(s, x + 0.3, y + 0.32, 0.18, TEAL)
        otf = o.text_frame
        otf.margin_left = otf.margin_right = otf.margin_top = otf.margin_bottom = 0
        otf.vertical_anchor = MSO_ANCHOR.MIDDLE
        para(otf, num, size=12, bold=True, color=WHITE, align=PP_ALIGN.CENTER, first=True,
             space_after=0)
        label(s, x + 0.56, y + 0.14, cw - 0.62, 0.36, head, size=15, color=INK, bold=True,
              align=PP_ALIGN.LEFT)
        tf = textbox(s, x + 0.16, y + 0.56, cw - 0.3, chh - 0.6)
        para(tf, sub, size=11.5, color=MUTED, first=True, space_after=0, line=0.95)
    xm1, xm2 = x1 + cw / 2, x2 + cw / 2
    ym1, ym2 = y1 + chh / 2, y2 + chh / 2
    line(s, x1 + cw + 0.06, ym1, x2 - 0.08, ym1, width=3, head=True)
    line(s, xm2, y1 + chh + 0.06, xm2, y2 - 0.08, width=3, head=True)
    line(s, x2 - 0.06, ym2, x1 + cw + 0.08, ym2, width=3, head=True)
    line(s, xm1, y2 - 0.06, xm1, y1 + chh + 0.08, width=3, head=True)
    label(s, xm2 - 1.5, (y1 + chh + y2) / 2 - 0.14, 1.4, 0.28, "flagged contigs", size=11,
          align=PP_ALIGN.RIGHT)
    label(s, xm1 + 0.1, (y1 + chh + y2) / 2 - 0.14, 1.4, 0.28, "next round", size=11,
          align=PP_ALIGN.LEFT)
    label(s, (xm1 + xm2) / 2 - 0.9, (y1 + chh + y2) / 2 - 0.16, 1.8, 0.32, "up to 5 rounds",
          size=14, color=SEA_TXT, bold=True)
    # in and out, above the loop
    chip(s, xm1 - 0.7, y1 - 0.62, 1.4, "raw MAG", AMBER, INK, size=11)
    line(s, xm1, y1 - 0.31, xm1, y1 - 0.05, color=AMBER, width=2.5, head=True)
    chip(s, xm2 - 0.75, y1 - 0.62, 1.5, "refined MAG", DEEP, WHITE, size=11)
    line(s, xm2, y1 - 0.03, xm2, y1 - 0.29, color=DEEP, width=2.5, head=True)
    label(s, xm2 + 0.12, y1 - 0.31, 1.25, 0.26, "nothing flagged", size=10.5,
          align=PP_ALIGN.LEFT)
    # how many MAGs each round still tests
    x0 = x2 + cw + 0.45
    w0 = W - M - x0
    ch = MD._bar_chart(s, XL_CHART_TYPE.COLUMN_CLUSTERED, x0, BODY_TOP, w0, 3.05,
                       ["first test"] + [f"round {r_['round']}" for r_ in rd[1:]],
                       [("MAGs tested", [r_["audited"] for r_ in rd])], fmt="#,##0", vmin=0,
                       vmax=1.12 * n, gap=45, legend=False, label_size=11)
    chart_title(ch, f"MAGs still being tested ({n:,} salterns MAGs)")
    ch.plots[0].series[0].format.fill.solid()
    ch.plots[0].series[0].format.fill.fore_color.rgb = TEAL
    other = n - st["CONVERGED"] - st["FROZEN_QC"] - st["MAX_ITER"]
    ends = [(f"{st['CONVERGED']:,}", "end with nothing left to flag"),
            (f"{st['FROZEN_QC']}", "keep an earlier version: the last removal lowered quality"),
            (f"{other}", "left as they were: no clear reference, or too small"),
            (f"{st['MAX_ITER']}", "stop at the 5-round limit")]
    assert sum(int(a.replace(",", "")) for a, _ in ends) == n
    for k, (num, txt) in enumerate(ends):
        yy = BODY_TOP + 3.2 + k * 0.3
        label(s, x0, yy, 0.72, 0.28, num, size=13, color=SEA_TXT, bold=True, align=PP_ALIGN.RIGHT)
        label(s, x0 + 0.82, yy, w0 - 0.82, 0.28, txt, size=11.5, color=INK, align=PP_ALIGN.LEFT)
    takeaway(s, f"Three in four MAGs finish within one round", M, 6.22, W - 2 * M)
    assert 0.73 < done1 / n < 0.77
    footer(s, "mag_pipeline steps 2–5, 39 salterns samples; refine.json of every round "
              "(presentations/mag_loop_counts.py)")
    notes(s, "How the MAG pipeline cleans a metagenome-assembled genome, so that the before-and-after "
             "results on the next slide can be read. Step 1: the MAG's closest reference genomes are "
             "found by whole-genome ANI and merged into a probabilistic genome, the yardstick for "
             "what belongs in this organism. Step 2: every contig is aligned to the MAG's own "
             "references and to competitors (the best hit of each other genus, and the other MAGs' "
             "references). A contig is flagged when a competitor explains it clearly better than its "
             "own reference; or, if it does not align to its own reference, when GUNC places it in "
             "another clade in a MAG that GUNC calls chimeric, or when both its sequence composition "
             "and its coverage are outliers. Step 3: flagged contigs are removed; nothing is ever "
             "added, so the loop must end. Step 4: CheckM2 and GUNC are run again. The removal is "
             "undone, and the MAG kept at its earlier version, if contamination rises by more than "
             "1 point, if GUNC goes from pass to fail, or if completeness falls by more than 2 "
             "points without enough contamination removed to pay for it. Otherwise the reference is "
             "rebuilt for the smaller MAG and the next round begins, at most 5 of them. "
             f"In production on {L['runs']} salterns samples, {n:,} MAGs were tested; "
             f"{rd[0]['mags_flagged']:,} had contigs flagged ({rd[0]['contigs_flagged']:,} contigs), "
             + ", ".join(f"{r_['audited']:,} were tested again after round {r_['round']}"
                         for r_ in rd[1:]) + ". "
             f"{done1:,} of {n:,} ({100 * done1 / n:.0f}%) were finished by the end of round 1. "
             f"At the end {st['CONVERGED']:,} had nothing left to flag; {st['FROZEN_QC']} were frozen "
             "at an earlier version by the quality check; "
             f"{other} were left as they were ({st['ABSTAINED_NO_CHANGE']} had no reference and "
             f"nothing to remove, {st['MINORITY_ANCHOR']} matched a reference with only a minority "
             f"of their sequence, {st['IDENTITY_CONFLICT']} had conflicting references, and "
             f"{st['FLOOR']} would have become too small); {st['MAX_ITER']} reached the 5-round "
             "limit. The removal rule was chosen on planted chimeras, where 98% of the sequence it "
             "removed was planted contamination and it found 65% of it. minimap2, CheckM2 and GUNC "
             "have no GPU path in our stack, so this ran on CPU. Sources: mag_pipeline/refine.py, "
             "contig_audit.py and qc.py; mag_pipeline/runs/salterns_all.")
    return s


def D_kbase_total(D):
    return MD.KBASE_D100["codif"]["n"] + MD.KBASE_D100["emilykin"]["n"]


def D_kbase_asvs(D):
    return MD.KBASE_D100["codif"]["asvs"] + MD.KBASE_D100["emilykin"]["asvs"]


P10K_DARK = RGBColor(0x0A, 0x5A, 0x66)    # genus masked: one step darker than TEAL
P10K_DEEP = RGBColor(0x05, 0x34, 0x3D)    # family masked: DEEP; source kept is INCL_TINT, dashed


def add_error_bars(series, sd, *, color=INK, width_pt=1.25):
    """Native custom error bars (plus and minus = the given SD per point; None = no bar).
    python-pptx has no API for them, so the c:errBars element is written into the series,
    before c:cat as the schema orders it."""
    ser = series._element
    eb = ser.makeelement(qn("c:errBars"), {})
    for tag, val in (("c:errBarType", "both"), ("c:errValType", "cust"), ("c:noEndCap", "0")):
        eb.append(eb.makeelement(qn(tag), {"val": val}))
    for side in ("c:plus", "c:minus"):
        el = eb.makeelement(qn(side), {})
        lit = el.makeelement(qn("c:numLit"), {})
        fc = lit.makeelement(qn("c:formatCode"), {})
        fc.text = "General"
        lit.append(fc)
        lit.append(lit.makeelement(qn("c:ptCount"), {"val": str(len(sd))}))
        for i, v in enumerate(sd):
            if v is None:
                continue
            pt = lit.makeelement(qn("c:pt"), {"idx": str(i)})
            vv = pt.makeelement(qn("c:v"), {})
            vv.text = f"{v:.4f}"
            pt.append(vv)
            lit.append(pt)
        el.append(lit)
        eb.append(el)
    sp = eb.makeelement(qn("c:spPr"), {})
    ln = sp.makeelement(qn("a:ln"), {"w": str(int(width_pt * 12700)), "cap": "rnd"})
    sf = ln.makeelement(qn("a:solidFill"), {})
    sf.append(sf.makeelement(qn("a:srgbClr"), {"val": str(color)}))
    ln.append(sf)
    sp.append(ln)
    eb.append(sp)
    ser.find(qn("c:cat")).addprevious(eb)


def s3_results(prs, D):
    s = blank(prs)
    # Panel-10k as rebuilt 2026-12-23 to 12-31 (gem_flux_validation/PANEL10K_DESIGN.md): repaired gapfiller, corrected templates,
    # function-string vote, genus and family masks by NCBI and by GTDB names. Andrew, 2026-12-20: mean +- SD, source kept and
    # removed, genus and family masks; the MAG arm has kept and removed only. 2026-12-30: these scores on this slide.
    base = os.path.join(MD.REPO, "gem_flux_validation", "data", "panel10k_release", "gtdb")
    P, ST, BL, CX, W_, NC = (json.load(open(os.path.join(base, f + ".json"))) for f in
                             ("summary", "steps", "baselines", "context", "unnamed", "against_ncbi_masks"))
    A = P["arms"]
    groups = [("Full-length 16S", "s16_fl"), ("V4 16S", "s16_v4"), ("MAG, complete", "mag_c100")]
    regimes = [("Source kept", "incl"), ("Source removed", "excl"), ("Genus masked", "gmask"),
               ("Family masked", "fmask")]
    M_ = lambda a: A[a]["metrics"]["flux_glc_internal"] if a in A else None  # noqa: E731
    mean = {f"{g}_{r}": M_(f"{g}_{r}")["mean"] for _, g in groups for _, r in regimes if M_(f"{g}_{r}")}
    sd = {f"{g}_{r}": M_(f"{g}_{r}")["sd"] for _, g in groups for _, r in regimes if M_(f"{g}_{r}")}
    nn = {f"{g}_{r}": M_(f"{g}_{r}")["n"] for _, g in groups for _, r in regimes if M_(f"{g}_{r}")}
    n_org = P["n_scoreable"]
    for g in ("s16_fl", "s16_v4"):
        m = [mean[f"{g}_{r}"] for _, r in regimes]
        if m != sorted(m, reverse=True):
            raise SystemExit("s3_results: agreement no longer falls at each step")
    title(s, check_title("Model agreement falls as relatives are removed"),
          sub=f"{min(nn.values()):,} to {max(nn.values()):,} organisms per bar · function-string vote · one fixed way of "
              "building models")
    cw, chh_chart = 7.25, 4.25
    series = [(lab, [mean.get(f"{g}_{r}") for _, g in groups]) for lab, r in regimes]
    ch = MD._bar_chart(s, XL_CHART_TYPE.COLUMN_CLUSTERED, M, BODY_TOP + 0.05, cw, chh_chart,
                       [lab for lab, _ in groups], series, fmt="0.00", vmin=0, vmax=1.1,
                       gap=55, legend=True, label_size=11)
    chart_title(ch, "Glucose flux agreement with the truth genome's model (1 = identical)")
    ch.plots[0].overlap = -6
    fills = [INCL_TINT, TEAL, P10K_DARK, P10K_DEEP]
    for i, (sr, (_, r)) in enumerate(zip(ch.plots[0].series, regimes)):
        sr.format.fill.solid()
        sr.format.fill.fore_color.rgb = fills[i]
        if r == "incl":
            sr.format.line.color.rgb = TEAL
            sr.format.line.width = Pt(1.75)
            sr.format.line.dash_style = MSO_LINE_DASH_STYLE.DASH
        dl = sr.data_labels
        dl.position = XL_LABEL_POSITION.INSIDE_BASE
        dl.font.size = Pt(11)
        dl.font.color.rgb = INK if r == "incl" else WHITE
        add_error_bars(sr, [sd.get(f"{g}_{r}") for _, g in groups])
    ky = BODY_TOP + 0.05 + chh_chart + 0.02
    label(s, M + 0.1, ky, cw - 0.2, 0.3, "Mean ± 1 SD across organisms · dashed: source kept, the ceiling · "
          "MAG: no masked runs", size=10.5, color=MUTED, align=PP_ALIGN.LEFT)
    x2 = M + cw + 0.4
    w2 = W - M - x2
    kb, asv = D_kbase_total(D), D_kbase_asvs(D)
    AB, b = BL["arm_minus_baseline"], {k: v["mean"] for k, v in BL["baselines"].items()}
    fg, vg, ff, vf = (AB[k] for k in ("s16_fl_excl - genus", "s16_v4_excl - genus", "s16_fl_gmask - family",
                                      "s16_v4_gmask - family"))
    fam = W_["by_family"]
    lead = {k: v["masks by both"]["organisms"] for k, v in NC["random_relative"].items()}
    # what the two cards and the takeaway say; a change of these signs needs new words
    if not (fg["ci"][0] > 0 > vg["ci"][1] and ff["ci"][0] > 0 and fam["s16_fl_gmask - family"]["families"][1] > 0
            and fam["s16_v4_gmask - family"]["families"][1] < 0 < fam["s16_v4_gmask - family"]["families"][2]):
        raise SystemExit("s3_results: a comparison with a random relative changed sides")
    cards = [(f"{fg['arm']:.2f} vs {fg['baseline']:.2f}", "full-length 16S, source removed, vs a random genome of its true genus "
              f"(V4: {vg['arm']:.2f} vs {vg['baseline']:.2f})", TEAL),
             (f"{ff['arm']:.2f} vs {ff['baseline']:.2f}", "full-length 16S, genus masked, vs a random genome of its family "
              f"(V4: {vf['arm']:.2f} vs {vf['baseline']:.2f}, unclear)", AMBER_TXT),
             (f"{kb:,}", f"probabilistic genomes in KBase, from {asv:,} real ASVs", TEAL),
             (f"{KFOLD['vote']:.2f} vs {KFOLD['picrust2']:.2f}",
              "EC F1, genus held out: protein-family vote vs PICRUSt2", AMBER_TXT)]
    chh, cg = 1.02, 0.14
    for i, (v, lab, col) in enumerate(cards):
        stat(s, x2, BODY_TOP + 0.1 + i * (chh + cg), w2, v, lab, color=col, h=chh)
    takeaway(s, "Without its genus, a 16S model is worth about one random relative", M, 6.22, W - 2 * M)
    footer(s, "Chart, first two cards: gem_flux_validation/data/panel10k_release/gtdb, PANEL10K_DESIGN.md  ·  "
              "other cards: sources in the notes")
    ar = {a: A[a]["answer_rate"] for a in A}
    bj = {a: A[a]["metrics"]["biolog_jaccard"]["mean"] for a in A}
    T, I, L = ST["pfba"]["steps"], ST["pfba"]["inputs"], ST["l2"]["arms"]
    ci3 = lambda v: f"{v[0]:.3f} ({v[1]:.3f} to {v[2]:.3f})"  # noqa: E731
    sci = lambda v: f"{sg(v[0])} ({sg(v[1])} to {sg(v[2])})"  # noqa: E731
    wu = [W_["weight_unnamed"][f"{g}_{r}"]["mean"] for g in ("s16_fl", "s16_v4") for r in ("gmask", "fmask")]
    drop = {k: -v["flux_glc_internal"]["change"][0] for k, v in NC["masked_arms"].items()}
    nr = {g: A[f"{g}_incl"]["abstain_reasons"]["no_record"] for g in ("s16_fl", "s16_v4")}

    def arm_line(g, glab):
        parts = []
        for lab, r in regimes:
            k = f"{g}_{r}"
            if k in mean:
                parts.append(f"{lab.lower()} {mean[k]:.2f} ± {sd[k]:.2f} (n = {nn[k]:,}, answers "
                             f"{100 * ar[k]:.0f}%)")
        return f"{glab}: " + "; ".join(parts) + "."

    def vs(a, base="genus"):
        v = AB[f"{a} - {base}"]
        return f"{v['arm']:.2f} against {v['baseline']:.2f}"
    notes(s, "The most direct test of the whole idea, on the 10,000-genome panel: for each organism a genome-scale model is "
             "built by one fixed ModelSEED procedure from its own genome (the truth) and from the probabilistic genome PrGR "
             "gives it, and the two models' internal glucose fluxes (pFBA, Ruzicka similarity, 1 = identical) are compared. "
             "Only the gene content differs between the two models. This is the rebuilt panel (23 to 31 December): the "
             "gapfilling bug is repaired, annotations that name several functions are split, some reactions that cells run one "
             "way only are limited to that direction (next slide), and the vote counts function strings. "
             "The genus and family masks remove every relative that NCBI or GTDB places in the source's genus or family. The "
             "first masks went by NCBI's names alone and missed genomes whose NCBI number was merged into another and genomes "
             "that NCBI leaves without a genus or family name; both were found after the first scores had been read. Adding "
             f"GTDB's names lowered the genus-masked bars by {drop['s16_fl_gmask']:.3f} (full-length) and "
             f"{drop['s16_v4_gmask']:.3f} (V4), and the family-masked bars by {drop['s16_fl_fmask']:.3f} and "
             f"{drop['s16_v4_fmask']:.3f}. Relatives that neither taxonomy can place still pass; they hold "
             f"{100 * min(wu):.0f} to {100 * max(wu):.0f}% of the vote's weight, which would make the masked bars too high; a mask by either "
             "taxonomy is also stricter than one alone, and how these errors balance is not known. "
             f"{n_org:,} of 10,000 organisms can be scored; one cannot be gapfilled. Four regimes per input: the source "
             "genome kept in the reference (dashed, the ceiling); removed, as if the organism were new; its whole genus "
             "masked; its whole family masked. Values: "
             + arm_line("s16_fl", "Full-length 16S") + " " + arm_line("s16_v4", "V4 16S") + " "
             + arm_line("mag_c100", "Complete MAG") + " "
             "The bars rest on different organisms, so steps are read on the organisms every regime of an input scores: "
             f"full-length 16S (n = {T['s16_fl']['n']:,}) loses {ci3(T['s16_fl']['incl-excl'])} when the source is removed, "
             f"{ci3(T['s16_fl']['excl-gmask'])} more with its genus masked and {ci3(T['s16_fl']['gmask-fmask'])} more with its "
             f"family masked; V4 (n = {T['s16_v4']['n']:,}) loses {ci3(T['s16_v4']['incl-excl'])}, "
             f"{ci3(T['s16_v4']['excl-gmask'])} and {ci3(T['s16_v4']['gmask-fmask'])} (95% intervals). These are averages: in "
             "many single organisms a step goes the other way or changes nothing. "
             "What the numbers mean (first two cards): the baseline replaces the prediction with the truth model of a random other "
             f"panel genome on the same template. One of the same genus scores {b['genus']:.2f}, one of another genus of the same "
             f"family {b['family']:.2f}, one of another family of the same phylum {b['phylum']:.2f}, one of another phylum "
             f"{b['other']:.2f}. Compare them only on shared organisms, not with the bars. "
             f"With the source removed: complete MAG {vs('mag_c100_excl')} (n = {AB['mag_c100_excl - genus']['n']:,}), "
             f"full-length 16S {vs('s16_fl_excl')} (n = {fg['n']:,}), V4 {vs('s16_v4_excl')} (n = {vg['n']:,}). So V4 does "
             "slightly less well than someone who already knows the true genus and picks any genome of it, and the other two do "
             "better. "
             f"With the genus masked, against a random genome of another genus of the family: full-length 16S "
             f"{vs('s16_fl_gmask', 'family')}, a lead of {sci(lead['s16_fl_gmask'])} (n = {ff['n']:,}); V4 "
             f"{vs('s16_v4_gmask', 'family')}, a lead of {sci(lead['s16_v4_gmask'])} (n = {vf['n']:,}). V4's lead is not "
             f"established: resampling whole families gives {sg(fam['s16_v4_gmask - family']['families'][1])} to "
             f"{sg(fam['s16_v4_gmask - family']['families'][2])}, and on the sources that GTDB lists it is "
             f"{sci(NC['random_relative']['s16_v4_gmask']['masks by both, source in GTDB']['organisms'])}. On the organisms whose voters can all be placed, neither input "
             f"leads (full-length {sci(W_['all_voters_named']['s16_fl_gmask - family'][1:])}, V4 "
             f"{sci(W_['all_voters_named']['s16_v4_gmask - family'][1:])}). With the family masked, both still beat a random genome of "
             f"another family of the phylum ({vs('s16_fl_fmask', 'phylum')} and {vs('s16_v4_fmask', 'phylum')}). "
             "The baselines were added after the scores had been read. "
             "Full-length 16S leads V4 on the organisms both answer, by "
             + ", ".join(f"{I[f'fl-v4 {r}'][1]:.3f} ({lab.lower()})" for lab, r in regimes) +
             f", but more organisms have a V4 record: {nr['s16_fl']:,} panel genomes have no full-length 16S record, against "
             f"{nr['s16_v4']:,} without V4. Where the record exists and the masked genus or family has a name, both answer for "
             f"{100 * min(CX['coverage'][f'{g}_{r}']['share'] for g in ('s16_fl', 's16_v4') for _, r in regimes):.0f}% or more. "
             "Full-length results are results for bacteria: only 35 archaea have such a record. The MAG arm with its source "
             f"removed answers for {100 * ar['mag_c100_excl']:.0f}%, because removing the source's species (95% ANI) leaves most "
             "MAGs without a reference; its kept bar is a ceiling by construction. Its lead over 16S may rest partly on a looser "
             "rule: 95% ANI removes only the source's species, while 16S at 0.987 often removes neighboring species too. "
             "Checks: the masked scores, the steps, the baselines and the vote's weights were recomputed with independent code (the scores without a mask on 25 December); the steps hold when whole families are resampled; a flux vector that does not depend on solver ties "
             "(minimum L2) gives the same order (full-length "
             + ", ".join(f"{L[f's16_fl_{r}']['mean']:.2f}" for _, r in regimes) + "; V4 "
             + ", ".join(f"{L[f's16_v4_{r}']['mean']:.2f}" for _, r in regimes) + "). "
             f"Growth calls on Biolog media fall in the same order (full-length 16S {bj['s16_fl_incl']:.2f}, "
             f"{bj['s16_fl_excl']:.2f}, {bj['s16_fl_gmask']:.2f}, {bj['s16_fl_fmask']:.2f}; V4 {bj['s16_v4_incl']:.2f}, "
             f"{bj['s16_v4_excl']:.2f}, {bj['s16_v4_gmask']:.2f}, {bj['s16_v4_fmask']:.2f}; MAG {bj['mag_c100_incl']:.2f}, "
             f"{bj['mag_c100_excl']:.2f}). The truth is itself a model, not measured fluxes, and the level of agreement depends "
             "on the reconstruction version: the truth models of the first run and of the rebuild agree with each other at only "
             "0.57 (8,159 organisms usable in both). "
             f"The other cards: {kb:,} probabilistic genomes from {asv:,} real ASVs are in KBase (codiffusion bioreactor and "
             "EmilyKin), uploaded on 18 December. On the controlled shared-reference benchmark, with genera held out, PICRUSt2 "
             f"predicts EC content better (population EC F1 {KFOLD['picrust2']:.3f} against {KFOLD['vote']:.3f} for the "
             "protein-family vote; the function-string vote used in the chart is about 0.01 better than that where it answers); "
             "most of that gap is PrGR's abstention. "
             "Two cards of earlier versions of this slide, still valid: on the 10,000-genome 16S benchmark, with the source and its "
             f"species removed, the amplicons that answer recover {GENECAP_NOVEL} of the true gene families and the right family "
             f"{FAMILY_NOVEL} of the time; and MAG refinement removes planted contigs from 1,679 chimeras at "
             f"{100 * PLANTED['precision']:.1f}% base-pair precision and {100 * PLANTED['recall']:.0f}% recall ({PLANTED['rule']}). "
             "Sources: gem_flux_validation/data/panel10k_release/gtdb (summary, steps, baselines, unnamed, context, "
             "against_ncbi_masks), PANEL10K_DESIGN.md; deployment_d100/README.md; shared_reference/data/summary_genus.json "
             "(PICRUSt2) and shared_reference/picrust2_matching_review/CONSENSUS_RESULTS.md (vote); region_validation_d100 "
             "gene_capture_by_region.json; mag_pipeline/REPORT_2026-12-03.md.")
    return s


RULE = RGBColor(0xD9, 0xE2, 0xE3)          # hairline between the rows of s_template_fixes


def s_template_fixes(prs, D):
    """Why nine reactions were made one-way in the panel's templates (Andrew, 2026-12-23: justify them in the slides)."""
    p = os.path.join(MD.REPO, "gem_flux_validation", "data", "tpl_review", "nine_evidence.json")
    E = json.load(open(p))
    g, allm = E["groups_pilot260"], E["groups_present_all"]
    n = E["pilot260_prs"]["n"]
    s = blank(prs)
    title(s, check_title("Nine reactions made one-way before the rebuild"),
          sub=f"Run backwards, each lets a model skip a cost cells must pay · {n} test models built from real genomes")
    rows = [("trehalose", "Free sugars → UDP-glucose", "rxn00606", "Could hold 1–7 nM UDP-glucose; E. coli holds 2.5 mM"),
            ("sulfur", "Sulfate → tetrathionate, thiosulfate", "rxn48586 · rxn48583", "720 and 380 kJ/mol uphill with cytochrome c"),
            ("glutamate", "Glutamate → proline precursor, no ATP", "rxn09487", "Rat enzyme: reverse, if any, 1/15,000 of forward"),
            ("sulfatases", "Sulfate activated without ATP", "rxn06798 · 02798 · 02444 · 00925", "About 90 kJ/mol uphill; cells spend two ATP"),
            ("lactate", "Pyruvate → lactate from cytochrome c", "rxn00145", "85 kJ/mol uphill; closed as a precaution")]
    x1, x2, x3 = M, M + 4.35, M + 7.55
    y0, rh = BODY_TOP + 0.42, 0.78
    for x, w, t in ((x1, 4.2, "Shortcut"), (x2, 3.1, f"Models using it, of {n}: before → after"),
                    (x3, W - M - x3, "Why cells do not run it")):
        label(s, x, BODY_TOP + 0.02, w, 0.32, t, size=12.5, color=MUTED, bold=True, align=PP_ALIGN.LEFT)
    top = max(v["pull_requests"] for v in g.values())
    for i, (k, what, ids, why) in enumerate(rows):
        y = y0 + i * rh
        if i:
            rect(s, M, y - 0.055, W - 2 * M, 0.012, RULE, adj=0).shadow.inherit = False
        label(s, x1, y, 4.2, 0.36, what, size=15, color=INK, bold=True, align=PP_ALIGN.LEFT)
        label(s, x1, y + 0.34, 4.2, 0.28, ids, size=11, color=MUTED, align=PP_ALIGN.LEFT)
        v = g[k]["pull_requests"]
        assert g[k]["curated"] == 0, k
        w = max(0.05, 1.75 * v / top)
        rect(s, x2, y + 0.13, w, 0.36, AMBER, adj=0.08).shadow.inherit = False
        label(s, x2 + w + 0.08, y + 0.11, 1.2, 0.4, f"{v} → 0", size=15, color=INK, bold=True, align=PP_ALIGN.LEFT)
        label(s, x3, y + 0.05, W - M - x3, 0.52, why, size=13.5, color=INK, align=PP_ALIGN.LEFT)
    nt = E["distinct_pilot_models"]
    takeaway(s, f"With the limits in place, all {nt} test models grow and none makes ATP from nothing", M, 6.22, W - 2 * M)
    footer(s, "gem_flux_validation/data/tpl_review/nine_evidence.json; PANEL10K_DESIGN.md; paper, table on reaction directions")
    b = E["biolog"]
    gr, gn = E["growth_ratio_pilot"], E["growth_nine_only"]
    pa = E["present_all"]
    notes(s, "Why the panel was rebuilt with corrected templates, and why nine reactions were made one-way in them. "
             "ModelSEED's templates let many reactions run both ways that cells run one way only, and gapfilling, which looks "
             "for the cheapest route to growth, finds them. Thirteen of our correction proposals are open at the ModelSEED "
             "templates. With all of them in place, plus nine relatives of those reactions that we had tested earlier, "
             f"{E['pilot260_prs']['any_nine']} of {n} test models still ran at least one more reaction backwards. The bars "
             "count those models by group. After the limits the count is 0 by construction, because a one-way reaction cannot "
             f"run backwards; what the rebuilt models test is that all {nt} still grow on glucose and that none makes ATP from "
             f"nothing. Among the {pa['n']:,} true-genome models built with the earlier templates, the same groups were run "
             f"backwards by {allm['trehalose']['backwards']:,} (trehalose-6-phosphate), {allm['sulfur']['backwards']:,} (sulfate "
             f"to tetrathionate or thiosulfate), {allm['glutamate']['backwards']:,} (glutamate), {allm['lactate']['backwards']} "
             f"(lactate) and {allm['sulfatases']['backwards']} (sulfatases) models. "
             "The case for each. (1) Trehalose-6-phosphate hydrolase is a degrading enzyme (Rimmele and Boos 1994); run "
             "backwards with a reversed synthase it makes UDP-glucose without UTP, 20 to 25 kJ/mol uphill by eQuilibrator, "
             "which at 10 mM glucose and the 1.8 mM UDP measured in E. coli allows about 1 to 7 nM, against 2.5 mM measured "
             "(Bennett 2009). (2) Sulfate to tetrathionate is about 720 kJ/mol uphill and sulfate to thiosulfate about 380, "
             "by our calculation from published potentials for a cytochrome c near +0.25 V (He 2025, Wikstrom 2018). A "
             "literature search found no bacterium or archaeon that runs either with that cytochrome; sulfate reducers do "
             "form thiosulfate, but from sulfite and with the low-potential cytochrome c3. The two are closed together: with "
             "only the first closed, 81 of 100 models moved to the second. (3) Glutamate to its semialdehyde is about 51 "
             "kJ/mol uphill and skips glutamate 5-kinase's ATP; aldehyde dehydrogenases reduce only activated acids (Heider "
             "and Hege 2025). The rat liver enzyme runs the reverse, if at all, at 1/15,000 of its forward rate (Small and "
             "Jones 1990); we found no assay on a bacterial enzyme. (4) The sulfatases, run backwards with a reversed "
             "sulfotransferase, activate sulfate to PAPS without ATP, a detour about 90 kJ/mol uphill by eQuilibrator; cells "
             "spend two ATP on it. The four are closed as a group: with rxn06798 closed, all 5 models that used it moved to "
             "rxn02798 or rxn02444. No model has used rxn00925, which is closed on the same chemistry. (5) Pyruvate to lactate "
             "with cytochrome c is about 85 kJ/mol uphill (Keller and Wall 2011); closing it is a precaution, because it could "
             "close an ATP loop that no rebuilt model shows. "
             f"What it changes: on the {n} models the limits, together with three proposed edits that we changed or left out, "
             f"leave median growth on glucose the same; it changes by more than 1% in {gn['over1pct']}. All corrections "
             f"together change it by more than 20% in {gr['over20pct']} of {gr['n']}. A cost: growth on thiosulfate as the "
             f"only sulfur source falls from {b['pull_requests']['thiosulfate']} to {b['curated']['thiosulfate']} models, and "
             "12 of the 17 lost carry a gene for using it, so some losses are probably wrong; growth on tetrathionate falls "
             f"from {b['pull_requests']['tetrathionate']} to {b['curated']['tetrathionate']}. Two other backwards reactions "
             "were left alone because their energies allow it (rxn01780, ornithine aminomutase; rxn09188, proline "
             "dehydrogenase), and 837 more stay reversible against the database's direction, which is not reliable enough to "
             "apply unseen. 301 of the test models have the first six limits, and none of them runs one of the last three "
             "backwards; the other 128 have all nine. The test models are built from the genomes' own annotation, so nothing "
             "predicted is scored here. Three of the nine limits (rxn00145, rxn48583, rxn48586) are in "
             "ModelSEEDTemplates pull request #23, open since 2026-12-24; the other six are in #24, open since 2026-12-30.")
    return s


def s4_salterns(prs, D):
    sa = salterns_inputs()
    s = blank(prs)
    (nm, fm), (nk, fk) = sa["mcrA"], sa["markers"]
    outside = 1 - fm[0]
    title(s, check_title("Salterns: 3 in 4 mcrA (methane) reads miss the MAGs"),
          sub="Where each read sits · 24 sediment metagenomes · mcrA = the methanogenesis "
              "marker (methyl-coenzyme M reductase)")
    cd = CategoryChartData()
    cats = [f"8 ribosomal markers\n{nk / 1e6:.2f} M reads", f"mcrA\n{nm:,} reads"]
    cd.categories = cats
    names = ["In a kept MAG", "In another bin", "Unbinned contig", "Unassembled"]
    for k, nmz in enumerate(names):
        cd.add_series(nmz, [fk[k], fm[k]], number_format="0%")
    cw = 7.6
    gf = s.shapes.add_chart(XL_CHART_TYPE.BAR_STACKED_100, Inches(M), Inches(BODY_TOP + 0.15),
                            Inches(cw), Inches(4.4), cd)
    c = gf.chart
    style_chart(c, legend=True, size=12)
    chart_title(c, "Share of classified reads")
    c.plots[0].gap_width = 45
    c.plots[0].overlap = 100
    va, ca = c.value_axis, c.category_axis
    va.visible = False
    va.has_major_gridlines = False
    ca.tick_labels.font.size = Pt(12)
    ca.tick_labels.font.color.rgb = INK
    ca.format.line.fill.background()
    cols = [TEAL, AMBER_LT, AMBER, AMBER_TXT]
    txt = [WHITE, INK, INK, WHITE]
    for k, sr in enumerate(c.series):
        sr.format.fill.solid()
        sr.format.fill.fore_color.rgb = cols[k]
        sr.has_data_labels = True
        dl = sr.data_labels
        dl.show_value = True
        dl.number_format, dl.number_format_is_linked = "0%", False
        dl.position = XL_LABEL_POSITION.CENTER
        dl.font.size = Pt(13)
        dl.font.bold = True
        dl.font.color.rgb = txt[k]
    x2 = M + cw + 0.4
    w2 = W - M - x2
    other = sa["other"] / sa["genus_total"]
    cards = [(f"1 of {SALT_SPECIES_MAGS}", "species MAGs is a methanogen (Methanolobus)"),
             (f"{pct(other)}%", f"of methanogen mcrA reads in the 12 cores: {sa['other_genera']} "
                                "genera with no MAG"),
             (f"{pct(sa['other_unasm'] / sa['other'])}%", "of those reads never assembled")]
    chh, cg = 1.36, 0.16
    for i, (v, lab) in enumerate(cards):
        stat(s, x2, BODY_TOP + 0.15 + i * (chh + cg), w2, v, lab, color=AMBER_TXT if i else TEAL,
             h=chh)
    takeaway(s, "Methanogen diversity lives in the reads: it needs genomes too", M, 6.22,
             W - 2 * M)
    footer(s, "MicrobiomeNotebooks/salterns/reassembly_2026: read_markers_v2 (split_per_gene_by_"
              "habitat.tsv), modelling_2026/synthesis/mcrA_genus_placement.tsv (12 cores)")
    mhp = sa["mhp"]
    notes(s, "Why the read and contig paths matter, in a real system. In the salterns, the "
             "methane question rests on a handful of archaeal genera, and the MAGs hold almost "
             f"none of them: one of the {SALT_SPECIES_MAGS} species MAGs is a methanogen "
             "(Methanolobus); in the 1,394 per-sample bins of the 39-sample rollout that the MAG "
             "pipeline refines, the only methanogens are two bins of that same Methanolobus "
             "species (rollout_final/results/bins_all.tsv). Counting the methanogenesis marker mcrA directly in the reads of "
             f"the 24 sediment metagenomes ({nm:,} classified reads), {pct(fm[0], 1)}% sit on "
             f"contigs of a kept MAG, {pct(fm[1], 1)}% in other DAS Tool bins, {pct(fm[2], 1)}% "
             f"on unbinned contigs of at least 1 kb and {pct(fm[3], 1)}% in no contig at all: "
             f"{pct(outside)}% of mcrA reads miss the MAGs (mcrA is mostly methanogens here, plus "
             "some ANME-related methane oxidizers, which the genus counts below exclude). "
             "The community as a whole "
             "behaves the same way (the 8 ribosomal-protein marker families, "
             f"{nk:,} reads: {pct(fk[0], 1)}% in a kept MAG, {pct(fk[3], 1)}% unassembled), so "
             "this is not a methanogen quirk: most of the sediment community never reaches a "
             f"MAG. In the 15 water samples all {sa['water'][0]} mcrA reads are unassembled. "
             f"In the 12 unrestored cores, of {sa['genus_total']} methanogen mcrA reads (ANME "
             f"excluded), {sa['methanolobus_in_mag']} sit on the Methanolobus MAG; the "
             f"{sa['other']} reads ({pct(other)}%) from {sa['other_genera']} other genera, led "
             f"by Methanohalophilus ({mhp[0]} reads, {mhp[1]} in a MAG, {mhp[2]} unassembled), "
             "Methanogenium and Methanococcoides, have no MAG at all, and "
             f"{pct(sa['other_unasm'] / sa['other'])}% of them never assembled. Counterweight: "
             "in the 12 cores, mcrA copies per genome equivalent are a median 1.8 times (range "
             "0.9 to 14.6) the Methanolobus MAG's genomes per genome equivalent "
             "(key_unrestored_cores_summary.tsv), and the first read survey (v1, "
             "read_markers/README.md) attributed about half of the mcrA reads to the "
             "Methanolobus MAG's species at 95% identity or more; so the MAG is not missing most "
             "of the methanogens' abundance, it is missing their diversity. These "
             "organisms can only enter a metabolic model through a probabilistic genome built "
             "from contigs or reads, which is what steps 7 to 9 of the salterns MAG pipeline "
             "build; their genome objects are the next step (interim: clusters in 27 of 39 "
             "samples). Sources: MicrobiomeNotebooks/salterns/reassembly_2026/read_markers/"
             "README.md and read_markers_v2/results/split_per_gene_by_habitat.tsv; "
             "modelling_2026/synthesis/mcrA_genus_placement.tsv.")
    return s


def s5_users(prs, D):
    s = blank(prs)
    title(s, check_title("Users bring sequence, get genomes and models"),
          sub="Envisioned service: one entry point for amplicons, genomes, MAGs, contigs and reads")
    flow(s, M, BODY_TOP + 0.15, W - 2 * M, 1.3,
         [("Upload", "any sequence"), ("Map", "to species representatives"),
          ("Probabilistic genome", "pangenome + p(function)"),
          ("Refine", "clean MAGs, place the unbinned"), ("Model", "KBase GEM → prFBA")],
         size=16, gap=0.36)
    em = MD.KBASE_D100["emilykin"]
    uses = [("Amplicon survey", f"{em['n']:,}", f"genomes in KBase from {em['asvs']:,} EmilyKin "
                                                  "ASVs"),
            ("MAG study", f"{SALT_FINAL_MAGS:,}", "salterns MAGs, 39 samples, audited for "
                                                    "contamination"),
            ("Novel organisms", f"{SALT_NOVEL}", "salterns MAGs with no independent "
                                                 f"reference in {CH_GENOMES / 1e6:.2f} M genomes")]
    gap = 0.35
    uw = (W - 2 * M - 2 * gap) / 3
    uy, uh = 3.35, 2.25
    for i, (head, val, lab) in enumerate(uses):
        ux = M + i * (uw + gap)
        b = rect(s, ux, uy, uw, uh, LIGHT)
        tf = b.text_frame
        tf.margin_left = tf.margin_right = Inches(0.2)
        tf.margin_top, tf.margin_bottom = Inches(0.32), Inches(0.14)
        tf.vertical_anchor = MSO_ANCHOR.TOP
        para(tf, head, size=17, bold=True, color=INK, font=HEAD, first=True, space_after=4)
        para(tf, val, size=36, bold=True, color=TEAL, font=HEAD, space_after=0)
        para(tf, lab, size=13, color=MUTED, space_after=0, line=0.95)
    takeaway(s, "One call for any input; every answer carries provenance or an abstention", M,
             6.12, W - 2 * M)
    footer(s, "Today these run as scripts and pipelines; the service is the proposal  ·  "
              "deployment_d100/README.md, mag_pipeline/runs/novel_mag_db")
    notes(s, "How a user would use it, as we envision the service: upload whatever sequence "
             "they have (an ASV table, isolate genomes, MAGs, an assembly's contigs, or raw "
             "reads); the service maps it against the clearinghouse's species representatives; "
             "each input gets a probabilistic genome, a pangenome of its organism with a weight "
             "p on every function, or an explicit abstention with its reason when no relative "
             "is close; MAGs come back cleaned of contaminant contigs, and the unbinned contigs "
             "and reads are placed in a MAG or given a genome of their own; finally the genomes "
             "become KBase metabolic models for prFBA and community flux balance analysis. Each "
             "genome ships with its provenance: the code version, input hashes, parameters and "
             "the references it came from. Three uses already run, as scripts rather than as a "
             f"service. An amplicon survey: EmilyKin's {em['asvs']:,} ASVs gave {em['n']:,} "
             f"probabilistic genomes, in KBase as GenomeSet {em['ref']}, the rest abstaining. A "
             f"MAG study: all {SALT_FINAL_MAGS:,} final salterns MAGs of 39 samples went "
             "through the contamination audit and refinement loop, and the unbinned contigs and "
             "reads through recruitment and clustering. Novelty: "
             f"{SALT_NOVEL} salterns MAGs have no relative anywhere in the "
             f"{CH_GENOMES:,}-genome clearinghouse apart from genomes others derived from our own "
             "SRA runs, so they are flagged as new organisms rather than given a guessed "
             "metabolism, and are staged in KBDL for review; 77 of them have no hit at all, and the "
             "other 258 match only genomes that SPIRE, Bin Chicken or the KBase Salterns set "
             "re-binned from our own runs. What the user does not see, and "
             "what the next slide is about: the reference genomes, their precomputed "
             "reconstructions and the mapping services.")
    return s


def s6_infra(prs, D):
    s = blank(prs)
    title(s, check_title("Infrastructure: references, reconstructions, services"),
          sub="Built bottom-up: what exists today, and what a service for every user needs")
    reps = CH_REPS_GTDB + CH_REPS_NOVEL
    layers = [  # top to bottom
        ("KBase apps", "upload, run, return Genome and Model objects with provenance",
         "to build", LIGHT, INK, MUTED),
        ("Mapping services", "16S: GPU alignment  ·  genomes, MAGs, contigs: ANI  ·  "
                             "reads: GPU seed-map, minimap2", "prototyped", RGBColor(0xD9, 0xEE, 0xEC),
         INK, MUTED),
        ("Pan-sequence reconstructions", "one per representative species: pangenome, "
                                         "p(function), draft model", "to build", TEAL, WHITE,
         RGBColor(0xD8, 0xF2, 0xEE)),
        ("Clearinghouse", f"{CH_GENOMES / 1e6:.2f} M genomes  →  {reps:,} representatives "
                          f"(~{CH_SPECIES_EST:,} species)", "exists", DEEP, WHITE, MINT)]
    lw, lh, lg, ly0 = 7.95, 0.92, 0.17, BODY_TOP + 0.15
    for i, (head, sub, st, fill, hc, sc) in enumerate(layers):
        y = ly0 + i * (lh + lg)
        card(s, M, y, lw, lh, head, sub, fill=fill, hcolor=hc, scolor=sc, hsize=17, ssize=12.5,
             right_pad=1.55)
        status_chip(s, M + lw - 1.42, y + (lh - 0.3) / 2, 1.28, st)
        if i < len(layers) - 1:
            arrow(s, M + 0.5, y + lh + 0.01, 0.26, lg - 0.02, color=MUTED,
                  shape=MSO_SHAPE.UP_ARROW)
    x2 = M + lw + 0.4
    w2 = W - M - x2
    cards = [(f"{reps:,}", f"representatives to precompute (~{CH_SPECIES_EST:,} species)"),
             (f"{GPU_GCUPS} GCUPS", "16S alignment on one GPU (RTX 5070 Ti)"),
             ("~90%", "of a model build: gapfill + ATP correction, CPU only")]
    chh, cg = 1.2, 0.17
    for i, (v, lab) in enumerate(cards):
        stat(s, x2, ly0 + i * (chh + cg), w2, v, lab, h=chh)
    takeaway(s, "Precompute once per species; map each user's sequence on demand", M, 6.22,
             W - 2 * M)
    footer(s, "Clearinghouse: KBDL / BERDL kbaseincubator.genome_clearhouse  ·  representatives: "
              f"GTDB r232 {CH_REPS_GTDB:,} + novel {CH_REPS_NOVEL:,}")
    notes(s, "What it takes to offer this to every user, layer by layer. At the bottom, the "
             f"clearinghouse already exists: about {CH_GENOMES / 1e6:.1f} million genomes in "
             "KBDL and BERDL (SPIRE, MGnify, AllTheBacteria, BV-BRC and the KBase MAG sets), "
             f"represented by {CH_REPS_GTDB:,} GTDB r232 species representatives plus "
             f"{CH_REPS_NOVEL:,} representatives of species outside GTDB r220, {reps:,} in all "
             "(about 29% of the novel ones have since fallen inside GTDB r232 species, so about "
             f"{CH_SPECIES_EST:,} distinct species, an estimate); the "
             "salterns MAG pipeline already searches it for what its own references miss. To "
             "build: a pan-sequence reconstruction for every representative species, computed "
             "once and refreshed as the clearinghouse grows: the species' pangenome (its member "
             "genomes' gene families, each with the share of members that carry it), the "
             "probabilistic genome that follows from it, and a draft metabolic model. Then a "
             "user's sequence only has to be mapped to species to inherit their "
             "reconstructions. That needs gene content for every representative: today, of the "
             "143,614 GTDB r226 representatives mapped to BV-BRC, only 36,607 have gene families "
             "cached, so the gene-family fetch or annotation is part of this layer. Prototyped: "
             "the mapping services exist as code (16S alignment with edlib and the gpusw "
             "GPU Smith-Waterman kernel; skani for genomes, MAGs and contigs; gpusw seed-map, "
             "minimap2 and sylph for reads) but run as scripts on our machines; the skani databases for "
             "the clearinghouse representatives (80 GB and 26 GB) sit only on poplar. To be a "
             "service they need hosting next to the reference data, with GPUs for alignment: "
             f"the 16S kernel scores {GPU_GCUPS} billion cell updates per second on one RTX "
             "5070 Ti, 7.8 times a 60-process CPU baseline. Model building stays on CPU with "
             "Gurobi: gapfilling and ATP correction, about 90% of a model's build time, have "
             "no GPU path. On top, KBase apps would expose the whole chain and return Genome and "
             "Model objects with provenance; today the uploads go through the Workspace API from "
             "scripts. The ModelSEED template and ModelSEEDpy fixes found along the way are "
             "upstream as pull requests (ModelSEEDpy #19 and #20 merged; ModelSEEDTemplates "
             "#11 to #13 and #15 in review). 'Pan-sequence reconstruction' and the hosted "
             "services are proposals, not existing systems. Sources: mag_pipeline/clearinghouse.py "
             "and analysis/clearinghouse_capture/README.md; the update deck's alignment, GEM "
             "design and accession-map slides.")
    return s


INCL_TINT = RGBColor(0xD6, 0xEC, 0xEE)      # pale teal fill of the dashed self-inclusion bars

# Each slide's evaluation regime (make_deck.REGIME, Andrew 2026-12-17): what was removed
# from the reference before scoring, or that the data are real and have no truth.
# None = a method, plan or infrastructure slide without a scored result.
REGIME_OVERVIEW = {
    "s1_title": None, "s2_what": None, "s2b_method": None, "s5_users": None, "s6_infra": None,
    "s2c_selection": ("genus", MD.GHO),
    "s_sankey_16s": ("real", "7,226 real ASVs of two studies; nothing removed, no truth genome: "
                             "counts only"),
    "s_mag_loop": ("real", "1,394 real salterns MAGs; counts of the loop's rounds, no truth genome"),
    "s_sankey_mags": ("real", "1,394 real salterns MAGs, CheckM2/GUNC estimates; the removal "
                              "rule was chosen on planted chimeras"),
    "s_sankey_contigs": ("real", "one real salterns sample (R2_C_D2); nothing removed, no truth "
                                 "genome: counts only"),
    "s_sankey_reads": ("real", "one real salterns sample (R2_C_D2); nothing removed, no truth "
                               "genome: counts only"),
    "s3_results": ("mixed", "source kept (dashed) / removed (16S ≥ 0.987, MAG ≥ 95% ANI) / "
                            "genus or family masked · cards name their test"),
    "s_template_fixes": ("check", "models built from the genomes' own annotation; no prediction is scored"),
    "s4_salterns": ("real", "24 real sediment metagenomes; nothing removed, no truth genome"),
    "s_clearinghouse": ("real", "real salterns samples against the clearinghouse; nothing "
                                "removed, no truth genome"),
}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args()
    MD.configure_depth(100, "union")
    D = MD.load()
    if D["gem"] is None:
        raise SystemExit("gem_flux_validation summary.json absent: the results slide needs it")
    MD.CURRENT_SLIDE = None                 # no NEW chips in this deck
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(W), Inches(H)
    sankeys = [f for fn in SANKEY_SLIDES
               for f in ((s_mag_loop, fn) if fn.__name__ == "s_sankey_mags" else (fn,))]
    for fn in (s1_title, s2_what, s2b_method, s2c_selection, *sankeys, s3_results,
               s_template_fixes, s4_salterns, s5_users, s6_infra, s_clearinghouse):
        MD._STATS.clear()
        fn(prs, D)
        MD.regime_tag(prs.slides[len(prs.slides) - 1], fn.__name__, REGIME_OVERVIEW)
        finish_stats()
    prs.core_properties.title = "PrGR and prFBA overview"
    prs.core_properties.author = "Andrew Freiburger"
    prs.save(args.out)
    print(f"[make_deck_overview] {len(prs.slides)} slides -> {args.out}")


if __name__ == "__main__":
    main()
