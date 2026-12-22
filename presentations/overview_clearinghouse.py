"""One overview-deck slide: the full clearinghouse versus its species representatives, and GTDB as a
source that complements the clearinghouse's own ("novel") representatives.

Written by the mag_pipeline orchestrator session on 2026-12-16 at Andrew's request ("add this comparison
slide to the overview slideshow generated today"). The overview deck's owner wires it into
make_deck_overview.main() and rebuilds; this module only defines the slide.

    from overview_clearinghouse import s_clearinghouse
    s_clearinghouse(prs, D)            # D is unused; kept for the deck's slide-function signature

Every number is a constant copied from a verified result; each constant names its source. All
measurements were CPU-only (skani and sylph have no GPU path in our stack).
"""
from pptx.chart.data import CategoryChartData
from pptx.enum.chart import XL_CHART_TYPE, XL_LABEL_POSITION
from pptx.util import Inches, Pt

import make_deck as MD
from make_deck import (M, W, BODY_TOP, DEEP, INK, TEAL, MINT, WHITE, MUTED, AMBER_TXT, blank, title,
                       footer, notes, stat, takeaway, style_chart, chart_title)

# --- the clearinghouse and its representative layer --------------------------------------------
# Full turned-around search of 2026-12-06 (mag_pipeline/analysis/novel_mags/RESULT.md; per-source
# counts runs/novel_mag_db/evidence/full_checks/genomes_by_source.tsv)
CH_GENOMES = 5_824_533
CH_GTDB_GENOMES = 928_585            # 9,287 archives: merge_r214_r220reps 366,889, r220_fill 237,315, r232_new 324,381
REPS_GTDB = 199_923                  # GTDB r232 species representatives (GTDB-Tk r232 skani DB)
REPS_NOVEL = 78_132                  # KBDL novel_all_representatives: SPIRE 64,161, MGnify 9,844, ATB 4,116, BV-BRC 11
# The novel reps are a 95% ANI dereplication of genomes outside every GTDB r220 species (top ANI to an r220 rep
# 94.99 at most; 0 of 1,500 sampled reps in an r220 species). GTDB r232 has since taken some in: 29.0% (95% CI
# 26.6-31.4) of a 1,500-rep sample falls in an r232 species (ANI >= 95, AF >= 50), mostly MGnify (350 of 400),
# median ANI 100; Chris's ANI-only count is 22,718 of 78,132 (29.1%). Scratchpad q234/A, 12-16.
NOVEL_IN_R232 = 0.29
NOVEL_BEYOND_R232 = 55_500           # estimate: 78,132 x (1 - 0.29), rounded

# --- reads: share of step 8's no-hit read pairs that sylph detects (sylph 1.0.0, c200 databases,
# -u, 8 threads; 12-16, scratchpad q234/C and sylph_trial; verified by an independent re-run) ------
# sample: (novel reps alone, GTDB r232 alone, one joint call over both), percent of no-hit pairs
READS = {"R2_C_D2": (8.674, 11.753, 16.137),
         "R2_restored_C_black": (5.871, 6.280, 10.008),
         "SF2_A_H2O": (3.459, 6.581, 8.623),
         "R2_restored_H2O": (1.089, 0.840, 1.363)}

# --- contigs: step-8 no-hit contigs of 3 greedy samples credited by the clearinghouse contig rule
# (clearinghouse.py: AF_query >= 50, ANI >= 80; per-contig best of the two databases) -------------
CONTIGS = {"no_hit": 107_284, "credited": 3_868, "gtdb_only": 1_833, "novel_only": 1_055, "both": 980}

# --- MAGs: the 1,394 iteration-0 salterns MAGs (step 1 and the 12-06 full search) -----------------
STEP1_BUILT = 903                    # every built MAG reaches its BV-BRC genome through GTDB (r226 -> BV-BRC map)
ABSTAINED = 491
FULL_VS_REPS_MOVED = 38              # abstained MAGs whose class changes when all 5.8 M are searched instead of
                                     # the reps (self-derived set aside): C->B-self 24, C->B 5, B-self->B 9
FULL_STILL_C = 79                    # abstained MAGs with no qualifying reference even among all 5.8 M


def pct1(x):
    return f"{x:.1f}%"


def s_clearinghouse(prs, D=None):
    s = blank(prs)
    title(s, "GTDB and the novel reps complement each other",
          sub=f"{CH_GENOMES / 1e6:.2f} M clearinghouse genomes ({CH_GTDB_GENOMES / 1e6:.2f} M from GTDB) → "
              f"{REPS_GTDB + REPS_NOVEL:,} reps: GTDB r232 {REPS_GTDB:,} + novel {REPS_NOVEL:,} "
              f"(~{NOVEL_IN_R232:.0%} of them now in r232 species)")

    # dominant visual: read pairs detected by each representative set alone and by both in one call
    cw = 7.55
    cd = CategoryChartData()
    cd.categories = list(READS)
    cd.add_series("Novel reps only", [v[0] / 100 for v in READS.values()])
    cd.add_series("GTDB r232 only", [v[1] / 100 for v in READS.values()])
    cd.add_series("Both, one call", [v[2] / 100 for v in READS.values()])
    gf = s.shapes.add_chart(XL_CHART_TYPE.COLUMN_CLUSTERED, Inches(M), Inches(BODY_TOP + 0.05),
                            Inches(cw), Inches(4.5), cd)
    c = gf.chart
    style_chart(c, legend=True, size=11)
    chart_title(c, "No-hit read pairs detected (sylph)")
    c.plots[0].gap_width = 60
    c.plots[0].overlap = -8
    va, ca = c.value_axis, c.category_axis
    va.has_major_gridlines = False
    va.tick_labels.number_format, va.tick_labels.number_format_is_linked = "0%", False
    va.tick_labels.font.size = Pt(11)
    va.format.line.fill.background()
    ca.tick_labels.font.size = Pt(11)
    ca.tick_labels.font.color.rgb = INK
    for sr, col in zip(c.series, (MINT, TEAL, DEEP)):
        sr.format.fill.solid()
        sr.format.fill.fore_color.rgb = col
    both = c.series[2]                                   # direct labels on the joint bars only
    both.has_data_labels = True
    dl = both.data_labels
    dl.show_value = True
    dl.number_format, dl.number_format_is_linked = "0.0%", False
    dl.position = XL_LABEL_POSITION.OUTSIDE_END
    dl.font.size = Pt(12)
    dl.font.bold = True
    dl.font.color.rgb = INK

    # three facts, one per scale
    x2 = M + cw + 0.35
    w2 = W - M - x2
    chh, cg = 1.36, 0.16
    cards = [(f"{STEP1_BUILT} / {STEP1_BUILT}", "built MAGs get their genome via GTDB (step 1, by design)", TEAL),
             (f"{CONTIGS['gtdb_only'] / CONTIGS['credited']:.0%}",
              f"of credited no-hit contigs hit GTDB only ({CONTIGS['novel_only'] / CONTIGS['credited']:.0%} "
              f"novel only)", TEAL),
             (f"{FULL_VS_REPS_MOVED} / {ABSTAINED}", "abstained MAGs change with all 5.8 M genomes vs reps",
              AMBER_TXT)]
    for i, (v, lab, col) in enumerate(cards):
        stat(s, x2, BODY_TOP + 0.15 + i * (chh + cg), w2, v, lab, color=col, h=chh)

    takeaway(s, "Search both rep sets; the full 5.8 M adds little", M, 6.22, W - 2 * M)
    footer(s, "mag_pipeline: analysis/novel_mags/RESULT.md (12-06 full search); greedy clearinghouse hits of "
              "3 samples and sylph profiles of 4 samples (12-16)")

    r = READS["R2_C_D2"]
    lo_g = min(v[2] - v[0] for v in READS.values())
    hi_g = max(v[2] - v[0] for v in READS.values())
    lo_n = min(v[2] - v[1] for v in READS.values())
    hi_n = max(v[2] - v[1] for v in READS.values())
    notes(s, "What the clearinghouse is, and what each part of it adds. The clearinghouse search of "
             f"6 December covered all {CH_GENOMES:,} genomes in KBDL's 59,123 genome archives: AllTheBacteria "
             "2.79 million, SPIRE 1.12 million, GTDB 0.93 million, MGnify 0.50 million, BV-BRC 0.29 million and "
             f"smaller sets. GTDB is part of it ({CH_GTDB_GENOMES:,} genomes in 9,287 archives). For everyday "
             "searches the pipeline uses the representative layer instead: GTDB r232's "
             f"{REPS_GTDB:,} species representatives plus the clearinghouse's {REPS_NOVEL:,} novel "
             "representatives (SPIRE 64,161, MGnify 9,844, AllTheBacteria 4,116, BV-BRC 11). The novel "
             "representatives were built in October as a 95% ANI dereplication of genomes outside every GTDB "
             "r220 species. GTDB r232 has since absorbed some of them: in a sample of 1,500, 29% now fall inside "
             "an r232 species (mostly MGnify genomes, often the identical genome), which agrees with Chris's "
             f"count of 22,718. So about {NOVEL_BEYOND_R232:,} novel representatives (an estimate) are species "
             f"beyond GTDB r232's {REPS_GTDB:,}, about {REPS_GTDB + NOVEL_BEYOND_R232:,} distinct species in "
             "all. The two layers still complement each other, and neither replaces the other, but those ~22,700 "
             "species sit in both layers, so part of the 'both' class below is one species (sometimes one "
             "assembly under two ids) counted twice. Reads: on the no-hit read pairs that step 8 leaves (R2_C_D2, 9.27 million pairs), sylph "
             f"detects {pct1(r[0])} with the novel representatives alone, {pct1(r[1])} with GTDB alone and "
             f"{pct1(r[2])} with both in one call, which assigns each read once and records which database "
             f"won. Over four samples GTDB adds {lo_g:.1f} to {hi_g:.1f} points over the novel representatives "
             f"alone, and the novel representatives add {lo_n:.1f} to {hi_n:.1f} points over GTDB alone. "
             "Some of that is twins: in R2_C_D2's joint call, 15 detected novel genomes, holding 2.2 of the "
             "novel layer's 5.9 points, sit at 95% ANI or more to an r232 genome, and for 9 of them GTDB alone "
             "detected that same-species r232 genome at nearly the same abundance. So at most about 3.7 points "
             "come from species outside r232. "
             f"Contigs: of {CONTIGS['no_hit']:,} no-hit contigs in three greedy samples, {CONTIGS['credited']:,} "
             f"are credited; {CONTIGS['gtdb_only']:,} qualify only in GTDB, {CONTIGS['novel_only']:,} only in the "
             f"novel representatives and {CONTIGS['both']} in both. The 27 taxfold shadow samples give the same "
             "split (49% GTDB only, 33% novel only). MAGs: step 1 searches GTDB and builds a MAG's genome only "
             f"through the GTDB-to-BV-BRC map, so all {STEP1_BUILT} built MAGs depend on GTDB; only 11 novel "
             "representatives are BV-BRC genomes, and none is a qualifying hit. Full versus representatives: "
             f"searching all {CH_GENOMES / 1e6:.1f} million genomes instead of the representatives changed the class "
             f"of {FULL_VS_REPS_MOVED} of the {ABSTAINED} abstained MAGs (24 from no reference to a reference "
             "binned from our own samples, 5 to an independent reference, 9 from self-derived to independent), "
             f"and {FULL_STILL_C} still have no reference. No subset of the 5.8 million, such as a new 500,000-"
             "genome stratified set, can do better than the full search. Adding 43,623 non-representative "
             "genomes near our MAGs raised R2_C_D2's detected read share only from 16.14% to 16.22%. "
             "Caveats: much of the credit comes from genomes that SPIRE and Bin Chicken binned from our own 39 "
             "public samples (at least two thirds of credited shadow contigs; most of the novel-representative "
             "read share in three of four samples), and GTDB's contig credit comes almost entirely from genomes "
             "new in r232, many of them Bin Chicken MAGs of these same samples. Credited contigs are already near-identical (82 to 89% at "
             "99% ANI or more); what stays uncredited is mostly no hit at all (96% of greedy no-hit contig bp), "
             "meaning species that neither layer holds. An exploratory sylph run at 90% ANI puts 6 to 23% of "
             "pairs on genomes at 90 to 95% ANI, which sylph itself says is inaccurate below 95%. Evidence: "
             "salterns MAGs and four read samples; wetland and GROW are untested.")
    return s
