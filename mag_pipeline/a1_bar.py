"""A1's bar: the six constants of the greedy format's no-hit rules (cpg_pool, format version 3; landing 2, and
Andrew's 2026-12-20 decisions).

A flip of one is the one edit here plus `greedy --run-dir R --redo format` on each run (the driver: --redo greedy
--args 'greedy=--redo format'): no VERSIONS bump, no golden regeneration. cpg_pool re-exports them and reads them at
call time (cpg_pool.a1_params); the greedy format key holds their values (greedy.spec_format params.nohit_rules.a1),
so a finished run is stale at format after a flip, and the driver refuses it as done (pipeline.greedy_a1_stale). This
file is kept out of the code digests (greedy.CODE_MODULES, the golden test's _CODE_MODULES): it holds these six
assignments and nothing else (tests/test_cpg_pool.py checks), so no logic can change outside them.
"""
A1_CONTIG_MIN_COLS = 500             # Andrew 2026-12-16 12:26 PM CST "yes, A1": >= 500 aligned columns on the MAG
A1_CONTIG_MIN_IDENTITY = None        # m / c floor for contigs (e.g. 0.95); None: no floor (the 12-16 default)
A1_EXCLUDE_GATE_REVERTED = False     # True: a contig recruit-qc's gate reverted from that same MAG is not credited
# read pairs: (min c / L, min m / c); a pair needs an own-MAG alignment (c > 0) whatever the coverage floor. Andrew
# 2026-12-20 9:37 PM CST chose "id >=0.92, any cov" (the F1 argmax of analysis/a1_pair_bar), replacing (0.80, 0.96) of
# 2026-12-16 1:58 PM CST; None: MAG-placed no-hit pairs stay residual (residual_mag_no_bar)
A1_PAIR_BAR = (0.0, 0.92)
# True: A1 credits only MAGs with keep_final = 1 in final/refine_summary.tsv; a fragment placed on any other MAG is
# residual_mag_failed_qc (a clearinghouse query). Andrew 2026-12-20 9:39 PM CST: "Only QC-passing MAGs"
A1_REQUIRE_MAG_QC = True
# True (needs A1_REQUIRE_MAG_QC): a fragment placed on a QC-failing MAG is credited to the passing MAG with the most
# matched bases among those its own-MAG alignment clears the bar on (ties to build order, flagged); False: it stays
# residual_mag_failed_qc. Its failing-MAG mapping is recorded either way (Andrew 2026-12-20 9:49 PM CST: "save the
# mappings of reads/contigs to QC-failing MAGs and clustered genomes"). Andrew 2026-12-20 10:01 PM CST, question card,
# with the caveat that the 0.92 bar was scored on the placed MAG: "Move to best passing MAG"
A1_MOVE_TO_PASSING_MAG = True
