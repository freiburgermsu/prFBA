"""A1's bar: the four constants of the greedy format's no-hit rules (cpg_pool, format version 2; landing 2).

A flip of one is the one edit here plus `greedy --run-dir R --redo format` on each run (the driver: --redo greedy
--args 'greedy=--redo format'): no VERSIONS bump, no golden regeneration. cpg_pool re-exports them and reads them at
call time (cpg_pool.a1_params); the greedy format key holds their values (greedy.spec_format params.nohit_rules.a1),
so a finished run is stale at format after a flip, and the driver refuses it as done (pipeline.greedy_a1_stale). This
file is kept out of the code digests (greedy.CODE_MODULES, the golden test's _CODE_MODULES): it holds these four
assignments and nothing else (tests/test_cpg_pool.py checks), so no logic can change outside them.
"""
A1_CONTIG_MIN_COLS = 500             # Andrew 2026-12-16 12:26 PM CST "yes, A1": >= 500 aligned columns on the MAG
A1_CONTIG_MIN_IDENTITY = None        # m / c floor for contigs (e.g. 0.95); None: no floor (the 12-16 default)
A1_EXCLUDE_GATE_REVERTED = False     # True: a contig recruit-qc's gate reverted from that same MAG is not credited
# read pairs: (min c / L, min m / c), Andrew 2026-12-16 1:58 PM CST ("i agree with your proposed 96% threshold");
# None: MAG-placed no-hit pairs stay residual (residual_mag_no_bar)
A1_PAIR_BAR = (0.80, 0.96)
