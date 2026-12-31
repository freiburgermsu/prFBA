# GUNC on FM and FF: is file order the cause? (declared 2026-12-30 ~7:50 PM CST, before any run)

**Background.** FF's first trial gave one GUNC difference from FM. In R2_B_H2O's pool QC, `R2_B_H2O__greedy.0308` had
CSS 0.43 on FM and 0.42 on FF, FAILED_QC on both (`../firstcheck_vs_fm_2026-12-29/RESULT.md`). Both runs used stock GUNC
1.1.1 with DIAMOND 2.1.24 from `bt_gunc` and 8 threads, and the same 594 input genomes (hashes equal).

**Already established, by reading code and stored files (no run):**
- G0a. The L3 pin cannot matter. GUNC's DIAMOND call passes `--algo 0` (`gunc/external_tools.py`, lines 115–116), so the
  L3 size cannot choose its search mode.
- G0b. GUNC calls genes per genome, then joins all gene calls into one DIAMOND query. It joins them in the order of
  `glob.glob(input_dir/*.fa)` (`gunc/gunc.py`, line 485, unsorted), and that order depends on the file system. The query
  runs with `--max-target-seqs 1`.
- G0c. The stored FM and FF runs:
  - all 594 gene-call files are byte-equal;
  - `gene_counts.json` holds equal counts with a different key order, so the join order differed;
  - only one DIAMOND output differs (greedy.0308's), and with it greedy.0308's two `gunc_output` files.

**Hypothesis.** The join order, not the machine, makes the difference.

**Arms.** All four run the pool command from the run's log, with 8 threads and nice 10, on the input folder where it
lies, read only: `/mnt/hot/magp_rf/R2_B_H2O.rf_merged/pool/cluster_bins` on FM and its mirror copy on FF. Each writes to a
new folder.
- G1 FM stock (`gunc` launcher);
- G2 FF stock, inside `~/fm_mirror/ff_bwrap.sh`;
- G3 FM sorted: `gunc_sorted.py`, which runs GUNC's own `main()` with `glob.glob` returning sorted lists, using the
  `bt_gunc` env's python. Nothing in the env is changed.
- G4 FF sorted (the same, inside ff_bwrap).

**Compared files:** `gene_calls/*.faa`, `diamond_output/*`, `gunc_output/*` and `GUNC.progenomes_2.1.maxCSS_level.tsv`,
byte for byte. `gene_counts.json` is compared as a mapping. Logs and the temp folder are not compared.

**Criteria:**
- C1 (deterministic on FM): G1 = FM's stored output (`/mnt/hot/magp_rf/R2_B_H2O.rf_merged/pool/qc/gunc`).
- C2 (deterministic on FF): G2 = FF's stored output (its mirror copy).
- C3 (order is the cause): G3 = G4.

**Reading:**
- C1, C2 and C3 all hold: file order explains the FM/FF GUNC difference, and a sorted listing removes it, as it did for
  CheckM2.
- C1 and C2 hold but C3 fails: something else on FF matters (for example a DIAMOND 2.1.24 CPU path), and that stays
  open.
- C1 or C2 fails: GUNC is not repeatable on one machine, and C3 cannot be read.

**Reported, not criteria:** which genomes' outputs differ between G3 and FM's stored run (the effect a sorted listing
would have on stored FM numbers for this sample), and whether any GUNC pass/fail value changes.

**Scope.** This is a measurement only. `qc.run_gunc` is not changed, and nothing is written into a run. Adopting a
sorted GUNC listing is a question for Andrew: his 2026-12-29 approval named CheckM2.
