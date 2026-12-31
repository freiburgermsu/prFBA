# GUNC on FM and FF: file order is the cause (RESULT, 2026-12-30, 7:57 PM CST)

**Result: C1, C2 and C3 all hold.** The criteria were declared in `PLAN.md` before the runs.
- GUNC is repeatable on each machine.
- With its input listing sorted, FF gives FM's output in every compared file.
- So the one FM/FF GUNC difference seen so far (R2_B_H2O pool QC, `greedy.0308`, CSS 0.43 vs 0.42) came from the order
  in which GUNC joins its gene calls. It did not come from the machine.

| Criterion | Comparison | Files compared | Result |
|---|---|---|---|
| C1 deterministic on FM | G1 (FM stock) vs FM's stored pool GUNC | 2,365 + gene counts | equal |
| C2 deterministic on FF | G2 (FF stock) vs FF's stored first-trial GUNC | 2,365 + gene counts | equal |
| C3 order is the cause | G3 (FM sorted) vs G4 (FF sorted) | 2,365 + gene counts | equal |

**Reported, not criteria:**
- G3 (FM sorted) equals FM's stored output in every file. On this sample, sorting would change no stored FM number:
  FM's own listing happened to give the sorted result.
- G4 (FF sorted) differs from FF's stored output in greedy.0308's three files and in the maxCSS row. That is the FM/FF
  difference, and the sorted run removes it.
- The stored FM and FF rows for greedy.0308: CSS 0.43 vs 0.42, contamination portion 0.66 vs 0.63. pass.GUNC was True
  on both, so no pass/fail value changed.

**Why.** GUNC 1.1.1 calls genes per genome, then joins all gene calls into one DIAMOND query in
`glob.glob(input_dir/*.fa)` order (`gunc/gunc.py`, line 485). That order depends on the file system. DIAMOND 2.1.24 runs
with `--max-target-seqs 1`, so where a protein sits in the query can decide which of two equal hits is kept. The L3 pin
does not apply: GUNC passes `--algo 0` (`gunc/external_tools.py`, lines 115–116), so DIAMOND's search mode is fixed.

**What ran.** Four arms, at 7:48 to 7:57 PM CST, each with 8 threads and nice 10:
- FM: G1 stock and G3 sorted, at the same time (about 9 min).
- FF: G2 stock and G4 sorted, inside `~/fm_mirror/ff_bwrap.sh` (about 6 min).

All four read the pool's 594 input genomes where they lie (hash `daf2c650e7601cc7` on both machines) and wrote to new
folders. The sorted arms ran GUNC's own `main()` with `glob.glob` patched to sort (`gunc_sorted.py`). Nothing in the env
or in any run was changed. CPU only: GUNC's Prodigal and DIAMOND have no GPU path in our stack.

**What this means.**
- GUNC needs no L3 pin.
- A sorted GUNC listing would make GUNC's numbers the same on every machine and file system, as the sorted listing does
  for CheckM2. It would be a small change to `qc.run_gunc`, launching GUNC through a wrapper like `gunc_sorted.py`.
- Andrew's approval of 2026-12-29 named CheckM2 only ("sorting checkm2 results makes sense for the sake generating and
  storing reproducible numbers"). Applying it to GUNC is his call. `qc.run_gunc` is unchanged.
- One sample cannot show how often FM's stored GUNC numbers would move under a sorted listing. Here they did not move.

**Files.** `PLAN.md`, `gunc_sorted.py`, `run_arm.sh`, `run.sh`, `hashes.py`, `compare.py`, `result.json`, and
`evidence/` (run log, the four arm records, and gzipped hash lists of all six outputs). The outputs stay in
`/mnt/hot/magp_gunc_order_2026-12-30` and under FF's `~/fm_mirror/home/` until the check copies are cleaned up.
