# Why DIAMOND differs on FF: investigation plan (written before any run)

MAG pipeline session, 2026-12-29, about 12:45 AM CST.
Andrew, 12-29 (answer to option b of `../checkm2_sort_2026-12-28/RESULT.md`): "proceed with (b) to investigate the FF discrepancy further".

## The difference to explain

- **Where it shows.** Step 6's CheckM2 call on the gate sample (R2_restored_D_shore, 18 MAGs, one DIAMOND chunk).
- **What differs.** FF's `DIAMOND_RESULTS.tsv` differs from FM's in 248 of 32,698 lines, with byte-equal protein files in the same order.
  - It is the same at 1 thread and at 8, and with FM's libm on FF.
  - It changes 8 MAGs' completeness or contamination.
- **What is ruled out.** Pool bins (30 chunks over two samples) gave byte-equal DIAMOND files on both machines.

## Harness

Each arm calls DIAMOND 2.1.11 directly, with CheckM2's own command (`checkm2/diamond.py`):
`diamond blastp --outfmt 6 --max-target-seqs 1 --query Q -o OUT --threads T --db uniref100.KO.1.dmnd --query-cover 80 --subject-cover 80 --id 30 --evalue 1e-05 --block-size 2.0 --tmpdir D`.
- **The query.** Built with CheckM2's own code (`sequenceClasses`, header `file` + `Ω` + gene), from the gate sample's step-6 protein files in `.rf_merged/recruit/qc/checkm2/out/protein_files`.
- **Machines.** The same binary and database (hash-equal) on FM (3970X, 64 threads, 251 GB) and on FF (7950X, 32 threads, 93 GB). No bubblewrap is needed: DIAMOND reads only the paths it is given.
- **Order.** Arms run one at a time, at nice 10, after a memory guard (40 GB available). All work is on the CPU: DIAMOND has no GPU build here.
- **Threads.** 8 threads, as in the lanes and in stock CheckM2 here (`qc.run_checkm2` is called with 8), unless a step says otherwise.

**Anchors** (the harness must pass both before any diagnosis counts):
- **H1.** FM, with the protein files in FM's own listing order of that folder (the order stock CheckM2 used), reproduces `.rf_merged`'s stock `DIAMOND_RESULTS.tsv` byte for byte.
- **H2.** With the sorted query (the recipe's order), FM and FF differ, by 248 lines as in S1 against S3.
- **H3.** A pool chunk through the same harness (250 pool bins of R2A_C_D2, whose DIAMOND files were byte-equal on both machines) is byte-equal on FM and FF.

## Steps

0. **Classify the differing lines** (H2's pair, joined by query id): same query and same bitscore but another subject (a tie-break); another score or alignment (arithmetic or search); a query present on one side only (a threshold). The same classification for FM sorted against FM listing order, which is a small version of the same kind of effect on one machine.
1. **Logs.** Add `--verbose --log` on both machines (sorted query) and list every parameter that DIAMOND chose by itself and that differs: hardware threads, memory, block and index-chunk counts, algorithm, seed settings, CPU features (the log's own line, as evidence for AVX2 on both).
2. **What DIAMOND can read about the machine.**
   - Grep DIAMOND 2.1.11's source (public, github.com/bbuchfink/diamond, tag v2.1.11) for `hardware_concurrency`, `sysconf`, `sysinfo`, `meminfo`, `cpuid` and `cache`.
   - strace one run on each machine for opens under `/proc` and `/sys`, and for `sched_getaffinity` and `sysinfo`. cpuid reads do not show in strace, so the grep covers those.
3. **Minimize.** Each of the 18 MAGs alone, then halves of the set, on both machines: does the difference belong to particular queries or to the size of the query set?
4. **Fix each differing parameter explicitly** on both machines (for example `--index-chunks`, `--algo`, `--bin`), one at a time.
5. **Change what DIAMOND can read about the machine**, where steps 1 and 2 point:
   - the CPUs it may use (`taskset -c 0-31` on FM first; a fake `/sys/devices/system/cpu/online` through bubblewrap if the source reads that instead);
   - the memory it sees;
   - the full set of system libraries DIAMOND loads from the system (libc, libm, libpthread, libdl; glibc 2.39-0ubuntu8.12 on FM, 8.14 on FF). Last night only libm was swapped.

## What counts as explained

Either of these, then repeated on a second sample's step-6 MAGs (R2_C_H2O, both machines, with and without the change):
- **a cause:** a change in what DIAMOND sees about the machine under which one machine gives the other's bytes (for example FM giving FF's output with FF's CPU count), even if no pipeline setting can apply it;
- **a fix:** a setting, applied on both machines, under which FF's output is byte-equal to FM's.

What changes in FM's own output under that setting is recorded. Adopting any setting in the pipeline is Andrew's call, and the pinned lanes are not touched.

If no step explains it, the result says so and lists what was tried.

## Records

The query files are not kept (they hold unpublished MAG proteins). Kept: their hashes, every DIAMOND log (checked for host names before any commit), line counts, and the differing lines' query and subject ids.
