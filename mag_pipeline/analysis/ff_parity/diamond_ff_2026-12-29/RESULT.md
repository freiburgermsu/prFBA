# Why DIAMOND differs on FF: result

MAG pipeline session, 2026-12-29, 12:42 to 1:32 AM CST. Plan and expected outcomes: `PLAN.md`, committed before each group of arms (32d8460, abdf538).

## Bottom line

- **The cause is the CPU's L3 cache size.**
  - DIAMOND 2.1.11's default `--algo auto` takes the query-indexed search when the query's seed hash table fits in max(8 MB, L3 size), and the double-indexed search otherwise (`run/double_indexed.cpp`, `use_query_index`).
  - The L3 size comes from `sysconf(_SC_LEVEL3_CACHE_SIZE)`, which reads 16 MB on FM (Threadripper 3970X) and 32 MB on FF (Ryzen 7950X).
  - The two searches find partly different best hits.
- **It matters only for a query table of exactly 32 MB:** roughly 10 to 20 million residues, which covers many step-6 calls. Smaller queries (the pool chunks, R2_C_H2O's step 6) are query-indexed on both machines, and larger ones double-indexed on both.
- **Shown both ways, and on a second sample.**
  - FF made to see a 16 MB L3 gives FM's output byte for byte, and FM made to see 32 MB gives FF's.
  - The same holds on R2A_C_D2's step-6 MAGs, a second query in the 32 MB band.
- **A fix that changes nothing on FM.** A preload library (`l3shim.c`) makes that one call return 16 MB.
  - With it, CheckM2 end to end on FF (sorted listing, the TensorFlow switches, the pin) gives exactly FM's step-6 report and DIAMOND file. Last night's failed criterion S-C passes on the gate sample.
  - On FM the pin returns FM's own value and changes nothing (E2).

## Arms and results

All arms ran DIAMOND 2.1.11 with CheckM2's command, 8 threads, at nice 10, on the CPU (DIAMOND has no GPU build here). Each query was built with CheckM2's own code.

| Arm | Query, machine, change | Expected | Result |
|---|---|---|---|
| H1 | gate, FM, stock file order | = stock `.rf_merged` DIAMOND file | byte-equal |
| H2 | gate, sorted, FM and FF | 248 lines differ | 248 lines differ |
| logs | gate, both machines, `--verbose` | list what differs | `L3 cache size` 16 vs 32 MB; `Algorithm` Double- vs Query-indexed; hash table 32 MB on both; CPU features equal (ssse3 popcnt sse4.1 avx2) |
| C1 | gate, FF, L3 seen as 16 MB | = FM | byte-equal (Double-indexed) |
| C2 | gate, FM, L3 seen as 32 MB | = FF | byte-equal (Query-indexed) |
| F1 | gate, FF, `--algo 0` | = FM | byte-equal |
| F2 | gate, FM, `--algo 0` | = FM | byte-equal |
| C3 | gate, FM, `--algo 1` | = FF | byte-equal |
| R1, R2 | R2_C_H2O step 6 (8.0M residues), FM and FF | logs say | Query-indexed on both (8 MB table), byte-equal |
| R3 | the same, FF at 16 MB | = R1 | byte-equal |
| R4, R5 | the same, `--algo 0` on both | equal | equal to each other; 30 lines differ from the default |
| P1, P2 | 250 pool bins of R2A_C_D2, FM and FF | byte-equal, Double-indexed on both | byte-equal, but **Query-indexed on both (16 MB table): the expected algorithm was wrong** |
| R6, R7 | R2A_C_D2 step 6 (16.8M residues), FM and FF | differ if its table is 32 MB | table 32 MB; Double- vs Query-indexed; 275 lines differ |
| R8 | the same, FF at 16 MB | = R6 | byte-equal |
| E1 | CheckM2 end to end on FF, gate step-6 inputs (byte-equal to FM's), recipe + pin | rows = S1, DIAMOND = H2 FM | same rows as S1; DIAMOND byte-equal |
| E2 | the same on FM | = S1 | same rows as S1; DIAMOND byte-equal |

**What differs** (`classify_*.json`, one best hit per query):
- **Gate sample, FM against FF:** 132 queries in all 18 MAGs. 102 get another best hit or score, 16 get a hit only on FF, and 14 are ties broken toward another subject.
- **R2A_C_D2:** 149 queries; 112, 23 and 14 in the same three classes.
- So the difference is in which hits each search finds, not in arithmetic.
- For comparison, the file order alone changes 1 query on FM (stock listing against sorted).

**Times and memory.**
- The gate query took 3:38 on FM (double-indexed) and 1:12 on FF (query-indexed), or 1:46 on FF with the pin.
- So the pin costs FF about 30 s per step-6 call in the band.
- Peak memory was 9.5 GB at most.

## What this means

1. **Every CheckM2 difference between FM and FF found so far is now explained, and each has a fix.**
   - The listing order (sorted listing).
   - oneDNN on Zen 4 (`TF_ENABLE_ONEDNN_OPTS=0 ONEDNN_MAX_CPU_ISA=AVX2`).
   - DIAMOND's L3-dependent choice (the pin).
   - With all three, FF gave FM's numbers in every test: pool QC on two samples (last night) and step 6 on the gate sample (E1). The DIAMOND layer was also shown on a second sample in the band (R6 to R8).
2. **The fix options for the DIAMOND layer:**
   - **The pin (recommended).** Every machine makes FM's choice. FM's stored numbers stay valid (FM already reads 16 MB) and no rerun is needed for this layer. It is a small C preload library given to the CheckM2 process.
   - **`--algo 0` everywhere.** Machine-independent without a preload library, but it changes FM's own output for queries with a table of 16 MB or less (30 lines on R2_C_H2O, so most pool chunks too). It would mean rerunning stored values, and it is slower on small queries.
   - **Neither.** CheckM2 stays on FM only.
3. **For whole lanes on FF,** CheckM2 would no longer be a reason to keep step 6 and the pool on FM, once the recipe and the pin are in `qc.run_checkm2`.
   - That is a code change after the pinned lanes, plus a validation run of the new split.
   - The other two reasons stay: FF has no route to poplar (the contig search), and the /mnt/cold rows' copy bug.
4. **Not checked here:** whether any stored CheckM2 values were made on a machine whose L3 is not 16 MB (TF when it had the 7950X, before 12-27; poplar). Queries in the 32 MB band would have taken the other search there.

## Records

- `PLAN.md`: the plan and its two addenda, each committed before its arms.
- `build_query.py`: CheckM2's query construction. `probe.sh`, `steps.sh`, `steps2.sh`: the arms. `l3shim.c`: the preload library. `classify.py`: step 0.
- `probe_log.txt`: every arm and comparison, with times. `arms_outputs.tsv`: line counts, sha256, wall time and peak memory of each output.
- `logs/*.diamond_log.txt`: DIAMOND's verbose logs, with each machine's L3 size and chosen algorithm.
- `classify_*.json`: the differing queries by class, with examples (query and subject ids only).
- `e2e/`: E1 and E2's quality reports, run records and DIAMOND hashes.
- The query files (unpublished MAG proteins), the DIAMOND outputs and the work folders on FM and FF are deleted after these records were written.
