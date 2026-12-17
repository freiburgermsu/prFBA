# Where does MAG-pipeline genome content feed back into assignment?

Date: 2026-12-17 (CST).
This is the companion to `README.md` in this folder.
The question comes from taxfold's assessment of Andrew's decision that the consensus vote applies to the MAG pipeline too.
Taxfold asked where genome content feeds back into assignment, not only into the final outputs.

**Method:** read-only workflow wf_d42e6553-5b5, 215 agents.
- Six tracers, one per subsystem:
  - synth and the refine loop
  - recruit
  - fragments and gene_seqs
  - cluster and greedy
  - cpg, pool and clearinghouse, including the uncommitted landing-2 diffs
  - vote semantics and every builder call site
- Every edge that fed a decision or could depend on the vote was checked twice, once for the code path and once for vote sensitivity: 101 edges.
- A completeness critic then added 3 edges, which were verified the same way.

Line numbers refer to the live tree at 775d5ac.

Content classes used below:
- **(a)** selected reference ids and their whole-genome DNA (`cache/ref_contigs`, `recruit/db/inputs/refs`).
- **(b)** a genome object's feature list, probabilities and per-feature gene DNA.
- **(c)** genomes the pipeline builds itself.
- **(d)** taxonomy headers.

## Headline

No production decision that assigns, keeps, removes or routes a contig, read pair or fragment reads class (b) or (d) content.
These decisions are:
- the contig audit;
- refine and its QC gate;
- recruit and recruit-qc;
- step-7 search and routing;
- step-8 top hits;
- the greedy cover and fold;
- landing 2's A1 and B1;
- cluster-pool QC;
- the clearinghouse export.

Every one of them reads (a) or the sample's own DNA: MAG bins, member contigs, the fragment pool.
Reference selection is content-independent: `synth.py:224` passes no gene provider to `select_representatives`.
The vote does not change selection.
**The vote therefore changes no assignment directly.**
It changes genome objects, which production treats as terminal exports (`final/manifest.json`, then `pool/manifest.json`).

## The loops

**L1: refine iterations (production).**
- The cycle:
  1. skani search and selection give `selection.json` (synth.py:218-230).
  2. The selected references' DNA goes into `cache/ref_contigs` (synth.py:378-384).
  3. The contig audit runs minimap2 against a panel of own references, competitors and other MAGs' references (contig_audit.py:791-841).
  4. Pruning writes `iter<k+1>/bins` (refine.py:271), which go back into step 1.
- The genome built at synth.py:308 sits off this cycle; nothing in the loop reads it.
- Class (a) only, so the loop is vote-insensitive.

**L2: greedy hard EM (production step 8).**
- The cycle:
  1. `cpg_algos.hard_em` (:387-425): the M-step rebuilds each greedy genome as a set of at most 5 REFDB reference ids (:325-352).
  2. The next E-step reassigns fragments by matched bases on whole-genome alignments (`hits.npz`).
- It stops at a fixed point, at stop_tol 0.001, on a repeated state, or after 30 rounds.
- Reference ids and alignments only, so the loop is vote-insensitive.

**L3: cpg_assign E/M (12-09 pilot, off the production path).**
- It loops over the `_c` genomes' member reference sets on whole-reference hits.
- Vote-insensitive.

## Where content does matter: gates and indirect paths

A MAG vote amendment must handle these.

1. **The step-7/8 lane's gene-DNA gate (production run control).**
   - What it checks:
     - `analysis/step78_launch/verify_run.py:67-96` compares every feature's DNA and protein in the step-1, step-7 and synth genome objects against the gene-DNA store (MIN_DNA_SHARE 0.95).
     - `gate_lane.sh:20-27` stops the lane on failure.
   - How a failure stops greedy: the record-only call in `s78_one.sh` writes "verify: FAILED". Then `runs.lane_release` holds the run, and the hold is enforced at three places:
     - `pipeline.gate_check` (pipeline.py:390-395);
     - the plan check (pipeline.py:492-494);
     - `greedy.py:734` (LaneHold, exit 11).
   - Why the vote would trip it:
     - Donor features (functions from a carrier that is not a selected reference) would carry no DNA. `gene_seqs.ensure` covers only the selected references (synth.py:292-294), and the vote's donor loader bypasses `gene_seqs.patch`.
     - A vote genome with enough donor features would fall below 0.95, and its sample's greedy stage would be held.
   - Fix in the port: run `ensure` and `patch` over `consensus_vote.required_genomes`.
2. **Step-7 routing reads the build status.**
   - The rule:
     - `fragments.py:1624-1626` routes a fragment to `own_genome` only when its genome's status is BUILT; PARTIAL or failed goes to the pool.
     - `cluster.py:727` and `:739` then drop `own_genome` contigs from step 8.
   - The vote must never turn BUILT into PARTIAL or failed, for example through a donor fetch failure or donors counted as built genome ids.
   - D6 (no usable neighbour) keeps the union genome, so the status stays built.
3. **Step-7 floors are a frozen calibration.**
   - `fragments.py:419-427` reads L\* from `validation/length_study/work/full/report.json`. That file was generated 12-03 and is identical in all 39 runs.
   - The study derived L\* from union gene-content F1.
   - The floors change only if the study is re-run under the vote; the E2 2,000 bp floor could move.
   - The E1 150 bp floor never binds, because the pool admits only contigs of at least 1 kb.
4. **The gene-DNA rebuild acceptance test (terminal).**
   - `analysis/gene_dna/rebuild.py:85-92` and `:146-169` compare a union rebuild with the `final/` object.
   - If `final/` objects were built under the vote, every rebuild would be rejected. `rebuild.py:219` passes no content, so it builds the union.
   - `cluster_pool` would then record the original paths.
5. **cluster-pool's `same_references_as` flag** (cluster_pool.py:69-72, 249).
   - Its docstring assumes that equal reference sets mean equal functions. Under the vote that no longer holds.
   - It is a label, not a pool gate.
6. **Pilot only.**
   - `cpg_hits` maps fragments onto the gene DNA of the `_c` genomes, read through `cpg_hits.py:47-59`.
   - `cpg_assign`'s static A0/B0 arms read those hits (cpg_assign.py:486-503). Their per-fragment results are discarded, and only `static_2x2.tsv` is written.
   - That route was retired 12-09 in favour of whole references.

## Greedy genomes (taxfold's question)

Greedy genomes have no genome object and no content rule.
- **No genome object:** `greedy.py:858` sets OBJECT_STATUS "deferred", and `cpg_pool.py:205-212` writes `genome_path` null.
- **Pool QC uses member contigs only:** cluster-pool's QC is CheckM2 and GUNC on member-contig bins (cluster_pool.py:266-284), built from `fragment_clusters.parquet` and `fragments/pool.fa` or the assembly.
- **Where the reference sets go:** a greedy genome's reference set reaches only `greedy/synth/manifest.json` (`built_refs`) and two flags, `on_mag_reference` and `same_references_as` (cluster_pool.py:235-255).

So greedy content reaches neither the QC nor any assignment, and building objects later would not change the QC.
If objects are built (decision 3, designed, not built), their records carry no `decisions`.
The vote would then fall back to an equal-weight majority over 1-5 references.

## What the vote would change (terminal outputs)

- **Step-1 MAG genomes:** see `README.md`.
  - The shipped port is a no-op except for one two-reference MAG.
  - With ANI_KNOBS, up to 88 of 909 MAGs.
- **Step-7 fragment genomes:** the records have no `decisions`, so the vote is an equal-weight majority over the selected references.
  - It equals the union at n = 1.
  - At n = 2, one donor per family loses the second reference's function strings in shared families.
  - At n ≥ 3, families held by fewer than half the references are dropped.
  - Recounted from `fragments/synth/manifest.json` over the 39 runs (about 10:35 AM CST): 44,626 built step-7 genomes.
    By n: 39,660 at n = 1, 4,384 at n = 2, 360 at n = 3, 97 at n = 4, 125 at n = 5.
    So 582 (1.3%) are at n ≥ 3 and 4,384 (9.8%) at n = 2.
    None of the 3,045,772 `fragments/selection.json.gz` records carries `decisions`.
- **Retired builders:** `cluster.build_cluster_genomes` (k-means; read only with `--clusters-subdir clusters`), `cluster_merge` and `cluster_pgenome` (`_c`). All are off the production path.

## Port gaps for the MAG amendment

These come from the trace and are not decisions.
1. **Donor gene DNA:** see gate 1 above.
2. **Placement:** no refine phase reads the genome object. The vote can therefore run once, on each MAG's accepted iteration or at finalize, without changing any decision, which avoids donor fetches for proposals that are later rejected.
3. **n = 1 pricing:**
   - The port's `ContentContext.apply` prices at p = 1 when n_built = 1.
   - Andrew chose E3 at n = 1 on 12-17 at 9:47 AM CST, so the MAG amendment must state its pricing.
   - The E3 stage 0 shares the vote's knob problem.
4. **Stand-in mismatch:**
   - What the docs say: DESIGN §3.7 and refs.py:11-14 call the selected references' contigs the genome's nucleotide stand-in in steps 2, 6 and 9.
   - Under the vote that description is no longer exact:
     - donor genes are not in the stand-in DNA;
     - reference genes with q < 0.5 are in the DNA but not in the features.
   - No decision changes; the description does.
5. **Provenance:**
   - `consensus_vote.py` must enter the snapshots' PRFBA_MODULES and the code hashes in the manifest `_meta`.
   - Taxfold notes that a lazy import keeps the union path and the snapshots unaffected.
6. **PGFam sets for the references:**
   - The shared cache lacks 179 of the 250 step-1 references (`README.md`).
   - The MAG caller should pass the sets from `mag_pipeline/cache/genomes`.
