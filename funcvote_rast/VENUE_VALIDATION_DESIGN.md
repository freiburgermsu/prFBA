# Validating non-BV-BRC RASTtk sources against BV-BRC's annotation (pilot)

Written 2026-12-20, 11:00 PM CST, before any pilot genome beyond the one smoke genome was run.

## Question

Can an annotation made outside BV-BRC stand in for BV-BRC's own, so that every genome in an analysis carries the same annotation?
- For the PGFam route, the venue must return BV-BRC's PGFam ids.
- For the function-string route, it must return BV-BRC's function strings.

## Sources

| Id | Source | Input | Status |
|---|---|---|---|
| A1 | SEED tutorial server, RastClient's stages (kmer_v2; similarity on hypotheticals). The route ModelSEEDpy uses. | BV-BRC's own proteins | pilot |
| A2 | SEED tutorial server, BV-BRC's protein stages in BV-BRC's order (kmer_v2; phage; similarity; special proteins; `annotate_families_patric`; null to hypothetical) | BV-BRC's own proteins | pilot |
| B1 | SEED tutorial server, full default workflow (gene calling plus A2's stages) | BV-BRC's contigs | pilot, after A |
| B2 | KBase RAST_SDK | BV-BRC's contigs | later (job plumbing) |
| B3 | local RASTtk container | contigs | blocked: no container runtime on FM or TF, and no Docker access on poplar |
| C | existing RAST annotation outputs on poplar | as run | if any on-disk job matches a BV-BRC genome |

- Layer A isolates function assignment: same proteins in, so gene calling cannot differ.
- Layer B adds gene calling; genes are matched to BV-BRC's by exact protein MD5.

## Sample

- 40 public BV-BRC genomes from the fv1 benchmark store, seed 20261220.
- Four strata of 10:
  - high or low PGFam row share (≥ 0.90 or < 0.75; a proxy for isolate versus metagenome-derived);
  - inserted into BV-BRC before 2021 or in 2024 or later.
- Excluded: the two empty records (`record_status.json`) and genomes with more than 8,000 PATRIC CDSs.
- Only public BV-BRC genomes are sent to the SEED server (no unpublished MAGs). Concurrency 2.

## Measures (per source, per genome, then median and pooled)

Per gene (Layer A: same patric_id; Layer B: same protein MD5), over BV-BRC CDSs with a non-hypothetical product (a product that is not "hypothetical protein"; hypotheticals inflate agreement and are reported separately):
1. exact string equality;
2. equality after normalisation (trim, collapse whitespace, drop a trailing `# comment`);
3. role-set equality (split on ` / `, ` @ `, `; `);
4. EC-set equality (`function_maps.EC_RE`);
5. template-reaction-set equality (the roles' reactions in the ModelSEED template the builder uses);
6. the source returns no function where BV-BRC has one, and the reverse.

PGFam (A2, B1): share of BV-BRC CDSs with a PGFam that get the same PGFam; share that get a different one; share that get none.

Per genome: Jaccard of the distinct non-hypothetical string sets, and of the template-reaction sets.

## Control: BV-BRC's own noise floor

The same protein (identical MD5) annotated by BV-BRC in different genomes:
- within the 40 genomes, every MD5 shared by two or more of them;
- plus a seeded sample of 500 MD5s, each queried across all BV-BRC genomes (read-only).

Measures 1-5 over those pairs give the agreement BV-BRC has with itself across genomes annotated at different times. A venue cannot be expected to agree with BV-BRC more than BV-BRC agrees with itself.

## Reading

- Reported descriptively. The pass bar is Andrew's (proposed: per-gene agreement on measure 5 within 1 point of BV-BRC's own noise floor, and PGFam agreement ≥ 0.99).
- No source becomes a data point in any analysis from this pilot alone; scale runs need Andrew.
- The SEED tutorial server is run by the same group as BV-BRC; the pilot sends it ≤ 50 genomes.

## Compute

Remote services plus light local parsing on FM (CPU; no GPU path: RAST runs on the servers, and parsing is small).
Scripts: `~/prfba_funcvote/venue_pilot/scripts/` (in the repository: `funcvote_rast/scripts/rasttk/venue_pilot/`); outputs `~/prfba_funcvote/venue_pilot/out/`.
