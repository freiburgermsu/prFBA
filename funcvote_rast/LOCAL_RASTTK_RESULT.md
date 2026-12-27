# Local RASTtk on poplar in a rootless container: it works

2026-12-22, about 11:30 AM CST; speed, setup and organism-name sections updated the same day, about 3:45 PM CST. Follows route B3 of `VENUE_VALIDATION_DESIGN.md`, which was marked blocked.

## Result

- **RASTtk now runs on poplar without Docker access, KBase or any network.** It uses rootless podman, which poplar's administrators allow.
- **It gives the same names as the public SEED server's protein route** for all but 191 of 128,356 genes (0.15%), over the 40 pilot genomes.
- **Against BV-BRC it is 97.3–97.5% identical, with 2.1–2.3% blank.** The remaining gap is almost all one missing database (below), not the software.
- **It does not assign PGFams.** That still needs BV-BRC's family server.

| Route, 40 genomes | Identical string | Blank | Same reactions, metabolic genes |
|---|---|---|---|
| **Local, from BV-BRC's proteins** | **97.34%** | **2.27%** | **99.16%** |
| **Local, from contigs** | **97.53%** | **2.12%** | **99.22%** |
| SEED server, proteins, placeholder name (A3) | 97.48% | 2.14% | 99.18% |
| SEED server, proteins, real organism name (A3n, new) | 99.38% | 0.19% | 99.71% |
| SEED server, full pipeline from contigs (B1) | 99.57% | 0.06% | 99.74% |

- Percentages are over genes that BV-BRC names (67,417 for the protein routes; about 66,590 for the contig routes, matched by protein MD5), with the pilot scorer's definitions.
- Gene calls match the server's: 127,317 of the server's 127,355 distinct proteins.
- Where BV-BRC says "hypothetical protein", local RASTtk gives a name for 3.1% of genes and the SEED server (A3n) for 3.7%. The scores above don't count these.

## Why genes stayed blank: the organism name

The 12-21 note said the cause of the protein route's last 2% of blanks was unknown. It is the name we sent.

- RASTtk's similarity stage picks its protein database by **genus**, from the genome's scientific name (`NR/Collinsella.fasta.nr`, for example).
- The protein-only routes (A1–A4) sent "pilot genome", so that stage searched nothing. The full pipeline (B1) sent the real name.
- With the real name, the fast route recovers 1,274 of the 1,281 genes that only B1 had named.
- **So the server's fast route is nearly as good as its full pipeline, if the name is right.** It takes a median of 11 s per genome (longest 281 s) instead of about 300 s.
- **ModelSEEDpy's `RastClient` has both gaps:** it sends no organism name, and its `kmer_v1` stage is commented out (`modelseedpy/core/rast_client.py:60-69, 172`). It matches route A1: 4.80% blank, 95.18% identical. The fix is pull request 119 of ModelSEEDpy (open): on the 40 genomes it leaves 0.28% blank and gives 99.25% identical strings with the name (2.26% and 97.35% without).
- **For most MAGs the name changes nothing.** The server has no database for GTDB placeholders (`UBA1234`) or for genus names with a GTDB suffix (`Treponema_D`), and then the stage does nothing, without an error. Of the 85,121 unannotated representatives, about 15,000 (18%) belong to a genus that has one, once GTDB suffixes are removed.
- **A wrong name does a little harm.** Another genus's database fills few blanks, and at least half of the names it adds differ from BV-BRC's. Names starting with "uncultured" or "Candidatus" open databases of their own.

## What the local install lacks

| Piece | Effect | Where it could come from |
|---|---|---|
| Per-genus protein databases (`/opt/patric-common/data/NR/`) | about 2% of named genes blank; the server route that has them names 1,409 of the 1,542 local blanks, 1,371 with BV-BRC's exact string | BV-BRC, or an approximate rebuild from BV-BRC's public proteins |
| Phage protein database | a few phage genes | BV-BRC |
| PGFam family server and data | no PGFams | BV-BRC |

## Speed

Measured with 8, 16 and 32 containers of one thread each, using the 40 genomes repeated.

| Input | Containers | Runs | Wall time | Time per genome (mean) |
|---|---|---|---|---|
| Contigs, with gene calling | 8 | 40 | 525 s | 93 s |
| Contigs | 16 | 80 | 513 s | 81 s |
| Contigs | 32 | 160 | 560 s | 82 s |
| Proteins | 32 | 320 | 70 s | 6.0 s |
| Proteins, packed 20,000 to a file | 4 | 40 genomes in 7 files | about 23 s | 1.8 s |

- **It scales to 32 containers,** and no run failed.
- **Proteins are far cheaper than contigs,** and most of the time per genome is start-up. Packing several genomes into one file removes most of that and changes no names (40 of 128,356 genes switch between named and blank, close to the noise below).
- **Memory is not a limit:** all containers share one copy of the tables, at most 23 GB in total.
- **For all 85,121 representatives:** about 2.3 days from contigs with 32 containers, or 4 to 7 hours in all from packed proteins with 16, depending on how busy poplar is. The plan is in `LOCAL_RASTTK_RUN_PLAN.md`.
- All steps are CPU; RASTtk has no GPU path.

**Repeat runs are not quite identical.** About 0.1% of genes switched between named and blank, because `kmer_v1` breaks ties at random. The scripts now fix the random seed, which leaves about 0.02%. The SEED server varies too, by about 0.06%. So part of the 0.15% difference between the local and server routes above is noise.

## Setup on poplar

- Folder: `$RASTTK_ROOT` (`bin/`, `cfg/`, `data/`, `in/`, `out/`, `logs/`). The scripts are in `funcvote_rast/scripts/rasttk/local_rasttk/`.
- Image: `docker.io/kbase/rast_base:1.9.1` (6.1 GB on `/scratch`).
- Data: `kmer.tgz`, the k-mer data of KBase's RASTtk container (28.4 GB; 95 GB unpacked on `/scratch1`).
- **Lookup tables:** copied to a local disk, `$RASTTK_SCRATCH/rasttk_kmer` (64 GB, checksums equal). The first genome after a cold start now takes 36 s; reading the large table over the network took 22 minutes.
- **Many inputs:** `bin/pool.sh <contigs|proteins> <ids file> <containers> <in dir> <out dir>` runs several containers over one list and resumes where it stopped.
- **Kernel keys:** each container used to leave a key behind, and poplar allows 200 per user. The scaling test reached that limit and new containers failed. `bin/pod` now starts containers without one.
- To annotate a few: put `<id>.contigs.gto.json` or `<id>.proteins.gto.json` in `in/`, then run `bin/run_local.sh contigs|proteins <id> [<id> ...]`.
- **A flaw in the container, now fixed here:** if its k-mer program is killed or runs out of memory, the genome comes back without most names and no error. Four program files with one changed line each are now mounted over the originals (`run/patched/`). The results above show no sign of this fault: they match the SEED server on all but 0.15% of genes.
- One patch, mounted over the image's module: `kmer_v1` runs only on blank genes, as in the SEED server's default workflow. (BV-BRC's current public workflow has no `kmer_v1` at all.) Unpatched, it named 222 genes that BV-BRC calls hypothetical, in 4 genomes.
- Stages left out because this 2020 build or its data lacks them: phage, similarity, CDS pruning, AMR, special proteins, families, close neighbours, MLST and genome quality.

## Limits

- Some of the 40 genomes are themselves in the genus databases, so 99.38% slightly flatters the route for new genomes. Without the clearest case it is 99.36%.
- The 40 genomes are already in BV-BRC. Agreement here measures reproducibility, not accuracy on novel MAGs.
- The local runs and the named rerun came after the pilot's results were known; they were not pre-declared.
- Scores: `funcvote_rast/scripts/rasttk/local_rasttk/results/scores_local.json`.
