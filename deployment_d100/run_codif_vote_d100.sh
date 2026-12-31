#!/usr/bin/env bash
# Deployment A, consensus-vote gene content, at the depth-100 standard: the 3,276 codiffusion
# bioreactor V4-V5 ASVs. Adopted 2026-12-16 (the vote is the official gene-content rule);
# E3 prices every selection size, a single source genome included (released 2026-12-17; the
# E3_N1=on pin below keeps that rule).
#
# It runs ONLY the build stage of d100_pipeline.sh (CONTENT=vote): the alignment and the
# selection are the union build's, read from
#   .../synthetic_genomes_bvbrc_d100/asv_reference_selection_d100.json   (SELECTION_IN)
# so the vote build differs from the union build in gene content alone. Nothing of the union
# build, of bvbrc_alignment_hits_d100/ or of the shared caches is written:
#   * new outputs         .../synthetic_genomes_vote_bvbrc_d100/            (SYN, must be new/empty)
#   * private genome cache .../synthetic_genomes_vote_bvbrc_d100.genome_cache_overlay/ (OVERLAY):
#     symlinks to prFBA/bvbrc_cache/kbase_genome_cache; a carrier or donor genome fetched by the
#     vote is written into the overlay only (os.replace, never through a symlink)
#   * the shared PGFam cache and clade catalogue are streamed read-only; what the run fetches from
#     BV-BRC goes to SYN/pfunc/pgfam_fetched.json
# After the build: deployment_stats.py (the union's audit) and write_mapping_provenance.py.
#
# Launch (long; PYTHONHASHSEED=0 as in the BV-BRC-only builds of 2026-11-13). Memory: this
# deployment's BV-BRC-only union build peaked at 21,418 MiB (cgroup memory.peak, page cache
# included; logs/codif_bvbrc_d100.log, bvbrc-d100-codif-e3.service, 2026-11-13); the vote build
# is larger (a 29,994-genome store against the union's 23,318, measured 2026-12-17; E3 over every
# answered ASV at --pfunc-min-n 1; the vote state), hence MemoryMax=40G, an estimate: no vote
# build of this size has been measured. Run this one FIRST and read its final mempeak line
# ("memory.peak=... MiB") before launching EmilyKin (run_emilykin_vote_d100.sh says how to size
# it). The pipeline refuses an uncapped launch and derives its memory gate from the cap: it
# starts only when MemAvailable >= 40 + 20 = 60 GB, so FM keeps its 20 GB floor at the cap; it
# also takes /tmp/prfba-vote-d100.lock, so the two vote builds never run at once.
# The code must be committed and pushed first (the pipeline refuses otherwise).
#   systemd-run --user --unit=prfba-codif-vote-d100 --collect -p MemoryMax=40G -p MemorySwapMax=0 \
#     -E PYTHONHASHSEED=0 -E GIT_OPTIONAL_LOCKS=0 nice -n 10 \
#     bash <this tree>/deployment_d100/run_codif_vote_d100.sh
# Check a launch without building (same unit options, -E CHECK_ONLY=1 --wait): every guard runs,
# nothing is written.
set -u
HERE=$(dirname "$(realpath "${BASH_SOURCE[0]}")")      # this tree's deployment_d100
CODIF=/home/freiburger/Documents/codiffusion_bioreactor
export NAME=codif_vote_d100
export STAGE=build
export CONTENT=vote
# The PGFam vote RULE of 2026-12-18 (the key, and E3 at n = 1 as it was priced), pinned since the
# role key (2026-12-30; d100_pipeline.sh CONTENT_KEY) and --e3-n1 off (2026-12-30, Andrew's
# decision 5; d100_pipeline.sh E3_N1) became the defaults. These pins reproduce the rule, NOT
# the 2026-12-18 builds or uploads, and this wrapper does not build as it stands (review
# 2026-12-30): SELECTION_IN below, the 2026-11-13 union audit, is refused by the builders'
# merged.dmp lineage check (it names genomes filed under retired NCBI taxon ids), so a vote
# build needs a post-fix union audit first, and with it and the catalog rebuilt with merged.dmp
# the genomes differ from 2026-12-18's. A new deployment build under decision 5 drops E3_N1=on
# (and CONTENT_KEY=pgfam if the role key is chosen); that waits on Andrew's call on the
# selection key, and kbase_upload_vote_d100.sh accepts only the 'p=E3(n>=1)' tail until then.
export CONTENT_KEY=pgfam
export E3_N1=on
export FASTA=$CODIF/new_data/dna-sequences_codif_all.fasta
export TAXCSV=$CODIF/new_data/taxonomy_codif_all.csv
export OUT=$CODIF/bvbrc_alignment_hits_d100                       # read only (hits for the stats)
export UNION=$CODIF/synthetic_genomes_bvbrc_d100                  # read only (audit + provenance texts)
export SELECTION_IN=$UNION/asv_reference_selection_d100.json
export SYN=$CODIF/synthetic_genomes_vote_bvbrc_d100
exec /bin/bash "$HERE/d100_pipeline.sh"
