Pinned arm of the gate control (2026-12-27): the control's step-6 outputs (final/, recruit/, iter0-4 COPIED from
R2_restored_D_shore.rf_control, pipeline.json without the stages from fragments on), then steps 7 to the clearinghouse
with production's reference set: fragments --refdb-gids production_refdb_gids.txt (production's 12,844 E1 targets,
fragments/e1/targets.tsv of R2_restored_D_shore.combined_031) and cluster --targets-list production_cluster_targets.tsv
(production's clusters/work/targets.tsv, the same 12,844 genomes; every path still resolves, sizes and mtimes unchanged).
Question: with production's reference set, does today's code reproduce production from step 7 to the clearinghouse?
The control used 12,845 targets (1914406.3 was fetched into cache/ref_contigs at 12-26 23:30 by the rfprep of the
added genomes) and differs from production from E1 on; the E1-only arm (rf_control_e1pinned) already showed E1 equal.
Code: snapshot rf_2026-12-27b (the lanes' code); driver logs/rf_lane.used.sh (tools/rf_lane.sh with REFDB_GIDS and
TARGETS_LIST). Writes only here and /mnt/hot/magp_rf/R2_restored_D_shore.rf_control_pinned. Removable once Andrew
has decided (a verification arm, not a production output).
