Step-7-only test arm (2026-12-27): the merged run's step-6 outputs (final/, recruit/, iter*/ COPIED from
R2_restored_D_shore.rf), then step 7 with BOTH --reuse-from production (link unchanged genomes, the 4 build modules
accepted as in the merged lane) and --refdb-gids production_refdb_gids.txt (production's 12,844 REFDB genomes):
the setup reference-set choice (i) would use for the other samples, which no run had combined before. Checks: linked
count (~1,263 expected), new disk (~0.7 GB expected), and how routing differs from the merged run (expected: only
fragments that hit 1914406.3). Removable once Andrew has decided.
