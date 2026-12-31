A tiny NCBI-format taxdump for the tests of the merged.dmp fix (2026-12-28), loadable by taxopy.

- Bacteria (domain) > Pseudomonadati (kingdom) > ... > Escherichia coli 562 (species) > K-12 83333 (strain); Salmonella enterica 28901.
- Archaea (domain) > ... > Methanobrevibacter smithii 2173.
- merged.dmp (retired -> current): 900001 -> 562 (species rank), 900002 -> 83333 (strain), 900003 -> 561 (genus), 900004 -> 2173 (archaeon).
- 900099 is in neither file: a deleted taxon, which stays unresolved.

Every merged target is in nodes.dmp (taxopy reads the target's rank and parent at load).
