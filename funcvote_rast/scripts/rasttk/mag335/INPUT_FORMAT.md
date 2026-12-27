# Input format for the local RASTtk run of the 335 MAGs (2026-12-24)
- in/packs/p000000.proteins.gto.json, p000001...: 20,000 distinct proteins each (the last may hold fewer):
  {"id":"p000000","scientific_name":"Unknown","domain":"Bacteria","genetic_code":11,"contigs":[],"features":[{"id":"<sha256 hex>","type":"CDS","protein_translation":"<seq>","location":[]}, ...]}
- Each protein once across all packs. id = SHA-256 of exactly the string in protein_translation: upper case, no trailing "*", not empty, X for unknown residues.
- in/packs.tsv, tab-separated, header "pack proteins ids_sha256"; ids_sha256 = SHA-256 over the raw 32-byte digests, joined in the pack's order.
- write() and the packs.tsv line in ~/prfba_funcvote/scale_plan/run/pack.py do exactly this.
- MAGs with genetic code 4 or 25 are translated with that code before hashing.
- genes.tsv (genome, gene, protein, code) stays on FM, outside in/packs.
- Back comes out/functions.parquet: sha256 (32 raw bytes), function, stage, hits; nulls = blank.
