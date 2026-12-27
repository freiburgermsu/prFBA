#!/usr/bin/env python
"""Inputs for the local RASTtk container (poplar, rootless podman) from the venue pilot's saved BV-BRC records.
<gid>.contigs.gto.json : contigs only (route L1, full pipeline; same genome object as seed_full.py sends for B1)
<gid>.proteins.gto.json: BV-BRC's own proteins as features (route L3, protein stages; same input as A3)"""
import gzip, json, os, sys
B = os.path.expanduser("~/prfba_funcvote/venue_pilot"); O = os.path.join(B, "local_rasttk/inputs")
GC = {"3066321.3": 4}
NM = json.load(open(f"{B}/local_rasttk/names.json"))
for g in sys.argv[1:]:
    base = {"id": g, "scientific_name": NM.get(g, {}).get("genome_name", "pilot genome"), "domain": NM.get(g, {}).get("superkingdom") or "Bacteria", "genetic_code": GC.get(g, 11)}
    c = json.load(gzip.open(f"{B}/inputs/{g}.contigs.json.gz"))
    json.dump({**base, "contigs": [{"id": r["accession"], "dna": r["sequence"].lower()} for r in c["contigs"]], "features": []}, open(f"{O}/{g}.contigs.gto.json", "w"))
    p = json.load(gzip.open(f"{B}/inputs/{g}.proteins.json.gz"))
    seq = p["seq"]
    fs = []
    for r in p["rows"]:
        aa = seq.get(r.get("aa_sequence_md5"))
        if aa: fs.append({"id": r["patric_id"], "type": "CDS", "protein_translation": aa, "location": []})
    json.dump({**base, "contigs": [], "features": fs}, open(f"{O}/{g}.proteins.gto.json", "w"))
    print(g, "contigs", len(c["contigs"]), "bp", sum(len(r["sequence"]) for r in c["contigs"]), "proteins", len(fs), "of", len(p["rows"]))
