#!/usr/bin/env python
"""ModelSEEDTemplates#20: how many of the 9,996 panel genomes (BV-BRC names) carry the Na+-translocating pyrophosphatase, and which other pyrophosphatase
role of the v7.0 templates (soluble PPase rxn00001, H+-PPase rxn42569 of #17) they carry too.  -> data/napase_census.json"""
import collections, glob, gzip, json, re
norm = lambda s: re.sub(r"[\W_]+", "", s.strip().lower())
NA, NCBI, HP = "K(+)-stimulated pyrophosphate-energized sodium pump", "sodium-translocating pyrophosphatase", "Pyrophosphate-energized proton pump (EC 3.6.1.1)"
SOL = ("Inorganic pyrophospatase PpaX", "Manganese-dependent inorganic pyrophosphatase (EC 3.6.1.1)", "Inorganic pyrophosphatase (EC 3.6.1.1)", "Inorganic pyrophosphatase", "Pyrophosphatase PpaX (EC 3.6.1.1)", "inorganic diphosphatase (EC 3.6.1.1)")
c = collections.Counter()
for p in glob.glob("../data/panel10k_fix/truth_sets/*.gz"):
    F = {norm(x) for l in gzip.open(p, "rt").read().split("\n") if l for x in re.split(r"\s*;\s+|\s+[@/]\s+", l)}
    c["genomes"] += 1; c["NCBI name"] += norm(NCBI) in F; c["inorganic diphosphatase (EC 3.6.1.1)"] += norm(SOL[-1]) in F
    if norm(NA) in F:
        c["Na+ pump, BV-BRC name"] += 1; s, h = any(norm(n) in F for n in SOL), norm(HP) in F
        c["  also a soluble PPase" if s else "  only the H+-PPase besides" if h else "  no other pyrophosphatase role"] += 1
json.dump(dict(c), open("data/napase_census.json", "w"), indent=1); print(json.dumps(c, indent=1))
