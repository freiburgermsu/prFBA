"""GUNC scoring of pre-assembled DIAMOND outputs, run by the GUNC env's own interpreter:

    <GUNC_ENV>/bin/python -I gunc_rescore.py jobs.json

jobs.json: {"db": "progenomes_2.1", "jobs": [{"genome", "diamond_file", "genes_called",
"out_dir"}, ...]}. For each job this calls GUNC 1.1.1's own run_gunc() (the function `gunc run`
calls after DIAMOND) with the flags qc.run_gunc uses (--contig_taxonomy_output
--detailed_output, defaults otherwise: not sensitive, min_mapped_genes 11, no species level),
then writes <out_dir>/GUNC.<db>.maxCSS_level.tsv exactly as gunc.gunc.run() does. GUNC writes
<out_dir>/gunc_output/<genome>.contig_assignments.tsv and .<db>.all_levels.tsv itself.

This file imports only the GUNC package and the standard library (it does not run in
~/Documents/py_venv); the mag_pipeline driver (run_planted.py) assembles the DIAMOND files.
"""
import json
import os
import sys

from gunc import __version__ as GUNC_VERSION
from gunc import gunc as G


def main(path):
    with open(path) as fh:
        spec = json.load(fh)
    db = spec.get("db", "progenomes_2.1")
    done = []
    for job in spec["jobs"]:
        genome = job["genome"]
        base = os.path.basename(job["diamond_file"]).split(".diamond.")[0]
        if base != genome:
            raise SystemExit(f"diamond file {job['diamond_file']} is not named for {genome}")
        os.makedirs(job["out_dir"], exist_ok=True)
        res = G.run_gunc([job["diamond_file"]], {genome: int(job["genes_called"])},
                         job["out_dir"], False, True, db, 11, False, True, None)
        out = os.path.join(job["out_dir"], f"GUNC.{db}.maxCSS_level.tsv")
        res.to_csv(out, index=False, sep="\t", na_rep="nan")
        done.append(genome)
    print(json.dumps({"gunc_version": GUNC_VERSION, "done": len(done)}))


if __name__ == "__main__":
    main(sys.argv[1])
