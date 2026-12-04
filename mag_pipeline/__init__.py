"""prFBA MAG refinement pipeline (mag_pipeline).

Per MAG: synthetic probabilistic genome (step 1) -> contig audit against the references that
stand for it (steps 2-3) -> prune and rebuild until no contig is flagged (steps 4-5) ->
recruit unbinned contigs and reads (step 6) -> synthetic genomes for long-enough leftover
fragments (step 7) -> top-hit clustering of the rest and one synthetic genome per cluster
(steps 8-9). See DESIGN.md for the frozen contracts and README.md for how to run it.

Run as `~/Documents/py_venv/bin/python -m mag_pipeline <command>` from the prFBA directory.
"""
__version__ = "0.1.0"
