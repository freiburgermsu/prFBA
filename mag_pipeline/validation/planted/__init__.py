"""W3: planted-contaminant benchmark of steps 2-5 (mag_pipeline DESIGN.md section 6).

Modules: plib (shared helpers), make_chimeras (real-chimera arm generator), run_planted
(protocol driver: step 1, GUNC, alignments, evidence, fidelity checks), score_planted (metrics,
parameter grid, pre-declared criterion), panel_arm (panel-genome arm generator and exclude
regime), gate_check (CheckM2 + QC gate on panel-arm bins). See README.md in this directory.

Run from prFBA/: ~/Documents/py_venv/bin/python -m mag_pipeline.validation.planted.<module> ...
"""
