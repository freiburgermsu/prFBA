"""Step-7 fragment-length study (mag_pipeline DESIGN.md section 8): finds L*, the shortest
single-fragment length whose synthetic genome is non-inferior to V4 exclude_0.987 in paired
conditional gene-capture F1. See README.md in this directory.

Modules: study (driver CLI), scorer (cells, pairing, bootstrap, L* rule), report (tables and
figure). Run from prFBA/: ~/Documents/py_venv/bin/python -m mag_pipeline.validation.length_study.study
"""
