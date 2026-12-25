#!/usr/bin/env python
"""Bounds of the BiGG counterparts of rxn00145, rxn48583, rxn48586 (found by equation in the full BiGG reaction list: six for L-lactate:cytochrome c, none for the
other two) in every BiGG model that has them. -> data/bigg_bounds_cyt3.json"""
import re
s = open("bigg_bounds_nine.py").read(); s = re.sub(r"RX = \{.*?\}\n", 'RX = {"rxn00145": ["L_LACDcm", "LLDH_ferr_m", "LLDH_ferr_x", "L_LACD2cm", "L_LACDm", "L_LACD"]}\n', s, flags=re.S).replace("bigg_bounds_nine.json", "bigg_bounds_cyt3.json")
exec(compile(s, "bigg_bounds_cyt3", "exec"))
