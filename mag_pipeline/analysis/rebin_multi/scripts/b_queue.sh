#!/usr/bin/env bash
# Cell B (production's three sets) at 0.5 and 0.3 for each sample, then the gate-1 check. Sequential, 2 threads.
D=/home/freiburger/Documents/prFBA-taxfold/mag_pipeline/analysis/rebin_multi/scripts
for S in "$@"; do
  bash $D/das_multi.sh $S B_D5 mb2500_prod,mx1000_prod,cc2500_prod 0.5
  /home/freiburger/Documents/py_venv/bin/python -I $D/das_validate.py $S
  bash $D/das_multi.sh $S B_D3 mb2500_prod,mx1000_prod,cc2500_prod 0.3
done
