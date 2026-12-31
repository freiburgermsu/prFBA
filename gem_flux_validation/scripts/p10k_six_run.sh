#!/usr/bin/env bash
# The test behind the pull request on six template directions: 360 truth models with four template sets. Arguments: workers per set.
R=$(cd "$(dirname "$0")" && pwd); D=$R/Documents; export GF_DOCS=$D PYTHONPATH=$D/ModelSEEDpy-p10kfix P10K_SPLIT=1 TMPDIR=$R/tmp
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1 PYTHONWARNINGS=ignore PYTHONDONTWRITEBYTECODE=1; unset GRB_LICENSE_FILE
cd $D/prFBA/gem_flux_validation || exit 1; F=data/panel10k_fix
for t in base basesix open opensix; do
  P10K_TEMPLATES=$t nice -n 19 $P10K_PYTHON scripts/p10k_rebuild.py validate --unitsjson units_rebuild.json --units $F/six_units.txt --out $F/six_split_tpl-$t --workers $1 --mem-floor 400 > $F/six_$t.log 2>&1 &
done; wait; echo done > $F/six.done
