#!/usr/bin/env bash
# Start the arm models once the string vote is in data/panel10k_fix/vote_strings (Andrew, 2026-12-23: function strings).
# Writes units_strings.json (every set checked against its digest), copies what TF needs, and starts the watcher,
# which starts TF (from the start of the list) and FM (from its end) and stops them when all models exist.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."; F=data/panel10k_fix; T=TF:tf_runs/gemflux_p10k/Documents/prFBA/
[ -s $F/vote_strings/arms.json ] || { echo "no vote_strings/arms.json yet"; exit 1; }
PYTHONPATH=$HOME/Documents/ModelSEEDpy-p10kfix nice -n 10 $HOME/Documents/py_venv/bin/python -W ignore scripts/p10k_units_strings.py
(cd .. && rsync -aR gem_flux_validation/scripts gem_flux_validation/$F/vote_strings gem_flux_validation/$F/units_strings.json $T)
systemctl --user reset-failed gemflux-p10karms-watch 2>/dev/null || true
systemd-run --user --unit=gemflux-p10karms-watch --nice=10 --working-directory="$PWD" $HOME/Documents/py_venv/bin/python scripts/p10k_arms_watch.py
