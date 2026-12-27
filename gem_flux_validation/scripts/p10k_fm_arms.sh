#!/usr/bin/env bash
# FM's side of the arm models: from the end of the list, only into free threads (thread_cap counts every running thread
# of this user, all sessions) and with 30 GB left. Live limits: workers_max_split and thread_cap in data/panel10k_fix.
G=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd); D=${GF_DOCS:-$HOME/Documents}; U=gemflux-p10karms-fm; cd "$G" || exit 1
systemctl --user reset-failed $U 2>/dev/null
exec systemd-run --user --unit=$U --nice=15 -E PYTHONUNBUFFERED=1 -E PYTHONWARNINGS=ignore -E OMP_NUM_THREADS=1 -E OPENBLAS_NUM_THREADS=1 \
  -E MKL_NUM_THREADS=1 -E GF_DOCS=$D -E PYTHONPATH=$D/ModelSEEDpy-p10kfix -E P10K_SPLIT=1 --working-directory=$G \
  bash -c "$HOME/Documents/py_venv/bin/python scripts/p10k_rebuild.py run --phase arms --unitsjson units_strings.json --reverse --out data/panel10k_fix/models_split --workers 36 --mem-floor 30 >> data/panel10k_fix/run_arms_fm.log 2>&1"
