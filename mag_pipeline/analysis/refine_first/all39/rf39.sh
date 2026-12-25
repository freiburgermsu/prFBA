#!/usr/bin/env bash
# Control of the 29-sample F1 run.  usage: rf39.sh start|stop|kill|status|log
#   start   (also resume) removes the STOP file and starts the queue unit explab2-rf39-queue; finished work is reused
#   stop    writes the STOP file: nothing new starts, steps waiting for room end, running binners and refinement runs finish (up to ~3 h), the queue exits
#   kill    stops all units now; the interrupted steps start again on the next `start`
set -euo pipefail
C=$(dirname "$(readlink -f "$0")"); R=$HOME/magp_refine_first/all39; PY=$HOME/Documents/py_venv/bin/python; export PYTHONDONTWRITEBYTECODE=1
case ${1:-status} in
  start)  mkdir -p "$R/logs"; rm -f "$R/STOP"
          systemctl --user is-active -q explab2-rf39-queue && { echo "queue already running"; exit 0; }
          systemd-run --user --collect --quiet --unit=explab2-rf39-queue --description="refine-first F1, 29 salterns samples: queue" -p Nice=10 -p MemoryMax=2G -p Restart=on-failure -p RestartSec=60 \
            --setenv=PYTHONDONTWRITEBYTECODE=1 --working-directory="$R" bash -c "exec $PY -u $C/rf39_queue.py run >> $R/logs/queue.log 2>&1"
          echo "queue started" ;;
  stop)   touch "$R/STOP"; echo "STOP file written: $R/STOP" ;;
  kill)   touch "$R/STOP"; systemctl --user stop 'explab2-rf39-*'; echo "all units stopped; STOP file written" ;;
  status) $PY "$C/rf39_queue.py" status ;;
  log)    tail -n 40 "$R/logs/queue.log" ;;
  *)      sed -n 2,6p "$0"; exit 2 ;;
esac
