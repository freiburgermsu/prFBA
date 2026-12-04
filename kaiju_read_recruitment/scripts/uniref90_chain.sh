#!/bin/bash
# Post-export chain for the full BERDL UniRef90 Kaiju index (run on FM as a systemd --user unit).
#   1. wait for the export's export_manifest.json (or stop if the export unit died without one)
#   2. conform every part for KBDL's ProteinSet validator (8 in parallel)
#   3. copy the conformed parts to poplar /scratch1
#   4. on poplar: wait until >= MIN_AVAIL_GB memory is available and the 1-min load < MAX_LOAD,
#      then start the KBDLBuildProteinSurveyDB harness in tmux under /usr/bin/time -v
# Status lines go to $STATUS (one per step) so a later session can see where it stopped.
set -uo pipefail
P=/home/freiburger/Documents/prFBA/kaiju_read_recruitment
PARTS=$P/work/uniref90_2026_03_parts
CONF=$P/work/uniref90_2026_03_proteinset
KBDL=/home/freiburger/Documents/KBDLJobRunningPrototype-readmap
STATUS=$P/work/uniref90_chain.status
R=/scratch1/afreiburger/kbdl_readsurvey
PY=/home/freiburger/Documents/py_venv/bin/python
MIN_AVAIL_GB=${MIN_AVAIL_GB:-400}
MAX_LOAD=${MAX_LOAD:-450}
say() { echo "$(date '+%F %T %Z') $*" | tee -a "$STATUS"; }

say "chain start"
restarts=0
until [ -s "$PARTS/export_manifest.json" ]; do
  if ! systemctl --user is-active -q berdl-uniref90-export; then
    # The exporter is resumable (per-part sidecars); an overnight BERDL failure should cost a
    # restart, not the night. Up to 3 restarts, then stop.
    if [ "$restarts" -ge 3 ]; then
      say "STOP: export unit inactive without export_manifest.json after $restarts restarts"; exit 1
    fi
    restarts=$((restarts + 1))
    say "export unit inactive without a manifest; restart $restarts/3"
    systemctl --user reset-failed berdl-uniref90-export 2>/dev/null
    systemd-run --user --unit=berdl-uniref90-export --collect -p MemoryMax=8G -p CPUWeight=20 -p Nice=10 \
      -p WorkingDirectory=$KBDL $PY $KBDL/scripts/export_berdl_uniref_fasta.py \
      --release uniprot_2026_03__xml --level uniref90 --out $PARTS --workers 6 --min-interval 0.25 \
      || { say "STOP: could not restart the export"; exit 1; }
  fi
  sleep 300
done
say "export finished: $($PY -c "import json;m=json.load(open('$PARTS/export_manifest.json'));print(m['exported_rows'],'rows',m['exported_residues'],'residues')")"

mkdir -p "$CONF"
ls "$PARTS"/part-*.faa.gz | xargs -P 4 -I{} bash -c '
  b=$(basename {} .faa.gz)
  [ -s "'"$CONF"'/$b.faa.gz" ] && exit 0
  PYTHONPATH='"$KBDL"'/src /home/freiburger/Documents/py_venv/bin/python '"$KBDL"'/scripts/proteinset_conform.py \
    --in {} --out "'"$CONF"'/$b.faa.gz.tmp" --excluded "'"$CONF"'/$b.excluded.faa.gz" > "'"$CONF"'/$b.conform.json" \
  && mv "'"$CONF"'/$b.faa.gz.tmp" "'"$CONF"'/$b.faa.gz"'
n=$(ls "$CONF"/part-*.faa.gz 2>/dev/null | grep -vc excluded)
say "conformed $n parts; excluded records: $(cat "$CONF"/*.conform.json | $PY -c "import sys,json;print(sum(json.loads(l)['excluded'] for l in sys.stdin))")"
[ "$n" -eq "$(ls "$PARTS"/part-*.faa.gz | wc -l)" ] || { say "STOP: conformed part count mismatch"; exit 1; }

# poplar sits behind login.kbase.us (password + Duo). Every poplar call rides the ControlMaster that
# Andrew opens in tmux poplar-conn; an ssh without a master fails ~4 auths per call and got FM's IP
# locked out on 2026-12-02. So: never touch the network unless `ssh -O check poplar` (local socket
# test) passes; wait up to 4 days for the master.
master() { ssh -O check poplar 2>/dev/null; }
tries=0
until master && ssh poplar "mkdir -p $R/uniref90_parts" && rsync -a "$CONF"/part-*[0-9].faa.gz "$PARTS/export_manifest.json" "$CONF"/*.conform.json poplar:$R/uniref90_parts/; do
  tries=$((tries + 1))
  [ "$tries" -ge 384 ] && { say "STOP: no poplar ControlMaster for 4 days"; exit 1; }
  [ $((tries % 8)) -eq 1 ] && say "waiting for the poplar ControlMaster (tmux poplar-conn); try $tries, every 15 min"
  sleep 900
done
say "copied to poplar:$R/uniref90_parts"

while true; do
  master || { say "poplar ControlMaster gone; waiting"; sleep 900; continue; }
  read -r avail load < <(ssh poplar "free -g | awk '/^Mem:/{print \$7}'; cut -d' ' -f1 /proc/loadavg" | tr '\n' ' ')
  if [ "${avail:-0}" -ge "$MIN_AVAIL_GB" ] && awk -v l="$load" -v m="$MAX_LOAD" 'BEGIN{exit !(l<m)}'; then break; fi
  say "poplar busy (available ${avail} GB, load ${load}); waiting"
  sleep 900
done
master && ssh poplar "cd /scratch1/afreiburger/kbdl_readmap/KBDLJobRunningPrototype && tmux new-session -d -s uniref90_build \"cd \$PWD && PYTHONPATH=src nice /usr/bin/time -v /home/chenry/venvs/kbdl/bin/python agent-io/research/read-survey-acceptance/run_protein_survey.py build --store $R/store_uniref90 --kaiju-bin-dir /scratch1/afreiburger/tools/kaiju_build/kaiju-1.10.4/bin --threads 8 --proteins \$(ls $R/uniref90_parts/part-*.faa.gz | tr '\n' ' ') --taxdump $R/taxdump.tar.gz --name uniref90_2026_03 --workdir $R/work_uniref90_build --out $R/uniref90_build.json > $R/uniref90_build.log 2>&1\"" \
  && say "launched the UniRef90 build on poplar (tmux uniref90_build; log $R/uniref90_build.log)" \
  || { say "STOP: could not launch the build"; exit 1; }
