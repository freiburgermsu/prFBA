#!/usr/bin/env bash
# PLAN.md arms I1 (FM) and I2 (FF), both from one frozen copy of the code under test; then check.py.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
PKG=/home/freiburger/Documents/prFBA/mag_pipeline
IN=$PKG/runs/salterns_rf/R2_restored_D_shore.rf_merged/recruit/qc/input
W=/mnt/hot/magp_checkm2_impl_2026-12-30
WFF=magp_checkm2_impl_2026-12-30          # FF: ~/fm_mirror/home/$WFF, seen as /home/freiburger/$WFF inside ff_bwrap.sh
PY=/home/freiburger/Documents/py_venv/bin/python
mkdir -p "$W/code/prFBA/mag_pipeline"
log() { echo "[impl $(date '+%F %T %Z')] $*" | tee -a "$W/run.log"; }
rsync -a --include='/*.py' --include='/tools/' --include='/tools/***' --exclude='*' "$PKG/" "$W/code/prFBA/mag_pipeline/"
cp "$HERE/run_arm.py" "$W/code/"
(cd "$W/code" && find . -type f -not -path '*__pycache__*' | sort | xargs sha256sum) > "$W/code.sha256"
log "code copy: $(wc -l < "$W/code.sha256") files, qc.py $(grep ' ./prFBA/mag_pipeline/qc.py$' "$W/code.sha256" | cut -c1-16)"
log "input: $(cd "$IN" && ls *.fa | wc -l) MAGs, $(cd "$IN" && cat *.fa | sha256sum | cut -c1-16)"
# I2 on FF (started first, runs while I1 runs on FM)
ssh FF "mkdir -p ~/fm_mirror/home/$WFF/input"
rsync -a "$W/code" "FF:fm_mirror/home/$WFF/"
rsync -a "$IN/" "FF:fm_mirror/home/$WFF/input/"
log "FF copy: input $(ssh FF "cd ~/fm_mirror/home/$WFF/input && cat *.fa | sha256sum" | cut -c1-16), code $(ssh FF "cd ~/fm_mirror/home/$WFF/code && find . -type f -not -path '*__pycache__*' | sort | xargs sha256sum" | cmp -s - "$W/code.sha256" && echo same || echo DIFFERENT)"
ssh FF "cd ~/fm_mirror/home/$WFF && nice -n 10 ~/fm_mirror/ff_bwrap.sh $PY -I /home/freiburger/$WFF/code/run_arm.py /home/freiburger/$WFF/code/prFBA /home/freiburger/$WFF/input /home/freiburger/$WFF/I2_ff > I2_ff.stdout 2>&1; echo rc=\$? >> I2_ff.stdout" &
FFPID=$!
log "I1 FM start"
set +e
nice -n 10 "$PY" -I "$W/code/run_arm.py" "$W/code/prFBA" "$IN" "$W/I1_fm" > "$W/I1_fm.stdout" 2>&1; echo "rc=$?" >> "$W/I1_fm.stdout"
log "I1 FM end: $(tail -1 "$W/I1_fm.stdout")"
wait $FFPID
set -e
mkdir -p "$W/I2_ff/out"
rsync -a "FF:fm_mirror/home/$WFF/I2_ff.stdout" "$W/"
rsync -a "FF:fm_mirror/home/$WFF/I2_ff/checkm2_recipe.json" "FF:fm_mirror/home/$WFF/I2_ff/checkm2.log" "$W/I2_ff/"
rsync -a "FF:fm_mirror/home/$WFF/I2_ff/out/quality_report.tsv" "$W/I2_ff/out/"
ssh FF "sha256sum ~/fm_mirror/home/$WFF/I2_ff/out/diamond_output/DIAMOND_RESULTS.tsv" | cut -d' ' -f1 > "$W/I2_ff/diamond_sha256.txt"
sha256sum "$W/I1_fm/out/diamond_output/DIAMOND_RESULTS.tsv" | cut -d' ' -f1 > "$W/I1_fm/diamond_sha256.txt"
log "I2 FF end: $(tail -1 "$W/I2_ff.stdout")"
"$PY" "$HERE/check.py" "$W" "$HERE/result.json" | tee -a "$W/run.log"
