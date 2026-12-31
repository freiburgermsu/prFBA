#!/usr/bin/env bash
# PLAN.md arms G1-G4 (FM: G1, G3; FF: G2, G4, at the same time), then hashes on each host and compare.py.
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
W=/mnt/hot/magp_gunc_order_2026-12-30
WFF=magp_gunc_order_2026-12-30              # FF: ~/fm_mirror/home/$WFF = /home/freiburger/$WFF inside ff_bwrap.sh
IN=/mnt/hot/magp_rf/R2_B_H2O.rf_merged/pool/cluster_bins
STORED=/mnt/hot/magp_rf/R2_B_H2O.rf_merged/pool/qc/gunc
PY=/home/freiburger/Documents/py_venv/bin/python
mkdir -p "$W/h"
log() { echo "[gunc-order $(date '+%F %T %Z')] $*" | tee -a "$W/run.log"; }
ssh FF "mkdir -p ~/fm_mirror/home/$WFF/h" && scp -q "$HERE/gunc_sorted.py" "$HERE/run_arm.sh" "$HERE/hashes.py" "FF:fm_mirror/home/$WFF/"
log "inputs: FM $(cd "$IN" && ls *.fa | wc -l) files $(cd "$IN" && cat $(ls *.fa | sort) | sha256sum | cut -c1-16); FF $(ssh FF "cd ~/fm_mirror/hot/magp_rf/R2_B_H2O.rf_merged/pool/cluster_bins && cat \$(ls *.fa | sort) | sha256sum" | cut -c1-16)"
B="~/fm_mirror/ff_bwrap.sh bash /home/freiburger/$WFF/run_arm.sh"
ssh FF "$B G2_ff_stock stock $IN /home/freiburger/$WFF /home/freiburger/$WFF & $B G4_ff_sorted sorted $IN /home/freiburger/$WFF /home/freiburger/$WFF & wait" &
FFPID=$!
log "FM G1 + G3 start"
bash "$HERE/run_arm.sh" G1_fm_stock stock "$IN" "$W" "$HERE" & P1=$!
bash "$HERE/run_arm.sh" G3_fm_sorted sorted "$IN" "$W" "$HERE" & P3=$!
wait $P1 $P3; log "FM done: $(tail -qn1 "$W"/G1_fm_stock.arm.txt "$W"/G3_fm_sorted.arm.txt | tr '\n' ' ')"
wait $FFPID; log "FF done: $(ssh FF "tail -qn1 ~/fm_mirror/home/$WFF/G2_ff_stock.arm.txt ~/fm_mirror/home/$WFF/G4_ff_sorted.arm.txt" | tr '\n' ' ')"
"$PY" "$HERE/hashes.py" "$STORED" "$W/h/fm_stored.json"
"$PY" "$HERE/hashes.py" "$W/G1_fm_stock" "$W/h/G1_fm_stock.json"
"$PY" "$HERE/hashes.py" "$W/G3_fm_sorted" "$W/h/G3_fm_sorted.json"
ssh FF "~/fm_mirror/ff_bwrap.sh $PY /home/freiburger/$WFF/hashes.py /mnt/hot/magp_rf/R2_B_H2O.rf_merged/pool/qc/gunc /home/freiburger/$WFF/h/ff_stored.json; for a in G2_ff_stock G4_ff_sorted; do ~/fm_mirror/ff_bwrap.sh $PY /home/freiburger/$WFF/hashes.py /home/freiburger/$WFF/\$a /home/freiburger/$WFF/h/\$a.json; done"
scp -q "FF:fm_mirror/home/$WFF/h/*.json" "FF:fm_mirror/home/$WFF/*.arm.txt" "$W/h/"
"$PY" "$HERE/compare.py" "$W/h" | tee -a "$W/run.log"
cp "$W/h/result.json" "$HERE/result.json"
