#!/usr/bin/env bash
# PLAN.md FF-P: qc.run_checkm2 (frozen snapshot, via run_one.py) on R2_B_H2O's 594 pool bins on FM and on FF (FF on a
# copied input, as FF's queue jobs run). PASS = byte-equal reports and byte-equal DIAMOND output; writes W/ffp/PASS or FAIL.
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
W=/mnt/hot/magp_checkm2_rescore_2026-12-30; WFF=magp_checkm2_rescore_2026-12-30
CODE=$HERE/../../runs/code_snapshots/rescore_2026-12-30/prFBA; CODE=$(cd "$CODE" && pwd)
IN=/mnt/hot/magp_rf/R2_B_H2O.rf_merged/pool/cluster_bins
PY=/home/freiburger/Documents/py_venv/bin/python
mkdir -p "$W/ffp"; log() { echo "[ffp $(date '+%F %T %Z')] $*" | tee -a "$W/ffp/ffp.log"; }
# rsync makes only the last folder of a destination: create code/prFBA/mag_pipeline first (attempt 1, 12-30 8:07 PM,
# failed on FF with "No module named mag_pipeline" because code/prFBA did not exist; no CheckM2 ran on FF).
ssh FF "mkdir -p ~/fm_mirror/home/$WFF/ffp/input ~/fm_mirror/home/$WFF/code/prFBA/mag_pipeline"
rsync -a --delete --include='/*.py' --include='/tools/' --include='/tools/***' --exclude='*' "$CODE/mag_pipeline/" "FF:fm_mirror/home/$WFF/code/prFBA/mag_pipeline/"
rsync -a "$HERE/run_one.py" "FF:fm_mirror/home/$WFF/code_run_one.py"
rsync -a "$IN/" "FF:fm_mirror/home/$WFF/ffp/input/"
log "input FM $(cd "$IN" && cat $(ls | sort) | sha256sum | cut -c1-16) FF $(ssh FF "cd ~/fm_mirror/home/$WFF/ffp/input && cat \$(ls | sort) | sha256sum" | cut -c1-16)"
ssh FF "nice -n 10 ~/fm_mirror/ff_bwrap.sh $PY -I /home/freiburger/$WFF/code_run_one.py /home/freiburger/$WFF/code/prFBA /home/freiburger/$WFF/ffp/input /home/freiburger/$WFF/ffp/out > ~/fm_mirror/home/$WFF/ffp/run.log 2>&1; echo rc=\$? >> ~/fm_mirror/home/$WFF/ffp/run.log" &
FFPID=$!
# The FM half is reused when it already finished with rc=0 (same frozen code and input); else it runs here.
if [ -f "$W/ffp/fm/job.json" ] && [ "$(tail -n1 "$W/ffp/fm_run.log" 2>/dev/null)" = "rc=0" ]; then
  log "FM half reused (finished rc=0 at $(stat -c %y "$W/ffp/fm/job.json" | cut -c1-19))"
else
  nice -n 10 "$PY" -I "$HERE/run_one.py" "$CODE" "$IN" "$W/ffp/fm" > "$W/ffp/fm_run.log" 2>&1; echo "rc=$?" >> "$W/ffp/fm_run.log"
fi
wait $FFPID
mkdir -p "$W/ffp/ff"; rsync -a "FF:fm_mirror/home/$WFF/ffp/out/job.json" "FF:fm_mirror/home/$WFF/ffp/out/checkm2_recipe.json" "FF:fm_mirror/home/$WFF/ffp/run.log" "$W/ffp/ff/"
log "FM $(tail -n1 "$W/ffp/fm_run.log"); FF $(tail -n1 "$W/ffp/ff/run.log")"
"$PY" - "$W/ffp" <<'PYEOF' | tee -a "$W/ffp/ffp.log"
import json, os, sys
d = sys.argv[1]
fm, ff = (json.load(open(os.path.join(d, p))) for p in ("fm/job.json", "ff/job.json"))
rep = fm["report_sha256"] == ff["report_sha256"]
dia = fm["diamond_sha256"] == ff["diamond_sha256"] and bool(fm["diamond_sha256"])
prot = fm["protein_sha256"] == ff["protein_sha256"]
l3 = [json.load(open(os.path.join(d, p)))["machine"]["l3_bytes"] for p in ("fm/checkm2_recipe.json", "ff/checkm2_recipe.json")]
ok = rep and dia
print(f"report equal {rep}; DIAMOND equal {dia} ({len(fm['diamond_sha256'])} files); proteins equal {prot}; L3 FM {l3[0]} FF {l3[1]} -> {'PASS' if ok else 'FAIL'}")
open(os.path.join(d, "PASS" if ok else "FAIL"), "w").write(json.dumps({"report": rep, "diamond": dia, "proteins": prot, "l3": l3}) + "\n")
PYEOF
