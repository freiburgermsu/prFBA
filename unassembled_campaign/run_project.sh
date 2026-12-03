#!/bin/bash
# run_project.sh PROJECT SAMPLES_TSV TIER2_DB [TIER3_DB_DIR]
# Per sample (resumable): pass 0 (pairs with no mate on the sample's own assembly) -> cascade
#   tier "own"     : the sample's own MAGs   (DB built on demand with --include from TIER2_DB's genome set)
#   tier "dataset" : every MAG of the project (TIER2_DB)
#   tier "external": TIER3_DB_DIR/<sample> if it exists (external genomes chosen for that sample)
# SAMPLES_TSV columns (header): sample  r1  r2  assembly  own_mags (comma list or @file)
# Output: /mnt/hot/unassembled_nt_lca/PROJECT/<sample>/ ; knobs: Illumina (--preset sr, min-block 50, cov-min 0.8).
set -euo pipefail
PROJECT=$1; SAMPLES=$2; T2=$3; T3=${4:-}
PY=/home/freiburger/Documents/py_venv/bin/python
L=/home/freiburger/Documents/prFBA/mag_read_lca.py
OUT=/mnt/hot/unassembled_nt_lca/$PROJECT
TH=${THREADS:-16}
KN="--min-block 50 --cov-min 0.8"
mkdir -p "$OUT"
ev() { echo "[$(date '+%F %T %Z')] $*" | tee -a "$OUT/events.log"; }
tail -n +2 "$SAMPLES" | while IFS=$'\t' read -r S R1 R2 ASM OWN; do
  D=$OUT/$S; mkdir -p "$D"
  [ -s "$D/$S.manifest.json" ] && { ev "skip $S (done)"; continue; }
  free=$(df -BG --output=avail /mnt/hot | tail -1 | tr -dc 0-9); [ "$free" -lt 200 ] && { ev "STOP: /mnt/hot below 200 GB"; exit 3; }
  ev "start $S"
  [ -s "$D/$S.unassembled.json" ] || $PY $L unassembled --assembly "$ASM" --min-contig 1000 --reads "$R1" --reads2 "$R2" --out "$D/$S" --threads "$TH" 2>> "$D/run.log"
  rm -f "$D/$S.asm_ge1000.fa"
  # tier 1 DB: the sample's own MAGs, same taxonomy as the dataset DB
  if [ ! -s "$D/db_own/genomes.tsv" ]; then
    $PY - "$T2" "$D/db_own" "$OWN" <<'PYEOF' 2>> "$D/run.log"
import json, subprocess, sys
t2, out, own = sys.argv[1:4]
info = json.load(open(f"{t2}/build_info.json"))
a = info["argv"]
cmd = [sys.executable, "/home/freiburger/Documents/prFBA/mag_read_lca.py", "build"] + a + ["--include", own, "--out", out,
       "--preset", "sr", "--threads", "8"]
subprocess.run(cmd, check=True)
PYEOF
  fi
  TIERS="--tier own=$D/db_own --tier dataset=$T2"
  [ -n "$T3" ] && [ -s "$T3/$S/genomes.tsv" ] && TIERS="$TIERS --tier external=$T3/$S"
  $PY $L cascade $TIERS --reads "$D/$S.unassembled_1.fq.gz" --reads2 "$D/$S.unassembled_2.fq.gz" \
      --out "$D/$S" --preset sr --threads "$TH" --resume $KN 2>> "$D/run.log"
  ev "done $S $($PY -c "import json;m=json.load(open('$D/$S.manifest.json'));print(m['final'])" 2>/dev/null || true)"
done
ev "project $PROJECT finished"
