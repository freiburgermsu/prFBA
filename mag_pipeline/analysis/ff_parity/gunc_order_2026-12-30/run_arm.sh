#!/usr/bin/env bash
# run_arm.sh ARM MODE(stock|sorted) INPUT_DIR OUT_ROOT WRAPPER_DIR: the pool's GUNC command (8 threads, nice 10) into OUT_ROOT/ARM
set -uo pipefail
ARM=$1; MODE=$2; IN=$3; ROOT=$4; WD=$5
E=/home/freiburger/Documents/salterns_rollout_local/envs/bt_gunc
DB=/home/freiburger/Documents/salterns_rollout_local/refdata/gunc/gunc_db_progenomes2.1.dmnd
O=$ROOT/$ARM; mkdir -p "$O/tmp"
if [ "$MODE" = sorted ]; then CMD=("$E/bin/python" "$WD/gunc_sorted.py"); else CMD=(gunc); fi
echo "arm=$ARM mode=$MODE input=$IN start=$(date '+%F %T %Z')" > "$ROOT/$ARM.arm.txt"
PATH="$E/bin:$PATH" nice -n 10 "${CMD[@]}" run --input_dir "$IN" --file_suffix .fa --db_file "$DB" --threads 8 --out_dir "$O" \
  --temp_dir "$O/tmp" --contig_taxonomy_output --detailed_output > "$ROOT/$ARM.stdout" 2>&1
rc=$?; rm -rf "$O/tmp"
echo "end=$(date '+%F %T %Z') rc=$rc" >> "$ROOT/$ARM.arm.txt"
