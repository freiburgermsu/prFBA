#!/usr/bin/env bash
# One arm of the CheckM2 parity test: run_arm.sh ARM MODE INPUT OUTROOT [VAR=value ...]
# MODE sorted (checkm2_sorted.py) or stock (the env's checkm2 launcher). Same command and environment as the pipeline's
# qc.run_checkm2 (8 threads, --allmodels, OMP_NUM_THREADS=${CM2_THREADS:-8}, CUDA_VISIBLE_DEVICES=-1, tmp inside the output folder).
set -euo pipefail
ARM=$1 MODE=$2 IN=$3 ROOT=$4; shift 4
E=/home/freiburger/Documents/salterns_rollout_local/envs/checkm2
DB=/home/freiburger/Documents/salterns_rollout_local/refdata/checkm2/CheckM2_database/uniref100.KO.1.dmnd
HERE=$(cd "$(dirname "$0")" && pwd)
O=$ROOT/$ARM; [ -e "$O" ] && { echo "exists: $O" >&2; exit 2; }
mkdir -p "$O/tmp"
case $MODE in sorted) CMD=("$E/bin/python" "${CHECKM2_SORTED:-$HERE/checkm2_sorted.py}");; stock) CMD=("$E/bin/checkm2");; *) exit 2;; esac
echo "arm=$ARM mode=$MODE input=$IN start=$(date '+%F %T %Z') env=$*" > "$O/arm.txt"
env "$@" TMPDIR="$O/tmp" OMP_NUM_THREADS=${CM2_THREADS:-8} CUDA_VISIBLE_DEVICES=-1 PATH="$E/bin:$PATH" \
  nice -n 10 "${CMD[@]}" predict --input "$IN" -x fa --output-directory "$O/out" --threads ${CM2_THREADS:-8} \
  --database_path "$DB" --tmpdir "$O/tmp" --allmodels --force > "$O/checkm2.log" 2>&1
echo "end=$(date '+%F %T %Z') rc=$?" >> "$O/arm.txt"
rm -rf "$O/tmp"
