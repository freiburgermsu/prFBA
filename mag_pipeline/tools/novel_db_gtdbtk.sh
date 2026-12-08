#!/usr/bin/env bash
# GTDB-Tk 2.8.0 / GTDB R232 classify_wf over the novel-database members (runs/novel_mag_db), so that
# novel_db._gtdbtk_taxonomy() finds <out>/gtdbtk/gtdbtk.{bac120,ar53}.summary.tsv keyed by genome_id nmag_<sha[:16]>.
# Same environment and core settings as the salterns re-assembly run (salterns/reassembly_2026/local/
# run_gtdbtk_reassembly.sh: ~/gtdbtk_kbase/env.sh, --min_perc_aa 10), plus --scratch_dir: pplacer keeps its
# working data in a memory-mapped file on disk instead of RAM (that run peaked at ~131 GB in RAM), so the run fits
# beside other FM jobs under a lower memory cap.
# Launch inside a memory-capped systemd user unit (MemoryMax, MemorySwapMax=0).
# Usage: novel_db_gtdbtk.sh BATCHFILE OUTDIR SCRATCHDIR
set -euo pipefail
source "$HOME/gtdbtk_kbase/env.sh"
CPUS="${CPUS:-16}"
PPLACER_CPUS="${PPLACER_CPUS:-4}"
batch="$1"
OUT="$2"
SCRATCH="$3"
mkdir -p "$TMPDIR" "$(dirname "$OUT")" "$SCRATCH"
want=$(wc -l < "$batch")
[ "$(cut -f2 "$batch" | sort | uniq -d | wc -l)" -eq 0 ] || { echo "duplicate genome names"; exit 1; }
while IFS=$'\t' read -r f n; do [ -s "$f" ] || { echo "missing $f"; exit 1; }; done < "$batch"
echo "[$(date '+%F %T %Z')] classify_wf on $want genomes (cpus=$CPUS, pplacer_cpus=$PPLACER_CPUS, scratch=$SCRATCH) in $(cat /proc/self/cgroup)"
gtdbtk --version 2>&1 | head -3
free -g | head -2
rc=0
gtdbtk classify_wf --batchfile "$batch" --out_dir "$OUT" --cpus "$CPUS" \
    --pplacer_cpus "$PPLACER_CPUS" --min_perc_aa 10 --tmpdir "$TMPDIR" --scratch_dir "$SCRATCH" || rc=$?
echo "[$(date '+%F %T %Z')] classify_wf exit=$rc"
echo "$rc" > "$OUT.exit_code"
exit "$rc"
