#!/usr/bin/env bash
# Step 7 (fragment genomes) and step 8 up to top hits for one salterns combined_031 run, from a code snapshot.
# Andrew, 2026-12-10 ~12:15 AM CST: sizing run on one sample first, then the other 38 in lanes sized from it;
# step 8 at -N 1000 stops after top hits (k-means retired; the greedy cover builds the genomes).
#
# Usage:  s78_one.sh <sample> <snapshot tag> [step-8 threads]     (run as a systemd-run --user unit)
# Step 7 goes through the driver and never past 'fragments' (its cluster stage would run k-means).
# Step 8 runs cluster.py directly with --stop-after tophits, the reads given explicitly (FM's copy of the
# poplar-route reads when the job's paths are not on FM, byte-size equal to what step 6 classified), and its
# --split-prefix temp on /mnt/hot. Each command runs under /usr/bin/time -v (peak RSS, CPU) into the run's logs/.
set -euo pipefail
S=${1:?sample}; TAG=${2:?snapshot tag}; T8=${3:-16}
PKG=/home/freiburger/Documents/prFBA/mag_pipeline
R=$PKG/runs/salterns_all/$S.combined_031
SNAP=$PKG/runs/code_snapshots/$TAG/prFBA
PY=/home/freiburger/Documents/py_venv/bin/python
TMP=/mnt/hot/magp_s78/$S
[ -d "$R" ] && [ -d "$SNAP/mag_pipeline" ] || { echo "missing $R or $SNAP" >&2; exit 2; }
mkdir -p "$TMP" "$R/logs"
cd "$SNAP"
stamp() { TZ=America/Chicago date '+%Y-%m-%d %H:%M:%S %Z'; }

# Step 7's own memory guards (E1 ~29 GB, E2 skani ~38 GB, each + the 20 GB FM keeps free) refuse rather than
# wait. On such a refusal (and only then) wait 10 min and rerun the driver: fragments resumes from its stage
# markers (a finished E1 is not redone). Up to WAIT_H hours in all; any other failure stops the script.
NEED_GB=${NEED_GB:-67}; WAIT_H=${WAIT_H:-12}
# A run whose step 7 is already done (pipeline.json) is redone only with the marker /mnt/hot/magp_s78/<S>.redo7
# (SF2_A_H2O, 2026-12-11: E1 at -p 0.2 and genomes with gene DNA; its e1/ and synth/ were cleared with
# fragments.redo(run, 'e1') beforehand, so --redo fragments resumes from its keyed intermediates; its 12-10 e2/ was
# keyed to the older snapshot's skani DB path and stopped the first attempt with StaleStage at 2:42 PM CST, so it
# was cleared the same way, fragments.redo(run, 'e2'), at 2:46 PM CST).
REDO7=(); [ -f "/mnt/hot/magp_s78/$S.redo7" ] && REDO7=(--redo fragments)
t0=$(date +%s)
echo "[$(stamp)] step 7 (driver, until fragments${REDO7:+, ${REDO7[*]}})"
until /usr/bin/time -v "$PY" -m mag_pipeline pipeline run --run-dir "$R" --rule combined --threads 8 \
    --until fragments --no-reads "${REDO7[@]}"; do
  if tail -40 "$R/logs/fragments.log" | grep -q "GB available; needs"; then
    [ $(( $(date +%s) - t0 )) -ge $(( WAIT_H * 3600 )) ] && { echo "[$(stamp)] step 7: gave up waiting for memory" >&2; exit 4; }
    echo "[$(stamp)] step 7 refused by its memory guard ($(tail -40 "$R/logs/fragments.log" | grep -o "[A-Z0-9]* [a-z]*: only [0-9]* GB available; needs ~[0-9.]* GB" | tail -1)); retry in 10 min"
    sleep 600
  else
    echo "[$(stamp)] step 7 failed (not a memory refusal)" >&2; exit 3
  fi
done
[ -f "$R/fragments/summary.json" ] && [ -f "$R/fragments/routing.tsv" ] || { echo "step 7 left no summary/routing" >&2; exit 3; }

# Gene DNA: a source whose fetch failed (a BV-BRC timeout: R2_C_D2, 2026-12-11) leaves its genomes without DNA. Fetch
# those sources again, up to 3 rounds 5 min apart, and resume step 7 after a round that got one: fragments rebuilds
# exactly the entries whose missing sources are now in the store (_entry_problem). What stays missing is left for
# verify_run.py to report.
missing_dna() {
  "$PY" - "$R" <<'PYEOF'
import json, sys
man = json.load(open(f"{sys.argv[1]}/fragments/synth/manifest.json"))
print(" ".join(sorted({str(g) for m, e in man.items() if m != "_meta" and isinstance(e, dict)
                       for g in ((e.get("gene_dna") or {}).get("missing_sources") or [])})))
PYEOF
}
for k in 1 2 3; do
  miss=$(missing_dna)
  [ -z "$miss" ] && break
  echo "[$(stamp)] gene DNA missing for source(s) $miss: fetch again (round $k)"
  # shellcheck disable=SC2086
  got=$("$PY" -c 'import os, sys
from mag_pipeline import common as C, gene_seqs as G
G.ensure(C.GENE_SEQS_STORE, sys.argv[1:])
print(sum(os.path.exists(G.store_path(C.GENE_SEQS_STORE, g)) for g in sys.argv[1:]))' $miss)
  if [ "$got" -gt 0 ]; then
    echo "[$(stamp)] $got now in the store: resume step 7"
    /usr/bin/time -v "$PY" -m mag_pipeline pipeline run --run-dir "$R" --rule combined --threads 8 \
        --until fragments --no-reads --redo fragments || { echo "[$(stamp)] step 7 resume failed" >&2; exit 3; }
  else
    sleep 300
  fi
done

read -r R1 R2 < <("$PY" - "$S" "$R" <<'PYEOF'
import json, os, sys
S, R = sys.argv[1], sys.argv[2]
job = json.load(open(f"{R}/recruit/reads/job/job.json"))
mp = [m for m in (f"/mnt/hot/magp_reads_gpu_fm/work/{S}/out/reads_all.manifest.json",
                  f"/mnt/hot/magp_reads_gpu_poplar/work/{S}/reads_all.manifest.json") if os.path.exists(m)]
if not mp:
    sys.exit(f"{S}: no classify manifest to check the reads against")
man = json.load(open(mp[0]))
out = []
for i in (1, 2):
    p = job[f"reads{i}"]
    if not os.path.exists(p):
        p = f"/mnt/hot/salterns_reads_poplar/{S}/map_{i}.fq.gz"
    if os.path.getsize(p) != man[f"reads{i}_stamp"]["size"]:
        sys.exit(f"{p}: {os.path.getsize(p)} bytes; step 6 classified {man[f'reads{i}_stamp']['size']}")
    out.append(p)
print(*out)
PYEOF
)
# cluster.py's guard models the read map at ~39 GB (index part 29.2 + batch 10); the -N 1000 pilot (2 M pairs,
# -K 500M batches, so not larger for a bigger pool) peaked at 46.9 GB. Wait for that measured peak + the 20 GB FM keeps
# free (40 before Andrew's 2026-12-10 "Lower to 20 GB"; NEED_GB overrides), up to WAIT_H hours, before starting step 8.
t0=$(date +%s)
while :; do
  avail=$(awk '/MemAvailable/ {printf "%d", $2/1048576}' /proc/meminfo)
  [ "$avail" -ge "$NEED_GB" ] && break
  [ $(( $(date +%s) - t0 )) -ge $(( WAIT_H * 3600 )) ] && { echo "[$(stamp)] gave up waiting: ${avail} GB < ${NEED_GB} GB" >&2; exit 4; }
  echo "[$(stamp)] waiting for memory: ${avail} GB available, need ${NEED_GB} GB"; sleep 300
done
# Step 8's map stage holds both maps: the read map's memory guard runs only after the contig map (~30 min), and
# memory can fall meanwhile (SF2_A_H2O, 2026-12-11 4:05 PM CST: 57 GB available, guard wants 39.2 + 20). On such a
# refusal (only then) wait until NEED_GB are available again and rerun; cluster.py resumes its finished stages (pool),
# the map stage is redone whole. Up to WAIT_H hours in all; any other failure stops the script.
L8="$R/logs/cluster_tophits.log"; t8=$(date +%s)
while :; do
  echo "[$(stamp)] step 8 to top hits: reads $R1 $R2, $T8 threads, temp $TMP/mm2split (${avail} GB available)"
  off=$(stat -c %s "$L8" 2>/dev/null || echo 0)
  if /usr/bin/time -v "$PY" -m mag_pipeline cluster --run-dir "$R" --threads "$T8" --split-index 4G \
      --tmp-dir "$TMP/mm2split" --reads1 "$R1" --reads2 "$R2" --stop-after tophits >> "$L8" 2>&1; then
    break
  fi
  why=$(tail -c +$((off + 1)) "$L8" | grep -o "map [a-z]*: only [0-9]* GB available; needs ~[0-9.]* GB" | tail -1 || true)
  [ -n "$why" ] || { echo "[$(stamp)] step 8 failed (not a memory refusal)" >&2; exit 1; }
  echo "[$(stamp)] step 8 refused by its memory guard ($why); wait for ${NEED_GB} GB, then rerun"
  while :; do
    avail=$(awk '/MemAvailable/ {printf "%d", $2/1048576}' /proc/meminfo)
    [ "$avail" -ge "$NEED_GB" ] && break
    [ $(( $(date +%s) - t8 )) -ge $(( WAIT_H * 3600 )) ] && { echo "[$(stamp)] step 8: gave up waiting for memory" >&2; exit 4; }
    sleep 300
  done
done
echo "[$(stamp)] done: $(du -sh "$R/fragments/" | cut -f1) fragments/, $(du -sh "$R/clusters/work/" | cut -f1) clusters/work"
# Record-only checks of every lane run (gate_lane.sh also checks its first run, and there a failure stops the lane):
# placement, gene DNA, flags, top hits, memory -> /mnt/hot/magp_s78/<S>.verify.json; a failure is logged, the lane goes on.
if "$PY" "$PKG/analysis/step78_launch/verify_run.py" "$S" --snapshot "$TAG" --need-gb "$NEED_GB" \
    > "/mnt/hot/magp_s78/$S.verify.out" 2>&1; then
  echo "[$(stamp)] verify: ok"
else
  echo "[$(stamp)] verify: FAILED (/mnt/hot/magp_s78/$S.verify.json)"
fi
