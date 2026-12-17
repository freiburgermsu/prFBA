#!/usr/bin/env bash
# Landing 2, switch-over B step 3: redo the greedy stage, cluster-pool and the clearinghouse on salterns runs, one run
# at a time, from a code snapshot that holds landing 2 (greedy_lane.sh is left as it is: running units read it).
#
#   greedy_lane_redo.sh <snapshot tag> <list file> <build|format> <shadow|saved> [threads]
#
# Admission, decided once at the start for the whole list (each held sample is printed and logged with its reason,
# and skipped; the list is not read again):
#   - the run dir RUNS/S.combined_031 and the hits source SRC exist (saved: with its DONE file);
#     SRC shadow = SHADOW/S/shadow/clearinghouse/contigs (taxfold's chain shadows), saved = SAVED/S;
#   - build mode only (the amendment-11 redo gate, Andrew 2026-12-16; parity_exact true, no parity_failures):
#     taxfold's parity row PARITY/old_vs_new_parity_S.tsv exists,
#     holds one row for S, its parity_exact is true and its parity_failures is empty ("" or "[]"). R2_restored_H2O and
#     SF2_A_H2O need no parity row while OVN/S exists (taxfold's preserved tol-None copies). Format mode rebuilds
#     nothing, so it reads no parity row (greedy itself refuses --redo format behind a stale build).
# For each admitted sample, from SNAP = PKG/runs/code_snapshots/<tag>/prFBA:
#   1. pipeline run --run-dir R --adopt --redo greedy --until clearinghouse --args 'greedy=--redo <mode>'
#      --args 'clearinghouse=--hits-from SRC' --threads T --dry-run (writes nothing). The sample is refused (skipped)
#      unless the plan lists the ten stages, every one before greedy as 'skip (done)' or 'skip (adopted)', greedy,
#      cluster-pool and clearinghouse as 'run', greedy's argv ending '--redo <mode>' and the clearinghouse's ending
#      '--hits-from SRC'. A plan that would rerun an earlier stage is never started.
#   2. the same without --dry-run under /usr/bin/time -v (OUTD/S.redo_<mode>.time; output in .out). A greedy exit 6
#      at --redo build (targets/map/hits recorded by older stage code) is the driver's; rerun that sample by hand with
#      'greedy=--redo targets'.
#   3. after rc=0: SNAP's analysis/greedy_stage/landing2_gate.py --run-dir R --out OUTD/S.gate.json, with
#      --control-profile SHADOW/S/shadow/clearinghouse/reads/profile_gtdb_r232.tsv when the hits source is shadow and
#      that file exists (plan G2: the GTDB-only profile equals the chain's without Sample_file when no pair is
#      credited). A gate that fails (3) or finds an input missing (2) stops the lane (exit 5): the next runs would use
#      the same code.
# Before each run it waits until /mnt/hot has NEED_HOT_GB (40) free, the run dirs' disk ROOT_MIN_GB (10) and
# MemAvailable is at least MEM_FLOOR_GB (20, FM's floor; each stage then waits for its own EXPECT_GB), and while no
# process matches BUSY (taxfold's parity comparison, compare_old_new, run by its parity_watch2.sh: that watcher
# defers its comparisons only while a greedy_lane.sh runs and does not see this launcher); exit 7 after WAIT_H (48)
# hours. A file OUTD/STOP stops the lane before its next run.
# Status lines go to OUTD/lane.status, its own file (OUTD defaults to /mnt/hot/magp_greedyB/redo_L2, not
# magp_greedyB/, whose lane.status ch_poplar_lane.sh reads for '] S: rc=0'): "[t] S: start (...)", "[t] S: rc=N (...)",
# and "[t] lane: ..." for everything else (held, refused, gate results).
# The snapshot must hold landing2_gate.py, a real copy (not a symlink) of each pre-merge prFBA file listed in PINS
# (PKG/runs/code_snapshots/premerge_prfba_pins_2026-12-16/SHA256SUMS: the four files the vote port changes) with
# the listed sha256, and reference_maps/clearinghouse_self_derived.tsv.gz and clearinghouse_r232_twins.tsv.gz;
# the tables' sha256s go into lane.status at the start.
# DRY_RUN=1: admission and step 1 only (no waits, no run, no gate); it writes only OUTD (lane.status, S.plan).
# PYTHONDONTWRITEBYTECODE=1 is exported, so no python call writes __pycache__ into the checksummed snapshot.
# Environment overrides (tests): GREEDY_REDO_PKG, _SNAP, _PINS, _RUNS, _OUTD, _PY, _PARITY, _OVN, _SHADOW, _SAVED, _HOT,
# _MEMINFO, _BUSY (a pgrep -f pattern; empty: never busy); POLL_S (60) between room checks.
# Exit: 0 done (or STOP), 2 bad arguments or a missing snapshot/list, 5 a gate failed, 7 no room after WAIT_H.
set -uo pipefail
export PYTHONDONTWRITEBYTECODE=1
TAG=${1:?snapshot tag}; LIST=${2:?list file}; MODE=${3:?build or format}; SRCKIND=${4:?shadow or saved}; T=${5:-8}
PKG=${GREEDY_REDO_PKG:-/home/freiburger/Documents/prFBA/mag_pipeline}
SNAP=${GREEDY_REDO_SNAP:-$PKG/runs/code_snapshots/$TAG/prFBA}
PINS=${GREEDY_REDO_PINS:-$PKG/runs/code_snapshots/premerge_prfba_pins_2026-12-16/SHA256SUMS}
RUNS=${GREEDY_REDO_RUNS:-$PKG/runs/salterns_all}
OUTD=${GREEDY_REDO_OUTD:-/mnt/hot/magp_greedyB/redo_L2}
PY=${GREEDY_REDO_PY:-/home/freiburger/Documents/py_venv/bin/python}
PARITY=${GREEDY_REDO_PARITY:-/home/freiburger/Documents/prFBA-taxfold/mag_pipeline/analysis/cpg_pool/old_vs_new/parity}
OVN=${GREEDY_REDO_OVN:-/mnt/hot/prfba_taxfold_runs/_ovn_tolnone}
SHADOW=${GREEDY_REDO_SHADOW:-/mnt/hot/prfba_taxfold_runs/_cpg_pool}
SAVED=${GREEDY_REDO_SAVED:-/mnt/hot/magp_greedyB/hits_saved}
HOT=${GREEDY_REDO_HOT:-/mnt/hot}
MEMINFO=${GREEDY_REDO_MEMINFO:-/proc/meminfo}
BUSY=${GREEDY_REDO_BUSY-mag_pipeline.analysis.cpg_pool.old_vs_new.compare_old_new}
NEED=${NEED_HOT_GB:-40}; ROOT_MIN=${ROOT_MIN_GB:-10}; FLOOR=${MEM_FLOOR_GB:-20}; WAIT_H=${WAIT_H:-48}
POLL=${POLL_S:-60}; DRY=${DRY_RUN:-0}
EXEMPT="R2_restored_H2O SF2_A_H2O"
GATE=mag_pipeline/analysis/greedy_stage/landing2_gate.py
TABLES="clearinghouse_self_derived.tsv.gz clearinghouse_r232_twins.tsv.gz"

die() { echo "greedy_lane_redo: $*" >&2; exit 2; }
case $MODE in build|format) ;; *) die "mode must be build or format, not '$MODE'";; esac
case $SRCKIND in shadow|saved) ;; *) die "hits source must be shadow or saved, not '$SRCKIND'";; esac
for v in T NEED ROOT_MIN FLOOR WAIT_H POLL; do
  [[ ${!v} =~ ^[0-9]+$ ]] || die "$v must be a whole number, not '${!v}'"
done
[ "$T" -ge 1 ] || die "threads must be at least 1"
case $DRY in 0|1) ;; *) die "DRY_RUN must be 0 or 1, not '$DRY'";; esac
[ -d "$SNAP/mag_pipeline" ] || die "no snapshot $SNAP"
[ -f "$SNAP/$GATE" ] || die "snapshot $SNAP has no $GATE (taken before landing 2?)"
[ -r "$PINS" ] || die "no pin list $PINS"
npin=0
while read -r sum f; do
  [ -n "$sum" ] || continue
  [ -n "$f" ] || die "pin list $PINS: line without a file name"
  [ -L "$SNAP/$f" ] && die "snapshot pin $f is a symlink: copy the pinned file into the snapshot"
  [ -f "$SNAP/$f" ] || die "snapshot $SNAP has no pinned $f"
  got=$(sha256sum < "$SNAP/$f" | cut -d' ' -f1)
  [ "$got" = "$sum" ] || die "snapshot pin $f has sha256 $got, not $sum ($PINS)"
  npin=$((npin + 1))
done < "$PINS"
[ "$npin" -ge 1 ] || die "pin list $PINS lists no file"
for t in $TABLES; do [ -f "$SNAP/reference_maps/$t" ] || die "snapshot $SNAP has no reference_maps/$t"; done
[ -r "$LIST" ] || die "no list $LIST"
mkdir -p "$OUTD" || die "cannot make $OUTD"
ST=$OUTD/lane.status
log() { echo "[$(TZ=America/Chicago date '+%F %T %Z')] $*" >> "$ST"; }
avail() { local a; a=$(df -BG --output=avail "$1" 2>/dev/null | tail -1 | tr -dc '0-9'); echo "${a:-0}"; }  # df failing: 0
mem_gb() { awk '/^MemAvailable:/ {printf "%d", $2 / 1048576; f = 1} END {if (!f) print 0}' "$MEMINFO" 2>/dev/null || echo 0; }
src_of() { if [ "$SRCKIND" = shadow ]; then echo "$SHADOW/$1/shadow/clearinghouse/contigs"; else echo "$SAVED/$1"; fi; }

# taxfold's parity row for $2 in file $1: exit 0 when it admits the sample, else 1 with the reason on stdout
PARITY_PY='
import csv, os, sys
path, s = sys.argv[1], sys.argv[2]
if not os.path.isfile(path):
    print("no parity row (" + os.path.basename(path) + ")")
    sys.exit(1)
with open(path, newline="") as fh:
    rows = [r for r in csv.DictReader(fh, delimiter="\t") if r.get("sample") == s]
if len(rows) != 1:
    print("%d parity rows for %s in %s" % (len(rows), s, os.path.basename(path)))
    sys.exit(1)
r = rows[0]
if r.get("parity_exact") is None or r.get("parity_failures") is None:
    print("parity row without parity_exact or parity_failures (status %r)" % r.get("status"))
    sys.exit(1)
if r["parity_exact"].strip().lower() != "true":
    print("parity_exact is %r" % r["parity_exact"])
    sys.exit(1)
if r["parity_failures"].strip() not in ("", "[]"):
    print("parity_failures %r" % r["parity_failures"][:200])
    sys.exit(1)
print("parity row exact")
'
# the dry run's plan (file $1) for mode $2 and hits source $3: exit 0 when the plan is the redo, else 1 with the reason
PLAN_PY='
import sys
path, sub, src = sys.argv[1], sys.argv[2], sys.argv[3]
STAGES = ["refine", "checkm1-final", "checkm1-fixed", "recruit", "recruit-qc", "fragments", "cluster", "greedy",
          "cluster-pool", "clearinghouse"]
TAIL = STAGES[7:]
plan = []
for line in open(path):
    p = line.split()
    if len(p) >= 2 and (p[0] in STAGES or p[0] == "init") and p[1] in ("run", "skip"):
        if p[1] == "run":
            plan.append((p[0], "run", p[2:]))
        else:
            plan.append((p[0], " ".join(p[1:3]), []))
got = [s for s, _, _ in plan]
if got != STAGES:
    print("the plan lists %s, not the ten stages" % got)
    sys.exit(1)
bad = [f"{s} {a}" for s, a, _ in plan[:7] if a not in ("skip (done)", "skip (adopted)")]
if bad:
    print("the plan would rerun an earlier stage: " + ", ".join(bad))
    sys.exit(1)
act = {s: (a, argv) for s, a, argv in plan}
bad = [f"{s} {act[s][0]}" for s in TAIL if act[s][0] != "run"]
if bad:
    print("the plan does not run " + ", ".join(bad))
    sys.exit(1)
if act["greedy"][1][-2:] != ["--redo", sub]:
    print("greedy argv does not end --redo %s: %s" % (sub, " ".join(act["greedy"][1])))
    sys.exit(1)
if act["clearinghouse"][1][-2:] != ["--hits-from", src]:
    print("clearinghouse argv does not end --hits-from %s: %s" % (src, " ".join(act["clearinghouse"][1])))
    sys.exit(1)
n_ad = sum(a == "skip (adopted)" for _, a, _ in plan)
print("plan ok: 7 earlier stages skipped (%d adopted); greedy --redo %s, clearinghouse --hits-from" % (n_ad, sub))
'

admit() {   # $1 = S: exit 0 and a note when the sample enters, else 1 and the reason
  local S=$1 src why
  [ -d "$RUNS/$S.combined_031" ] || { echo "no run dir $RUNS/$S.combined_031"; return 1; }
  src=$(src_of "$S")
  [ -d "$src" ] || { echo "no hits source $src"; return 1; }
  if [ "$SRCKIND" = saved ] && [ ! -e "$src/DONE" ]; then echo "hits source $src has no DONE"; return 1; fi
  [ "$MODE" = build ] || { echo "format mode: no parity row needed"; return 0; }
  if [[ " $EXEMPT " == *" $S "* ]]; then
    [ -d "$OVN/$S" ] || { echo "exempt from the parity row only while $OVN/$S exists, and it does not"; return 1; }
    echo "no parity row needed ($OVN/$S kept)"; return 0
  fi
  why=$("$PY" -I -c "$PARITY_PY" "$PARITY/old_vs_new_parity_$S.tsv" "$S") || { echo "$why"; return 1; }
  echo "$why"
}

busy() {    # "busy" while a process matches BUSY (taxfold's comparison), else "idle"
  if [ -n "$BUSY" ] && pgrep -f -- "$BUSY" > /dev/null 2>&1; then echo busy; else echo idle; fi
}

room() {    # 0 once /mnt/hot, the run dirs' disk and memory have room and taxfold compares nothing; 1 after WAIT_H hours
  local t0 said="" h r m b
  t0=$(date +%s)
  while h=$(avail "$HOT"); r=$(avail "$RUNS"); m=$(mem_gb); b=$(busy); [ "$h" -lt "$NEED" ] || [ "$r" -lt "$ROOT_MIN" ] || [ "$m" -lt "$FLOOR" ] || [ "$b" = busy ]; do
    [ -n "$said" ] || { log "lane: waiting for room before $S (/mnt/hot $h GB, run dirs $r GB, MemAvailable $m GB; need $NEED, $ROOT_MIN, $FLOOR; taxfold comparison $b)"; said=1; }
    [ $(( $(date +%s) - t0 )) -ge $(( WAIT_H * 3600 )) ] && return 1
    sleep "$POLL"
  done
  return 0
}

N=$(grep -cv '^[[:space:]]*\(#\|$\)' "$LIST")
log "lane: start $TAG, $N runs from $LIST, --redo $MODE, hits $SRCKIND, $T threads, NEED_HOT_GB $NEED, MEM_FLOOR_GB $FLOOR$([ "$DRY" = 1 ] && echo ', DRY_RUN') (pid $$)"
log "lane: snapshot pins ok ($npin, $PINS); tables $(for t in $TABLES; do printf '%s %s ' "$t" "$(sha256sum < "$SNAP/reference_maps/$t" | cut -c1-16)"; done)"
ADMIT=()
for S in $(grep -v '^[[:space:]]*#' "$LIST"); do
  if why=$(admit "$S"); then
    ADMIT+=("$S"); log "lane: admitted $S ($why)"
  else
    log "lane: held $S ($why)"; echo "held: $S ($why)"
  fi
done
log "lane: ${#ADMIT[@]} of $N admitted"
echo "admitted: ${#ADMIT[@]} of $N (${ADMIT[*]:-none})"

for S in "${ADMIT[@]}"; do
  if [ -e "$OUTD/STOP" ]; then log "lane: STOP file; stopping before $S"; exit 0; fi
  R=$RUNS/$S.combined_031; SRC=$(src_of "$S")
  ARGS=(-m mag_pipeline pipeline run --run-dir "$R" --adopt --redo greedy --until clearinghouse
        --args "greedy=--redo $MODE" --args "clearinghouse=--hits-from $SRC" --threads "$T")
  ( cd "$SNAP" && exec nice -n 10 "$PY" "${ARGS[@]}" --dry-run ) > "$OUTD/$S.plan" 2>&1; prc=$?
  if [ $prc -ne 0 ]; then log "lane: refused $S (dry run exit $prc; see $S.plan)"; continue; fi
  if ! why=$("$PY" -I -c "$PLAN_PY" "$OUTD/$S.plan" "$MODE" "$SRC"); then log "lane: refused $S ($why)"; continue; fi
  if [ "$DRY" = 1 ]; then log "lane: dry run $S ($why)"; continue; fi
  if ! room; then log "lane: no room after $WAIT_H h; exit"; exit 7; fi
  if [ -e "$OUTD/STOP" ]; then log "lane: STOP file; stopping before $S"; exit 0; fi
  log "$S: start (pipeline run --adopt --redo greedy --args 'greedy=--redo $MODE' --args 'clearinghouse=--hits-from $SRC' --threads $T)"
  rc=0
  ( cd "$SNAP" && exec /usr/bin/time -v -o "$OUTD/$S.redo_$MODE.time" nice -n 10 "$PY" "${ARGS[@]}" ) \
    > "$OUTD/$S.redo_$MODE.out" 2>&1 || rc=$?
  wall=$(grep -m1 'Elapsed' "$OUTD/$S.redo_$MODE.time" 2>/dev/null | awk '{print $NF}')
  peak=$(grep -m1 'Maximum resident' "$OUTD/$S.redo_$MODE.time" 2>/dev/null | awk '{printf "%.1f GB", $NF/1048576}')
  log "$S: rc=$rc (wall ${wall:-?}, peak ${peak:-?})"
  [ $rc -eq 0 ] || continue
  grc=0; CTRL=()
  if [ "$SRCKIND" = shadow ] && [ -f "$SHADOW/$S/shadow/clearinghouse/reads/profile_gtdb_r232.tsv" ]; then
    CTRL=(--control-profile "$SHADOW/$S/shadow/clearinghouse/reads/profile_gtdb_r232.tsv")
  fi
  ( cd "$SNAP" && exec nice -n 10 "$PY" -I "$GATE" --run-dir "$R" --out "$OUTD/$S.gate.json" "${CTRL[@]}" ) \
    > "$OUTD/$S.gate.out" 2>&1 || grc=$?
  if [ $grc -ne 0 ]; then
    log "lane: gate FAILED for $S (exit $grc: $(tail -1 "$OUTD/$S.gate.out" | cut -c1-300)); stopping"
    exit 5
  fi
  log "lane: gate ok for $S"
done
log "lane: done"
