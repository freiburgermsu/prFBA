ssh -O check poplar || { echo "no live SSH master for poplar (ssh -O check poplar failed): open one (ssh -fN poplar) and retry" >&2; exit 1; }
# Full step-7 length study with the E1 mapping on poplar (shared, no scheduler); NOT launched by
# its author. Everything except map-e1 is light and runs on FM. Calls, from FM:
#
#   bash run_full_poplar.sh check    # read-only: sample poplar and say whether launch would go
#   bash run_full_poplar.sh launch   # guard, prepare on FM (if needed), stage inputs on poplar,
#                                    # guard again, start the mapping in a detached tmux session
#                                    # under nice
#   bash run_full_poplar.sh status   # is it running / finished?
#   bash run_full_poplar.sh fetch    # copy e1/ back, then search-e2 + score + report on FM
#                                    # (systemd user unit lenstudy-post, nice 10)
#
# Prefer run_full_fm.sh: the panel lives on FM, and this variant copies its 9,997 FASTAs (32 GB;
# rsync skips files already on poplar) to /scratch1/afreiburger. Use poplar when FM lacks the
# ~100 GB of headroom map-e1 reserves there (its 60 GB cap + the 40 GB FM keeps free). Cost on
# poplar: 32 threads, the same -I 4G partition as production (E1 hits depend weakly on the
# partition, so SPLIT is refused above 4G, as fragsearch.map_fragments would refuse it too),
# peak ~30 GB RSS, ~1-3 h depending on poplar's load; a few GB of split-prefix temp files plus
# the 32 GB copy.
#
# Guard (check, and twice in launch: before staging and right before tmux starts). poplar is
# shared and has no scheduler; our share is at most 160 busy threads in at most 5 concurrent
# jobs (CLAUDE.md, 2026-11-25). The guard samples /proc on poplar twice, 5 s apart, and sums the
# CPU time our processes (uid afreiburger) used in between: `ps` %CPU is a lifetime average and
# would count an idle long-lived process as busy or a fresh one as idle. busy threads = CPU
# seconds / wall seconds; a job = a session (SID; each tmux window and each ssh login is one)
# with >= JOB_MIN_BUSY (1.5) busy threads, marked "job" in the listing: a single-threaded
# process samples at 0.9-1.0 (tick granularity), so a threshold of 1.0 would count it or not at
# random; single-threaded work counts toward the busy-thread total, not the job count. It
# refuses when busy + THREADS > MAX_THREADS (160), jobs + 1 > MAX_JOBS (5), MemAvailable <
# MEM_NEED_GB (100), the tmux session already exists or, if MAX_LOAD is set, the 1-min load >
# MAX_LOAD (unset by default: poplar's load runs 180-600 on 336 threads in normal use). Jobs
# launched together from one login share a session and count as one job; the busy-thread total
# still counts all of them. Exit status of `check`: 0 would launch, 1 would refuse.
set -euo pipefail
MODE=${1:-check}
PRFBA=/home/freiburger/Documents/prFBA
PY=/home/freiburger/Documents/py_venv/bin/python
HERE=$PRFBA/mag_pipeline/validation/length_study
W=${W:-$HERE/work/full}
R=${R:-/scratch1/afreiburger/lenstudy}                 # run directory on poplar
THREADS=${THREADS:-32}
SPLIT=${SPLIT:-4G}
SESSION=${SESSION:-lenstudy}
MAX_THREADS=${MAX_THREADS:-160}
MAX_JOBS=${MAX_JOBS:-5}
MAX_LOAD=${MAX_LOAD:-}
JOB_MIN_BUSY=${JOB_MIN_BUSY:-1.5}                      # busy threads that make a session a job
MEM_NEED_GB=${MEM_NEED_GB:-100}
KEEP_FREE_GB=${KEEP_FREE_GB:-40}                       # on FM, for the fetch-stage unit
POST_MEM_GB=${POST_MEM_GB:-20}                         # MemoryMax of the fetch-stage unit
MM=/home/freiburger/Documents/EmilyKin/meta/mag_gene_ab/tools/minimap2-2.28_x64-linux/minimap2
if [ "$THREADS" -gt 32 ]; then echo "THREADS=$THREADS > 32 (poplar cap per job)" >&2; exit 2; fi
sb=$(awk -v s="$SPLIT" 'BEGIN { u = toupper(s); m = 1      # minimap2 -I size -> bases
    if (u ~ /^[0-9]+(\.[0-9]+)?[KMG]?$/) {
        if (u ~ /K$/) m = 1e3; else if (u ~ /M$/) m = 1e6; else if (u ~ /G$/) m = 1e9
        sub(/[KMG]$/, "", u); printf "%.0f\n", u * m } else print "bad" }')
if [ "$sb" = bad ] || [ "$sb" -gt 4000000000 ]; then
    echo "SPLIT=$SPLIT is not a minimap2 -I size <= 4G (production's partition)" >&2; exit 2
fi

guard() {   # 0 when poplar can take one more THREADS-thread job of ours; else 1, reasons on stderr
    local u tag busy jobs load avail rc=0
    u=$(ssh poplar python3 - "$JOB_MIN_BUSY" <<'EOF'
import os, sys, time
uid, tck, me = os.getuid(), float(os.sysconf("SC_CLK_TCK")), str(os.getpid())
job_min = float(sys.argv[1])

def snap():
    out = {}
    for p in os.listdir("/proc"):
        if not p.isdigit() or p == me:
            continue
        try:
            if os.stat("/proc/" + p).st_uid != uid:
                continue
            with open("/proc/" + p + "/stat") as fh:
                s = fh.read()
        except OSError:
            continue
        r = s[s.rindex(")") + 2:].split()        # r[k - 3] = field k of proc(5)
        out[p] = (r[3], int(r[11]) + int(r[12]), s[s.index("(") + 1:s.rindex(")")])
    return out

ta = time.time(); a = snap(); time.sleep(5); tb = time.time(); b = snap()
dt = tb - ta
sess = {}
for p, (sid, t, comm) in b.items():
    busy = ((t - a[p][1]) if p in a else t) / tck / dt   # born in the interval: all of it
    e = sess.setdefault(sid, [0.0, 0, "", -1.0])
    e[0] += busy
    e[1] += 1
    if busy > e[3]:
        e[2], e[3] = comm, busy
print("our processes on %s (uid %d): CPU over %.1f s, by session" % (os.uname()[1], uid, dt))
for sid, (busy, n, comm, _) in sorted(sess.items(), key=lambda kv: -kv[1][0]):
    if busy >= 0.05:
        print("  %s session %-8s %7.2f busy threads %4d processes  busiest: %s"
              % ("job" if busy >= job_min else "   ", sid, busy, n, comm))
total = sum(v[0] for v in sess.values())
jobs = sum(1 for v in sess.values() if v[0] >= job_min)
load = open("/proc/loadavg").read().split()[0]
avail = [int(x.split()[1]) // 1048576 for x in open("/proc/meminfo")
         if x.startswith("MemAvailable:")][0]
print("USAGE %.1f %d %s %d" % (total, jobs, load, avail))
EOF
) || { echo "could not sample /proc on poplar" >&2; return 1; }
    printf '%s\n' "$u" | sed '$d'
    read -r tag busy jobs load avail <<< "$(printf '%s\n' "$u" | tail -n 1)"
    if [ "$tag" != USAGE ]; then echo "unexpected sampler output: $(printf '%s\n' "$u" | tail -n 1)" >&2; return 1; fi
    echo "poplar: our busy threads ${busy} in ${jobs} job(s); load ${load}; ${avail} GB available"
    if awk -v b="$busy" -v t="$THREADS" -v m="$MAX_THREADS" 'BEGIN { exit !(b + t > m) }'; then
        echo "refuse: our busy threads ${busy} + THREADS ${THREADS} > MAX_THREADS ${MAX_THREADS}" >&2; rc=1
    fi
    if [ $((jobs + 1)) -gt "$MAX_JOBS" ]; then
        echo "refuse: ${jobs} job(s) of ours already busy; one more exceeds MAX_JOBS ${MAX_JOBS}" >&2; rc=1
    fi
    if [ "$avail" -lt "$MEM_NEED_GB" ]; then
        echo "refuse: ${avail} GB available < MEM_NEED_GB ${MEM_NEED_GB}" >&2; rc=1
    fi
    if [ -n "$MAX_LOAD" ] && awk -v l="$load" -v m="$MAX_LOAD" 'BEGIN { exit !(l > m) }'; then
        echo "refuse: 1-min load ${load} > MAX_LOAD ${MAX_LOAD}" >&2; rc=1
    fi
    if ssh poplar "tmux has-session -t $SESSION 2>/dev/null"; then
        echo "refuse: tmux session $SESSION already exists on poplar" >&2; rc=1
    fi
    return $rc
}

case "$MODE" in
check)
    ssh poplar 'uptime'
    if guard; then echo "check: launch would go ahead (THREADS=$THREADS)"; else echo "check: launch would refuse"; exit 1; fi
    ;;
launch)
    ssh poplar 'uptime; free -g | sed -n 1,2p'
    guard || { echo "not launching" >&2; exit 1; }
    cd "$PRFBA"
    [ -s "$W/config.json" ] || nice -n 10 "$PY" -m mag_pipeline.validation.length_study.study prepare --work "$W"
    ssh poplar "mkdir -p $R/bin $R/contigs $R/code/mag_pipeline $R/out/e1"
    rsync -a "$MM" "poplar:$R/bin/minimap2"
    rsync -a "$PRFBA/select_references.py" "$HERE/remote_map.py" "poplar:$R/code/"
    rsync -a "$PRFBA/mag_pipeline/__init__.py" "$PRFBA/mag_pipeline/common.py" \
          "$PRFBA/mag_pipeline/fragsearch.py" "poplar:$R/code/mag_pipeline/"
    rsync -a "$W/queries_e1.fa" "poplar:$R/"
    # targets: same files, same order as targets.txt (the order fixes the index partition)
    sed 's#.*/##' "$W/targets.txt" > "$W/targets.names"
    rsync -az --files-from="$W/targets.names" "$PRFBA/mag_validation/contigs/" "poplar:$R/contigs/"
    sed "s#^#$R/contigs/#" "$W/targets.names" > "$W/targets.poplar.txt"
    rsync -a "$W/targets.poplar.txt" "poplar:$R/targets.txt"
    guard || { echo "poplar got busier while staging; inputs are staged, re-run launch later" >&2; exit 1; }
    ssh poplar "tmux new-session -d -s $SESSION \"cd $R && MAGP_MINIMAP2=$R/bin/minimap2 nice -n 10 \
        python3 $R/code/remote_map.py --queries $R/queries_e1.fa --targets $R/targets.txt \
        --out $R/out/e1/hits.paf.gz --threads $THREADS --split-index $SPLIT --extra study \
        --tmp-dir $R/out/e1/split > $R/map.log 2>&1; echo \\\$? > $R/map.exit\""
    echo "started tmux session $SESSION on poplar; log $R/map.log; then: bash $0 fetch"
    ;;
status)
    ssh poplar "tmux has-session -t $SESSION 2>/dev/null && echo running || echo 'no session'; \
        cat $R/map.exit 2>/dev/null | sed 's/^/exit code: /'; tail -3 $R/map.log 2>/dev/null"
    ;;
fetch)
    code=$(ssh poplar "cat $R/map.exit 2>/dev/null || echo none")
    if [ "$code" != "0" ]; then echo "map on poplar not finished cleanly (exit: $code); see $R/map.log" >&2; exit 1; fi
    mkdir -p "$W/e1"
    rsync -a "poplar:$R/out/e1/hits.paf.gz" "poplar:$R/out/e1/hits.paf.gz.log" \
          "poplar:$R/out/e1/map.json" "poplar:$R/map.log" "$W/e1/"
    [ -s "$W/e1/hits.paf.gz" ] || { echo "no $W/e1/hits.paf.gz after the copy" >&2; exit 1; }
    "$PY" - "$W" <<'EOF'
import json, sys
w = sys.argv[1]
m = json.load(open(f"{w}/e1/map.json"))
assert m["extra"] == ["-c", "-N", "1000", "-p", "0.01"] and m["paf_lines"] > 0, m
print("fetched e1:", m["paf_lines"], "PAF lines,", m["seconds"], "s on", m.get("host"))
EOF
    avail=$(awk '/MemAvailable/ {printf "%d", $2/1048576}' /proc/meminfo)
    if [ "$avail" -lt $((KEEP_FREE_GB + POST_MEM_GB)) ]; then
        echo "FM has only ${avail} GB available (< ${POST_MEM_GB} + ${KEEP_FREE_GB}); re-run fetch later" >&2; exit 1
    fi
    # map-e1 is skipped (its output exists), so the unit only runs search-e2, score and report
    systemd-run --user --unit lenstudy-post --collect -p LimitNOFILE=1048576 -p Nice=10 \
        -p MemoryMax="${POST_MEM_GB}G" -p MemorySwapMax=0 --working-directory "$PRFBA" \
        -E W="$W" -E THREADS=16 -E SPLIT="$SPLIT" -E KEEP_FREE_GB="$KEEP_FREE_GB" \
        -E MEM_CAP_GB="$POST_MEM_GB" \
        nice -n 10 bash "$HERE/run_stages.sh"
    echo "post-processing unit lenstudy-post started on FM; log $W/run.log"
    echo "after checking the results, remove the poplar copy: ssh poplar rm -rf $R"
    ;;
*) echo "usage: $0 check|launch|status|fetch" >&2; exit 2 ;;
esac
