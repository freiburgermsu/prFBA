#!/usr/bin/env bash
# The correctness pilot of the step-7 length study (rerun 2026-12-03 4:06 PM CST on FM, 4 threads,
# 7 min 42 s; peak RSS 4.0 GB, nearly all of it prepare's read-only mmap of the 4 GB V4 hit file,
# i.e. page cache; anonymous memory < 0.2 GB; minimap2 <= 2.25 GB):
# 30 phylum-stratified sources with an 80-95% ANI panel neighbour (quotas: 4 with an ANI >= 95
# neighbour at AF >= 15, 3 without a 50-kb contig), 1 window per length on the whole ladder,
# targets = the sources + up to 2 ANI >= 95 and 2 best 80-95% neighbours each (<= 70 others,
# <= 0.4 Gbp; 87 genomes, 0.25 Gbp). Numbers from it are sanity checks, not results.
# Each stage takes seconds to a minute; check-exclusion (30 extra minimap2 runs) ~6 min.
set -euo pipefail
cd /home/freiburger/Documents/prFBA
PY=/home/freiburger/Documents/py_venv/bin/python
W=${W:-mag_pipeline/validation/length_study/work/pilot}
T=${THREADS:-4}
M=(-m mag_pipeline.validation.length_study.study)
free -g | sed -n 1,2p
mkdir -p "$W"
nice -n 10 "$PY" "${M[@]}" prepare --work "$W" --pilot --n-genomes 30 --windows 1
nice -n 10 "$PY" "${M[@]}" map-e1 --work "$W" --threads "$T" --split-index 100M          # study flags
nice -n 10 "$PY" "${M[@]}" map-e1 --work "$W" --threads "$T" --split-index 100M \
    --out-name e1_naive --extra production                                                # the shadowed naive run
nice -n 10 "$PY" "${M[@]}" search-e2 --work "$W" --threads "$T"
nice -n 10 "$PY" "${M[@]}" check-split --work "$W" --threads "$T"                         # 1 part vs 100M parts
nice -n 10 "$PY" "${M[@]}" check-exclusion --work "$W" --threads "$T" --split-index 100M  # physical exclusion
nice -n 10 "$PY" "${M[@]}" score --work "$W" --engines e1,e2,e1_naive
nice -n 10 "$PY" "${M[@]}" report --work "$W"
echo "pilot report: $W/REPORT.md"
