#!/bin/bash
# Species-group effect on the saved CAN_2 nanopore leave-one-MAG-out runs (branch species-groups, not merged).
# Mirrors run_nt_lca.sh / rescore_nt_lca.sh / calibrate_nt_lca.sh with the MAG species groups added
# (meta/mag_species_groups_291.json, MAG -> representative; ext lane: merged with step1/genome_groups_exclusive.json
# into meta/genome_groups_extG.json). Every call uses the worktree module; classify always --backend cpu.
#   build     : db_magG, db_magG_loo{A,B}, db_extG, db_extG_loo{A,B} (--no-index; the saved PAFs are rescored)
#   rescore   : classify --paf on the saved PAFs -> out/grp_{mag,ext}_{full,looA,looB,CAN_1,CAN_3,CAN_4,CAN_5}
#   looC      : whole Competibacter trio held out (--exclude @loo_C.txt --exclude-species), classified with minimap2
#   calibrate : out/calibration_grp_{mag,ext}.json (A+B), out/calibration_grp_{mag,ext}_abc.json (A+B+C),
#               out/calibration_{mag,ext}_recheck.json (ungrouped DBs, legacy arguments, new code)
# Run each stage under systemd-run --user (MemoryMax=24G, CPUWeight=20); at most 8 threads in total.
set -euo pipefail
STAGE=$1
P=/home/freiburger/Documents/prFBA/kaiju_read_recruitment
W=$P/work/nt_lca
PY=/home/freiburger/Documents/py_venv/bin/python
L=/home/freiburger/Documents/prFBA-species-groups/mag_read_lca.py
MAGDIR=/home/freiburger/Documents/EmilyKin/dereplicated_genomes
TAX=/home/freiburger/Documents/EmilyKin/leftover_reads_analysis/mag_taxonomy.json
GM=$W/meta/mag_species_groups_291.json
GE=$W/meta/genome_groups_extG.json
EXT="--genomes $W/refs --taxonomy $W/meta/refs_manifest.tsv --genome-groups $GE"
LG=$W/grp_logs
T=${THREADS:-6}
mkdir -p $W/out $LG
cd $W
build() {  # name, extra args
  local n=$1; shift
  [ -s $W/$n/genomes.tsv ] || $PY $L build --genomes $MAGDIR --taxonomy $TAX --out $W/$n "$@" 2> $LG/$n.build.log
}
case $STAGE in
build)
  build db_magG --genome-groups $GM --no-index
  build db_magG_looA --genome-groups $GM --exclude @$P/work/loo_A.txt --no-index
  build db_magG_looB --genome-groups $GM --exclude @$P/work/loo_B.txt --no-index
  build db_extG $EXT --no-index
  build db_extG_looA $EXT --exclude @$P/work/loo_A.txt --no-index
  build db_extG_looB $EXT --exclude @$P/work/loo_B.txt --no-index
  ;;
rescore)
  # rescore_nt_lca.sh decides every saved run against the lane's FULL DB (db_$D); the leave-out DBs only carry the
  # included flags that calibrate's 4th --loo field reads. Decisions do not depend on the included flags.
  jobs=()
  for D in mag ext; do
    jobs+=("db_${D}G $P/work/reads/CAN_2.sub100k.fastq ${D}_full")
    for S in A B; do jobs+=("db_${D}G $P/work/reads/loo_$S.fastq ${D}_loo$S"); done
    for C in 1 3 4 5; do jobs+=("db_${D}G $P/work/reads/CAN_$C.sub100k.fastq ${D}_CAN_$C"); done
  done
  printf '%s\n' "${jobs[@]}" | xargs -P 7 -L 1 bash -c \
    '[ -s out/grp_$2.summary.json ] || '"$PY $L"' classify --backend cpu --db $0 --reads $1 --out out/grp_$2 --paf out/$2.paf.gz 2> '"$LG"'/grp_$2.rescore.log'
  # calibrate reads PREFIX.paf.gz: point the new prefixes at the saved PAFs (classify --paf never writes one)
  for D in mag ext; do for S in full looA looB; do
    [ -e out/grp_${D}_$S.paf.gz ] || ln -s ${D}_$S.paf.gz out/grp_${D}_$S.paf.gz
  done; done
  ;;
looC)
  [ -s $P/work/loo_C.txt ] || echo "CAN_2_bin.85,CAN_5_bin.106,CAN_4_bin.192" > $P/work/loo_C.txt
  # reads whose truth MAG is excluded (run_pilot.sh stage loo)
  [ -s $P/work/reads/loo_C.fastq ] || $PY - "$P/work/out/reads_split.tsv" "$(cat $P/work/loo_C.txt)" \
      "$P/work/reads/CAN_2.sub100k.fastq" "$P/work/reads/loo_C.fastq.part" <<'PYEOF'
import sys, csv
split, excl, fq, out = sys.argv[1], set(sys.argv[2].split(",")), sys.argv[3], sys.argv[4]
keep = {r["read_id"] for r in csv.DictReader(open(split), delimiter="\t") if r["best_mag"] in excl}
n = 0
with open(fq) as fh, open(out, "w") as fo:
    while True:
        h = fh.readline()
        if not h: break
        rec = h + fh.readline() + fh.readline() + fh.readline()
        if h[1:].split()[0] in keep:
            fo.write(rec); n += 1
print(f"loo reads: {n}", file=sys.stderr)
PYEOF
  [ -s $P/work/reads/loo_C.fastq ] || mv $P/work/reads/loo_C.fastq.part $P/work/reads/loo_C.fastq
  for D in mag ext; do
    if [ $D = mag ]; then G="--genome-groups $GM"; else G="$EXT"; fi
    build db_${D}G_looC $G --exclude @$P/work/loo_C.txt --exclude-species --no-index
    [ -s out/grp_${D}_looC.summary.json ] || /usr/bin/time -v $PY $L classify --backend cpu --db $W/db_${D}G_looC \
        --reads $P/work/reads/loo_C.fastq --out $W/out/grp_${D}_looC --threads $T 2> $W/out/grp_${D}_looC.log
    rm -f $W/db_${D}G_looC/db.fna
  done
  ;;
calibrate)
  S=$P/work/out/reads_split.tsv
  jobs=()
  for D in mag ext; do
    AB="--loo A:out/grp_${D}_looA:@$P/work/loo_A.txt:db_${D}G_looA --loo B:out/grp_${D}_looB:@$P/work/loo_B.txt:db_${D}G_looB"
    jobs+=("calibration_grp_$D|--db db_${D}G --split $S --full out/grp_${D}_full $AB --gate-pool absent")
    jobs+=("calibration_grp_${D}_abc|--db db_${D}G --split $S --full out/grp_${D}_full $AB --loo C:out/grp_${D}_looC:@$P/work/loo_C.txt:db_${D}G_looC --gate-pool absent")
    jobs+=("calibration_${D}_recheck|--db db_$D --split $S --full out/${D}_full --loo A:out/${D}_looA:@$P/work/loo_A.txt --loo B:out/${D}_looB:@$P/work/loo_B.txt")
  done
  printf '%s\n' "${jobs[@]}" | xargs -P 3 -d '\n' -I{} bash -c \
    'n=${1%%|*}; args=${1#*|}; [ -s out/$n.json ] || '"$PY $L"' calibrate $args --out out/$n.json 2> '"$LG"'/$n.log' _ {}
  ;;
*) echo "unknown stage $STAGE"; exit 2;;
esac
echo "stage $STAGE done $(date)"
