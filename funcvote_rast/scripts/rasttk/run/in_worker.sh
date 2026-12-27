#!/bin/bash
# Runs inside kbase/rast_base:1.9.1 with --network none: one worker of the pool. $1 = workflow json, $2 = file of pack ids.
# Workers share the list through claim folders (mkdir is atomic), skip finished packs, and stop when /out/STOP exists.
# The GTO stays on the container's local temp folder; only the reduced table goes to /out/<pack>.tsv.gz (written as <pack>.<container>.tmp, then renamed).
. /kb/deployment/user-env.sh
export PATH=$PATH:$KB_TOP/services/genome_annotation/bin:$KB_TOP/services/cdmi_api/bin:/kb/dev_container/bin:/kb/runtime/search_for_rnas/programs/bin
export KB_DEPLOYMENT_CONFIG=/run_cfg/deploy_local.cfg
T=/kb/module/work/tmp; t0=$(date +%s); export TMPDIR=$T
sed 's#^export KB_DEPLOYMENT_CONFIG=.*#export KB_DEPLOYMENT_CONFIG=/run_cfg/deploy_local.cfg#' /kb/deployment/services/kmer_annotation_figfam/start_service > $T/start_v1.sh
( cd $T && sh $T/start_v1.sh ); for i in $(seq 1800); do (echo > /dev/tcp/localhost/7105) 2>/dev/null && break; sleep 1; done
(echo > /dev/tcp/localhost/7105) 2>/dev/null || { echo "WORKER $WID v1 service did not start: exit"; exit 3; }
echo "WORKER $WID ready after $(( $(date +%s)-t0 ))s"
n=0; bad=0; row=0; mkdir -p /out/claim /out/fail
while read -r g; do
  [ -e /out/STOP ] && { echo "WORKER $WID stop file"; break; }
  [ -n "$(find /out/alive -mmin -30 2>/dev/null)" ] || { echo "WORKER $WID no sign of pool.sh for 30 minutes: end"; break; }
  [ -s /out/$g.tsv.gz ] && continue
  mkdir /out/claim/$g 2>/dev/null || continue
  s=$(date +%s.%N); rm -f $T/o.*
  timeout ${PACK_TIMEOUT:-1800} rast_run_pipeline_local_direct -i /in/$g.proteins.gto.json -o $T/o.json -w $1 2> $T/o.err; rc=$?
  [ $rc = 0 ] && grep -q '"failure"' <(head -c 300 $T/o.json) && rc=99
  [ $rc = 0 ] && { perl /run_bin/reduce.pl /in/$g.proteins.gto.json $T/o.json > $T/o.tsv 2>> $T/o.err && gzip -1 < $T/o.tsv > /out/$g.$HOSTNAME.tmp && mv /out/$g.$HOSTNAME.tmp /out/$g.tsv.gz || rc=98; }
  if [ $rc = 0 ]; then n=$((n+1)); row=0; rm -f /out/fail/$g; else bad=$((bad+1)); row=$((row+1)); { echo "rc=$rc worker=$WID $(date)"; tail -c 3000 $T/o.err; } > /out/fail/$g; fi
  echo "$g rc=$rc start=$s seconds=$(perl -e "printf '%.1f', $(date +%s.%N)-$s")"
  [ $row -ge 3 ] && { echo "WORKER $WID three failures in a row: exit"; break; }   # a broken container must not eat the list
done < $2
rm -f $T/o.*
# CPU seconds and bytes of every process of this container (finished children are counted in their parents)
echo "USAGE $WID $(perl -e 'for(glob "/proc/[0-9]*/stat"){open F,$_ or next;$_=<F>;s/.*\) //;@f=split;$u+=$f[11]+$f[13];$s+=$f[12]+$f[14]} for(glob "/proc/[0-9]*/io"){open F,$_ or next;while(<F>){/(\w+): (\d+)/ and $i{$1}+=$2}} printf "user_s=%.1f sys_s=%.1f rchar=%d wchar=%d read_bytes=%d write_bytes=%d",$u/100,$s/100,@i{qw(rchar wchar read_bytes write_bytes)}')"
echo "WORKER $WID done n=$n failed=$bad in $(( $(date +%s)-t0 ))s"
