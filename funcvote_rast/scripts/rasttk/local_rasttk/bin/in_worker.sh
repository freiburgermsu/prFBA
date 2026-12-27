#!/bin/bash
# Runs inside kbase/rast_base:1.9.1 with --network none: one worker of a pool. $1 = workflow json, $2 = file of ids; mode suffix in $MODE.
# Workers share the id list through claim folders (mkdir is atomic), skip finished ids, and stop when /out/STOP exists.
. /kb/deployment/user-env.sh
export PATH=$PATH:$KB_TOP/services/genome_annotation/bin:$KB_TOP/services/cdmi_api/bin:/kb/dev_container/bin:/kb/runtime/search_for_rnas/programs/bin
export KB_DEPLOYMENT_CONFIG=/run_cfg/deploy_local.cfg
t0=$(date +%s)
sed 's#^export KB_DEPLOYMENT_CONFIG=.*#export KB_DEPLOYMENT_CONFIG=/run_cfg/deploy_local.cfg#' /kb/deployment/services/kmer_annotation_figfam/start_service > /tmp/start_v1.sh
( cd /tmp && sh /tmp/start_v1.sh ) ; for i in $(seq 1800); do (echo > /dev/tcp/localhost/7105) 2>/dev/null && break; sleep 1; done
(echo > /dev/tcp/localhost/7105) 2>/dev/null || { echo "WORKER $WID v1 service did not start: exit"; exit 3; }
echo "WORKER $WID ready after $(( $(date +%s)-t0 ))s"
n=0; bad=0; mkdir -p /out/claim
while read -r g; do
  [ -e /out/STOP ] && { echo "WORKER $WID stop file"; break; }
  [ -s /out/$g.$MODE.gto.json ] && continue
  mkdir /out/claim/$g.$MODE 2>/dev/null || continue
  s=$(date +%s.%N)
  timeout ${GENOME_TIMEOUT:-3600} rast_run_pipeline_local_direct -i /in/$g.$MODE.gto.json -o /out/$g.$MODE.tmp -w $1 2> /out/$g.$MODE.stderr
  rc=$?; e=$(date +%s.%N)
  grep -q '"failure"' <(head -c 300 /out/$g.$MODE.tmp) && rc=99
  [ $rc = 0 ] && ! [ -s /out/$g.$MODE.tmp ] && rc=98
  if [ $rc = 0 ]; then mv /out/$g.$MODE.tmp /out/$g.$MODE.gto.json; n=$((n+1)); else bad=$((bad+1)); fi
  echo "$g $MODE rc=$rc start=$s seconds=$(perl -e "printf '%.1f', $e-$s")"
done < $2
echo "WORKER $WID done n=$n failed=$bad in $(( $(date +%s)-t0 ))s"
