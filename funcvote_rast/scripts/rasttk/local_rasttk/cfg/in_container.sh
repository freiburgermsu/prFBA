#!/bin/bash
# Runs inside kbase/rast_base:1.9.1 with --network none. $1 = workflow json, rest = genome ids; mode suffix in $MODE
. /kb/deployment/user-env.sh
export PATH=$PATH:$KB_TOP/services/genome_annotation/bin:$KB_TOP/services/cdmi_api/bin:/kb/dev_container/bin:/kb/runtime/search_for_rnas/programs/bin
export KB_DEPLOYMENT_CONFIG=/run_cfg/deploy_local.cfg
sed 's#^export KB_DEPLOYMENT_CONFIG=.*#export KB_DEPLOYMENT_CONFIG=/run_cfg/deploy_local.cfg#' /kb/deployment/services/kmer_annotation_figfam/start_service > /tmp/start_v1.sh
( cd /tmp && sh /tmp/start_v1.sh ) ; for i in $(seq 60); do (echo > /dev/tcp/localhost/7105) 2>/dev/null && break; sleep 1; done
echo "v1 service up after ${i}s"
WF=$1; shift
for g in "$@"; do
  [ -s /out/$g.$MODE.gto.json ] && continue
  s=$(date +%s.%N)
  rast_run_pipeline_local_direct -i /in/$g.$MODE.gto.json -o /out/$g.$MODE.tmp -w $WF 2> /out/$g.$MODE.stderr
  rc=$?; e=$(date +%s.%N)
  grep -q '"failure"' <(head -c 300 /out/$g.$MODE.tmp) && rc=99
  [ $rc = 0 ] && mv /out/$g.$MODE.tmp /out/$g.$MODE.gto.json
  echo "$g $MODE rc=$rc seconds=$(echo "$e - $s" | bc 2>/dev/null || perl -e "print $e-$s")"
done
cat /proc/self/status | grep -E 'VmHWM'; ls /tmp/*.log 2>/dev/null
