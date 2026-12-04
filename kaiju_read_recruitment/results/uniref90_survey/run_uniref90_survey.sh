#!/bin/bash
# UniRef90 (full, 2026_03) Kaiju survey of the CAN_1-5 nanopore 100k subsamples, subtracting the 291 MAGs (minimap2 map-ont,
# >=80% id, >=200 bp), same parameters as the 2026-12-01 subset smoke test (ps_survey_subset.json) except 4 threads
# (poplar 160-thread cap; launched 2026-12-04 by the prFBA Kaiju session). One sample at a time.
cd /scratch1/afreiburger/kbdl_readmap/KBDLJobRunningPrototype
for s in CAN_1 CAN_2 CAN_3 CAN_4 CAN_5; do
  [ -s /scratch1/afreiburger/kbdl_readsurvey/uniref90_survey_$s.json ] && continue
  PYTHONPATH=src nice /usr/bin/time -v /home/chenry/venvs/kbdl/bin/python agent-io/research/read-survey-acceptance/run_protein_survey.py survey \
    --store /scratch1/afreiburger/kbdl_readsurvey/store_uniref90 --kaiju-bin-dir /scratch1/afreiburger/tools/kaiju_build/kaiju-1.10.4/bin --threads 4 \
    --db-object ref:47bbda833fe0032ddb7b7c2c401bbd24e8b05a5468f043035e50b98eafe92354 --sample ${s}_sub100k \
    --r1 /scratch1/afreiburger/kbdl_readsurvey/$s.sub100k.fastq --subtract-dir /scratch1/afreiburger/emilykin/EmilyKin/dereplicated_genomes --subtract-ext fa \
    --preset map-ont --top-n 30 --workdir /scratch1/afreiburger/kbdl_readsurvey/work_uniref90_survey_$s --out /scratch1/afreiburger/kbdl_readsurvey/uniref90_survey_$s.json > /scratch1/afreiburger/kbdl_readsurvey/uniref90_survey_$s.log 2>&1
  echo "$(date "+%F %T %Z") $s exit $?" >> /scratch1/afreiburger/kbdl_readsurvey/uniref90_survey.status
done
echo "$(date "+%F %T %Z") ALL_DONE" >> /scratch1/afreiburger/kbdl_readsurvey/uniref90_survey.status
