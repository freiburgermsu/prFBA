#!/usr/bin/env bash
# sha256 of every file the full runs import from outside this folder; usage: hashes.sh > out/imports_start.sha256 ; sha256sum -c --quiet out/imports_start.sha256
cd ~; R=Documents/prFBA; { find $R/gem_flux_validation/scripts $R/gem_flux_validation/atp_loops $R/region_validation/shared_reference/picrust2_matching_review $R/region_validation/shared_reference/scripts $R/region_validation/picrust2_comparison/scripts $R/region_validation_d100/picrust2_comparison/scripts $R/deployment_d100/downstream_e3 -name '*.py' -not -path '*/__pycache__/*' 2>/dev/null
ls $R/*.py Documents/prFBA-fv/function_strings.py prfba_funcvote/fv_bench/*.py; find Documents/ModelSEEDpy-p10kfix/modelseedpy -name '*.py'; } | sort -u | xargs sha256sum
