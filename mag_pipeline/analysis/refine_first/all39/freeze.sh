#!/usr/bin/env bash
# Copy the code the units run (this folder, ../pilot/*.py, ../scripts) to ~/magp_refine_first/all39/code/<version> with checksums; a version is never overwritten.
# usage: freeze.sh VERSION     then: ~/magp_refine_first/all39/code/VERSION/all39/rf39.sh start
set -euo pipefail
A=$(dirname "$(dirname "$(readlink -f "$0")")"); D=$HOME/magp_refine_first/all39/code/$1; [ -e "$D" ] && { echo "$D exists"; exit 1; }
mkdir -p "$D"/{pilot,scripts,all39}; cp -p "$A"/pilot/*.py "$D/pilot/"; cp -p "$A"/scripts/* "$D/scripts/"; cp -p "$A"/all39/*.{py,sh} "$D/all39/"; cp -rp "$A/all39/shim" "$D/all39/"
( cd "$D" && find . -type f ! -name SHA256SUMS | sort | xargs sha256sum > SHA256SUMS ); ln -sfn "$1" "$HOME/magp_refine_first/all39/code/current"; echo "$D: $(wc -l < "$D/SHA256SUMS") files"
