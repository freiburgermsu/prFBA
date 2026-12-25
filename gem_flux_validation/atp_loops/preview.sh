#!/usr/bin/env bash
# build the report and render its pages for a visual check
cd $(dirname $0); ~/Documents/py_venv/bin/python build_report.py | grep -E "Pages|Error|error"
D=${PAGES:-$(mktemp -d)}; mkdir -p $D; rm -f $D/p-*.png; pdftoppm -r ${1:-70} -png "../../reports/ATP from nothing in panel models.pdf" $D/p; ls -d $D/*
