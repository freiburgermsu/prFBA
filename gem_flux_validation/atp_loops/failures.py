#!/usr/bin/env python
"""Units whose arm-A1 rebuild errored or does not grow (for arm A7). failures.py <arm folder> -> data/units_fail_<folder>.txt"""
import glob, json, os, sys
d = sys.argv[1]; F = []
for f in sorted(glob.glob(f'data/arms/{d}/*.json')):
    r = json.load(open(f)); R = r.get('record')
    if r['status'] != 'ok' or R['growth']['glucose'] <= 1e-5 or R['gapfill']['error']: F.append(os.path.basename(f)[:-5])
open(f'data/units_fail_{d}.txt', 'w').write('\n'.join(F) + '\n'); print(d, len(glob.glob(f'data/arms/{d}/*.json')), 'failed', len(F))
