"""Audit of the per-file block sums: files per model and scenario, calendars, versions, time units, days the files lack.
usage: python3 -I cmip6_audit_parts.py FILES.json PARTSDIR EXCLUDE"""
import sys, os, json, collections
import numpy as np
F = json.load(open(sys.argv[1])); parts = sys.argv[2]; EX = [m for m in sys.argv[3].split(',') if m]
tot = 0; lack = []
for m in F:
    if m in EX:
        continue
    info = collections.defaultdict(set); n = 0
    for sc in F[m]:
        for y, f in F[m][sc]['files'].items():
            z = np.load(os.path.join(parts, m, f'{sc}_{y}.npz'))
            assert str(z['key']) == f['key']
            n += 1
            info['cal'].add(str(z['calendar'])); info['ver'].add(str(z['version'])); info['units'].add(str(z['units']))
            info['valid'].add(int(z['valid'].sum()))
            if 'absent' in z.files and z['absent'].size:
                lack.append((m, sc, int(y), z['absent'].tolist(), z['ndays'].tolist()))
    tot += n
    print(f"{m:18s} {n:3d} files  {sorted(info['cal'])}  v{sorted(info['ver'])}  {sorted(info['units'])}  valid cells {sorted(info['valid'])}")
print('files', tot)
print('files lacking days (0-based day of the model year; days per block 5-25):')
for x in lack:
    print('  ', x)
