"""Recompute some per-file block sums with the current cmip6_blocks.py and compare them with those already written.
usage: python3 -I cmip6_regress_parts.py FILES.json WEIGHTS.npz PARTSDIR MODEL:SCEN:YEAR ..."""
import sys, os, json, importlib.util
import numpy as np
spec = importlib.util.spec_from_file_location('cb', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cmip6_blocks.py'))
cb = importlib.util.module_from_spec(spec); spec.loader.exec_module(cb)
F = json.load(open(sys.argv[1])); W = np.load(sys.argv[2]); parts = sys.argv[3]
cr = W['cells_row'] - cb.R0; cc = W['cells_col'] - cb.C0
for a in sys.argv[4:]:
    m, sc, y = a.split(':')
    old = np.load(os.path.join(parts, m, f'{sc}_{y}.npz'))
    new = cb.process((m, sc, int(y), F[m][sc]['files'][y]['key'], None, cr, cc, False))
    same = all(np.array_equal(old[k], new[k]) for k in ('sums', 'ndays', 'valid'))
    print(a, str(new['calendar']), 'identical to the stored part:', same, 'absent days', new['absent'].tolist())
