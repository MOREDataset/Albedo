"""The CSV tables of stage 2e of alb_eda.m from the per-file block sums of cmip6_blocks.py (NEX-GDDP-CMIP6 v2.0 tas).
usage: python3 -I cmip6_assemble.py FILES.json WEIGHTS.npz PARTSDIR OUTDIR BASE0 HISTLAST BASE1 FUT0 FUT1 EXCLUDE
  BASE0-BASE1: baseline years (historical runs to HISTLAST, the scenario after); FUT0-FUT1: future years;
  EXCLUDE: comma-separated models left out ('' for none).
Writes OUTDIR/alb_cmip6_tas_<scenario>.csv (model, scenario, code, block, tas_base_K, tas_future_K, n_base_days,
n_future_days; a block without days: n = 0 and -9999), OUTDIR/alb_cmip6_pixels.csv (code, pixels, pixels_with_tas) and
OUTDIR/cmip6_cell_block_means_<scenario>.npz (per model and cell: the block means, for maps and checks).
Region mean of a block = sum over the region's 1-km pixels whose 0.25-degree cell has a value of the cell's block mean,
divided by their number (cells weighted by those pixel counts)."""
import sys, os, json
import numpy as np
fF, fW, parts, out = sys.argv[1:5]
BASE0, HISTLAST, BASE1, FUT0, FUT1 = map(int, sys.argv[5:10])
EXCLUDE = [m for m in sys.argv[10].split(',') if m]
SCEN = os.environ.get('CMIP6_SCEN', 'ssp245,ssp585').split(',')   # 27 Oct 2026 evening: env CMIP6_SCEN
B0, B1 = map(int, os.environ.get('CMIP6_BLOCKS', '5,25').split(','))   # 26 Oct 2026: env CMIP6_BLOCKS as cmip6_blocks.py
BLOCKS = np.arange(B0, B1 + 1)
F = json.load(open(fF)); W = np.load(fW)
w = W['w'].astype(np.float64)                                   # [9 x ncells] 1-km pixels per code and cell
assert set(EXCLUDE) <= set(F), EXCLUDE
models = [m for m in F if m not in EXCLUDE]


def load(m, sc, y):
    """The block sums of one file; None when the bucket has no such file (listed as missing)."""
    if str(y) not in F[m][sc]['files']:
        assert y in F[m][sc]['missing'], (m, sc, y)
        return None
    fp = os.path.join(parts, m, f'{sc}_{y}.npz')
    assert os.path.exists(fp), f'not read yet: {fp}'
    return np.load(fp)


valid = None
os.makedirs(out, exist_ok=True)
cellmeans = {}
summary = []
for sc in SCEN:
    rows = []
    for m in models:
        per = {'base': [('historical', y) for y in range(BASE0, HISTLAST + 1)] + [(sc, y) for y in range(HISTLAST + 1, BASE1 + 1)],
               'future': [(sc, y) for y in range(FUT0, FUT1 + 1)]}
        acc = {}
        for p, lst in per.items():
            S = np.zeros((BLOCKS.size, w.shape[1])); N = np.zeros(BLOCKS.size, np.int64)
            for s_, y in lst:
                r = load(m, s_, y)
                if r is None:
                    continue
                if valid is None:
                    valid = r['valid'].copy()
                assert np.array_equal(r['valid'], valid), f'{m} {s_} {y}: cells with values differ from the other files'
                S += r['sums']; N += r['ndays']
            acc[p] = (S, N)
        wv = w * valid                                           # pixels whose cell has a value
        T = {}
        for p, (S, N) in acc.items():
            cm = np.full(S.shape, np.nan)
            ok = N > 0
            cm[ok] = S[ok] / N[ok, None]
            cm[:, ~valid] = np.nan
            T[p] = cm
            cellmeans[f'{m}|{sc}|{p}'] = cm.astype(np.float32)
            cellmeans[f'{m}|{sc}|{p}|ndays'] = N
        for c in range(1, 10):
            for i, k in enumerate(BLOCKS):
                v = {}
                for p, (S, N) in acc.items():
                    v[p] = (np.sum(wv[c - 1] * S[i]) / (wv[c - 1].sum() * N[i])) if N[i] > 0 else -9999.0
                rows.append((m, sc, c, int(k), v['base'], v['future'], int(acc['base'][1][i]), int(acc['future'][1][i])))
    with open(os.path.join(out, f'alb_cmip6_tas_{sc}.csv'), 'w', newline='') as fo:
        fo.write('model,scenario,code,block,tas_base_K,tas_future_K,n_base_days,n_future_days\n')
        for r in rows:
            fo.write(f'{r[0]},{r[1]},{r[2]},{r[3]},{r[4]:.6f},{r[5]:.6f},{r[6]},{r[7]}\n')
    nb = np.array([r[6] for r in rows]); nf = np.array([r[7] for r in rows])
    summary.append(f'{sc}: {len(models)} models, {len(rows)} rows, baseline days per block {nb.min()}-{nb.max()}, future {nf.min()}-{nf.max()}')
with open(os.path.join(out, 'alb_cmip6_pixels.csv'), 'w', newline='') as fo:
    fo.write('code,pixels,pixels_with_tas\n')
    for c in range(1, 10):
        fo.write(f'{c},{int(w[c - 1].sum())},{int((w[c - 1] * valid).sum())}\n')
for sc in SCEN:                                                 # one file per scenario (each under 25 MB)
    np.savez_compressed(os.path.join(out, f'cmip6_cell_block_means_{sc}.npz'), cells_row=W['cells_row'],
                        cells_col=W['cells_col'], valid=valid, blocks=BLOCKS,
                        **{k: v for k, v in cellmeans.items() if k.split('|')[1] == sc})
print('\n'.join(summary))
print('excluded:', EXCLUDE)
