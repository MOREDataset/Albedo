"""Year-by-year tables of NEX-GDDP-CMIP6 v2.0 tas for the projection of stage 2h of alb_eda.m (fig19): the mean of
every 8-day block of the April-May temperature window (blocks 12-19), ecoregion code and model, in every year
2003-2060. Written 27 Oct 2026 (thread "Alaska blue-sky albedo script review").

usage: python3 -I cmip6_assemble_years.py FILES.json FILES_2026_2040.json WEIGHTS.npz PARTS PARTS_2026_2040 TABLES OUT
  FILES.json, PARTS: the file list and per-file block sums of 21 Oct 2026 (blocks 5-25; years 2003-2025 and
  2041-2060); FILES_2026_2040.json, PARTS_2026_2040: those of 27 Oct 2026 (blocks 12-19; years 2026-2040);
  TABLES: the folder with alb_cmip6_tas_<scenario>.csv and alb_cmip6_pixels.csv of 27 Oct 2026 (the period means the
  yearly values must reproduce).
Writes OUT/alb_cmip6_tas_years_<scenario>.csv: model, scenario, code, block, year, tas_K, n_days (a year without the
file: no row). Years 2003-2014 come from the historical run, 2015-2060 from the scenario (the split of the period
tables). Region mean of a block in a year = the sum over the region's 1-km pixels whose 0.25-degree cell has a value
of the cell's mean over the block's days of that year, divided by their number (cmip6_assemble.py, one year at a time).
Models: those of the period tables (CMCC-CM2-SR5 left out; HadGEM3-GC31-MM has no SSP2-4.5).
Checks (the run stops on a failure): every model and year present once per block; per block, the day-weighted mean of
the yearly values over 2003-2025 and over 2041-2060 equals tas_base_K and tas_future_K of the period tables (1e-4 K),
and the summed days equal n_base_days and n_future_days; the cells with a value are those of every other file."""
import sys, os, json, csv
import numpy as np

fF, fF2, fW, parts, parts2, tables, out = sys.argv[1:8]
SCEN = ['ssp245', 'ssp585']
BLOCKS = np.arange(12, 20)                    # the April-May window of stage 2h (E.albTempTBlocks = 12:19)
OLD0 = 5                                      # first block of the parts of 21 Oct (blocks 5-25)
NEW0 = 12                                     # first block of the parts of 27 Oct (blocks 12-19)
YEARS = list(range(2003, 2061))
HISTLAST = 2014
F = json.load(open(fF)); F2 = json.load(open(fF2)); W = np.load(fW)
w = W['w'].astype(np.float64)                 # [9 x ncells] 1-km pixels per code and cell

# the period tables (models, period means and day counts per model, code, block)
per = {}
for sc in SCEN:
    with open(os.path.join(tables, f'alb_cmip6_tas_{sc}.csv')) as fi:
        for r in csv.DictReader(fi):
            k = int(r['block'])
            if k in BLOCKS:
                per[(r['model'], sc, int(r['code']), k)] = (float(r['tas_base_K']), float(r['tas_future_K']),
                                                            int(r['n_base_days']), int(r['n_future_days']))
pix = {}
with open(os.path.join(tables, 'alb_cmip6_pixels.csv')) as fi:
    for r in csv.DictReader(fi):
        pix[int(r['code'])] = (int(r['pixels']), int(r['pixels_with_tas']))
assert [pix[c][0] for c in range(1, 10)] == [int(w[c - 1].sum()) for c in range(1, 10)], 'pixels per code differ'


def part(m, sc, y):
    """(sums [8 x cells] of blocks 12-19, ndays [8], valid [cells]) of one model, scenario and year, or None."""
    if y <= 2025 or y >= 2041:
        fl, pdir, b0 = F, parts, OLD0
    else:
        fl, pdir, b0 = F2, parts2, NEW0
    if str(y) not in fl[m][sc]['files']:
        assert y in fl[m][sc]['missing'], (m, sc, y)
        return None
    r = np.load(os.path.join(pdir, m, f'{sc}_{y}.npz'))
    assert r['key'] == fl[m][sc]['files'][str(y)]['key'], (m, sc, y, 'file key')
    i = BLOCKS - b0
    assert i.min() >= 0 and i.max() < r['sums'].shape[0], (m, sc, y, r['sums'].shape)
    return r['sums'][i], r['ndays'][i], r['valid']


valid = None
report = []
for sc in SCEN:
    models = sorted({k[0] for k in per if k[1] == sc})
    rows = []
    worst = 0.0
    for m in models:
        Y = {}
        for y in YEARS:
            run = 'historical' if y <= HISTLAST else sc
            p = part(m, run, y)
            if p is None:
                continue
            S, N, v = p
            if valid is None:
                valid = v.copy()
            assert np.array_equal(v, valid), (m, run, y, 'cells with a value differ')
            assert (N > 0).all(), (m, run, y, 'a block without days', N)
            Y[y] = (S, N)
        if sc == 'ssp245' and m == 'HadGEM3-GC31-MM':
            assert all(y <= 2014 for y in Y), 'HadGEM3-GC31-MM: SSP2-4.5 years found'
        wv = w * valid
        for c in range(1, 10):
            for i, k in enumerate(BLOCKS):
                vals = {}
                for y, (S, N) in Y.items():
                    vals[y] = (np.sum(wv[c - 1] * S[i]) / (wv[c - 1].sum() * N[i]), int(N[i]))
                    rows.append((m, sc, c, int(k), y, vals[y][0], vals[y][1]))
                tb, tf, nb, nf = per[(m, sc, c, int(k))]
                for (y0, y1, ref, nref) in ((2003, 2025, tb, nb), (2041, 2060, tf, nf)):
                    ys = [y for y in vals if y0 <= y <= y1]
                    n = sum(vals[y][1] for y in ys)
                    if nref == 0:
                        assert n == 0, (m, sc, c, k, y0, 'days where the period table has none')
                        continue
                    mean = sum(vals[y][0] * vals[y][1] for y in ys) / n
                    assert n == nref, (m, sc, c, k, y0, n, nref)
                    d = abs(mean - ref)
                    worst = max(worst, d)
                    assert d < 1e-4, (m, sc, c, k, y0, mean, ref)
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, f'alb_cmip6_tas_years_{sc}.csv'), 'w', newline='') as fo:
        fo.write('model,scenario,code,block,year,tas_K,n_days\n')
        for r in rows:
            fo.write(f'{r[0]},{r[1]},{r[2]},{r[3]},{r[4]},{r[5]:.6f},{r[6]}\n')
    yrs = sorted({r[4] for r in rows})
    report.append(f'{sc}: {len(models)} models, {len(rows)} rows, years {yrs[0]}-{yrs[-1]} ({len(yrs)}), blocks '
                  f'{BLOCKS[0]}-{BLOCKS[-1]}; largest difference of the yearly means from the period tables '
                  f'{worst:.2e} K (days equal)')
print('\n'.join(report))
