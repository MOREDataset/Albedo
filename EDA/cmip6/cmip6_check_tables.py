"""Independent check of the stage 2e CMIP6 tables written by cmip6_assemble.py. Rebuilds every row from the per-file block
sums of cmip6_blocks.py another way: each 1-km pixel of codes 1-9 takes the block mean of the 0.25-degree cell that
holds its centre, found from the grid's own latitude/longitude rasters (static_lat_deg.tif, static_lon_deg.tif; not
pyproj), and a region's value is the plain mean over its pixels; the years of each period are written out here.
Also checks the day counts expected from each model's calendar and the pixel table.
usage: python3 -I cmip6_check_tables.py FILES.json WEIGHTS.npz PARTSDIR TABLEDIR static_ecoregion.tif static_lat_deg.tif static_lon_deg.tif
27 Oct 2026: the blocks checked are those of the per-file block sums in PARTSDIR, set by the environment variable
CMIP6_BLOCKS as for cmip6_blocks.py (default '5,25'); the table may hold more blocks (blocks 5-37 since 27 Oct). The
blocks a 360-day calendar leaves a day short are worked out from its rule (day d goes to day round(365 d / 360)) instead
of being listed."""
import sys, os, csv, json
from fractions import Fraction
import numpy as np, tifffile
B0, B1 = map(int, os.environ.get('CMIP6_BLOCKS', '5,25').split(','))
fF, fW, parts, tabdir, f_eco, f_lat, f_lon = sys.argv[1:8]
F = json.load(open(fF))
eco = tifffile.imread(f_eco); lat = tifffile.imread(f_lat).astype(np.float64); lon = tifffile.imread(f_lon).astype(np.float64)
m1 = (eco >= 1) & (eco <= 9)
code = eco[m1].astype(int); la = lat[m1]; lo = np.mod(lon[m1], 360.0)
prow = np.floor((la + 60.0) / 0.25).astype(int); pcol = np.floor(lo / 0.25).astype(int)
# block sums are stored per cell of weights.npz; find each pixel's cell there by (row, col)
Wz = dict(np.load(fW))
key = {(int(r), int(c)): i for i, (r, c) in enumerate(zip(Wz['cells_row'], Wz['cells_col']))}
pidx = np.array([key.get((r, c), -1) for r, c in zip(prow, pcol)])
nmiss = int((pidx < 0).sum())
nflip = int((pidx != Wz['pix_cell']).sum()) if pidx.size == Wz['pix_cell'].size else -1
print(f'pixels {pidx.size}; cell from the lat/lon rasters differs from pyproj for {nflip} pixels; not among the cells: {nmiss}')
assert nmiss == 0
rows = {}
for sc in os.environ.get('CMIP6_SCEN', 'ssp245,ssp585').split(','):   # 27 Oct 2026 evening: env CMIP6_SCEN
    with open(os.path.join(tabdir, f'alb_cmip6_tas_{sc}.csv'), newline='') as fh:
        rd = csv.reader(fh)
        hdr = next(rd)
        assert hdr == ['model', 'scenario', 'code', 'block', 'tas_base_K', 'tas_future_K', 'n_base_days', 'n_future_days'], hdr
        for r in rd:
            k = (r[0], r[1], int(r[2]), int(r[3]))
            assert k not in rows, k
            rows[k] = (float(r[4]), float(r[5]), int(r[6]), int(r[7]))
models = sorted({k[0] for k in rows})
print('models in the tables:', len(models), 'rows', len(rows))
BASE = [('historical', y) for y in range(2003, 2015)]
maxd = 0.0; nchk = 0; cal_of = {}; maxd2 = [0.0]
valid0 = None
for sc in os.environ.get('CMIP6_SCEN', 'ssp245,ssp585').split(','):   # 27 Oct 2026 evening: env CMIP6_SCEN
    for m in models:
        if not any(k[0] == m and k[1] == sc for k in rows):
            continue
        val = {}
        for per, lst in (('base', BASE + [(sc, y) for y in range(2015, 2026)]), ('future', [(sc, y) for y in range(2041, 2061)])):
            S = 0; N = 0
            for s_, y in lst:
                fp = os.path.join(parts, m, f'{s_}_{y}.npz')
                if not os.path.exists(fp):
                    assert str(y) not in F[m][s_]['files'], f'missing part {fp}'
                    continue
                z = np.load(fp)
                cal_of.setdefault(m, set()).add(str(z['calendar']))
                if valid0 is None:
                    valid0 = z['valid']
                assert np.array_equal(z['valid'], valid0)
                S = S + z['sums']; N = N + z['ndays']
            val[per] = (S, N)
        for i, k in enumerate(range(B0, B1 + 1)):
            for c in range(1, 10):
                sel = (code == c) & valid0[pidx]
                got = rows[(m, sc, c, k)]
                exp = []
                for per in ('base', 'future'):
                    S, N = val[per]
                    if np.ndim(N) == 0 or N[i] == 0:
                        exp.append(-9999.0)
                    else:
                        exp.append(float(np.mean(S[i][pidx[sel]] / N[i])))
                        # the same with the pyproj cells of weights.npz: isolates the averaging from the cell lookup
                        sel2 = (code == c) & valid0[Wz['pix_cell']]
                        e2 = float(np.mean(S[i][Wz['pix_cell'][sel2]] / N[i]))
                        g2 = got[0] if per == 'base' else got[1]
                        maxd2[0] = max(maxd2[0], abs(g2 - e2))
                nb = int(val['base'][1][i]) if np.ndim(val['base'][1]) else 0
                nf = int(val['future'][1][i]) if np.ndim(val['future'][1]) else 0
                assert (got[2], got[3]) == (nb, nf), (m, sc, c, k, got, nb, nf)
                for g, e in zip(got[:2], exp):
                    d = abs(g - e)
                    maxd = max(maxd, d); nchk += 1
                    assert d < 2e-3, (m, sc, c, k, g, e)
# expected day counts per calendar; 360-day calendars: the 365-day days no 360-day day lands on (round half to even,
# as Python's round of a Fraction), and the 8-day blocks holding them
hit = {round(Fraction(365 * d, 360)) for d in range(1, 361)}
empty = sorted(set(range(1, 366)) - hit)
SHORT360 = sorted({(d - 1) // 8 + 1 for d in empty})
print('360-day calendars: days left empty', empty, '-> blocks a day short', SHORT360)
for (m, sc, c, k), (tb, tf, nb, nf) in rows.items():
    if not B0 <= k <= B1:
        continue
    cal = cal_of[m]
    assert len(cal) == 1, (m, cal)
    cal = next(iter(cal))
    short = cal == '360_day' and k in SHORT360
    yb = 12 + (11 if str(2015) in F[m][sc]['files'] else 0)
    yf = 20 if str(2041) in F[m][sc]['files'] else 0
    assert nb == (7 if short else 8) * yb and nf == (7 if short else 8) * yf, (m, sc, k, cal, nb, nf)
print(f'blocks {B0}-{B1}: {nchk} values rebuilt, max |difference| {maxd:.2e} K with the lat/lon rasters, {maxd2[0]:.2e} K with the pyproj cells (the tables round to 1e-6 K); day counts as each calendar implies '
      f'({sorted({(m, next(iter(c))) for m, c in cal_of.items()}, key=lambda x: x[1])})')
with open(os.path.join(tabdir, 'alb_cmip6_pixels.csv'), newline='') as fh:
    P = list(csv.DictReader(fh))
for p in P:
    c = int(p['code'])
    assert int(p['pixels']) == int((code == c).sum()), p
    assert int(p['pixels_with_tas']) == int(((code == c) & valid0[pidx]).sum()), p
print('pixel table agrees:', [(p['code'], p['pixels'], p['pixels_with_tas']) for p in P])
