"""Independent check of the CMIP6 tables of 2 Nov 2026 (cmip6_assemble_2031_2050.py) for stage 2h of alb_eda.m. Every
value of the period tables alb_cmip6_tas_<scenario>_2031-2050.csv and _2041-2060.csv (blocks 5-37) and of the yearly
tables alb_cmip6_tas_years_<scenario>.csv (blocks 12-19, 2003-2060) is rebuilt another way from the per-file block sums
of cmip6_blocks.py:
  - each 1-km pixel of codes 1-9 takes the 0.25-degree cell that holds its centre, found from the grid's own latitude
    and longitude rasters (static_lat_deg.tif, static_lon_deg.tif; the tables used pyproj), and a region's value is
    the mean over its pixels (a pixel-count matrix; checked against the literal mean over pixels on sampled files);
  - the folder each year is read from is fixed by the rule in src() below rather than searched, and the years
    2031-2040 of the yearly tables of SSP2-4.5 and SSP5-8.5 come from the reads of 27 Oct (the tables took them from
    those of 2 Nov);
  - the days of every block are worked out from each model's calendar (a 360-day calendar: day d goes to day
    round(365 d / 360), so some 8-day blocks get 7 days);
  - the rows present: a model without the scenario has -9999 and 0 future days in the period tables and only its
    2003-2014 rows in the yearly table; the pixel table's counts.
Written 2 Nov 2026 (thread "Alaska blue-sky albedo script review").
usage: python3 -I cmip6_check_2031_2050.py DIRS.json WEIGHTS.npz TABLEDIR static_ecoregion.tif static_lat_deg.tif
       static_lon_deg.tif
  DIRS.json: {"h525" | "h2637" | "n525" | "n2637" | "A" | "B" | "P": {"files": <file list of cmip6_list_files*.py>,
             "parts": <folder of <model>/<run>_<year>.npz>, "blocks": [first, last]}}"""
import sys, os, csv, json
from fractions import Fraction
import numpy as np, tifffile

fD, fW, tabdir, f_eco, f_lat, f_lon = sys.argv[1:7]
D = json.load(open(fD))
for d in D.values():
    d['F'] = json.load(open(d['files']))
    d['K'] = list(range(d['blocks'][0], d['blocks'][1] + 1))
SCEN = ['ssp126', 'ssp245', 'ssp370', 'ssp585']
PERIODS = [(2031, 2050), (2041, 2060)]
PB = list(range(5, 38))          # blocks of the period tables
YB = list(range(12, 20))         # blocks of the yearly tables
TOL_LL, TOL_PP = 2e-3, 2e-6      # K: lat/lon-raster cells (some pixels change cell); the pyproj cells (6 decimals)


def src(run_scen, year, kind):
    """the folders to read for a scenario's year (historical up to 2014): a list of names of DIRS.json"""
    old = run_scen in ('ssp245', 'ssp585')
    if year <= 2025 or year >= 2041:
        return ['h525', 'h2637'] if (old or year <= 2014) else ['n525', 'n2637']
    if 2031 <= year <= 2040:
        return ['P'] if (kind == 'years' and old) else ['A']
    assert kind == 'years', (run_scen, year, kind)        # 2026-2030: only in the yearly tables
    return ['P'] if old else ['B']


# pixels and cells
eco = tifffile.imread(f_eco)
lat = tifffile.imread(f_lat).astype(np.float64)
lon = tifffile.imread(f_lon).astype(np.float64)
m1 = (eco >= 1) & (eco <= 9)
code = eco[m1].astype(int)
prow = np.floor((lat[m1] + 60.0) / 0.25).astype(int)
pcol = np.floor(np.mod(lon[m1], 360.0) / 0.25).astype(int)
Wz = dict(np.load(fW))
key = {(int(r), int(c)): i for i, (r, c) in enumerate(zip(Wz['cells_row'], Wz['cells_col']))}
pidx = np.array([key.get((r, c), -1) for r, c in zip(prow, pcol)])
assert (pidx >= 0).all(), 'pixels outside the cells of weights.npz'
assert pidx.size == Wz['pix_cell'].size and np.array_equal(code, Wz['pix_code'])
nc = Wz['cells_row'].size
print(f'pixels {pidx.size}; the lat/lon rasters put {int((pidx != Wz["pix_cell"]).sum())} of them in another cell than '
      'pyproj')


def countMatrix(cells):
    M = np.zeros((9, nc))
    np.add.at(M, (code - 1, cells), 1.0)
    return M


WLL, WPP = countMatrix(pidx), countMatrix(Wz['pix_cell'])

hit = {round(Fraction(365 * d, 360)) for d in range(1, 361)}
SHORT360 = sorted({(d - 1) // 8 + 1 for d in sorted(set(range(1, 366)) - hit)})
print('360-day calendars: blocks a day short', SHORT360)

valid0 = [None]
cache = {}
nread = [0]
lit = {'n': 0, 'max': 0.0}
rng = np.random.default_rng(20261102)


def part(m, run, y, kind, blocks):
    """the block sums [len(blocks) x cells], days [len(blocks)] and calendar of a model's run and year, or None
    without a file; folders by src()"""
    ck = (m, run, y, kind, tuple(blocks))
    if ck in cache:
        return cache[ck]
    S = np.full((len(blocks), nc), np.nan)
    N = np.full(len(blocks), -1, dtype=np.int64)
    cal = set()
    have = []
    for nm in src(run, y, kind):
        d = D[nm]
        ent = d['F'].get(m, {}).get(run, {}).get('files', {})
        fp = os.path.join(d['parts'], m, f'{run}_{y}.npz')
        if str(y) not in ent:
            assert not os.path.exists(fp), ('a part without a file in its list', fp)
            have.append(False)
            continue
        assert os.path.exists(fp), ('missing part', fp)
        z = np.load(fp)
        nread[0] += 1
        assert str(z['key']) == ent[str(y)]['key'], (fp, str(z['key']))
        assert z['sums'].shape == (len(d['K']), nc) and z['ndays'].shape == (len(d['K']),), fp
        if valid0[0] is None:
            valid0[0] = z['valid'].copy()
        assert np.array_equal(z['valid'], valid0[0]), fp
        cal.add(str(z['calendar']))
        for i, k in enumerate(blocks):
            if k in d['K']:
                j = d['K'].index(k)
                S[i] = z['sums'][j]
                N[i] = z['ndays'][j]
        have.append(True)
        # the count matrix against the literal mean over the pixels, on a sample of files
        if rng.random() < 0.02:
            j = int(rng.integers(len(d['K'])))
            for c in range(1, 10):
                sel = (code == c) & z['valid'][pidx]
                a = float(np.mean(z['sums'][j][pidx[sel]]))
                b = float((WLL[c - 1] * z['valid']) @ z['sums'][j] / (WLL[c - 1] * z['valid']).sum())
                lit['max'] = max(lit['max'], abs(a - b) / max(abs(a), 1.0))
                lit['n'] += 1
    assert all(have) or not any(have), ('a year in some folders only', m, run, y)
    if not any(have):
        cache[ck] = None
        return None
    assert (N >= 0).all(), ('blocks not in the folders', m, run, y, blocks)
    assert len(cal) == 1, (m, run, y, cal)
    cal = cal.pop()
    exp = np.array([7 if (cal == '360_day' and k in SHORT360) else 8 for k in blocks])
    assert np.array_equal(N, exp), ('days not as the calendar implies', m, run, y, cal, N, exp)
    cache[ck] = (S, N, cal)
    return cache[ck]


def regions(S, N):
    """[9 x blocks] region means (K) with both cell lookups"""
    v = valid0[0].astype(float)
    T = S / N[:, None]
    a = (WLL * v) @ T.T / (WLL * v).sum(1, keepdims=True)
    b = (WPP * v) @ T.T / (WPP * v).sum(1, keepdims=True)
    return a, b


def runOf(y, sc):
    return 'historical' if y <= 2014 else sc


def readCsv(fp, hdr):
    with open(fp, newline='') as fh:
        rd = csv.reader(fh)
        h = next(rd)
        assert h == hdr, (fp, h)
        return [r for r in rd]


maxd = {'period_ll': 0.0, 'period_pp': 0.0, 'years_ll': 0.0, 'years_pp': 0.0}
nval = {'period': 0, 'years': 0}
for sc in SCEN:
    PT = {}
    for (f0, f1) in PERIODS:
        fp = os.path.join(tabdir, f'alb_cmip6_tas_{sc}_{f0}-{f1}.csv')
        tab = {}
        for r in readCsv(fp, ['model', 'scenario', 'code', 'block', 'tas_base_K', 'tas_future_K', 'n_base_days',
                              'n_future_days']):
            k = (r[0], int(r[2]), int(r[3]))
            assert r[1] == sc and k not in tab, (fp, r)
            tab[k] = (float(r[4]), float(r[5]), int(r[6]), int(r[7]))
        PT[(f0, f1)] = tab
    models = sorted({k[0] for k in PT[PERIODS[0]]})
    for per, tab in PT.items():
        assert set(tab) == {(m, c, k) for m in models for c in range(1, 10) for k in PB}, (sc, per, 'rows')
    fy = os.path.join(tabdir, f'alb_cmip6_tas_years_{sc}.csv')
    TY = {}
    for r in readCsv(fy, ['model', 'scenario', 'code', 'block', 'year', 'tas_K', 'n_days']):
        k = (r[0], int(r[2]), int(r[3]), int(r[4]))
        assert r[1] == sc and k not in TY, (fy, r)
        TY[k] = (float(r[5]), int(r[6]))
    expKeys = set()
    nm = 0
    for m in models:
        cache.clear()                       # one model at a time (the parts of every model would not fit in memory)
        # the period tables
        for (f0, f1), tab in PT.items():
            acc = {}
            for per, yrs in (('base', range(2003, 2026)), ('fut', range(f0, f1 + 1))):
                St = np.zeros((len(PB), nc))
                Nt = np.zeros(len(PB), dtype=np.int64)
                for y in yrs:
                    p = part(m, runOf(y, sc), y, 'period', PB)
                    if p is None:
                        continue
                    St += p[0]
                    Nt += p[1]
                acc[per] = (St, Nt)
            got = np.array([[tab[(m, c, k)] for k in PB] for c in range(1, 10)])     # [9 x blocks x 4]
            for q, per in enumerate(('base', 'fut')):
                St, Nt = acc[per]
                assert np.array_equal(got[:, :, 2 + q], np.tile(Nt, (9, 1))), (sc, f0, m, per, 'days')
                if (Nt == 0).all():
                    assert (got[:, :, q] == -9999).all(), (sc, f0, m, per)
                    assert per == 'fut', (sc, f0, m, 'a model without baseline days')
                    continue
                assert (Nt > 0).all(), (sc, f0, m, per, Nt)
                a, b = regions(St, Nt.astype(float))
                dl, dp = np.abs(got[:, :, q] - a).max(), np.abs(got[:, :, q] - b).max()
                assert dl < TOL_LL and dp < TOL_PP, (sc, f0, m, per, dl, dp)
                maxd['period_ll'] = max(maxd['period_ll'], dl)
                maxd['period_pp'] = max(maxd['period_pp'], dp)
                nval['period'] += a.size
        # the yearly table
        has = False
        for y in range(2003, 2061):
            p = part(m, runOf(y, sc), y, 'years', YB)
            if p is None:
                continue
            has = has or y >= 2015
            S, N, cal = p
            a, b = regions(S, N.astype(float))
            got = np.array([[TY[(m, c, k, y)][0] for k in YB] for c in range(1, 10)])
            dn = np.array([[TY[(m, c, k, y)][1] for k in YB] for c in range(1, 10)])
            assert np.array_equal(dn, np.tile(N, (9, 1))), (fy, m, y, 'days')
            dl, dp = np.abs(got - a).max(), np.abs(got - b).max()
            assert dl < TOL_LL and dp < TOL_PP, (fy, m, y, dl, dp)
            maxd['years_ll'] = max(maxd['years_ll'], dl)
            maxd['years_pp'] = max(maxd['years_pp'], dp)
            nval['years'] += a.size
            expKeys |= {(m, c, k, y) for c in range(1, 10) for k in YB}
        nm += has
    assert set(TY) == expKeys, (fy, 'rows', len(TY), len(expKeys))
    print(f'{sc}: 2031-2050 and 2041-2060 tables of {len(models)} models ({sum(len(t) for t in PT.values())} rows) '
          f'and the yearly table ({nm} models with the scenario, {len(TY)} rows) rebuilt', flush=True)

print(f'period tables: {nval["period"]} values, largest difference {maxd["period_ll"]:.1e} K with the lat/lon-raster '
      f'cells, {maxd["period_pp"]:.1e} K with the pyproj cells')
print(f'yearly tables: {nval["years"]} values, largest difference {maxd["years_ll"]:.1e} K with the lat/lon-raster '
      f'cells, {maxd["years_pp"]:.1e} K with the pyproj cells')
print(f'count matrix vs literal mean over pixels: {lit["n"]} region values of sampled files, largest relative '
      f'difference {lit["max"]:.1e}')
P = {r['code']: r for r in csv.DictReader(open(os.path.join(tabdir, 'alb_cmip6_pixels.csv'), newline=''))}
for c in range(1, 10):
    assert int(P[str(c)]['pixels']) == int((code == c).sum()), P[str(c)]
    assert int(P[str(c)]['pixels_with_tas']) == int(((code == c) & valid0[0][pidx]).sum()), P[str(c)]
print('pixel table agrees; part files read:', nread[0])
print('CHECK_2031_2050_PASSED')
