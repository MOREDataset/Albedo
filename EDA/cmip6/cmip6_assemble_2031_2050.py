"""The CMIP6 tables of stage 2h of alb_eda.m for its temperature-scaled estimate of every year of 2031-2050
(E.whatIfYears = [2031 2050]), from the per-file block sums of cmip6_blocks.py (NEX-GDDP-CMIP6 v2.0 daily tas) read on
21 Oct, 27 Oct and 2 Nov 2026. Written 2 Nov 2026 (thread "Alaska blue-sky albedo script review").

usage: python3 -I cmip6_assemble_2031_2050.py SOURCES.json WEIGHTS.npz OLD OUT
  SOURCES.json  the block sums: a list of {"name", "files" (a file list of cmip6_list_files*.py), "parts" (its
                folder of <model>/<run>_<year>.npz), "blocks": [first, last], "years": [[first, last], ...] (the
                years read into that folder)}, in the order they are searched: the blocks of a model, run and year
                come from the first source whose years hold it, whose list has that file and whose blocks hold them
                (the file key of every part is checked against its list)
  WEIGHTS.npz   1-km pixels per ecoregion code and 0.25-degree cell (cmip6_weights.py)
  OLD           the tables of 27 Oct 2026: alb_cmip6_tas_<scenario>.csv (2041-2060, blocks 5-37), alb_cmip6_tas_years_
                ssp245.csv and _ssp585.csv (blocks 12-19, 2003-2060), alb_cmip6_pixels.csv
Writes to OUT:
  alb_cmip6_tas_<scenario>_2031-2050.csv  block means of the baseline 2003-2025 (historical runs to 2014, the
      scenario after) and of 2031-2050, blocks 5-37: the columns and rules of cmip6_assemble.py
  alb_cmip6_tas_<scenario>_2041-2060.csv  the same for 2041-2060: the tables of 27 Oct 2026 rebuilt (checked equal
      to them byte for byte), under the name stage 2h now reads (cmip6Table)
  alb_cmip6_tas_years_<scenario>.csv      the block means of every year 2003-2060, blocks 12-19 (model, scenario,
      code, block, year, tas_K, n_days): the format and rules of cmip6_assemble_years.py of 27 Oct 2026 (a year
      without a file: no row; years to 2014 from the historical run)
  alb_cmip6_pixels.csv                    copied unchanged
Models: those of the tables of 27 Oct 2026, in their order (CMCC-CM2-SR5 left out); a model without the scenario keeps
its period rows with 0 days (-9999), which stage 2h leaves out, and its historical rows in the yearly table.
Region mean of a block = the sum over the region's 1-km pixels whose 0.25-degree cell has a value of the cell's mean
over the block's days, divided by their number (cmip6_assemble.py).
Checks (the run stops on a failure): every part's file key equals its list's; the cells with a value are those of
every other file; every block has days; the rebuilt 2041-2060 tables equal those of 27 Oct byte for byte; the
2031-2050 tables hold the rows of those tables in their order with the same baseline columns, byte for byte; the
yearly tables of SSP2-4.5 and SSP5-8.5 equal those of 27 Oct byte for byte; the block sums of 2031-2040 read on 2 Nov
equal those read on 27 Oct (blocks 12-19) where both exist; for every model, code and block 12-19 the day-weighted mean
of the yearly values over 2003-2025, 2031-2050 and 2041-2060 equals the period tables (1e-4 K) with the same days."""
import sys, os, json, csv, hashlib
import numpy as np

fS, fW, old, out = sys.argv[1:5]
SCEN = ['ssp126', 'ssp245', 'ssp370', 'ssp585']
EXCLUDE = ['CMCC-CM2-SR5']
PERIOD_BLOCKS = np.arange(5, 38)               # blocks 5-37, as the tables of 27 Oct 2026
YEAR_BLOCKS = np.arange(12, 20)                # E.albTempTBlocks = 12:19
BASE = (2003, 2025)
HISTLAST = 2014
FUTURES = [(2031, 2050), (2041, 2060)]
YEARS = range(2003, 2061)
SRC = json.load(open(fS))
for s in SRC:
    s['F'] = json.load(open(s['files']))
    s['blocks'] = np.arange(s['blocks'][0], s['blocks'][1] + 1)
W = np.load(fW)
w = W['w'].astype(np.float64)                  # [9 x ncells]
valid = None
used = {}                                      # (source name, run) -> files used


def covers(src, m, run, y):
    return any(a <= y <= b for a, b in src['years']) and m in src['F'] and run in src['F'][m]


def listed(src, m, run, y):
    return covers(src, m, run, y) and str(y) in src['F'][m][run]['files']


def missing_everywhere(m, run, y):
    """True if a source whose years hold y has the model and run and lists the year as missing, and none lists it."""
    found = False
    for src in SRC:
        if covers(src, m, run, y):
            e = src['F'][m][run]
            if str(y) in e['files']:
                return False
            if y in e['missing']:
                found = True
    return found


def blocks_of(m, run, y, blocks):
    """(sums [len(blocks) x cells], ndays [len(blocks)]) of one file, the blocks taken source by source in SRC order;
    None if no source lists the file (checked to be missing)."""
    global valid
    S = np.full((blocks.size, w.shape[1]), np.nan); N = np.full(blocks.size, -1, np.int64)
    todo = np.ones(blocks.size, bool)
    for src in SRC:
        if not todo.any():
            break
        if not listed(src, m, run, y):
            continue
        take = todo & np.isin(blocks, src['blocks'])
        if not take.any():
            continue
        fp = os.path.join(src['parts'], m, f'{run}_{y}.npz')
        r = np.load(fp)
        assert str(r['key']) == src['F'][m][run]['files'][str(y)]['key'], (fp, 'file key')
        assert r['sums'].shape == (src['blocks'].size, w.shape[1]) and r['ndays'].shape == (src['blocks'].size,), fp
        if valid is None:
            valid = r['valid'].copy()
        assert np.array_equal(r['valid'], valid), (fp, 'cells with a value differ')
        i = np.searchsorted(src['blocks'], blocks[take])
        S[take] = r['sums'][i]; N[take] = r['ndays'][i]
        todo &= ~take
        used.setdefault((src['name'], run), set()).add((m, y))
    if todo.all():
        assert missing_everywhere(m, run, y), (m, run, y, 'not read and not listed as missing')
        return None
    assert not todo.any(), (m, run, y, 'blocks not read', blocks[todo])
    assert (N > 0).all(), (m, run, y, 'a block without days', N)
    return S, N


def run_of(sc, y):
    return 'historical' if y <= HISTLAST else sc


def region_mean(S_i, N_i, c, wv):
    return np.sum(wv[c - 1] * S_i) / (wv[c - 1].sum() * N_i)


def period_rows(sc, models, fut):
    """The rows of alb_cmip6_tas_<sc>.csv for the baseline and the future years fut (cmip6_assemble.py)."""
    rows = []
    for m in models:
        acc = {}
        for p, years in (('base', range(BASE[0], BASE[1] + 1)), ('future', range(fut[0], fut[1] + 1))):
            S = np.zeros((PERIOD_BLOCKS.size, w.shape[1])); N = np.zeros(PERIOD_BLOCKS.size, np.int64)
            for y in years:
                r = blocks_of(m, run_of(sc, y), y, PERIOD_BLOCKS)
                if r is None:
                    continue
                S += r[0]; N += r[1]
            acc[p] = (S, N)
        wv = w * valid
        for c in range(1, 10):
            for i, k in enumerate(PERIOD_BLOCKS):
                v = {p: (region_mean(S[i], N[i], c, wv) if N[i] > 0 else -9999.0) for p, (S, N) in acc.items()}
                rows.append(f'{m},{sc},{c},{int(k)},{v["base"]:.6f},{v["future"]:.6f},{int(acc["base"][1][i])},'
                            f'{int(acc["future"][1][i])}\n')
    return rows


HDR = 'model,scenario,code,block,tas_base_K,tas_future_K,n_base_days,n_future_days\n'
HDRY = 'model,scenario,code,block,year,tas_K,n_days\n'
os.makedirs(out, exist_ok=True)
report = []
period = {}                                    # (sc, fut) -> {(m, c, k): (tb, tf, nb, nf)}
for sc in SCEN:
    oldtxt = open(os.path.join(old, f'alb_cmip6_tas_{sc}.csv'), newline='').read()
    oldrows = oldtxt.split('\n')[1:-1]
    models = []
    for ln in oldrows:                         # the models of 27 Oct in their order
        if ln.split(',')[0] not in models:
            models.append(ln.split(',')[0])
    assert not set(models) & set(EXCLUDE) and len(oldrows) == len(models) * 9 * PERIOD_BLOCKS.size, sc
    for fut in FUTURES:
        rows = period_rows(sc, models, fut)
        txt = HDR + ''.join(rows)
        fn = f'alb_cmip6_tas_{sc}_{fut[0]}-{fut[1]}.csv'
        if fut == (2041, 2060):
            assert txt == oldtxt, (sc, 'the rebuilt 2041-2060 table differs from that of 27 Oct')
        else:
            for a, b in zip(rows, oldrows):    # same rows and baseline columns as the table of 27 Oct
                fa = a.rstrip('\n').split(','); fb = b.split(',')
                assert fa[:5] == fb[:5] and fa[6] == fb[6], (sc, fut, a, b)
            assert len(rows) == len(oldrows), sc
        open(os.path.join(out, fn), 'w', newline='').write(txt)
        P = {}
        for ln in rows:
            f = ln.rstrip('\n').split(',')
            P[(f[0], int(f[2]), int(f[3]))] = (float(f[4]), float(f[5]), int(f[6]), int(f[7]))
        period[(sc, fut)] = P
        nf = [v[3] for v in P.values()]
        report.append(f'{fn}: {len(models)} models, {len(rows)} rows, future days per block {min(nf)}-{max(nf)}'
                      + (' (equal to the table of 27 Oct byte for byte)' if fut == (2041, 2060) else
                         ' (baseline columns equal to the tables of 27 Oct)'))
    # ---------- the yearly table ----------
    lines = [HDRY]
    worst = {fut: 0.0 for fut in [BASE] + FUTURES}
    for m in sorted(models):                   # the order of cmip6_assemble_years.py
        Y = {}
        for y in YEARS:
            r = blocks_of(m, run_of(sc, y), y, YEAR_BLOCKS)
            if r is not None:
                Y[y] = r
        wv = w * valid
        for c in range(1, 10):
            for i, k in enumerate(YEAR_BLOCKS):
                vals = {}
                for y, (S, N) in Y.items():
                    vals[y] = (region_mean(S[i], N[i], c, wv), int(N[i]))
                    lines.append(f'{m},{sc},{c},{int(k)},{y},{vals[y][0]:.6f},{vals[y][1]}\n')
                for per in [BASE] + FUTURES:   # the yearly values against the period tables
                    P = period[(sc, FUTURES[0])] if per == BASE else period[(sc, per)]
                    tb, tf, nb, nf = P[(m, c, int(k))]
                    ref, nref = (tb, nb) if per == BASE else (tf, nf)
                    ys = [y for y in vals if per[0] <= y <= per[1]]
                    n = sum(vals[y][1] for y in ys)
                    assert n == nref, (sc, m, c, k, per, n, nref)
                    if nref == 0:
                        continue
                    mean = sum(vals[y][0] * vals[y][1] for y in ys) / n
                    worst[per] = max(worst[per], abs(mean - ref))
                    assert abs(mean - ref) < 1e-4, (sc, m, c, k, per, mean, ref)
    txt = ''.join(lines)
    open(os.path.join(out, f'alb_cmip6_tas_years_{sc}.csv'), 'w', newline='').write(txt)
    same = ''
    fo = os.path.join(old, f'alb_cmip6_tas_years_{sc}.csv')
    if os.path.exists(fo):
        assert txt == open(fo, newline='').read(), (sc, 'the yearly table differs from that of 27 Oct')
        same = ' (equal to the table of 27 Oct byte for byte)'
    yrs = sorted({int(ln.split(',')[4]) for ln in lines[1:]})
    report.append(f'alb_cmip6_tas_years_{sc}.csv: {len(models)} models, {len(lines) - 1} rows, years {yrs[0]}-{yrs[-1]}'
                  f'{same}; largest difference of the day-weighted yearly means from the period tables: '
                  + ', '.join(f'{p[0]}-{p[1]} {d:.1e} K' for p, d in worst.items()) + ' (days equal)')
# the block sums of 2031-2040 read on 2 Nov against those read on 27 Oct (blocks 12-19, SSP2-4.5 and SSP5-8.5)
new = [s for s in SRC if s['name'] == 'runA'][0]
prj = [s for s in SRC if s['name'] == 'proj27oct'][0]
nd = 0; worst = 0.0
for m in new['F']:
    for sc in ('ssp245', 'ssp585'):
        for y in range(2031, 2041):
            if not (listed(new, m, sc, y) and listed(prj, m, sc, y)):
                assert not listed(new, m, sc, y) and not listed(prj, m, sc, y), (m, sc, y, 'listed in one run only')
                continue
            a = np.load(os.path.join(new['parts'], m, f'{sc}_{y}.npz'))
            b = np.load(os.path.join(prj['parts'], m, f'{sc}_{y}.npz'))
            assert str(a['key']) == str(b['key']), (m, sc, y)
            i = np.searchsorted(new['blocks'], prj['blocks'])
            assert np.array_equal(a['ndays'][i], b['ndays']) and np.array_equal(a['valid'], b['valid']), (m, sc, y)
            d = np.nanmax(np.abs(a['sums'][i] - b['sums']))
            worst = max(worst, d); nd += 1
            assert d <= 1e-9 * np.nanmax(np.abs(b['sums'])), (m, sc, y, d)
report.append(f'block sums of 2031-2040 read on 2 Nov vs on 27 Oct (blocks 12-19): {nd} files, largest difference '
              f'{worst:.1e} K day')
pt = open(os.path.join(old, 'alb_cmip6_pixels.csv'), newline='').read()
open(os.path.join(out, 'alb_cmip6_pixels.csv'), 'w', newline='').write(pt)
for (name, run), mys in sorted(used.items()):
    yrs = sorted({y for _, y in mys})
    report.append(f'used {name} {run}: {len(mys)} files, years {yrs[0]}-{yrs[-1]}')
print('\n'.join(report))
for fn in sorted(os.listdir(out)):
    print(hashlib.md5(open(os.path.join(out, fn), 'rb').read()).hexdigest(), fn)
