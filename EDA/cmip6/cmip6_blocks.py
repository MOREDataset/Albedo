"""8-day block sums of NEX-GDDP-CMIP6 v2.0 daily tas over the 0.25-degree cells of the albedo analysis grid, read
straight from the public S3 bucket (s3://nex-gddp-cmip6, over HTTPS) by range requests of the HDF5 chunks that hold the
days of blocks 5-25. Nothing is kept on disk except the small per-file sums. Written 21 Oct 2026 for stage 2e of
alb_eda.m (thread "Replacing RQ3: temperature sensitivity + CMIP6 what-if").

usage: python3 -I cmip6_blocks.py FILES.json WEIGHTS.npz OUTDIR NPROC MODEL [MODEL ...]   (MODEL 'all' = every model)
       python3 -I cmip6_blocks.py --verify FILES.json WEIGHTS.npz WORKDIR MODEL SCENARIO YEAR
Per file (model, scenario, year) writes OUTDIR/<model>/<scenario>_<year>.npz with
  sums [21 x ncells] float64: per block 5-25, the sum of the day values of tas (K) of each cell of WEIGHTS (0 where the
        cell has no value), ndays [21]: the days of each block in the file, valid [ncells]: cells with a value,
  calendar, ntime, key.
Calendar of the analysis: 365 days, block k = days 8k-7..8k; each value's day comes from its time value (a file may
lack days: IITM-ESM lacks 1 January every fifth year). Real calendars (standard, gregorian, proleptic_gregorian) lose
29 February; noleap/365_day as they are; 360_day: day d (1-360) goes to day round(365 d / 360) (round half to even;
xarray's convert_calendar(align_on='year') rule), which leaves 5 days of the 365 empty."""
import sys, os, re, json, time, zlib, calendar as pycal, datetime, threading, traceback
from concurrent.futures import ThreadPoolExecutor
from multiprocessing import Pool
import numpy as np

B = 'https://nex-gddp-cmip6.s3-us-west-2.amazonaws.com/'
BLOCK_FIRST, BLOCK_LAST = map(int, os.environ.get('CMIP6_BLOCKS', '5,25').split(','))   # 8-day blocks read (26 Oct 2026: env CMIP6_BLOCKS, e.g. '26,37'; default the blocks of 21 Oct)
NB = BLOCK_LAST - BLOCK_FIRST + 1
NY, NX = 600, 1440
R0, R1, C0, C1 = 457, 526, 767, 921            # rows/cols of the grid holding every cell of WEIGHTS (checked below)
MISSING = np.float32(1e20)                     # fill value of tas (float32)
SPAN_BYTES = 16_000_000                        # bytes per range request
THREADS_PER_FILE = 4
RETRIES = 4
REAL = ('standard', 'gregorian', 'proleptic_gregorian')
NOLEAP = ('noleap', '365_day')


def doy365(cal, year, ref, tv):
    """Day of the 365-day analysis year (1-365) of each time value of a one-year file (0 = left out: 29 February),
    from the time values themselves, so a file may lack days (IITM-ESM lacks 1 January every fifth year); also the
    0-based days of the model's year that the file lacks."""
    frac = tv - np.floor(tv)
    assert np.unique(frac).size == 1 and frac[0] in (0.0, 0.5), 'time values not all at 00:00 or all at 12:00'
    step = np.diff(tv)
    assert np.all(step >= 1.0) and np.all(step == np.round(step)), 'time not increasing by whole days'
    dd = np.floor(tv).astype(np.int64) - time0_expected(cal, year, ref)       # 0-based day of the model's year
    ny = {**{c: 366 if pycal.isleap(year) else 365 for c in REAL}, **{c: 365 for c in NOLEAP}, '360_day': 360}[cal]
    assert dd.min() >= 0 and dd.max() < ny, (cal, year, int(dd.min()), int(dd.max()))
    if cal in REAL:
        d = np.where(dd < 59, dd + 1, np.where(dd == 59, 0, dd)) if ny == 366 else dd + 1   # dd 59 = 29 February
    elif cal in NOLEAP:
        d = dd + 1
    else:
        d = np.round(365.0 * (dd + 1) / 360.0).astype(np.int64)          # numpy rounds half to even
        assert np.unique(d).size == d.size
    assert d.max() <= 365
    return d, np.setdiff1d(np.arange(ny), dd)


def time0_expected(cal, year, ref):
    """Time value (days since 1 January of year ref) of 1 January of year, in the file's calendar."""
    if cal in REAL:
        if cal != 'proleptic_gregorian' and ref < 1583:
            raise ValueError(f'mixed Julian/Gregorian calendar with reference year {ref} not handled')
        return (datetime.date(year, 1, 1) - datetime.date(ref, 1, 1)).days
    if cal in NOLEAP:
        return 365 * (year - ref)
    if cal == '360_day':
        return 360 * (year - ref)
    raise ValueError(cal)


def s(v):
    return v.decode() if isinstance(v, (bytes, np.bytes_)) else str(v)


_loc = threading.local()


def session():
    import requests
    if getattr(_loc, 's', None) is None:
        _loc.s = requests.Session()
    return _loc.s


def get_range(url, a, b):
    """Bytes a..b (inclusive) of url; retries only network errors and HTTP 5xx, then raises."""
    import requests
    for attempt in range(RETRIES + 1):
        try:
            r = session().get(url, headers={'Range': f'bytes={a}-{b}'}, timeout=300)
            if r.status_code >= 500:
                raise requests.HTTPError(f'HTTP {r.status_code}')
            assert r.status_code == 206, (url, r.status_code)
            buf = r.content
            assert len(buf) == b - a + 1, (url, a, b, len(buf))
            return buf
        except (requests.ConnectionError, requests.Timeout, requests.HTTPError, requests.exceptions.ChunkedEncodingError):
            if attempt == RETRIES:
                raise
            time.sleep(2 ** (attempt + 1))


def file_layout(url, year):
    """Metadata and chunk index of one file, with checks of everything the decoder assumes."""
    import fsspec, h5py
    fs = fsspec.filesystem('https')
    for attempt in range(RETRIES + 1):
        try:
            with fs.open(url, 'rb', block_size=2**20, cache_type='readahead') as f, h5py.File(f, 'r') as h:
                d = h['tas']
                nt = d.shape[0]
                assert d.shape == (nt, NY, NX) and d.dtype == np.dtype('<f4') and d.chunks == (1, NY, NX), (d.shape, d.dtype, d.chunks)
                pl = d.id.get_create_plist()
                filt = [pl.get_filter(i)[:3] for i in range(pl.get_nfilters())]
                assert [x[0] for x in filt] == [2, 1] and tuple(filt[0][2]) == (4,), filt   # shuffle(4 bytes), then deflate
                assert not d.fletcher32 and d.scaleoffset is None
                assert np.float32(d.fillvalue) == MISSING and np.float32(np.ravel(d.attrs['missing_value'])[0]) == MISSING
                assert s(d.attrs['units']) == 'K', d.attrs['units']
                lat, lon = h['lat'][:], h['lon'][:]
                assert np.abs(lat - (-59.875 + 0.25 * np.arange(NY))).max() < 1e-6, 'lat grid'
                assert np.abs(lon - (0.125 + 0.25 * np.arange(NX))).max() < 1e-6, 'lon grid'
                tv = h['time'][:]
                cal = s(h['time'].attrs['calendar'])
                units = s(h['time'].attrs['units'])
                mu = re.fullmatch(r'days since (\d{1,4})-0?1-0?1(?:[ T]0?0:0?0(?::0?0(?:\.0*)?)?)?', units)
                assert mu, units                     # days since 1 January of some year, 00:00 (any spelling)
                ref = int(mu.group(1))
                info = [d.id.get_chunk_info(i) for i in range(d.id.get_num_chunks())]
                version = s(h.attrs.get('version', 'none'))
            break
        except (OSError, ConnectionError, TimeoutError) as e:     # fsspec/aiohttp network errors surface as OSError
            if attempt == RETRIES:
                raise
            time.sleep(2 ** (attempt + 1))
    assert tv.size == nt
    doy, absent = doy365(cal, year, ref, tv)
    assert len(info) == nt and all(c.filter_mask == 0 and c.chunk_offset[1:] == (0, 0) for c in info)
    off = np.zeros(nt, np.int64); size = np.zeros(nt, np.int64)
    for c in info:
        off[c.chunk_offset[0]] = c.byte_offset; size[c.chunk_offset[0]] = c.size
    assert (size > 0).all()
    return dict(nt=nt, cal=cal, off=off, size=size, version=version, units=units, doy=doy, absent=absent)


def decode(buf):
    """One chunk (one day, the whole grid): inflate, then undo the 4-byte shuffle on the rows/cols of the box only."""
    raw = zlib.decompress(buf)
    assert len(raw) == 4 * NY * NX
    planes = np.frombuffer(raw, np.uint8).reshape(4, NY, NX)[:, R0:R1, C0:C1]
    return np.ascontiguousarray(np.moveaxis(planes, 0, -1)).view('<f4')[..., 0]    # [rows x cols] float32 (K)


def process(task):
    """task = (model, scenario, year, key, outfile, cells_r, cells_c, keep_days): the block sums of one file."""
    model, sc, year, key, outfile, cr, cc, keep = task
    url = B + key
    t = time.time()
    L = file_layout(url, year)
    doy = L['doy']
    blk = np.where(doy > 0, (doy - 1) // 8 + 1, 0)
    need = np.flatnonzero((blk >= BLOCK_FIRST) & (blk <= BLOCK_LAST))
    # contiguous runs of needed chunk indices, cut into spans of about SPAN_BYTES
    spans, cur = [], [need[0]]
    for j in need[1:]:
        a = L['off'][cur[0]]
        if j == cur[-1] + 1 and L['off'][j] + L['size'][j] - a <= SPAN_BYTES:
            cur.append(j)
        else:
            spans.append(cur); cur = [j]
    spans.append(cur)

    def fetch(sp):
        a, b = L['off'][sp[0]], L['off'][sp[-1]] + L['size'][sp[-1]] - 1
        buf = get_range(url, int(a), int(b))
        return [(j, decode(buf[L['off'][j] - a: L['off'][j] - a + L['size'][j]])) for j in sp]

    with ThreadPoolExecutor(THREADS_PER_FILE) as ex:
        days = dict(x for r in ex.map(fetch, spans) for x in r)
    assert sorted(days) == need.tolist()
    v0 = days[need[0]]
    valid_box = v0 < 1e19
    sums = np.zeros((NB, cr.size)); nd = np.zeros(NB, np.int64)
    kept = {}
    for j in need:
        x = days[j]
        assert not np.isnan(x).any(), (key, j, 'NaN')
        vb = x < 1e19
        assert np.array_equal(vb, valid_box), (key, j, 'land mask changes between days')
        assert (x[vb] > 150).all() and (x[vb] < 350).all(), (key, j, x[vb].min(), x[vb].max())
        assert (x[~vb] == MISSING).all(), (key, j, 'missing cells not 1e20')
        b = blk[j] - BLOCK_FIRST
        sums[b] += np.where(vb[cr, cc], x[cr, cc], 0.0)
        nd[b] += 1
        if keep:
            kept[int(j)] = x
    res = dict(sums=sums, ndays=nd, valid=valid_box[cr, cc], calendar=L['cal'], ntime=L['nt'], key=key, units=L['units'],
               absent=L['absent'],
               version=L['version'], nbytes=int(sum(L['off'][sp[-1]] + L['size'][sp[-1]] - L['off'][sp[0]] for sp in spans)),
               seconds=time.time() - t)
    if outfile:
        os.makedirs(os.path.dirname(outfile), exist_ok=True)
        tmp = outfile + '.tmp.npz'
        np.savez(tmp, **res)
        os.replace(tmp, outfile)
    if keep:
        res['kept'] = kept; res['blk'] = blk
    return res


def tasks_for(F, W, outdir, models):
    cr = W['cells_row'] - R0; cc = W['cells_col'] - C0
    assert cr.min() >= 0 and cr.max() < R1 - R0 and cc.min() >= 0 and cc.max() < C1 - C0, 'box too small'
    T = []
    for m in models:
        for sc in ('historical', 'ssp126', 'ssp245', 'ssp370', 'ssp585'):   # 27 Oct 2026 evening: SSP1-2.6, SSP3-7.0
            if sc not in F[m]:                 # 27 Oct 2026: a file list of the scenario years 2026-2040 only
                continue
            for y, f in F[m][sc]['files'].items():
                out = os.path.join(outdir, m, f'{sc}_{y}.npz')
                if not os.path.exists(out):
                    T.append((m, sc, int(y), f['key'], out, cr, cc, False))
    return T


def run(task):
    try:
        r = process(task)
        return task[:3], None, r['nbytes'], r['seconds']
    except Exception:
        return task[:3], traceback.format_exc(), 0, 0.0


if __name__ == '__main__':
    if sys.argv[1] == '--verify':
        import h5py, requests
        fF, fW, work, m, sc, y = sys.argv[2:8]
        F = json.load(open(fF)); W = np.load(fW)
        key = F[m][sc]['files'][y]['key']
        cr = W['cells_row'] - R0; cc = W['cells_col'] - C0
        r = process((m, sc, int(y), key, None, cr, cc, True))
        os.makedirs(work, exist_ok=True)
        lp = os.path.join(work, 'full.nc')
        with requests.get(B + key, stream=True, timeout=600) as q, open(lp, 'wb') as fo:
            q.raise_for_status()
            for c in q.iter_content(2**22):
                fo.write(c)
        with h5py.File(lp, 'r') as h:
            ref = h['tas'][:, R0:R1, C0:C1]
            cal = s(h['time'].attrs['calendar'])
        os.remove(lp)
        js = sorted(r['kept'])
        same = all(np.array_equal(r['kept'][j], ref[j]) for j in js)
        # block sums from the full read, independently: every day of the file with its block
        blk = r['blk']
        s2 = np.zeros_like(r['sums']); n2 = np.zeros(NB, np.int64)
        okc = ref[0][cr, cc] < 1e19
        for j in range(ref.shape[0]):
            if BLOCK_FIRST <= blk[j] <= BLOCK_LAST:
                s2[blk[j] - BLOCK_FIRST] += np.where(okc, ref[j][cr, cc].astype(np.float64), 0.0); n2[blk[j] - BLOCK_FIRST] += 1
        print(f'{m} {sc} {y}: calendar {cal}, {ref.shape[0]} days, days read {len(js)}, days per block {r["ndays"].tolist()}')
        print(f'  decoded days identical to h5py: {same}; block sums identical: {np.array_equal(s2, r["sums"]) and np.array_equal(n2, r["ndays"])}; '
              f'valid cells {int(r["valid"].sum())} of {r["valid"].size}; {r["nbytes"] / 1e6:.0f} MB read in {r["seconds"]:.1f} s; version {r["version"]}')
        sys.exit(0)
    fF, fW, outdir, nproc = sys.argv[1:5]
    models = sys.argv[5:]
    F = json.load(open(fF)); W = np.load(fW)
    if models == ['all']:
        models = list(F)
    T = tasks_for(F, W, outdir, models)
    print(f'{len(T)} files to read', flush=True)
    t0 = time.time(); done = 0; tot = 0; fails = []
    with Pool(int(nproc)) as p:
        for (m, sc, y), err, nb, sec in p.imap_unordered(run, T):
            done += 1; tot += nb
            if err:
                fails.append((m, sc, y)); print('FAILED', m, sc, y, err, flush=True)
            if done % 25 == 0 or done == len(T):
                dt = time.time() - t0
                print(f'{done}/{len(T)} files, {tot / 1e9:.1f} GB in {dt / 60:.1f} min ({tot / 1e6 / dt:.0f} MB/s), failed {len(fails)}', flush=True)
    print('DONE', len(T) - len(fails), 'files written,', len(fails), 'failed:', fails, flush=True)
