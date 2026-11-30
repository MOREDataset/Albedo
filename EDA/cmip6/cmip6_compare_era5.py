"""Plausibility of the CMIP6 tables: the multi-model median baseline (2003-2025) block-mean temperature of each region
against the ERA5-Land block means of stage 2d over the same years (W.T, deg C, regions in W.names order), and the
projected warming (future - baseline) per region: multi-model median and 5-95 % range, for blocks 5-25.
usage: python3 -I cmip6_compare_era5.py W.mat TABLEDIR ecoregion_codes.csv
27 Oct 2026: the blocks compared are set by the environment variable CMIP6_BLOCKS (default '5,25', e.g. '5,37' for the
tables of 27 Oct); the warming is listed for the parts of the year below that fall in them."""
import sys, os, csv
import numpy as np, scipy.io as sio
fW, tab, fcodes = sys.argv[1:4]
W = sio.loadmat(fW, squeeze_me=True, struct_as_record=False)['W']
names = [str(n) for n in W.names]
with open(fcodes, newline='') as fh:
    codes = {r['level2']: int(r['code']) for r in csv.DictReader(fh)}
short = {'Alaska Range Trans.': 'Alaska Range Transition', 'Pacific Mtns Trans.': 'Pacific Mountains Transition',
         'Coast Mtns Trans.': 'Coast Mountains Transition'}
order = [codes[short.get(n, n)] for n in names[:9]]
with open(os.path.join(tab, 'alb_cmip6_pixels.csv'), newline='') as fh:
    wpix = {int(r['code']): int(r['pixels_with_tas']) for r in csv.DictReader(fh)}
B0, B1 = map(int, os.environ.get('CMIP6_BLOCKS', '5,25').split(','))
blocks = np.arange(B0, B1 + 1); nbk = blocks.size
era = np.nanmean(W.T[:, blocks - 1, :], axis=2)             # [10 x nbk] deg C, mean over 2003-2025
PARTS = [('Feb-Mar', 5, 11), ('Apr-May', 12, 19), ('Jun-Jul', 20, 26), ('Aug-Sep', 27, 34), ('Oct-Nov', 35, 41)]
PARTS = [(n, max(a, B0), min(b, B1)) for n, a, b in PARTS if max(a, B0) <= min(b, B1)]
for sc in os.environ.get('CMIP6_SCEN', 'ssp245,ssp585').split(','):   # 27 Oct 2026 evening: env CMIP6_SCEN
    rows = list(csv.DictReader(open(os.path.join(tab, f'alb_cmip6_tas_{sc}.csv'), newline='')))
    models = sorted({r['model'] for r in rows})
    Tb = np.full((len(models), 9, nbk), np.nan); Tf = Tb.copy(); ok = np.ones(len(models), bool)
    for r in rows:
        i = models.index(r['model']); c = int(r['code']); k = int(r['block'])
        if not B0 <= k <= B1:
            continue
        nb, nf = int(r['n_base_days']), int(r['n_future_days'])
        if nb < 0.75 * 184 or nf < 0.75 * 160:
            ok[i] = False
        Tb[i, c - 1, k - B0] = float(r['tas_base_K']); Tf[i, c - 1, k - B0] = float(r['tas_future_K'])
    print(f'\n{sc}: {ok.sum()} models used' + (f' (left out: {[m for m, o in zip(models, ok) if not o]})' if (~ok).any() else ''))
    Tb, Tf = Tb[ok], Tf[ok]
    w = np.array([wpix[c] for c in range(1, 10)], float)
    TbA = np.concatenate([Tb[:, [c - 1 for c in order], :], (Tb * w[None, :, None]).sum(1, keepdims=True) / w.sum()], 1)
    dT = Tf - Tb
    dTA = np.concatenate([dT[:, [c - 1 for c in order], :], (dT * w[None, :, None]).sum(1, keepdims=True) / w.sum()], 1)
    assert not np.isnan(Tb).any() and not np.isnan(Tf).any(), 'blocks missing from the tables'
    print(f'region                      CMIP6-ERA5 baseline (K): mean over blocks {B0}-{B1} [min, max]  | warming, median of '
          'models: ' + ', '.join(f'{n} ({a}-{b})' for n, a, b in PARTS) + '; 5-95 % over models (whole season)')
    for j, n in enumerate(names):
        d = np.median(TbA[:, j, :], 0) - 273.15 - era[j]
        med = np.median(dTA[:, j, :], 0)
        seas = dTA[:, j, :].mean(1)
        print(f'  {n:26s} {d.mean():+5.2f} [{d.min():+5.2f}, {d.max():+5.2f}]   | '
              + ' '.join(f'{med[a - B0:b - B0 + 1].mean():4.2f}' for _, a, b in PARTS)
              + f'  ({np.percentile(seas, 5):4.2f}-{np.percentile(seas, 95):4.2f})')
