"""Merge two sets of CMIP6 tables of cmip6_assemble.py made for consecutive block ranges (27 Oct 2026: blocks 5-25 of
21 Oct and blocks 26-37) into one set, as one cmip6_assemble.py run over the whole range would write it.
usage: python3 -I cmip6_merge_blocks.py DIR_A DIR_B OUTDIR
Checks: same columns, models, scenarios, codes and pixel table; DIR_B's blocks follow DIR_A's; every DIR_A line is kept
byte for byte. Rows ordered as cmip6_assemble.py writes them: model, code, block. The cell block means for maps
(cmip6_cell_block_means_<scenario>.npz) are not merged: keep each set's file (one npz per block range)."""
import sys, os

da, db, out = sys.argv[1:4]
os.makedirs(out, exist_ok=True)
HDR = 'model,scenario,code,block,tas_base_K,tas_future_K,n_base_days,n_future_days\n'


def rows(fp):
    L = open(fp, newline='').read().split('\n')
    assert L[0] + '\n' == HDR and L[-1] == '', fp
    R = {}
    for ln in L[1:-1]:
        f = ln.split(',')
        key = (f[0], int(f[2]), int(f[3]))
        assert key not in R, (fp, key)
        R[key] = (f[1], ln)
    return R


pa = open(os.path.join(da, 'alb_cmip6_pixels.csv'), newline='').read()
pb = open(os.path.join(db, 'alb_cmip6_pixels.csv'), newline='').read()
assert pa == pb, 'pixel tables differ'
open(os.path.join(out, 'alb_cmip6_pixels.csv'), 'w', newline='').write(pa)
for sc in os.environ.get('CMIP6_SCEN', 'ssp245,ssp585').split(','):   # 27 Oct 2026 evening: env CMIP6_SCEN
    A = rows(os.path.join(da, f'alb_cmip6_tas_{sc}.csv'))
    B = rows(os.path.join(db, f'alb_cmip6_tas_{sc}.csv'))
    assert all(v[0] == sc for v in A.values()) and all(v[0] == sc for v in B.values()), sc
    ma = sorted({k[0] for k in A}); mb = sorted({k[0] for k in B})
    assert ma == mb, (sc, set(ma) ^ set(mb))
    ka = sorted({k[2] for k in A}); kb = sorted({k[2] for k in B})
    assert ka == list(range(ka[0], ka[-1] + 1)) and kb == list(range(kb[0], kb[-1] + 1)) and kb[0] == ka[-1] + 1, (ka, kb)
    for R, ks in ((A, ka), (B, kb)):
        assert len(R) == len(ma) * 9 * len(ks), sc
    # model order as in the files (cmip6_assemble.py: the order of files.json)
    order = []
    for ln in open(os.path.join(da, f'alb_cmip6_tas_{sc}.csv')).read().split('\n')[1:-1]:
        m = ln.split(',')[0]
        if m not in order:
            order.append(m)
    lines = [HDR]
    for m in order:
        for c in range(1, 10):
            for k in ka + kb:
                lines.append((A if k in ka else B)[(m, c, k)][1] + '\n')
    txt = ''.join(lines)
    open(os.path.join(out, f'alb_cmip6_tas_{sc}.csv'), 'w', newline='').write(txt)
    # every line of DIR_A kept as it was
    old = set(open(os.path.join(da, f'alb_cmip6_tas_{sc}.csv'), newline='').read().split('\n')[1:-1])
    new = set(txt.split('\n')[1:-1])
    assert old <= new, sc
    print(f'{sc}: {len(order)} models, blocks {ka[0]}-{kb[-1]}, {len(lines) - 1} rows')
print('merged into', out)
