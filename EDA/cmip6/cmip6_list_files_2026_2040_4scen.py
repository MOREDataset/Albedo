"""List the NEX-GDDP-CMIP6 daily tas files needed (public S3 bucket nex-gddp-cmip6) and pick one file per model,
scenario and year: the highest version (v2.0 > v1.1 > unversioned). Writes the file list (27 Oct 2026 evening: SSP1-2.6 and SSP3-7.0; 2 Nov 2026: the years 2026-2040 of all four).
A scenario a model does not have (no variant folder) is recorded with variant None and every year missing.
usage: python3 -I cmip6_list_files.py OUT.json"""
import json, re, sys
import xml.etree.ElementTree as ET
import requests
B = 'https://nex-gddp-cmip6.s3-us-west-2.amazonaws.com'
NS = {'s3': 'http://s3.amazonaws.com/doc/2006-03-01/'}
MODELS = ['ACCESS-CM2', 'ACCESS-ESM1-5', 'BCC-CSM2-MR', 'CESM2', 'CESM2-WACCM', 'CMCC-CM2-SR5', 'CMCC-ESM2',
          'CNRM-CM6-1', 'CNRM-ESM2-1', 'CanESM5', 'EC-Earth3', 'EC-Earth3-Veg-LR', 'FGOALS-g3', 'GFDL-CM4', 'GFDL-ESM4',
          'GISS-E2-1-G', 'HadGEM3-GC31-LL', 'HadGEM3-GC31-MM', 'IITM-ESM', 'INM-CM4-8', 'INM-CM5-0', 'IPSL-CM6A-LR',
          'KACE-1-0-G', 'KIOST-ESM', 'MIROC-ES2L', 'MIROC6', 'MPI-ESM1-2-HR', 'MPI-ESM1-2-LR', 'MRI-ESM2-0', 'NESM3',
          'NorESM2-LM', 'NorESM2-MM', 'TaiESM1', 'UKESM1-0-LL']
NEED = {sc: list(range(2026, 2041)) for sc in ('ssp126', 'ssp245', 'ssp370', 'ssp585')}   # 2 Nov 2026: the years
#   between the periods of the tables, all four scenarios (the yearly 2031-2050 estimates of stage 2h)
S = requests.Session()


def ls(prefix, delimiter=None):
    """All keys (with sizes) and common prefixes under prefix, following the S3 v1 pagination markers."""
    keys, prefixes, marker = [], [], ''
    while True:
        p = {'prefix': prefix, 'marker': marker}
        if delimiter:
            p['delimiter'] = delimiter
        r = S.get(B + '/', params=p, timeout=60)
        r.raise_for_status()
        root = ET.fromstring(r.content)
        page_keys = [(c.find('s3:Key', NS).text, int(c.find('s3:Size', NS).text)) for c in root.findall('s3:Contents', NS)]
        page_prefixes = [c.find('s3:Prefix', NS).text for c in root.findall('s3:CommonPrefixes', NS)]
        keys += page_keys
        prefixes += page_prefixes
        trunc = root.find('s3:IsTruncated', NS).text
        assert trunc in ('true', 'false'), trunc
        if trunc == 'false':
            return keys, prefixes
        nm = root.find('s3:NextMarker', NS)
        marker = nm.text if nm is not None else max([k for k, _ in page_keys] + page_prefixes)


VRANK = {None: 0, 'v1.1': 1, 'v1.2': 2, 'v2.0': 3}   # v1.2 files exist for SSP1-2.6 (27 Oct 2026)
out = {}
for m in MODELS:
    out[m] = {}
    for sc, years in NEED.items():
        _, variants = ls(f'NEX-GDDP-CMIP6/{m}/{sc}/', '/')
        variants = [v.split('/')[-2] for v in variants]
        assert len(variants) <= 1, (m, sc, variants)
        if not variants:
            out[m][sc] = {'variant': None, 'files': {}, 'missing': years}
            print('NO SCENARIO', m, sc)
            continue
        keys, _ = ls(f'NEX-GDDP-CMIP6/{m}/{sc}/{variants[0]}/tas/')
        best = {}
        for k, size in keys:
            f = k.split('/')[-1]
            mm = re.fullmatch(r'tas_day_(.+)_(\w+)_(r\d+i\d+p\d+f\d+)_(g\w+)_(\d{4})(?:_(v\d\.\d))?\.nc', f)
            assert mm, f
            assert mm.group(1) == m and mm.group(2) == sc and mm.group(3) == variants[0], f
            y, v = int(mm.group(5)), mm.group(6)
            assert v in VRANK, f
            if y in years and (y not in best or VRANK[v] > VRANK[best[y][1]]):
                best[y] = (k, v, size, mm.group(4))
        out[m][sc] = {'variant': variants[0], 'files': {y: {'key': best[y][0], 'version': best[y][1],
                                                              'size': best[y][2], 'grid': best[y][3]} for y in sorted(best)},
                      'missing': [y for y in years if y not in best]}
        if out[m][sc]['missing']:
            print('MISSING', m, sc, out[m][sc]['missing'])
    print(m, {sc: (out[m][sc]['variant'], len(out[m][sc]['files']),
                   sorted({f['version'] or 'v1.0' for f in out[m][sc]['files'].values()}),
                   sorted({f['grid'] for f in out[m][sc]['files'].values()})) for sc in NEED}, flush=True)
json.dump(out, open(sys.argv[1], 'w'), indent=1)
n = sum(len(out[m][sc]['files']) for m in out for sc in out[m])
gb = sum(f['size'] for m in out for sc in out[m] for f in out[m][sc]['files'].values()) / 1e9
print(f'{n} files, {gb:.0f} GB in full')
