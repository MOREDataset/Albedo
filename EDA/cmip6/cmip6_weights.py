"""Weights of the NEX-GDDP-CMIP6 0.25-degree cells for each ecoregion code of the 1-km analysis grid.
Each 1-km pixel takes the value of the 0.25-degree cell that contains its centre (as Earth Engine's nearest-neighbour
resampling at the pixel centre would), so a region's mean is the mean of its cells weighted by the number of the
region's 1-km pixels whose centres lie in each cell.
usage: python3 -I cmip6_weights.py static_ecoregion.tif ecoregion_codes.csv static_lat_deg.tif static_lon_deg.tif OUT.npz
Writes: cells (row, col of the 0.25-degree grid: lat = -59.875 + 0.25 row, lon = 0.125 + 0.25 col, 0-360) and
w [9 x ncells] pixel counts of codes 1-9 per cell, plus the pixel index of every 1-km pixel of codes 1-9 (for checks)."""
import sys, csv
import numpy as np, tifffile, pyproj
f_eco, f_codes, f_lat, f_lon, f_out = sys.argv[1:6]
GT = (-706000.0, 1000.0, 2375000.0, -1000.0)      # x0, dx, y0, dy of the analysis grid (EPSG:3338), 2198 x 1833


def read(fp):
    with tifffile.TiffFile(fp) as t:
        p = t.pages[0]
        a = p.asarray()
        tags = {k.name: k.value for k in p.tags.values()}
        geo = t.geotiff_metadata
    scale, tie = tags['ModelPixelScaleTag'], tags['ModelTiepointTag']
    assert tuple(scale[:2]) == (GT[1], -GT[3]) and tuple(tie[:2]) == (0, 0) and tuple(tie[3:5]) == (GT[0], GT[2]), (fp, scale, tie)
    assert geo.get('ProjectedCSTypeGeoKey') in (3338,) or 'Alaska Albers' in str(geo), (fp, geo)
    return a, tags


eco, tags = read(f_eco)
print('ecoregion raster', eco.shape, eco.dtype, 'raster type', tifffile.TiffFile(f_eco).geotiff_metadata.get('GTRasterTypeGeoKey'),
      'nodata', tags.get('GDAL_NODATA'))
assert eco.shape == (1833, 2198), eco.shape
with open(f_codes, newline='') as fh:
    rows = list(csv.DictReader(fh))
assert [int(r['code']) for r in rows] == list(range(1, 10))
vals, cnt = np.unique(eco, return_counts=True)
print('values in raster:', dict(zip(vals.tolist(), cnt.tolist())))
for r in rows:
    n = int((eco == int(r['code'])).sum())
    assert n == int(r['cells']), (r, n)
# pixel centres -> lon/lat (EPSG:3338 -> EPSG:4326)
rr, cc = np.nonzero((eco >= 1) & (eco <= 9))
code = eco[rr, cc].astype(np.int64)
x = GT[0] + GT[1] * (cc + 0.5)
y = GT[2] + GT[3] * (rr + 0.5)
tr = pyproj.Transformer.from_crs(3338, 4326, always_xy=True)
print('transformation:', tr.description)
lon, lat = tr.transform(x, y)
# check against the grid's own latitude and longitude rasters
la, _ = read(f_lat)
lo, _ = read(f_lon)
dla = np.abs(la[rr, cc] - lat).max()
dlo = np.abs(((lo[rr, cc] - lon) + 180) % 360 - 180).max()
print(f'max |lat - static_lat_deg| = {dla:.2e} deg, max |lon - static_lon_deg| = {dlo:.2e} deg')
assert dla < 1e-4 and dlo < 1e-4
lon360 = np.mod(lon, 360.0)
row = np.floor((lat + 60.0) / 0.25).astype(np.int64)          # cell row: [-60 + 0.25 row, -60 + 0.25 (row + 1))
col = np.floor(lon360 / 0.25).astype(np.int64)                # cell col: [0.25 col, 0.25 (col + 1))
assert row.min() >= 0 and row.max() < 600 and col.min() >= 0 and col.max() < 1440
# distance of each centre to the nearest cell edge (m, roughly): how many pixels could flip cells with datum shifts
de = np.minimum.reduce([np.abs(lat - (-60 + 0.25 * row)), np.abs(lat - (-60 + 0.25 * (row + 1))),
                        np.abs(lon360 - 0.25 * col) * np.cos(np.radians(lat)), np.abs(lon360 - 0.25 * (col + 1)) * np.cos(np.radians(lat))]) * 111e3
print('pixel centres within 5 m of a cell edge:', int((de < 5).sum()), 'of', de.size)
cid = row * 1440 + col
ucid, inv = np.unique(cid, return_inverse=True)
w = np.zeros((9, ucid.size), np.int64)
np.add.at(w, (code - 1, inv), 1)
assert (w.sum(1) == np.array([int(r['cells']) for r in rows])).all()
print('cells', ucid.size, 'rows', row.min(), row.max(), 'cols', col.min(), col.max(), 'pixels', w.sum())
np.savez(f_out, cells_row=ucid // 1440, cells_col=ucid % 1440, w=w, pix_code=code, pix_cell=inv, pix_rr=rr, pix_cc=cc)
