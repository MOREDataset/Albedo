# CMIP6 air temperature for RQ3

For RQ3, `matlab/alb_eda.m` (stage 2h) multiplies the observed albedo-temperature slope by each CMIP6 model's
April-May warming. That gives a temperature-scaled albedo estimate for every year of 2031-2050. This folder holds the
air-temperature tables that `alb_eda.m` reads (`E.cmip6Dir`) and the Python scripts that made them.

## Tables read by alb_eda.m

| File | Contents |
|---|---|
| `alb_cmip6_tas_<scenario>_2031-2050.csv` | One row per model, ecoregion code (1-9) and 8-day block (5-37): `model, scenario, code, block, tas_base_K, tas_future_K, n_base_days, n_future_days`. Each row gives the block mean of daily near-surface air temperature over the baseline 2003-2025 and over 2031-2050, and the number of days averaged. A model without that scenario keeps its rows with 0 future days and -9999, and `alb_eda.m` leaves it out. |
| `alb_cmip6_tas_years_<scenario>.csv` | The block mean of every year 2003-2060 for blocks 12-19 (30 March to 1 June, the April-May window): `model, scenario, code, block, year, tas_K, n_days`. |
| `alb_cmip6_pixels.csv` | Per ecoregion code: its 1-km pixels and how many of them have a model value (all of them). |

Scenarios: SSP1-2.6, SSP2-4.5, SSP3-7.0 and SSP5-8.5. NEX-GDDP-CMIP6 has no SSP1-1.9. Baseline years 2003-2014 come
from the historical runs and 2015-2025 from the scenario run. The baseline of these tables must match `E.base` in
`alb_eda.m` (2003-2025).

## Data

NEX-GDDP-CMIP6 version 2.0 (Thrasher et al. 2022) provides daily `tas` of CMIP6 models, bias-corrected and downscaled
to 0.25 degree. The files were read from NASA's public bucket `s3://nex-gddp-cmip6` over HTTPS (no account needed).
The file lists in `file_lists/` record which file was read for every model, scenario and year. Every file used is
version 2.0.

The tables use 33 models. CMCC-CM2-SR5 is left out because its modelling centre retracted the daily temperatures its
`tas` is derived from, so version 2.0 has no temperature for it. Models used per scenario:

- SSP1-2.6: 31 (no run of CESM2-WACCM or GFDL-CM4)
- SSP2-4.5: 32 (no run of HadGEM3-GC31-MM)
- SSP3-7.0: 27 (no run of CESM2-WACCM, GFDL-CM4, HadGEM3-GC31-LL, HadGEM3-GC31-MM, KIOST-ESM or NESM3)
- SSP5-8.5: 33

## Method

- **Calendar.** A 365-day year split into 8-day blocks (block k = days 8k-7 to 8k), as in `alb_eda.m`. Models on a
  real calendar lose 29 February. Models on a 365-day calendar are used as they are. In 360-day models, day d goes to
  day round(365 d / 360), so a few blocks hold 7 days a year instead of 8. Each value's day comes from the time
  values in its file.
- **Ecoregion mean.** Each 1-km pixel of the analysis grid (`Prepared/grid_1km/static_ecoregion.tif`, EPSG:3338)
  takes the value of the 0.25-degree cell that holds its centre. A region's value is the mean over its pixels.
- **Reading.** `cmip6_blocks.py` fetches only the HDF5 chunks that hold the days it needs, by HTTP range requests, and
  keeps the sum of each block for each 0.25-degree cell. No model file is stored.

## Scripts, in the order the tables were made

The tables were built in several passes between 21 October and 2 November 2026 as the analysis grew: first blocks
5-25 of two scenarios, then blocks 26-37, then SSP1-2.6 and SSP3-7.0, then every year of 2031-2050. Run the scripts
from this folder with `python3 -I`. The docstring at the top of each script explains its arguments and checks.

1. **File lists** (written to `file_lists/`):
   - `cmip6_list_files.py`: `files.json` (historical, SSP2-4.5 and SSP5-8.5; the years 2003-2025 and 2041-2060)
   - `cmip6_list_files_ssp126_370.py`: `files_ssp126_370.json` (historical, SSP1-2.6 and SSP3-7.0; the same years)
   - `cmip6_list_files_2026_2040.py`: `files_2026_2040.json` (SSP2-4.5 and SSP5-8.5; 2026-2040)
   - `cmip6_list_files_2026_2040_4scen.py`: `files_2026_2040_4scen.json` (all four scenarios; 2026-2040). The files
     read in the last pass are its subsets `runA_2031_2040_4scen.json` (2031-2040) and
     `runB_2026_2030_ssp126_370.json` (2026-2030 of SSP1-2.6 and SSP3-7.0).
2. **Pixel-to-cell weights:** `cmip6_weights.py static_ecoregion.tif ecoregion_codes.csv static_lat_deg.tif
   static_lon_deg.tif weights.npz`, with the inputs from `Prepared/grid_1km/` (made by `matlab/alb_prepare.m`).
3. **Block sums:** `cmip6_blocks.py FILE_LIST weights.npz PARTS NPROC all` reads the files of a list and writes one
   small file per model, scenario and year to `PARTS/<model>/<scenario>_<year>.npz`. The environment variable
   `CMIP6_BLOCKS` sets the blocks read (default `5,25`). `sources_2031_2050.json` lists the seven passes (file list,
   blocks and years of each). Together they streamed about 1 TB.
4. **Intermediate tables for 2041-2060:** `cmip6_assemble.py` (period means of one block range; `CMIP6_SCEN` names
   the scenarios), `cmip6_merge_blocks.py` (joins blocks 5-25 and 26-37) and `cmip6_assemble_years.py` (yearly means
   of SSP2-4.5 and SSP5-8.5). These tables are not included here.
5. **Final tables:** `cmip6_assemble_2031_2050.py sources_2031_2050.json weights.npz OLD OUT`, where OLD is the folder
   with the tables of step 4. It joins all seven passes, writes the tables above, and stops if a check fails. It also
   writes the same tables for 2041-2060, which equal those of step 4 byte for byte.

`sources_2031_2050.json` gives the seven block-sum folders relative names (`parts/...`). The run that made the
published tables used the same file lists, blocks and years, in folders on the machine where it ran.

## Checks

- `cmip6_check_2031_2050.py` rebuilds every value of the final tables another way. It finds each pixel's cell from
  the grid's own latitude and longitude rasters and works out the days of each block from each model's calendar. All
  672,894 values agree within 1.8e-4 K, and within 5e-7 K when the same cells are used. (78 of 1,483,020 pixels lie
  within float32 rounding of a cell edge.)
- `cmip6_check_tables.py` did the same for the intermediate tables (largest difference 1.5e-4 K).
- `cmip6_compare_era5.py` compares the multi-model median baseline with ERA5-Land. For All Alaska it lies within
  -1.0 to +2.8 K of ERA5-Land in every block. This offset does not enter the estimates, which use each model's own
  warming (future minus baseline).
- `cmip6_audit_parts.py` lists the calendars, versions and missing days of the block sums. `cmip6_regress_parts.py`
  reads some files again and compares the sums.

The docstrings of the scripts mention dates and the names of the working sessions they were written in. They are
kept exactly as run.

## Requirements

Python 3 with numpy, scipy, h5py, fsspec, requests, tifffile and pyproj. The tables were made with Python 3.13.

## Reference

Thrasher, B., Wang, W., Michaelis, A., Melton, F., Lee, T., & Nemani, R. (2022). NASA Global Daily Downscaled
Projections, CMIP6. *Scientific Data*, 9, 262. https://doi.org/10.1038/s41597-022-01393-4
