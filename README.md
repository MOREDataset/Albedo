# A Multi-Decadal Analysis of Albedo Trends & Future Perspectives in Alaska

Code and result tables for the study of daily blue-sky shortwave albedo over Alaska on a 1-km grid, 2003-2025.
<p align="center">
  <img src="AlaskaMap_ecoregions.jpg" alt="Spatial distribution of the nine Level-II ecoregions in Alaska, as defined by Nowacki et al. (2003). Colors distinguish the ecoregion classes, while the globe provides geographic context." />
</p>

## Research questions

- **RQ1.** How have Alaska's albedo magnitude, seasonality and spatial distribution changed over 2003-2025,
  including when the season of albedo below 0.2 starts and ends and how long it lasts?
- **RQ2.** How are albedo anomalies associated with snow, temperature and vegetation across seasons and regions?
- **RQ3.** How sensitive is seasonal albedo to interannual spring air-temperature variability, and what changes do
  mid-century CMIP6 warming scenarios imply?
<p align="center">
  <img src="Methods.jpg" alt="Overview of the proposed approach studying historical Albedo variability and temperature-scaled future scenarios across Alaska." />
</p>

Results are given for the nine Level-2 ecoregions of Alaska and for Alaska as a whole.

## What is in this repository

| Path | Contents |
|---|---|
| `data_acquisition/Albedo_Data_acquisition_script.ipynb` | Google Earth Engine exports (Colab notebook): daily blue-sky albedo and its quality file, NDSI snow cover, NDVI, ERA5-Land variables and topography, as yearly GeoTIFFs on the 1-km grid |
| `matlab/alb_prepare.m` | Builds the static layers of the 1-km grid that `alb_eda.m` reads (`Prepared/grid_1km/`) |
| `matlab/alb_eda.m` | The analysis: every figure and table of RQ1-RQ3 |
| `matlab/Paper_Figures.m` | Study-area map of the ecoregions |
| `data/ecoregions_simplified/` | The nine Level-2 ecoregions (shapefile) |
| `EDA/cmip6/` | The CMIP6 air-temperature tables used in RQ3 and the Python scripts that made them ([README](EDA/cmip6/README.md)) |
| `EDA/matlab_1km/tables/` | The result tables written by `alb_eda.m` (CSV) |

The folders follow the layout the scripts expect, so a run writes its tables next to the published ones.

**Not included** because of their size (each can be made again with the code here):

- the daily GeoTIFFs (about 90 GB), made by the data acquisition notebook
- `Prepared/` (about 7.5 GB), made by `alb_prepare.m`
- the cache of `alb_eda.m` (`EDA/matlab_1km/cache/`, about 9 GB) and its figures (PDF)
- the per-cell maps `tab03b_driver_*_by_cell.tif` (about 300 MB each; `tab03b_bands.csv` lists their bands)
- the per-file CMIP6 block sums (made by the scripts in `EDA/cmip6/`)

The permafrost map (see Data) has to be downloaded from NSIDC.

## Data

| Variable | Source (Earth Engine ID) |
|---|---|
| Blue-sky shortwave albedo | MODIS MCD43A3 v6.1 black-sky and white-sky albedo (`MODIS/061/MCD43A3`), land mask from MCD43A2 (`MODIS/061/MCD43A2`), combined with a diffuse fraction from MAIAC aerosol optical depth (MCD19A2 v6.1, `MODIS/061/MCD19A2_GRANULES`) and the shortwave skylight look-up table of [mcd43-calculated-albedo](https://github.com/jjmcnelis/mcd43-calculated-albedo): albedo = (1 - S) BSA + S WSA. Full and magnitude BRDF inversions are kept, and a companion file records the share of each value's area that comes from full inversions. |
| NDSI snow cover | MOD10A1 v6.1 (`MODIS/061/MOD10A1`) |
| NDVI | MOD09GA v6.1 (`MODIS/061/MOD09GA`) |
| 2-m air temperature, snow water equivalent, snowfall, surface solar radiation | ERA5-Land daily aggregates (`ECMWF/ERA5_LAND/DAILY_AGGR`) |
| Elevation, slope, aspect | ALOS AW3D30 (`JAXA/ALOS/AW3D30/V4_1`) |
| Ecoregions | Unified Ecoregions of Alaska (Nowacki et al. 2003), dissolved to the nine Level-2 regions (included here) |
| Permafrost extent | Circum-Arctic Map of Permafrost and Ground-Ice Conditions, version 2 (Brown et al. 2002, NSIDC GGD318) |
| Future air temperature | NEX-GDDP-CMIP6 v2.0 (Thrasher et al. 2022), daily `tas` of 33 models, four SSP scenarios |

The notebook also exports MOD11A1 land surface temperature, which the analysis does not use.

## How to reproduce

1. **Get the data.** Run `data_acquisition/Albedo_Data_acquisition_script.ipynb` in Google Colab (it needs an Earth
   Engine account and writes to Google Drive). Put the yearly GeoTIFFs in `data/` with these names (YYYY = year).
   `alb_prepare.m` checks that every year of `C.years` (2000-2026) is there, and `alb_eda.m` reads the years of
   `E.years` (2000-2025).

   | Folder | Files |
   |---|---|
   | `data/BlueSky_Daily_TIFFs_v4/` | `BlueSky_albedo_daily_YYYY.tif` |
   | `data/BlueSky_Daily_QA_TIFFs_v4/` | `BlueSky_pctfull_daily_YYYY.tif` |
   | `data/SnowCover_Daily_TIFFs/` | `NDSI_SnowCover_MOD10A1_daily_YYYY.tif` |
   | `data/NDVI_Daily_TIFFs/` | `MOD09GA_NDVI_daily_YYYY.tif` |
   | `data/ERA5_Daily_TIFFs/` | `ERA5_t2m_daily_YYYY.tif`, `ERA5_swe_daily_YYYY.tif`, `ERA5_snowfall_daily_YYYY.tif`, `ERA5_ssrd_daily_YYYY.tif` |
   | `data/topography/` | `ALOS_AW3D30_topography.tif` |

   Download the permafrost map from NSIDC (GGD318) and note where its `permaice.shp` is.
2. **Set the paths.** The scripts start from the folder that holds `matlab/`, `data/`, `Prepared/` and `EDA/`. Set it
   in `E.root` (`alb_eda.m`), `C.root` (`alb_prepare.m`) and `root` (`Paper_Figures.m`), and set `F.permafrost` in
   `alb_eda.m` to the path of `permaice.shp`.
3. **Run `matlab/alb_prepare.m`.** It writes the static 1-km layers to `Prepared/grid_1km/` (about 1-1.5 hours).
4. **Run `matlab/alb_eda.m`** with `E.figuresOnly = false` the first time. A first run at 1 km takes several hours.
   It caches its results, and afterwards `E.figuresOnly = true` redraws the figures and tables in minutes.
   `E.figures` selects the figures drawn (`1:19` = all) and `E.nWorkers` the parallel workers (each needs about
   2-3 GB of memory). The CMIP6 tables of RQ3 are already in `EDA/cmip6/`; its README explains how to make them again.
5. **Run `matlab/Paper_Figures.m`** for the study-area map. It draws the map on screen. To save it as PNG and PDF in
   `paper/figures/`, create that folder and uncomment the two `exportgraphics` lines at the end of the script.

Band dates are read from the GDAL band descriptions (`dYYYYMMDD`) that the Earth Engine exports write.

## Outputs of alb_eda.m

Figures go to `EDA/matlab_1km/figures/` (PDF) and tables to `EDA/matlab_1km/tables/` (CSV). The paper's figures were
laid out in Adobe Illustrator from these PDFs.

**RQ1: albedo in space and time**
- `fig01_mean_annual_cycle`: the daily regional albedo of every year (7-day smoothed), coloured by period (2003-2009,
  2010-2019, 2020-2025), with each period's mean, the mean of all years and annual metrics in the legends;
  `fig01_driver_<variable>_annual_cycle` shows the same for NDSI, NDVI, air temperature, SWE and snowfall
- `fig07_five_year_means`: five-year February-October mean albedo per cell and its difference from the 2003-2025 mean
- `fig09_snow_years`, `fig16`, `fig17`: statewide snow years, albedo and NDSI together, and the daily series 2003-2025
- `fig18a`-`fig18f`: how many days each year albedo stays below 0.2 (with each year's onset and end), sits at its
  summer low, NDSI snow cover stays below 0.15, sits at its summer low, air temperature stays above 0 degC, and sits
  near its summer high, with Theil-Sen trends
- `tab01` data by year, `tab02` regional monthly climatology, `tab09` five-year means, `tab11` annual albedo metrics
  and `tab11b` their trends, `tab12` driver annual cycles, `tab13` the snow years, `tab18` the season lengths,
  `tab18b` their trends and `tab18c` the trends of their onsets and ends

**RQ2: albedo anomalies and their drivers**
- `fig02_driver_anomaly_maps`: per cell and season, Spearman's rho between the 8-day anomalies of albedo and of each
  driver
- `fig03_dependence_rho_xi`: Spearman's rho and Chatterjee's xi between albedo and each covariate, by ecoregion
- `tab03` driver anomalies by region (`tab03c` by permafrost class), `tab04` rho and xi statewide and `tab04b` by
  region, `tab05` Spearman matrices over the sampled pixel-days of each season

**RQ3: temperature sensitivity and the 2031-2050 estimate**
- `fig19_temperature_sensitivity`: All Alaska, the observed years and, per scenario, the temperature-scaled albedo of
  every year of 2031-2050 (a box over the models and a line through the yearly means)
- `fig19b_sensitivity_map`: the albedo change per degC of April-May air temperature, by ecoregion
- `fig19c_change_maps`: the 2031-2050 albedo change by ecoregion, one map per scenario
- `tab19` the fit, checks and estimate of every region and scenario, `tab19b` every region and year, `tab19c` the
  table of the paper, `tab19d` every region, scenario and year of 2031-2050, `tab19e` every model

## Methods in brief

- **Grid and period.** 1-km grid in Alaska Albers (EPSG:3338). Every statistic uses the baseline 2003-2025, the
  complete years with both Terra and Aqua in MCD43. Earlier years enter only `tab01` and the five-year means.
- **Regional curves.** The daily regional mean over the valid pixels (at least 5 % of the region's pixels), smoothed
  with a centred 7-day mean on a 365-day calendar. Annual metrics come from each year's curve.
- **Trends.** Theil-Sen slopes with Mann-Kendall tests and Benjamini-Hochberg false discovery rates. For the season
  lengths the Mann-Kendall test is corrected for autocorrelated years (Hamed and Rao 1998).
- **Anomalies.** 8-day cell means minus the cell's 2003-2025 mean of that block. Spearman's rho and Chatterjee's xi
  are computed per cell and season over the (year, block) pairs.
- **Covariates.** 10,000 random pixels: rho and xi of albedo against the daily covariates over the pixel-days of a
  season, and against the static ones (elevation, slope, northness, latitude, peak NDVI, permafrost class).
- **RQ3.** A is the sunlight-weighted albedo of 18 February to 23 October (weights from the ERA5-Land solar radiation
  climatology), and T is the mean air temperature of 30 March to 1 June. The slope b of A = a + bT is fitted by least
  squares over 2003-2025, with a 90 % range from 2,000 resamples of the years. The estimate for year y is the mean A
  plus b times a CMIP6 model's April-May warming of year y over 2003-2025. It is a temperature-scaled estimate, not
  a projection: it assumes that today's year-to-year relation holds under forced warming.

## Requirements

- MATLAB with the Mapping Toolbox (R2021a or later; developed on R2026b). The Parallel Computing Toolbox is optional.
  No Statistics Toolbox is needed.
- Google Colab with an Earth Engine account for the data acquisition notebook.
- Python 3 for the CMIP6 scripts (see their README).

## References

- Brown, J., Ferrians, O., Heginbottom, J. A., & Melnikov, E. (2002). Circum-Arctic Map of Permafrost and Ground-Ice
  Conditions, Version 2. NSIDC. https://doi.org/10.7265/skbg-kf16
- Hall, D. K., & Riggs, G. A. (2021). MODIS/Terra Snow Cover Daily L3 Global 500m SIN Grid, Version 61. NSIDC.
  https://doi.org/10.5067/MODIS/MOD10A1.061
- Hamed, K. H., & Rao, A. R. (1998). A modified Mann-Kendall trend test for autocorrelated data. *Journal of
  Hydrology*, 204, 182-196.
- Lyapustin, A., & Wang, Y. (2022). MODIS/Terra+Aqua Land Aerosol Optical Depth Daily L2G Global 1km SIN Grid,
  Version 61. NASA LP DAAC. https://doi.org/10.5067/MODIS/MCD19A2.061
- Muñoz-Sabater, J., et al. (2021). ERA5-Land: a state-of-the-art global reanalysis dataset for land applications.
  *Earth System Science Data*, 13, 4349-4383. https://doi.org/10.5194/essd-13-4349-2021
- Nowacki, G., Spencer, P., Fleming, M., Brock, T., & Jorgenson, T. (2003). Unified Ecoregions of Alaska: 2001. U.S.
  Geological Survey Open-File Report 02-297 (map).
- Schaaf, C., & Wang, Z. (2021). MODIS/Terra+Aqua BRDF/Albedo Daily L3 Global 500m, Version 61. NASA LP DAAC.
  https://doi.org/10.5067/MODIS/MCD43A3.061
- Tadono, T., et al. (2014). Precise Global DEM Generation by ALOS PRISM. *ISPRS Annals of the Photogrammetry, Remote
  Sensing and Spatial Information Sciences*, II-4, 71-76.
- Thrasher, B., et al. (2022). NASA Global Daily Downscaled Projections, CMIP6. *Scientific Data*, 9, 262.
  https://doi.org/10.1038/s41597-022-01393-4
- Vermote, E., & Wolfe, R. (2021). MODIS/Terra Surface Reflectance Daily L2G Global 1km and 500m SIN Grid, Version
  61. NASA LP DAAC. https://doi.org/10.5067/MODIS/MOD09GA.061

## License

MIT (see [LICENSE](LICENSE)).
