# AI weather forecasts and water delivery rules in irrigation

Code and result tables for the manuscript

> El-Naggar, A.G. Water delivery rules shape the value of AI weather forecasts for irrigation from field to global scale. Manuscript prepared for submission.

The study simulates daily irrigation orders with a root-zone water balance (FAO-56) in 31,738 grid cells, at 7,018 rain gauges and in twelve field seasons. It compares five sources of information on rain (no rain expected, average rain, a physics-based forecast, an AI forecast and a perfect forecast) under four forms of water delivery (on demand, final orders placed one to five days ahead, orders that can be withdrawn, and fixed turns).

## Folders

| Folder | Content |
|---|---|
| `code/` | All scripts. `paths.py` sets the folders |
| `results/` | Tables behind the numbers, tables and figures of the manuscript |
| `data/` | Not included. Created by the download scripts (about 26 GB). Another location can be set with the environment variable `AIFI_DATA` |
| `figures/` | Created by `code/figures.py` |

## Order of the scripts

| Step | Scripts |
|---|---|
| 1. Study cells | `grid.py`, `cells.py` |
| 2. Downloads | `dl_wapor.py`, `dl_pcp.py`, `dl_pcp2.py` (reference rain and ET0), `dl_fc.py` (AIFS and IFS), `dl_ep.py` (ensembles), `dl_wb.py` (WeatherBench 2), `dl_era5.py`, `dl_clim.py` (average rain), `ghcnd2.py`, `dl_ghcnh.py` (rain gauges), `dl_field.py` (forecasts at the field sites) |
| 3. Preparation | `prep_e1.py`, `mk.py`, `ghcnh_parse.py`, `ghcnh_parse2.py` |
| 4. Decision model | `engine.py` (orders with notice), `engine2.py` (withdrawal, ponded rice), `engine3.py` (fixed turns, growth stages); `verify.py` and `verify_rules.py` compare them with a separate implementation in plain Python |
| 5. Grid experiments | `e1.py`, `e2.py`, `e3.py`, `cpc.py`, `clim_refs.py`, `nr1.py`, `revision_runs.py`, `rice.py`, `smooth_ifs.py`, `era5_rain_only.py` |
| 6. Rain gauges | `gauge2.py`, `gauge3.py`, `gauge3_rules.py`, `gauge_satellite.py` |
| 7. Field seasons | `field.py`, `field_run.py`, `field3.py` |
| 8. Statistics and figures | `skill.py`, `stats5.py`, `leads.py`, `gauge3_post.py`, `source5.py`, `ens_check2.py`, `figures.py` |

`wb.py` and `fc.py` read the WeatherBench 2 and ECMWF archives, and `agg.py` and `post.py` hold functions that several scripts share. Python 3.11 or later is needed; the packages are listed in `requirements.txt`. Run the scripts from the `code/` folder. In `figures.py`, `figS1`, `figS2` and `figS3` draw the supplementary figures S2, S3 and S4 of the manuscript.

## Result tables

| File | Content |
|---|---|
| `grid_statistics.json` | Global results: field irrigation (km3 per year), savings, offset notice, ordering rules, climate classes, countries, other reference data, sensitivity. Lists hold the estimate and the 95% interval |
| `grid_cells.csv.gz` | Field irrigation per grid cell (million m3 per year) |
| `lead_over_average_rain.json` | Lead of the AI forecast over average rain for each form of delivery (Table 3) |
| `gauge_satellite.json`, `era5_rain_only.json` | Gauge experiment with satellite rain; experiment with ERA5 and climatological ET0 for all users |
| `gauge_statistics.json`, `gauge_ordering_rules.json` | Results at the rain gauges by region, climate class and ordering rule |
| `gauges.csv.gz` | Gauges used, with field irrigation (mm per month) |
| `ghcnh_stations.csv` | Stations of GHCN-hourly considered for the study |
| `field_statistics.json` | Savings for the field seasons |
| `field_seasons_public.csv` | Results per plot for the sites with public data (Bushland, Lleida, Sielinko) |
| `new_zealand_station_statistics.json` | Savings at three weather stations in New Zealand |
| `surface_water_statistics.json`, `paddy_rice.json`, `forecast_skill.json` | Results of the further tests |

Names in the tables: `No forecast` or `none` is a user who expects no rain, `Climatological rain` or `average` one who expects average rain, `ifs` the physics-based forecast and `aifs` the AI forecast. `0d` and `3d` give the notice in days, and `withdraw` means that an order can be withdrawn until the day before delivery. Field irrigation is the water applied plus the crop water deficit.

## Data sources

- ECMWF open data (AIFS, IFS and their ensembles): https://storage.googleapis.com/ecmwf-open-data
- WeatherBench 2: https://storage.googleapis.com/weatherbench2
- ERA5 (ARCO-ERA5): https://storage.googleapis.com/gcp-public-data-arco-era5
- FAO WaPOR version 3: https://storage.googleapis.com/fao-gismgr-wapor-3-data
- CPC Global Unified Precipitation: https://psl.noaa.gov
- GHCN-Daily and GHCN-hourly: NOAA National Centers for Environmental Information
- Area equipped for irrigation: https://doi.org/10.5281/zenodo.14219723; MIRCA2000: https://doi.org/10.5281/zenodo.7422506; Global Map of Irrigation Areas: https://www.fao.org/aquastat
- Field records: Bushland, Texas (https://doi.org/10.15482/USDA.ADC/1528713), Lleida, Spain (https://doi.org/10.5281/zenodo.18099928), Sielinko, Poland (https://doi.org/10.5281/zenodo.24084003)
- Coastlines and countries: Natural Earth (public domain)

The records of the New Zealand trials are being prepared for publication as a data set and are not included here. `field.py` and `field3.py` also run with the public sites only. They expect the field records in `data/field/` (`bushland/`, `z18099928/`, `z24084003/`) and a file `data/field/sites.json` with latitude and longitude per site, for example `{"Bushland": [35.19, -102.10]}`. The daily data of the New Zealand weather stations may not be redistributed under the licence of the provider (Earth Sciences New Zealand).

## Licence

Code: MIT (`LICENSE`). Tables in `results/`: Creative Commons Attribution 4.0 (`LICENSE-DATA.md`).

## Contact

Ahmed G. El-Naggar, IHE Delft Institute for Water Education, a.elnaggar@un-ihe.org
