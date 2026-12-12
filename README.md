# Climat Zaim model feeds

Independent personal project, not an official weather service or an endorsement by NOAA or ECMWF. Forecast data comes from NOAA/NCEP GFS and ECMWF IFS. These are deterministic forecasts, not observations or ensemble probabilities.

## Read the data

Read `gfs/latest.json` and `ecmwf/latest.json` relative to the GitHub Pages site, match frames by `valid_utc`, and use each file's `run_utc` and `model_name` when labelling it.

- `run_utc` is the model initialization time. `published_utc` is when this JSON was generated. These are not the same. Models can have different run times and stay on the last complete run if a source is late. Downstream clients should show the run time and warn if it is more than 12 hours old.
- Each file includes `model_id`, `model_name`, `variable_list`, `variables` (units and definitions), `source`, `grid`, and `frames`. `status.json` lists the current runs and relative feed paths.
- Every frame has `forecast_hour`, `valid_utc`, `grib_url` and `values`. `values` contains `temperature_2m_c`, `wind_u_10m_ms`, `wind_v_10m_ms`, `pressure_msl_hpa` and `total_precipitation_mm`.
- Each array has 1,176 values, ordered south to north by `grid.latitudes`, then west to east by `grid.longitudes`. The value at row `i`, column `j` is at `i * grid.longitudes.length + j`. If selecting a city, use and label the nearest published grid point. The grid runs from 18°N to 38°N, 20°W to 35°E in 1° steps.
- Leads are +6 h through +144 h every 6 h. `total_precipitation_mm` is the source's total from run start through that frame, not a six-hour amount. If deriving an interval, subtract adjacent totals from the **same model and run** and treat negative differences as a data-quality issue, not zero rainfall. Wind components are earth-relative and point east and north for positive values.

## Sources and processing

The converter reads indexed GRIB2 from the NOAA and ECMWF public cloud copies, with NOAA NOMADS and the ECMWF portal as fallback routes. Only the five required source messages are downloaded through byte ranges where available. The 1° coordinates are exact points in the providers' published 0.25° GRIB2 grid. This converter does not interpolate, average or import values from other models. It only samples points, converts units and rounds for JSON. On unavailable or invalid data it holds the prior valid snapshot with its original timestamps; it does not fill gaps with zero or copy another model's numbers.

- NOAA/NCEP Global Forecast System: [NOAA product reference](https://www.nco.ncep.noaa.gov/pmb/products/gfs/nomads/) and [Registry of Open Data entry](https://registry.opendata.aws/noaa-gfs-bdp-pds/). The JSON is modified by subsetting, unit conversion and rounding; NOAA does not endorse this project.
- ECMWF IFS: This service is based on data and products of the European Centre for Medium-Range Weather Forecasts (ECMWF). Source: [ECMWF Open Data](https://www.ecmwf.int/en/forecasts/datasets/open-data). This ECMWF data is published under a Creative Commons Attribution 4.0 International ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)). The source copyright year is in each file. ECMWF does not accept any liability whatsoever for any error or omission in the data, their availability, or for any loss or damage arising from their use. Modified by subsetting, unit conversion and rounding. See the [ECMWF licensing terms](https://apps.ecmwf.int/datasets/licences/general/).

## Operation

The workflow runs at 05:37, 11:37, 17:37 and 23:37 UTC, or manually from Actions. It uses only standard public-repository runners and GitHub Pages on the free plan, with no paid service, account tokens, or weather keys. The Pages source in repository settings must be **GitHub Actions**. If GitHub disables the schedule after 60 days of inactivity, re-enable it from Actions; a manual run can verify the feed. GitHub can delay or drop scheduled runs. The feeds are snapshots, not a run archive.

Local check with Python 3.10:

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install --only-binary=:all: -r requirements.txt
python -m unittest -v
python build.py --output site
```
