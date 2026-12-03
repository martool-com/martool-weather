# Martool weather data

Builds the data files behind the Weather & Sea map on [Martool](https://martool.com/).
A scheduled GitHub Actions job runs twice a day and publishes the files with GitHub Pages:

https://martool-com.github.io/martool-weather/latest/meta.json

The data is for display only. It is not a navigational, routing or safety service.

## What it contains

| Layer | Source | Notes |
|---|---|---|
| Wind at 10 m (u, v) | ECMWF open data, IFS HRES | 0 to 120 h, every 6 h |
| Significant wave height, mean wave direction | ECMWF open data, wave model | Combined wind sea and swell |
| Surface currents (u, v) | Copernicus Marine, GLOBAL_ANALYSISFORECAST_PHY_001_024 | Daily means |

All layers are sampled to a 1 degree global grid and rounded. Each `latest/step_XXX.bin`
file holds six layers. `latest/meta.json` describes the grid, the layer order and the
scale of each layer.

## Licences and credits

- Wind and waves: ECMWF open data, licensed under
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The values have been sampled
  and rounded by Martool.
- Currents: Generated using E.U. Copernicus Marine Service Information;
  https://doi.org/10.48670/moi-00016

## Running it

The job needs two repository secrets for Copernicus Marine:
`COPERNICUSMARINE_USERNAME` and `COPERNICUSMARINE_PASSWORD`.
If the currents cannot be fetched, the job still publishes wind and waves and
says so in `meta.json`.

Local run: `pip install -r requirements.txt` and `python scripts/build.py --out public`.
