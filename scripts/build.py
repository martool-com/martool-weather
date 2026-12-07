"""Build the Martool Weather & Sea data files.

Sources
  Wind (10u, 10v) and waves (swh, mwd): ECMWF open data, CC BY 4.0.
  Surface currents (uo, vo): E.U. Copernicus Marine Service,
  GLOBAL_ANALYSISFORECAST_PHY_001_024, daily means.

Output (in --out)
  latest/meta.json            run time, grid, steps, layer encoding, credits
  latest/step_XXX.bin         one file per forecast step, six layers
  latest/tiles/rRRcCC.bin     10 x 10 degree tiles with every step (route checks)
  index.html                  short landing page with credits
  static/                     copied from the repository (coastline file)
  .nojekyll
"""

import argparse
import datetime as dt
import json
import os
import shutil
import sys
import tempfile
import traceback
from pathlib import Path

import numpy as np
import xarray as xr

STEPS = list(range(0, 121, 6))
DLAT = 1.0
LATS = np.arange(90.0, -90.0 - DLAT / 2, -DLAT)
LONS = np.arange(-180.0, 180.0 - DLAT / 2, DLAT)

TILE = 10

CUR_DATASET = "cmems_mod_glo_phy-cur_anfc_0.083deg_P1D-m"
CUR_PRODUCT = "GLOBAL_ANALYSISFORECAST_PHY_001_024"
CUR_DOI = "https://doi.org/10.48670/moi-00016"

# Layer order and encoding inside each step file.
LAYERS = [
    {"name": "u10", "unit": "m/s", "dtype": "int8", "scale": 0.5, "missing": -128},
    {"name": "v10", "unit": "m/s", "dtype": "int8", "scale": 0.5, "missing": -128},
    {"name": "swh", "unit": "m", "dtype": "uint8", "scale": 0.1, "missing": 255},
    {"name": "mwd", "unit": "deg", "dtype": "uint8", "scale": 2.0, "missing": 255},
    {"name": "uo", "unit": "m/s", "dtype": "int8", "scale": 0.02, "missing": -128},
    {"name": "vo", "unit": "m/s", "dtype": "int8", "scale": 0.02, "missing": -128},
]

CREDITS = [
    "Wind and waves: ECMWF open data, licensed under CC BY 4.0 "
    "(https://creativecommons.org/licenses/by/4.0/). "
    "Values are sampled to a 1 degree grid and rounded.",
    "Generated using E.U. Copernicus Marine Service Information; "
    + CUR_DOI
    + ". Surface currents are daily means sampled to a 1 degree grid.",
]


def log(msg):
    print(f"[{dt.datetime.now(dt.timezone.utc):%H:%M:%S}] {msg}", flush=True)


def encode(values, layer):
    v = np.asarray(values, dtype="float64")
    q = np.round(v / layer["scale"])
    if layer["dtype"] == "int8":
        q = np.clip(q, -127, 127)
    else:
        q = np.clip(q, 0, 254)
    q = np.where(np.isfinite(v), q, layer["missing"])
    return q.astype(layer["dtype"])


def to_grid(da):
    """Put a lat/lon field on the 1 degree output grid by nearest sampling."""
    da = da.assign_coords(longitude=((da.longitude + 180) % 360) - 180)
    da = da.sortby("longitude").sortby("latitude", ascending=False)
    out = da.sel(latitude=LATS, longitude=LONS, method="nearest")
    lat_ok = (LATS >= float(da.latitude.min()) - DLAT) & (
        LATS <= float(da.latitude.max()) + DLAT
    )
    arr = out.values.astype("float64")
    arr[..., ~lat_ok, :] = np.nan
    return arr


def fetch_ecmwf(workdir):
    from ecmwf.opendata import Client

    last = None
    for source in ("ecmwf", "aws"):
        try:
            client = Client(source=source, maximum_retries=3, retry_after=30)
            run = client.latest(type="fc", stream="wave", param="swh", step=STEPS[-1])
            log(f"ECMWF source {source}, run {run:%Y-%m-%d %H}Z")
            wind = workdir / "wind.grib2"
            wave = workdir / "wave.grib2"
            client.retrieve(
                date=run, time=run.hour, type="fc", stream="oper",
                param=["10u", "10v"], step=STEPS, target=str(wind),
            )
            client.retrieve(
                date=run, time=run.hour, type="fc", stream="wave",
                param=["swh", "mwd"], step=STEPS, target=str(wave),
            )
            return run, wind, wave
        except Exception as exc:  # try the next mirror
            last = exc
            log(f"ECMWF source {source} failed: {exc}")
    raise RuntimeError(f"ECMWF open data not available: {last}")


def open_grib(path):
    return xr.open_dataset(
        path, engine="cfgrib", backend_kwargs={"indexpath": ""}, decode_timedelta=True
    )


def step_hours(ds):
    return [int(round(s / np.timedelta64(1, "h"))) for s in ds.step.values]


def load_ecmwf(wind_path, wave_path):
    wind = open_grib(wind_path)
    wave = open_grib(wave_path)
    out = {}
    for name, ds in (("u10", wind), ("v10", wind), ("swh", wave), ("mwd", wave)):
        hours = step_hours(ds)
        grid = to_grid(ds[name])
        out[name] = {h: grid[i] for i, h in enumerate(hours)}
    return out


def fetch_currents(run):
    import copernicusmarine

    start = run.date()
    end = (run + dt.timedelta(hours=STEPS[-1])).date()
    ds = copernicusmarine.open_dataset(
        dataset_id=CUR_DATASET,
        variables=["uo", "vo"],
        minimum_depth=0,
        maximum_depth=1,
        start_datetime=f"{start}T00:00:00",
        end_datetime=f"{end}T00:00:00",
        username=os.environ.get("COPERNICUSMARINE_SERVICE_USERNAME"),
        password=os.environ.get("COPERNICUSMARINE_SERVICE_PASSWORD"),
    )
    if "depth" in ds.dims:
        ds = ds.isel(depth=0)
    days = [np.datetime64(t, "D") for t in ds.time.values]
    uo = to_grid(ds["uo"])
    vo = to_grid(ds["vo"])
    log(f"Currents loaded for {days[0]} to {days[-1]}")
    return days, uo, vo


def currents_for_steps(run, days, uo, vo):
    out = {"uo": {}, "vo": {}}
    for h in STEPS:
        valid = np.datetime64(run + dt.timedelta(hours=h), "D")
        diffs = [abs((d - valid).astype(int)) for d in days]
        i = int(np.argmin(diffs))
        if diffs[i] > 1:
            continue
        out["uo"][h] = uo[i]
        out["vo"][h] = vo[i]
    return out


def write_tiles(latest, cube):
    """Write the forecast in 10 x 10 degree tiles with every step in one file.

    cube has shape (steps, layers, nlat, nlon) as raw bytes. Each tile file holds
    the cells of one tile for all steps and layers, ordered step, layer, row, col.
    A route check then loads a few small tiles instead of every global step file.
    """
    tdir = latest / "tiles"
    tdir.mkdir(exist_ok=True)
    nlat, nlon = cube.shape[2], cube.shape[3]
    for r in range(0, (nlat + TILE - 1) // TILE):
        for c in range(0, nlon // TILE):
            block = cube[:, :, r * TILE:(r + 1) * TILE, c * TILE:(c + 1) * TILE]
            (tdir / f"r{r:02d}c{c:02d}.bin").write_bytes(np.ascontiguousarray(block).tobytes())


def write_output(out_dir, run, fields, currents_ok, currents_note):
    latest = out_dir / "latest"
    latest.mkdir(parents=True, exist_ok=True)
    n = LATS.size * LONS.size
    blank = np.full((LATS.size, LONS.size), np.nan)
    steps_written = []
    stack = []
    for h in STEPS:
        if h not in fields["u10"] or h not in fields["swh"]:
            continue
        parts = [encode(fields[l["name"]].get(h, blank), l) for l in LAYERS]
        data = b"".join(p.ravel().tobytes() for p in parts)
        assert len(data) == n * len(LAYERS)
        (latest / f"step_{h:03d}.bin").write_bytes(data)
        steps_written.append(h)
        stack.append(np.stack([p.view("uint8") for p in parts]))
    write_tiles(latest, np.stack(stack))
    meta = {
        "run": f"{run:%Y-%m-%dT%H:00Z}",
        "generated": f"{dt.datetime.now(dt.timezone.utc):%Y-%m-%dT%H:%MZ}",
        "steps": steps_written,
        "file": "step_{step:03d}.bin",
        "grid": {
            "lat0": float(LATS[0]), "dlat": -DLAT, "nlat": int(LATS.size),
            "lon0": float(LONS[0]), "dlon": DLAT, "nlon": int(LONS.size),
            "order": "row-major, north to south, west to east",
        },
        "layers": LAYERS,
        "tiles": {
            "size": TILE,
            "file": "tiles/r{row:02d}c{col:02d}.bin",
            "order": "step, layer, row, col; row 0 starts at lat0, col 0 at lon0; "
                     "the last tile row has fewer rows",
        },
        "currents": {"available": currents_ok, "note": currents_note,
                     "dataset": CUR_DATASET, "product": CUR_PRODUCT, "doi": CUR_DOI},
        "notes": [
            "u10 and v10 are the 10 m wind components; positive u is towards the east.",
            "swh is significant wave height of combined wind sea and swell.",
            "mwd is mean wave direction, the direction the waves come from.",
            "uo and vo are surface current components; positive u is towards the east.",
        ],
        "credits": CREDITS,
    }
    (latest / "meta.json").write_text(json.dumps(meta, indent=1))
    return meta


def write_site(out_dir, meta):
    (out_dir / ".nojekyll").write_text("")
    cur = "available" if meta["currents"]["available"] else "not available in this run"
    html = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="robots" content="noindex">
<title>Martool weather data</title>
<style>body{{font:16px/1.55 Georgia,serif;color:#3a3a3a;max-width:44rem;margin:2rem auto;padding:0 1rem}}
h1{{color:#0f1e2d}}a{{color:#b8762a}}code{{background:#f0ece4;padding:0 .3em}}</style></head>
<body><h1>Martool weather data</h1>
<p>Data files for the Weather &amp; Sea map on <a href="https://martool.com/">Martool</a>.
They are for display only and are not a navigational or routing service.</p>
<p>Forecast run: <strong>{meta['run']}</strong>. Built: {meta['generated']}.
Steps: {meta['steps'][0]} to {meta['steps'][-1]} hours. Surface currents: {cur}.</p>
<p>Format: <a href="latest/meta.json"><code>latest/meta.json</code></a> describes the grid and the
layer encoding of each <code>step_XXX.bin</code> file.</p>
<h2>Sources and credits</h2>
<ul>{''.join(f'<li>{c}</li>' for c in meta['credits'])}</ul>
</body></html>
"""
    (out_dir / "index.html").write_text(html)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="public")
    args = ap.parse_args()
    out_dir = Path(args.out)
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)

    with tempfile.TemporaryDirectory() as tmp:
        run, wind_path, wave_path = fetch_ecmwf(Path(tmp))
        fields = load_ecmwf(wind_path, wave_path)
    log(f"Wind and wave steps: {sorted(fields['u10'])}")

    currents_ok, note = False, ""
    try:
        days, uo, vo = fetch_currents(run)
        fields.update(currents_for_steps(run, days, uo, vo))
        currents_ok = bool(fields["uo"])
        note = "Daily mean surface currents matched to each step by date."
    except Exception as exc:
        traceback.print_exc()
        note = f"Currents could not be fetched in this run: {type(exc).__name__}"
        log(note)

    # Without currents the step files still need the layers; they are written as blanks.
    fields.setdefault("uo", {})
    fields.setdefault("vo", {})
    meta = write_output(out_dir, run, fields, currents_ok, note)
    write_site(out_dir, meta)
    static = Path(__file__).resolve().parent.parent / "static"
    if static.is_dir():
        shutil.copytree(static, out_dir / "static")
    log(f"Done: {len(meta['steps'])} steps written to {out_dir}")


if __name__ == "__main__":
    sys.exit(main())
