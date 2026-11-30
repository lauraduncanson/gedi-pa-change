#!/usr/bin/env python
"""
Footprint-level disturbance labels for one 1-degree tile.

Reads the shot file written by extract_tile.py (shots_<tile>.parquet; no GEDI re-read) and the
30 m disturbance layers for the tile:
  * JRC TMF DeforestationYear and DegradationYear (v1.2025; year of first event, 0 = never)
  * UMD Global Forest Change lossyear (1..24 = 2001..2024, 0 = no loss)
Pixel rules (fixed before results):
  * disturbed in the window W = 2019-2025: TMF deforestation or degradation year in W, or GFC
    lossyear in W. Type: "defor" if TMF deforestation or GFC loss, else "degr" (TMF degradation only).
  * patches of disturbed pixels smaller than MIN_PATCH (6 pixels, ~0.5 ha, 8-connected) removed.
  * prior disturbance: same sources, years 2001-2018 (also patch-filtered), not disturbed in W.
Footprint rules: 3 x 3 pixel window around the footprint centre (allows ~10 m geolocation error).
  * disturbed if >= 2 of the 9 pixels are disturbed in W; dist_year = earliest year among them;
    dist_type = "defor" if any of those pixels is defor, else "degr".
  * recovering if not disturbed and >= 2 pixels had prior disturbance.
  * otherwise undisturbed.
  * timing (disturbed only): "before" if shot year < dist_year, "after" if >, "same_year" if equal.
Per 1 km EASE2 cell (all pixels of the tile, for area shares): n_pix, n_defor, n_degr, n_prior.

Outputs: shots_dist_<tile>.parquet, cells_dist_<tile>.parquet, dist_summary_<tile>.json

  python label_tile.py --tile S03_W060 --shots .../shots_S03_W060.parquet --out output
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
import rasterio
from rasterio.enums import Resampling
from rasterio.transform import from_origin
from rasterio.windows import from_bounds
from scipy import ndimage

HERE = os.path.dirname(os.path.abspath(__file__))
INDEX = os.environ.get("GEDI_PA_DIST_INDEX", os.path.join(HERE, "disturbance_index.json"))
RES = 0.00025                     # 30 m layers (TMF and GFC share this grid)
WIN_START, WIN_END = 2019, 2025
PRIOR_START = 2001
MIN_PATCH = 6
FOOT_MIN = 2
EASE = dict(res=1000.89502334956, x0=-17367530.4451615, y0=7314540.8306386, ncols=34704)
SHOT_COLS = ["shot_number", "cell_id", "epoch", "yr", "lon", "lat", "agbd", "agbd_c", "agbd_c_lo",
             "agbd_c_hi", "rh98", "rh98_c"]


def tile_bounds(tile, lon, lat):
    """1-degree tile bounds; taken from the shots (robust to the tile-naming convention)."""
    w, s = np.floor(np.nanmin(lon)), np.floor(np.nanmin(lat))
    if np.floor(np.nanmax(lon)) != w or np.floor(np.nanmax(lat)) != s:
        print(f"  note: shots of {tile} span more than one degree; using their full extent")
    return float(w), float(s), float(np.floor(np.nanmax(lon)) + 1), float(np.floor(np.nanmax(lat)) + 1)


def aws_session():
    """MAAP role credentials for GDAL's s3:// reads (GFC copy), from boto3 as in extract_tile.py:
    GDAL does not reliably find the DPS job role by itself."""
    try:
        import boto3
        from rasterio.session import AWSSession
        return AWSSession(boto3.Session(region_name="us-west-2"))
    except Exception as err:
        print(f"boto3 session unavailable ({err}); GDAL uses its own credential chain")
        return None


def read_layer(paths_bounds, bounds, shape, gdal_env):
    """Read the layer for the tile bounds from whichever indexed file contains them (0 if none)."""
    w, s, e, n = bounds
    tol = 2 * RES  # TMF v1.2025 file edges are offset by up to ~0.6 pixel from whole degrees; the
    # boundless read below fills such a sliver with 0. (Exact containment silently missed tiles.)
    for path, (pw, ps, pe, pn) in paths_bounds:
        if pw <= w + tol and ps <= s + tol and pe >= e - tol and pn >= n - tol:
            sess = aws_session() if path.startswith("s3://") else None
            with rasterio.Env(session=sess, **gdal_env) if sess else rasterio.Env(**gdal_env), \
                    rasterio.open(path) as src:
                win = from_bounds(w, s, e, n, src.transform)
                return src.read(1, window=win, out_shape=shape, boundless=True, fill_value=0,
                                resampling=Resampling.nearest), path
    return np.zeros(shape, np.uint16), None


def patch_filter(mask):
    lab, n = ndimage.label(mask, structure=np.ones((3, 3), bool))
    if n == 0:
        return mask
    sizes = np.bincount(lab.ravel())
    keep = sizes >= MIN_PATCH
    keep[0] = False
    return keep[lab]


def cell_ids(lon, lat):
    from pyproj import Transformer
    x, y = Transformer.from_crs("EPSG:4326", "EPSG:6933", always_xy=True).transform(lon, lat)
    col = np.floor((x - EASE["x0"]) / EASE["res"]).astype(np.int64)
    row = np.floor((EASE["y0"] - y) / EASE["res"]).astype(np.int64)
    return row * EASE["ncols"] + col


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tile", required=True)
    ap.add_argument("--shots", required=True, help="shots_<tile>.parquet (local or s3://)")
    ap.add_argument("--index", default=INDEX)
    ap.add_argument("--out", default="output")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    summary = dict(tile=a.tile, n_shots=0)

    def finish():
        with open(os.path.join(a.out, f"dist_summary_{a.tile}.json"), "w") as f:
            json.dump(summary, f)

    try:
        shots = pd.read_parquet(a.shots)
    except Exception as err:
        summary["error"] = f"no shot file: {err}"
        print(summary["error"])
        return finish()
    shots = shots[[c for c in SHOT_COLS if c in shots.columns]]
    summary["n_shots"] = len(shots)
    if shots.empty:
        return finish()

    idx = json.load(open(a.index))
    gdal_env = dict(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", GDAL_HTTP_MAX_RETRY="5",
                    GDAL_HTTP_RETRY_DELAY="2")
    bounds = tile_bounds(a.tile, shots.lon.to_numpy(), shots.lat.to_numpy())
    w, s, e, n = bounds
    shape = (int(round((n - s) / RES)), int(round((e - w) / RES)))
    layers = {}
    for name in ("tmf_defor", "tmf_degr", "gfc_loss"):
        layers[name], src = read_layer(idx[name], bounds, shape, gdal_env)
        summary[f"src_{name}"] = src
    gfc_year = np.where(layers["gfc_loss"] > 0, 2000 + layers["gfc_loss"].astype(np.int32), 0)
    tdef = layers["tmf_defor"].astype(np.int32)
    tdeg = layers["tmf_degr"].astype(np.int32)

    def in_range(y, a0, a1):
        return (y >= a0) & (y <= a1)

    defor_w = in_range(tdef, WIN_START, WIN_END) | in_range(gfc_year, WIN_START, WIN_END)
    degr_w = in_range(tdeg, WIN_START, WIN_END) & ~defor_w
    dist_w = patch_filter(defor_w | degr_w)
    defor_w &= dist_w
    degr_w &= dist_w
    prior = (in_range(tdef, PRIOR_START, WIN_START - 1) | in_range(tdeg, PRIOR_START, WIN_START - 1)
             | in_range(gfc_year, PRIOR_START, WIN_START - 1))
    prior = patch_filter(prior) & ~dist_w
    big = 9999
    year_w = np.full(shape, big, np.int32)
    for y in (tdef, tdeg, gfc_year):
        year_w = np.where(in_range(y, WIN_START, WIN_END) & dist_w, np.minimum(year_w, y), year_w)

    # footprint labels: 3x3 window sums
    k = np.ones((3, 3))
    n_dist = ndimage.convolve(dist_w.astype(np.int16), k, mode="constant")
    n_def = ndimage.convolve(defor_w.astype(np.int16), k, mode="constant")
    n_prior = ndimage.convolve(prior.astype(np.int16), k, mode="constant")
    min_year = ndimage.minimum_filter(year_w, size=3, mode="constant", cval=big)
    tr = from_origin(w, n, RES, RES)
    rows, cols = rasterio.transform.rowcol(tr, shots.lon.to_numpy(), shots.lat.to_numpy())
    rows = np.clip(np.asarray(rows), 0, shape[0] - 1)
    cols = np.clip(np.asarray(cols), 0, shape[1] - 1)
    nd, ndf, npr, my = n_dist[rows, cols], n_def[rows, cols], n_prior[rows, cols], min_year[rows, cols]
    disturbed = nd >= FOOT_MIN
    shots = shots.assign(
        fp_class=np.where(disturbed, "disturbed", np.where(npr >= FOOT_MIN, "recovering", "undisturbed")),
        dist_year=np.where(disturbed, my, np.nan),
        dist_type=np.where(disturbed, np.where(ndf > 0, "defor", "degr"), None))
    yr = shots.yr.to_numpy()
    dy = shots.dist_year.to_numpy()
    shots["timing"] = np.where(~disturbed, None,
                               np.where(yr < dy, "before", np.where(yr > dy, "after", "same_year")))
    shots.to_parquet(os.path.join(a.out, f"shots_dist_{a.tile}.parquet"), index=False)

    # per-cell pixel counts for area shares (every 4th pixel row/col in each direction would be
    # an approximation; all pixels are used here)
    rr, cc = np.mgrid[0:shape[0], 0:shape[1]]
    plon = w + (cc.ravel() + 0.5) * RES
    plat = n - (rr.ravel() + 0.5) * RES
    cid = cell_ids(plon, plat)
    cells = pd.DataFrame({"cell_id": cid, "d": defor_w.ravel(), "g": degr_w.ravel(), "p": prior.ravel()})
    cells = cells.groupby("cell_id").agg(n_pix=("d", "size"), n_defor=("d", "sum"),
                                         n_degr=("g", "sum"), n_prior=("p", "sum")).reset_index()
    cells.insert(0, "tile_id", a.tile)
    cells.to_parquet(os.path.join(a.out, f"cells_dist_{a.tile}.parquet"), index=False)

    vc = shots.fp_class.value_counts()
    summary.update({f"n_{c}": int(vc.get(c, 0)) for c in ("undisturbed", "recovering", "disturbed")},
                   pct_pix_disturbed=float(100 * dist_w.mean()), pct_pix_prior=float(100 * prior.mean()))
    print(json.dumps(summary))
    finish()


if __name__ == "__main__":
    main()
