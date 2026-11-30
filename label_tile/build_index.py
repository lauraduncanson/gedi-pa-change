#!/usr/bin/env python
"""
Build disturbance_index.json: which file covers which area, for each 30 m disturbance layer.
Run once on the Hub; the JSON is baked into the label_tile container so jobs need no listing.

Paths are stored as DPS-readable URLs:
  TMF v1.2025 (Source Cooperative, public): https://data.source.coop/epoch/jrc-tmf/v1_2025/<tile>/<layer>.tif
  GFC lossyear (Veronika's copy): Hub mount /home/jovyan/shared-buckets/<user>/... is stored as
  s3://maap-ops-workspace/shared/<user>/... (check with --check)

  python label_tile/build_index.py --out label_tile/disturbance_index.json
  python label_tile/build_index.py --tmf-local /home/jovyan/shared-buckets/leitoldv/JRC_TMF2024 ...   # v1.2024 copy instead
"""
import argparse
import glob
import json
import os

import rasterio

TMF_BUCKET = "us-west-2.opendata.source.coop/epoch/jrc-tmf/v1_2025"
TMF_HTTPS = "https://data.source.coop/epoch/jrc-tmf/v1_2025"
GFC_DIR = "/home/jovyan/shared-buckets/leitoldv/Hansen_GFC2024"
HUB_SHARED, S3_SHARED = "/home/jovyan/shared-buckets/", "s3://maap-ops-workspace/shared/"


def bounds_of(path):
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR"), rasterio.open(path) as s:
        b = s.bounds
        return [b.left, b.bottom, b.right, b.top]


def tmf_from_source_coop():
    import s3fs
    fs = s3fs.S3FileSystem(anon=True, client_kwargs={"region_name": "us-west-2"})
    out = {"tmf_defor": [], "tmf_degr": []}
    for f in fs.glob(f"{TMF_BUCKET}/*/DeforestationYear.tif"):
        folder = f.split("/")[-2]
        for key, layer in (("tmf_defor", "DeforestationYear"), ("tmf_degr", "DegradationYear")):
            url = f"{TMF_HTTPS}/{folder}/{layer}.tif"
            out[key].append([url, bounds_of(url)])
    return out


def tmf_from_local(root):
    out = {}
    for key, layer in (("tmf_defor", "DeforestationYear"), ("tmf_degr", "DegradationYear")):
        files = sorted(glob.glob(os.path.join(root, layer, "*.tif")))
        out[key] = [[f.replace(HUB_SHARED, S3_SHARED), bounds_of(f)] for f in files]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--gfc-dir", default=GFC_DIR)
    ap.add_argument("--gfc-pattern", default="*lossyear*.tif")
    ap.add_argument("--tmf-local", default=None, help="use a local TMF copy (folders DeforestationYear/, DegradationYear/)")
    ap.add_argument("--check", action="store_true", help="open one file of each layer through its stored path")
    a = ap.parse_args()

    idx = tmf_from_local(a.tmf_local) if a.tmf_local else tmf_from_source_coop()
    gfc = sorted(glob.glob(os.path.join(a.gfc_dir, a.gfc_pattern)))
    idx["gfc_loss"] = [[f.replace(HUB_SHARED, S3_SHARED), bounds_of(f)] for f in gfc]
    for k, v in idx.items():
        print(f"{k}: {len(v)} files; e.g. {v[0][0] if v else 'none'}")
    if a.check:
        for k, v in idx.items():
            if v:
                try:
                    bounds_of(v[0][0])
                    print(f"  {k}: stored path opens OK")
                except Exception as err:
                    print(f"  {k}: stored path FAILED ({err})")
    json.dump(idx, open(a.out, "w"), indent=0)
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
