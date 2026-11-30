#!/usr/bin/env python
"""
Run label_tile.py on the Hub for the tiles covering one country's matched cells (e.g. Brazil),
reading the shot files from the drift-v1 extraction outputs. Finished tiles are skipped, so an
interrupted run can simply be restarted.

  python label_tile/run_local.py --matches <BRA matching RDS> --iso3 BRA \
      --shots-dir /home/jovyan/my-private-bucket/<drift-v1 output folder> \
      --index label_tile/disturbance_index.json --out /home/jovyan/GEDI/results/disturbance --workers 3
"""
import argparse
import glob
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "analysis"))


def tile_id(lon, lat):
    la, lo = int(np.floor(lat)), int(np.floor(lon))
    return f"{'N' if la >= 0 else 'S'}{abs(la):02d}_{'E' if lo >= 0 else 'W'}{abs(lo):03d}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--matches", required=True)
    ap.add_argument("--iso3", required=True)
    ap.add_argument("--shots-dir", required=True, help="folder containing shots_<tile>.parquet (searched recursively), or an s3:// prefix")
    ap.add_argument("--index", default=os.path.join(HERE, "disturbance_index.json"))
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=3)
    a = ap.parse_args()

    from did_country import read_matches
    m = read_matches(a.matches, a.iso3)
    tiles = sorted({tile_id(x, y) for x, y in zip(m.lon, m.lat)})
    if a.shots_dir.startswith("s3://"):  # list on S3 (the bucket mount can drop); latest file per tile
        import boto3
        bucket, prefix = a.shots_dir[5:].split("/", 1)
        shots = {}
        for page in boto3.client("s3").get_paginator("list_objects_v2").paginate(Bucket=bucket, Prefix=prefix):
            for o in page.get("Contents", []):
                k = o["Key"]; base = os.path.basename(k)
                if base.startswith("shots_") and base.endswith(".parquet"):
                    shots[base[6:-8]] = f"s3://{bucket}/{k}"
    else:
        shots = {os.path.basename(f)[6:-8]: f for f in glob.glob(os.path.join(a.shots_dir, "**", "shots_*.parquet"),
                                                                  recursive=True)}
    os.makedirs(a.out, exist_ok=True)
    done = {os.path.basename(f)[13:-5] for f in glob.glob(os.path.join(a.out, "dist_summary_*.json"))}
    todo = [t for t in tiles if t in shots and t not in done]
    print(f"{len(tiles)} tiles cover {a.iso3}'s matched cells; {len([t for t in tiles if t in shots])} have shot files; "
          f"{len(done & set(tiles))} already labelled; running {len(todo)}")

    def run(t):
        r = subprocess.run([sys.executable, os.path.join(HERE, "label_tile.py"), "--tile", t,
                            "--shots", shots[t], "--index", a.index, "--out", a.out],
                           capture_output=True, text=True)
        return t, r.returncode, r.stderr[-300:]

    with ThreadPoolExecutor(a.workers) as ex:
        for i, (t, rc, err) in enumerate(ex.map(run, todo), 1):
            if rc != 0:
                print(f"  {t} FAILED: {err}")
            if i % 10 == 0:
                print(f"  {i}/{len(todo)} tiles", flush=True)
    print("done")


if __name__ == "__main__":
    main()
