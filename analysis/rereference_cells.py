#!/usr/bin/env python
"""
Rebuild the per-tile cell files with the drift correction referenced to another year (Laura,
2026-11-30: 2019, the most trusted early-mission year, for comparison with the 2023 stock).

Reads each drift-v1 shot file (s3), recomputes rh_shift_m, rh98_c, rh50_c, agbd_c, agbd_c_lo,
agbd_c_hi with correction.Drift.correction(..., reference=<year>) and the same drift table and L4A
models, and aggregates exactly as extract_tile.py (aggregate(), METRICS + CORR_METRICS). Uncorrected
metrics are unchanged. Writes cells_<tile>.parquet and summary_<tile>.json (with the max |difference|
between the drift-v1 recomputation and the stored agbd_c, which must be 0) to --out; skips tiles
whose summary exists. Then: dps/collect.py --done-dir <out> and dps/combine_cells.py as for drift-v1.

  python analysis/rereference_cells.py --reference 2019 --out /home/jovyan/GEDI/results/drift_v1_ref2019/tiles
"""
import argparse
import json
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pyarrow.fs as pafs
import pyarrow.parquet as pq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "extract_tile"))
import correction as C  # noqa: E402
import extract_tile as E  # noqa: E402
from drift_reference_test import shot_files  # noqa: E402


def one(tile, path, M, Dr, ref, out, fs):
    sj = os.path.join(out, f"summary_{tile}.json")
    if os.path.exists(sj):
        return "skip"
    df = pq.read_table(path, filesystem=fs).to_pandas()
    summ = dict(tile=tile, reference=ref, n_shots=len(df), shots_file=path)
    if len(df):
        rh = {p: df[f"rh{p}"].to_numpy(float) for p in (50, 60, 70, 98)}
        st = df.stratum.to_numpy(object)
        valid = df.agbd.notna().to_numpy()
        s_v1 = Dr.correction(df.tcover, df.yr, "central")
        chk = np.where(valid, M.predict(st, rh, s_v1), np.nan) - df.agbd_c.to_numpy(float)
        summ["v1_agbd_c_max_absdiff"] = float(np.nanmax(np.abs(chk))) if np.isfinite(chk).any() else 0.0
        for which, col in (("central", "agbd_c"), ("low", "agbd_c_lo"), ("high", "agbd_c_hi")):
            s = Dr.correction(df.tcover, df.yr, which, reference=ref)
            df[col] = np.where(valid, M.predict(st, rh, s), np.nan)
            if which == "central":
                df["rh_shift_m"] = s
                df["rh98_c"] = df.rh98 + s
                df["rh50_c"] = df.rh50 + s
        cells = E.aggregate(df, E.METRICS + E.CORR_METRICS)
        cells.insert(0, "tile_id", tile)
        tmp = os.path.join(out, f".cells_{tile}.parquet")
        cells.to_parquet(tmp, index=False)
        os.replace(tmp, os.path.join(out, f"cells_{tile}.parquet"))
        summ["n_cell_rows"] = len(cells)
    with open(sj, "w") as f:
        json.dump(summ, f)
    return summ.get("v1_agbd_c_max_absdiff", 0.0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reference", default="2019")
    ap.add_argument("--tiles", nargs="*")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    ref = a.reference if a.reference == "T1" else int(a.reference)
    os.makedirs(a.out, exist_ok=True)
    ex = os.path.join(HERE, "..", "extract_tile")
    M = C.L4AModels(os.path.join(ex, "l4a_model_data.json"), os.path.join(ex, "l4a_overrides.json"))
    Dr = C.Drift(os.path.join(ex, "drift_correction.csv"))
    files = shot_files()
    tiles = a.tiles or sorted(files)
    fs = pafs.S3FileSystem(region="us-west-2")
    print(f"{len(tiles)} tiles, reference {ref}", flush=True)
    worst, n = 0.0, 0
    with ThreadPoolExecutor(a.workers) as pool:
        for i, r in enumerate(pool.map(lambda t: one(t, files[t], M, Dr, ref, a.out, fs), tiles), 1):
            if r != "skip":
                worst = max(worst, r); n += 1
            if i % 200 == 0:
                print(f"  {i}/{len(tiles)}; max drift-v1 recomputation diff so far {worst:.6f}", flush=True)
    print(f"done: {n} tiles written; max |drift-v1 recomputation - stored agbd_c| = {worst:.6f}")


if __name__ == "__main__":
    main()
