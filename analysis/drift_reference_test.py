#!/usr/bin/env python
"""
Stock implications of referencing the drift correction to 2019 instead of the T1 mean
(sample estimate; no GEDI re-read, uses the drift-v1 shot files).

drift-v1:  correction = drift(cover, year) - mean drift over T1 shots   (T1 means unchanged)
2019 ref:  correction = drift(cover, year) - drift(cover, 2019)
         = drift-v1 correction - drift-v1 correction(cover, 2019)
so every shot gets an extra cover-dependent constant (largest under dense canopy), the same in
both epochs: absolute AGBD/stocks change, T2 - T1 change should not (only through the
non-linear L4A model and epoch differences in cover mix). Same drift table, same L4A models
(extract_tile/correction.py); central and low/high bounds.

For a random sample of tiles: per shot (L4A-valid, i.e. `agbd` not null) recompute AGBD with
both references, check the drift-v1 recomputation equals the stored `agbd_c`, and sum per
tile x epoch x (in a PA cell or not, output/cell_pa.parquet) x PFT.

  python analysis/drift_reference_test.py --n-tiles 300 --out /home/jovyan/GEDI/results/drift_reference
"""
import argparse
import os
import random
import sys
from concurrent.futures import ThreadPoolExecutor

import boto3
import numpy as np
import pandas as pd
import pyarrow.fs as pafs
import pyarrow.parquet as pq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "extract_tile"))
import correction as C  # noqa: E402

SHOTS = "s3://maap-ops-workspace/lduncanson/dps_output/gedi-pa-change-extract-tile_14/drift-v1/"
COLS = ["cell_id", "epoch", "yr", "tcover", "stratum", "pft_class", "rh50", "rh60", "rh70", "rh98",
        "agbd", "agbd_c", "agbd_c_lo", "agbd_c_hi"]
VARIANTS = ("central", "low", "high")


def shot_files():
    bucket, key = SHOTS[5:].split("/", 1)
    out = {}
    for page in boto3.client("s3").get_paginator("list_objects_v2").paginate(Bucket=bucket, Prefix=key):
        for o in page.get("Contents", []):
            b = o["Key"].rsplit("/", 1)[-1]
            if b.startswith("shots_") and b.endswith(".parquet"):
                t = b[6:-8]
                p = f"{bucket}/{o['Key']}"
                if t not in out or p > out[t]:
                    out[t] = p
    return out


def one(tile, path, M, Dr, pa_cells, fs):
    df = pq.read_table(path, columns=COLS, filesystem=fs).to_pandas()
    df = df[df.agbd.notna() & df.epoch.isin(["T1", "T2"])]
    if df.empty:
        return None
    rh = {p: df[f"rh{p}"].to_numpy(float) for p in (50, 60, 70, 98)}
    st = df.stratum.to_numpy(object)
    out = {}
    for v, col in zip(VARIANTS, ("agbd_c", "agbd_c_lo", "agbd_c_hi")):
        s = Dr.correction(df.tcover, df.yr, v)
        s19 = s - Dr.correction(df.tcover, np.full(len(df), 2019.0), v)
        a = M.predict(st, rh, s)
        out[f"{col}_check"] = np.nanmax(np.abs(a - df[col].to_numpy(float))) if len(df) else 0.0
        df[f"{col}_19"] = M.predict(st, rh, s19)
        if v == "central":
            df["shift"], df["shift19"] = s, s19
    df["in_pa"] = np.isin(df.cell_id.to_numpy(), pa_cells)
    vals = ["agbd", "agbd_c", "agbd_c_19", "agbd_c_lo", "agbd_c_lo_19", "agbd_c_hi", "agbd_c_hi_19",
            "shift", "shift19", "tcover"]
    g = df.groupby(["epoch", "in_pa", "pft_class"])[vals].agg(["sum"]).droplevel(1, axis=1)
    g["n"] = df.groupby(["epoch", "in_pa", "pft_class"]).size()
    g = g.reset_index().assign(tile=tile, **{k: v for k, v in out.items()})
    return g


def summary(g, by):
    s = g.groupby(by)[[c for c in g.columns if c.startswith(("agbd", "shift", "tcover")) and not c.endswith("_check")] + ["n"]].sum()
    m = s.drop(columns="n").div(s.n, axis=0)
    m["n"] = s.n
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-tiles", type=int, default=300)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--cell-pa", default="output/cell_pa.parquet")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    ex = os.path.join(HERE, "..", "extract_tile")
    M = C.L4AModels(os.path.join(ex, "l4a_model_data.json"), os.path.join(ex, "l4a_overrides.json"))
    Dr = C.Drift(os.path.join(ex, "drift_correction.csv"))
    pa_cells = np.unique(pd.read_parquet(a.cell_pa, columns=["cell_id"]).cell_id.to_numpy())
    files = shot_files()
    tiles = sorted(files)
    random.Random(a.seed).shuffle(tiles)
    tiles = tiles[:a.n_tiles]
    fs = pafs.S3FileSystem(region="us-west-2")
    print(f"{len(files)} shot files; sampling {len(tiles)} tiles; {len(pa_cells):,} PA cells", flush=True)
    res = []
    with ThreadPoolExecutor(a.workers) as pool:
        for i, r in enumerate(pool.map(lambda t: one(t, files[t], M, Dr, pa_cells, fs), tiles), 1):
            if r is not None:
                res.append(r)
            if i % 25 == 0:
                print(f"  {i}/{len(tiles)}", flush=True)
    g = pd.concat(res, ignore_index=True)
    g.to_parquet(os.path.join(a.out, "drift_reference_sums.parquet"), index=False)
    chk = g.filter(like="_check").max()
    print("max |recomputed drift-v1 AGBD - stored| (Mg/ha):", chk.round(6).to_dict())

    pd.set_option("display.width", 220)
    cols = ["n", "tcover", "shift", "shift19", "agbd", "agbd_c", "agbd_c_19", "agbd_c_lo_19", "agbd_c_hi_19"]
    for name, d in (("all GEDI shots", g), ("shots in PA cells", g[g.in_pa])):
        m = summary(d, ["epoch"])
        print(f"\n{name}: mean per shot (AGBD Mg/ha, shifts m)")
        print(m[cols].round(3).to_string())
        ch = m.loc["T2"] - m.loc["T1"]
        print("  T2 - T1 change: " + ", ".join(f"{c} {ch[c]:.3f}" for c in
                                                 ["agbd", "agbd_c", "agbd_c_19", "agbd_c_lo", "agbd_c_lo_19",
                                                  "agbd_c_hi", "agbd_c_hi_19"]))
        print("  2019-ref / drift-v1, T1: central {:.4f}  low {:.4f}  high {:.4f}".format(
            m.loc["T1", "agbd_c_19"] / m.loc["T1", "agbd_c"], m.loc["T1", "agbd_c_lo_19"] / m.loc["T1", "agbd_c_lo"],
            m.loc["T1", "agbd_c_hi_19"] / m.loc["T1", "agbd_c_hi"]))
    p = summary(g[g.in_pa], ["pft_class", "epoch"])
    p["ratio_19"] = p.agbd_c_19 / p.agbd_c
    print("\nPA cells by PFT (1 ENT, 2 EBT, 3 DBT, 4 DNT, 5 GSW, 6 grass): 2019-ref / drift-v1")
    print(p[["n", "tcover", "shift", "shift19", "agbd_c", "agbd_c_19", "ratio_19"]].round(3).to_string())


if __name__ == "__main__":
    main()
