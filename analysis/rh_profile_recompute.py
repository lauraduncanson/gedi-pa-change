#!/usr/bin/env python
"""
RH recomputation from the RH0..RH100 energy profile with a corrected ground and restored ground
energy, compared with the uniform shift used in drift-v1 (test on one tile; reads GEDI).

L2A: RH_k = height (relative to the ground = lowest mode) at which the cumulative return energy,
counted from the bottom of the signal, reaches k%. rh_l2a holds RH0..RH100, i.e. the cumulative
energy profile at 1% steps.

  * Ground moved only (ground echo present, lowest mode picked too high by D): the energy profile
    does not change, so every RH_k rises by D = the uniform shift (drift-v1).
  * Ground echo partly missing: a fraction g of the (restored) total energy is put back as a
    narrow return at the corrected ground (old ground - D). New cumulative distribution
        F_new(h) = g * 1[h >= -D] + (1 - g) * F_old(h)
    and RH_k_new = F_new^-1(k) + D. RH98 hardly moves; RH50 drops relative to the uniform shift.

Reported for T2 shots of the tile, by cover class: mean uniform shift D (drift table) and the
mean recomputed minus uniform-shift RH50/60/70/98 for several g (sensitivity), and for g from
--gfrac-table if given (per cover: missing ground fraction in T2).

  python analysis/rh_profile_recompute.py --tile S03_W060 --drift extract_tile/drift_correction.csv \
      --out /home/jovyan/GEDI/results/ground_drift_energy/rh_profile_S03_W060.csv
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "extract_tile"))
sys.path.insert(0, HERE)
import extract_tile as E  # noqa: E402
import drift_correction as D  # noqa: E402

PCTS = (50, 60, 70, 98)
ORDER = D.ORDER
BINS = [0, 10, 30, 50, 70, 80, 90, 101]


def recompute(rh, shift, g, pcts=PCTS):
    """rh: (n, 101) heights of RH0..RH100 relative to the old ground; shift: (n,) D (m, >= 0
    lowers the ground); g: scalar or (n,) restored ground-energy fraction. Returns {k: RH_k new}."""
    n = rh.shape[0]
    g = np.broadcast_to(np.asarray(g, float), (n,))
    lev = np.linspace(0, 1, 101)
    out = {k: np.empty(n) for k in pcts}
    for i in range(n):
        q = np.maximum.accumulate(rh[i])  # monotone
        h0 = -shift[i]
        hs = np.union1d(q, [h0])
        F = (1 - g[i]) * np.interp(hs, q, lev, left=0.0, right=1.0) + g[i] * (hs >= h0)
        F = np.maximum.accumulate(F)
        for k in pcts:
            out[k][i] = np.interp(k / 100, F, hs) + shift[i] if F[0] < k / 100 else h0 + shift[i]
    return out


def read(tile):
    con = E.connect()
    years = sorted({y for a, b in E.EPOCHS.values() for y in range(a, b + 1)})
    files = E.tile_files(con, f"{E.ROOT}/manifest.txt", tile, years)
    fl = ", ".join(f"'{f}'" for f in files)
    return con.sql(f"""
      SELECT shot_number, year(TIMESTAMP '2018-01-01' + to_seconds(delta_time_l2a)) AS yr,
             land_cover_data_landsat_treecover_l2a AS cover, rh_l2a AS rh,
             CASE WHEN {E.L2B_OK} AND rg_l2b + rv_l2b > 0 THEN rg_l2b / (rg_l2b + rv_l2b) END AS gfrac
      FROM read_parquet([{fl}], union_by_name=true)
      WHERE {E.BASE_FILTER} AND land_cover_data_landsat_treecover_l2a BETWEEN 0 AND 100""").df()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tile", default="S03_W060")
    ap.add_argument("--drift", default="extract_tile/drift_correction.csv")
    ap.add_argument("--gs", type=float, nargs="*", default=[0.01, 0.02, 0.05, 0.10])
    ap.add_argument("--gfrac-table", default=None, help="CSV cover_bin, g (missing T2 ground fraction)")
    ap.add_argument("--max-shots", type=int, default=20000, help="T2 shots sampled (speed)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    df = read(a.tile)
    lo, hi = E.EPOCHS["T2"]
    df = df[df.yr.between(lo, hi)]
    df = df.sample(min(len(df), a.max_shots), random_state=0).reset_index(drop=True)
    df["cover_bin"] = pd.cut(df.cover, BINS, right=False, labels=ORDER).astype(str)
    rh = np.vstack(df.rh.to_numpy()).astype(float)
    shift = np.maximum(D.correction(df.cover, df.yr, D.load(a.drift)), 0.0)
    gs = [("g", g) for g in a.gs]
    if a.gfrac_table:
        t = pd.read_csv(a.gfrac_table).set_index("cover_bin").g
        gs.append(("g_est", df.cover_bin.map(t).fillna(0).clip(lower=0).to_numpy()))
    rows = []
    for name, g in gs:
        new = recompute(rh, shift, g)
        d = pd.DataFrame({"cover_bin": df.cover_bin, "shift": shift})
        for k in PCTS:
            d[f"d_rh{k}"] = new[k] - (rh[:, k] + shift)  # recomputed minus uniform shift
        s = d.groupby("cover_bin").mean()
        s["n"] = d.groupby("cover_bin").size()
        s["g"] = float(np.mean(g)) if name == "g" else np.nan
        s["case"] = name
        rows.append(s.reset_index())
    r = pd.concat(rows, ignore_index=True)
    r["o"] = r.cover_bin.map({c: i for i, c in enumerate(ORDER)})
    r = r.sort_values(["case", "g", "o"]).drop(columns="o")
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    r.to_csv(a.out, index=False)
    print(f"{a.tile}: {len(df):,} T2 shots; recomputed minus uniform-shift RH (m), mean by cover")
    print(r.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
