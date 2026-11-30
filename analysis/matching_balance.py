#!/usr/bin/env python
"""
Covariate balance of two matching runs, per PA (CLAUDE.md, "Matching: propensity model").

  python analysis/matching_balance.py --runs linear=output/global_matches/BRA logit=output/global_matches_logit/BRA \
      --inputs s3://maap-ops-workspace/lduncanson/gedi_pa_change/matching_inputs_global --units BRA_01 BRA_02 ... \
      --attrs output/totals_pa_attrs.parquet --forest /home/jovyan/GEDI/results/pa_attributes.csv \
      --out results/matching_balance/BRA

Per PA (matches pooled over the PA's country x biome units, as in did_country.py): mean and SD of
every propensity covariate over matched PA cells and over matched control cells;
SMD = (mean PA - mean control) / sqrt((SD PA^2 + SD control^2) / 2). If the pooled SD is 0 the
SMD is 0 when the means are equal, otherwise infinite.
A PA is balanced at threshold t if it has >= MIN_CELLS matched PA cells and every |SMD| < t
(t = 0.25 headline, 0.1 also reported). The denominator is every PA in the matching inputs, so
PAs a run fails to match count as not balanced. Compared: number and share of PAs balanced, and
the total PA area (dissolved, overlaps removed; totals.py attrs) and forest area
(pa_attributes.py) they cover. DiD and biomass change are not read: the decision is on balance
only.

Outputs in --out: balance_by_pa.csv (one row per run x PA, SMD per covariate) and
balance_summary.csv (one row per run x threshold); summary printed.
"""
import argparse
import glob
import os
import tempfile

import numpy as np
import pandas as pd
import pyreadr

COVARS = ["mean_temp", "max_temp", "min_temp", "prec", "elevation", "slope",
          "d2road", "d2city", "popden", "popcnt", "tt2city", "gedi_l4b"]
THRESHOLDS = (0.25, 0.1)
MIN_CELLS = 10


def read_rds(path):
    r = pyreadr.read_r(path)
    return next(iter(r.values())) if r else pd.DataFrame()


def input_pas(prefix, units):
    """PA ids in the matching inputs (the denominator)."""
    import boto3
    s3 = boto3.client("s3")
    ids = set()
    for u in units:
        bucket, key = prefix.replace("s3://", "").split("/", 1)
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, "pa.RDS")
            s3.download_file(bucket, f"{key.rstrip('/')}/{u}/{u}_prepped_PAs.RDS", f)
            ids |= set(read_rds(f).pa_id.astype(str).unique())
    return ids


def per_pa(folder):
    rows = []
    files = glob.glob(os.path.join(folder, "**", "*_matching_results.RDS"), recursive=True)
    frames = [read_rds(f) for f in files]
    m = pd.concat([d for d in frames if len(d)], ignore_index=True)
    m["pa_id"] = m.pa_id.astype(str)
    covs = [c for c in COVARS if c in m.columns]
    for pid, g in m.groupby("pa_id"):
        t, c = g[g.status.astype(bool)], g[~g.status.astype(bool)]
        r = {"pa_id": pid, "n_pa_cells": len(t), "n_ctl_cells": len(c)}
        for v in covs:
            mt, mc = t[v].mean(), c[v].mean()
            sd = np.sqrt((t[v].std() ** 2 + c[v].std() ** 2) / 2)
            if not np.isfinite(sd) or sd == 0:
                smd = 0.0 if np.isclose(mt, mc) else np.inf
            else:
                smd = (mt - mc) / sd
            r[f"smd_{v}"] = smd
        rows.append(r)
    out = pd.DataFrame(rows)
    out["max_abs_smd"] = out.filter(like="smd_").abs().max(axis=1)
    return out, covs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", nargs="+", required=True, help="name=folder of per-PA matching RDS files")
    ap.add_argument("--inputs", required=True, help="s3:// prefix of the matching inputs (<prefix>/<unit>/)")
    ap.add_argument("--units", nargs="+", required=True)
    ap.add_argument("--attrs", default="output/totals_pa_attrs.parquet")
    ap.add_argument("--forest", default=None, help="optional CSV with forest_area_ha (default: from --attrs)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    pas = pd.DataFrame({"pa_id": sorted(input_pas(a.inputs, a.units))})
    cols = ["pa_id", "area_scaled_ha"] + (["forest_area_ha"] if not a.forest else [])
    at = pd.read_parquet(a.attrs)
    if "forest_area_ha" not in at and not a.forest:
        at["forest_area_ha"] = np.nan
    at = at[cols].assign(pa_id=lambda d: d.pa_id.astype(str))
    pas = pas.merge(at, on="pa_id", how="left")
    if not a.forest:
        pass  # forest_area_ha from the attributes table (totals.py forest)
    elif a.forest:
        fa = pd.read_csv(a.forest)[["pa_id", "forest_area_ha"]].assign(pa_id=lambda d: d.pa_id.astype(str))
        pas = pas.merge(fa.groupby("pa_id", as_index=False).forest_area_ha.sum(), on="pa_id", how="left")
    pas[["area_scaled_ha", "forest_area_ha"]] = pas[["area_scaled_ha", "forest_area_ha"]].fillna(0)
    print(f"{len(pas):,} PAs in the inputs of {len(a.units)} units; "
          f"{pas.area_scaled_ha.sum() / 1e6:.1f} Mha PA area, {pas.forest_area_ha.sum() / 1e6:.1f} Mha forest")

    tabs, summ = [], []
    for spec in a.runs:
        name, folder = spec.split("=", 1)
        b, covs = per_pa(folder)
        t = pas.merge(b, on="pa_id", how="left")
        t["n_pa_cells"] = t.n_pa_cells.fillna(0)
        t.insert(0, "run", name)
        tabs.append(t)
        for thr in THRESHOLDS:
            ok = (t.n_pa_cells >= MIN_CELLS) & (t.max_abs_smd < thr)
            summ.append(dict(run=name, threshold=thr, n_pas=len(t), n_matched=int((t.n_pa_cells > 0).sum()),
                             n_matched_min_cells=int((t.n_pa_cells >= MIN_CELLS).sum()), n_balanced=int(ok.sum()),
                             pct_pas_balanced=100 * ok.mean(),
                             area_balanced_mha=t.area_scaled_ha[ok].sum() / 1e6,
                             pct_area_balanced=100 * t.area_scaled_ha[ok].sum() / t.area_scaled_ha.sum(),
                             forest_balanced_mha=t.forest_area_ha[ok].sum() / 1e6,
                             pct_forest_balanced=(100 * t.forest_area_ha[ok].sum() / t.forest_area_ha.sum()
                                                  if t.forest_area_ha.sum() > 0 else np.nan),
                             matched_pa_cells=int(t.n_pa_cells.sum())))
        worst = t[t.n_pa_cells > 0].filter(like="smd_").abs()
        worst = (worst.ge(0.25)).mean().sort_values(ascending=False)
        print(f"{name}: share of matched PAs failing |SMD| < 0.25, by covariate: "
              + ", ".join(f"{k[4:]} {100 * v:.0f}%" for k, v in worst.head(5).items()))
    pd.concat(tabs, ignore_index=True).to_csv(os.path.join(a.out, "balance_by_pa.csv"), index=False)
    s = pd.DataFrame(summ)
    s.to_csv(os.path.join(a.out, "balance_summary.csv"), index=False)
    print(s.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
