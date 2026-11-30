#!/usr/bin/env python
"""
Does incidence angle explain the ground-finding drift? Uses ground_drift_stats.parquet from
ground_drift_quicklook.py with `laser` and `inc_bin` keys (no GEDI re-read). Gentle slopes only.

  1. Incidence mix: share of shots per 1-degree incidence bin, by epoch and year, all cover and
     90-100% cover.
  2. Incidence effect at fixed time: within tile x cover x year (x laser), WLS slope of the mean
     ground residual on incidence (bin midpoints), averaged over tiles (weights = shots).
     Comparing shots of the same tile and year removes time, so this is the incidence effect alone
     (m of ground residual per degree off nadir). 95% CI by resampling tiles.
  3. Drift with and without holding incidence fixed: drift_correction.fit as for the table
     (rate on 2020+, 2019 offset), (a) as now, (b) year vs T1 compared within the same incidence
     bin (`within=["inc_bin"]`). If (b) excess rates are much smaller, the drift is mostly the
     change in pointing geometry; if similar, it is drift at a given geometry. Also per laser.

  python analysis/ground_drift_incidence.py --stats .../ground_drift_inc/ground_drift_stats.parquet --out .../ground_drift_inc
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import drift_correction as D  # noqa: E402

MID = {"0-1": 0.5, "1-2": 1.5, "2-3": 2.5, "3-4": 3.5, "4-5": 4.5, "5-6": 5.5, "6+": 6.5}


def mix(st):
    out = []
    for name, d in (("all", st), ("90-100%", st[st.cover_bin == "90-100%"])):
        for by in (["epoch"], ["yr"]):
            t = d.groupby(by + ["inc_bin"]).n.sum().unstack().fillna(0)
            t = t[[c for c in MID if c in t]]
            mean_inc = (t * pd.Series(MID)[t.columns]).sum(1) / t.sum(1)
            t = 100 * t.div(t.sum(1), axis=0)
            t["mean_inc_deg"] = mean_inc
            t.index = [f"{name} {by[0]} {i}" for i in t.index]
            out.append(t)
    return pd.concat(out)


def inc_slopes(st, by, min_n=30):
    g = st.groupby(["tile_id", "cover_bin", "yr", *by, "inc_bin"])[["n", "s"]].sum().reset_index()
    g = g[g.n >= min_n]
    g["x"] = g.inc_bin.map(MID)
    g["m"] = g.s / g.n

    def slope(d):
        if d.x.nunique() < 2:
            return pd.Series({"b": np.nan, "w": 0.0})
        xm = np.average(d.x, weights=d.n)
        sxx = np.sum(d.n * (d.x - xm) ** 2)
        return pd.Series({"b": np.sum(d.n * (d.x - xm) * (d.m - np.average(d.m, weights=d.n))) / sxx,
                          "w": sxx})

    s = g.groupby(["tile_id", "cover_bin", "yr", *by]).apply(slope, include_groups=False).dropna().reset_index()
    s = s[s.w > 0]
    return s


def summarise_slopes(s, by, n_boot=300, seed=0):
    rng = np.random.default_rng(seed)
    tiles = s.tile_id.unique()
    keys = ["cover_bin", *by]
    est = s.groupby(keys).apply(lambda d: np.average(d.b, weights=d.w), include_groups=False)
    grp = {t: x for t, x in s.groupby("tile_id")}
    boots = []
    for _ in range(n_boot):
        b = pd.concat([grp[t] for t in rng.choice(tiles, len(tiles))])
        boots.append(b.groupby(keys).apply(lambda d: np.average(d.b, weights=d.w), include_groups=False))
    B = pd.concat(boots, axis=1)
    out = pd.DataFrame({"slope_m_per_deg": est, "lo": B.quantile(0.025, axis=1), "hi": B.quantile(0.975, axis=1),
                        "n_tiles": s.groupby(keys).tile_id.nunique()}).reset_index()
    out["o"] = out.cover_bin.map({c: i for i, c in enumerate(D.ORDER)})
    return out.sort_values(["o", *by]).drop(columns="o")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stats", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-boot", type=int, default=300)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    st = pd.read_parquet(a.stats)
    st = st[st.gentle & st.cover_bin.isin(D.ORDER)]
    pd.set_option("display.width", 200)

    m = mix(st)
    m.to_csv(os.path.join(a.out, "incidence_mix.csv"))
    print("1. Share of shots (%) by incidence bin (deg), gentle slopes\n", m.round(1).to_string())

    s = summarise_slopes(inc_slopes(st, []), [], a.n_boot)
    sl = summarise_slopes(inc_slopes(st, ["laser"]), ["laser"], a.n_boot)
    s.to_csv(os.path.join(a.out, "incidence_slope.csv"), index=False)
    sl.to_csv(os.path.join(a.out, "incidence_slope_laser.csv"), index=False)
    print("\n2. Ground residual vs incidence at fixed tile and year (m per degree; + = ground higher)")
    print(s.round(3).to_string(index=False))
    print(sl.round(3).to_string(index=False))

    rows = []
    for label, within in (("as now", ()), ("within incidence bin", ("inc_bin",))):
        t, _ = D.fit(st, n_boot=a.n_boot, within=within)
        rows.append(t.assign(fit=label, laser="both"))
        for las, d in st.groupby("laser"):
            t, _ = D.fit(d, n_boot=a.n_boot, within=within)
            rows.append(t.assign(fit=label, laser=las))
    for r in rows:
        r.attrs = {}
    f = pd.concat(rows, ignore_index=True)
    f.to_csv(os.path.join(a.out, "drift_fit_incidence.csv"), index=False)
    cols = ["fit", "laser", "cover_bin", "n_tiles", "rate", "excess_rate", "excess_lo", "excess_hi", "offset_2019"]
    print("\n3. Drift fit (m/yr), as now vs comparing years within the same incidence bin")
    print(f[cols].round(3).to_string(index=False))

    if "s_g" in st:
        e = energy_rates(st, a.n_boot)
        e.to_csv(os.path.join(a.out, "energy_rates.csv"), index=False)
        print("\n4. Within-tile rates per year, 2020+ (heights m/yr; gfrac = L2B rg/(rg+rv) per yr)")
        print(e.round(4).to_string(index=False))


VARS = {  # name: (count column, sum columns added together)
    "ground": ("n", ["s"]),
    "rh50": ("n", ["s_rh50"]), "rh98": ("n", ["s_rh98"]),
    "lvl50": ("n", ["s", "s_rh50"]), "lvl98": ("n", ["s", "s_rh98"]),
    "gfrac": ("n_g", ["s_g"]),
}


def energy_rates(st, n_boot=300, seed=0, min_n=30):
    """Within-tile rate (WLS on year, 2020+, as in the drift fit) of each VARS variable, per cover,
    for: all shots; per laser; and with years compared within the same incidence bin. Shared tile
    resamples give a CI for rh50 - rh98."""
    st = st[st.yr >= 2020]
    tiles = np.array(sorted(st.tile_id.unique()))
    rng = np.random.default_rng(seed)
    picks = [rng.choice(tiles, len(tiles)) for _ in range(n_boot)]
    out = []
    cases = [("all", st, ())] + [(f"laser {l}", d, ()) for l, d in st.groupby("laser")] \
        + [("within inc_bin", st, ("inc_bin",))]
    for name, d, within in cases:
        ye = {}
        for v, (nc, sc) in VARS.items():
            x = d.assign(n=d[nc], s=d[sc].sum(axis=1))[["tile_id", "cover_bin", "yr", "epoch", "inc_bin", "n", "s"]]
            ye[v] = D.year_effects(x, min_n, within)
        est = {v: {cb: D.wls_slope(y[y.cover_bin == cb]) for cb in D.ORDER} for v, y in ye.items()}
        by = {v: {t: g for t, g in y.groupby("tile_id")} for v, y in ye.items()}
        gaps = []
        for p in picks:
            r = {}
            for v in ("rh50", "rh98"):
                b = pd.concat([by[v][t] for t in p if t in by[v]])
                r[v] = {cb: D.wls_slope(b[b.cover_bin == cb]) for cb in D.ORDER}
            gaps.append({cb: r["rh50"][cb] - r["rh98"][cb] for cb in D.ORDER})
        G = pd.DataFrame(gaps)
        for cb in D.ORDER:
            row = {"case": name, "cover_bin": cb}
            row.update({v: est[v][cb] for v in VARS})
            row["rh50_minus_rh98"] = est["rh50"][cb] - est["rh98"][cb]
            row["gap_lo"], row["gap_hi"] = np.nanpercentile(G[cb], [2.5, 97.5])
            out.append(row)
    return pd.DataFrame(out)


if __name__ == "__main__":
    main()
