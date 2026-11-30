#!/usr/bin/env python
"""
How much of the biomass change in PAs and their counterfactuals comes from visible disturbance?

Footprint-level design (label_tile.py), no cell thresholds. For a group of matched cells
(protected, or their matched controls) in a country:
  area shares s_k (30 m pixels, patch-filtered) for k = undisturbed, recovering, defor, degr
  stratum change d_k:
     undisturbed / recovering: mean(T2 footprints of that class) - mean(T1 footprints of that class)
     defor / degr: mean(T2 footprints disturbed *before* the shot) - mean(T1 footprints over
                   pixels disturbed *after* the shot)   [loss per hectare disturbed]
  mean change = sum_k s_k d_k; contribution_k = s_k d_k (Mg/ha of the group's forest)
  DiD = change_P - change_C = composition + within:
     composition = sum_k (s_Pk - s_Ck) d_Pk     (protection effect via less disturbed area)
     within      = sum_k s_Ck (d_Pk - d_Ck)     (different change in the same kind of forest,
                                                 e.g. less invisible loss in undisturbed PA forest)
  Tg = Mg/ha x area of all PAs in the country, on two bases (Laura, 2026-11-30): forest area
  (contribution_Tg; forest_area_ha) and total PA area (contribution_Tg_pa_area; pa_area_ha), both
  from the totals attributes table (output/totals_pa_attrs.parquet: dissolved WDPA area, overlaps
  removed; forest area = PA area x share of the PA's GEDI cells with forest PFT).
A stratum needs >= --min-shots footprints in each period; defor/degr fall back to the pooled
disturbed change when one type is too thin. CIs: bootstrap over PAs (with their controls).

  python analysis/attribution.py country --iso3 BRA --matches <RDS> --dist-dir <label outputs> \
      --attributes output/totals_pa_attrs.parquet --out /home/jovyan/GEDI/results/attribution
  python analysis/attribution.py combine --out /home/jovyan/GEDI/results/attribution \
      --attributes output/totals_pa_attrs.parquet
"""
import argparse
import glob
import os

import duckdb
import numpy as np
import pandas as pd

from did_country import add_cell_id, read_matches

KS = ["undisturbed", "recovering", "defor", "degr"]
REGIONS = {1: "Europe", 2: "North Asia", 3: "Australasia", 4: "Africa",
           5: "South Asia", 6: "South America", 7: "North America"}


def load(dist_dir, cells, metrics):
    """Per-cell sufficient statistics, aggregated in DuckDB (the footprints themselves do not fit in
    memory for large countries): shots -> (cell_id, k, epoch) with count and sum per metric, using
    the same stratum and timing rules as before; pixels -> per-cell disturbed / prior counts."""
    con = duckdb.connect()
    con.sql("SET memory_limit = '8GB'; SET preserve_insertion_order = false;")
    con.register("m", pd.DataFrame({"cell_id": np.unique(cells)}))
    sp = os.path.join(dist_dir, "**", "shots_dist_*.parquet")
    cp = os.path.join(dist_dir, "**", "cells_dist_*.parquet")
    cols = set(con.sql(f"SELECT * FROM read_parquet('{sp}', union_by_name=true) LIMIT 0").columns)
    metrics = [x for x in metrics if x in cols]
    aggs = ", ".join(f"count({x}) AS n_{x}, sum({x}) AS s_{x}" for x in metrics)
    # k: undisturbed / recovering, or the disturbance type; disturbed footprints only when the
    # shot is T1 before the event or T2 after it (same-year and other combinations excluded)
    st = con.sql(f"""
        SELECT cell_id, CASE WHEN fp_class = 'disturbed' THEN coalesce(dist_type, 'defor') ELSE fp_class END AS k,
               epoch, {aggs}, count(*) AS n_all
        FROM read_parquet('{sp}', union_by_name=true) JOIN m USING (cell_id)
        WHERE fp_class <> 'disturbed' OR (epoch = 'T1' AND timing = 'before') OR (epoch = 'T2' AND timing = 'after')
        GROUP BY 1, 2, 3""").df()
    cls = con.sql(f"""SELECT fp_class, count(*) n FROM read_parquet('{sp}', union_by_name=true) JOIN m USING (cell_id)
                      GROUP BY 1""").df()
    pix = con.sql(f"""SELECT cell_id, sum(n_pix) n_pix, sum(n_defor) n_defor, sum(n_degr) n_degr,
                      sum(n_prior) n_prior FROM read_parquet('{cp}') c JOIN m USING (cell_id)
                      GROUP BY cell_id""").df()
    return st, pix, metrics, dict(zip(cls.fp_class, cls.n))


def unit_stats(matches, st, pix, metrics):
    """Sufficient statistics per PA x status: pixel sums and per-stratum/period (n, sum)."""
    u = matches[["pa_id", "status", "cell_id"]].drop_duplicates()
    px = u.merge(pix, on="cell_id").groupby(["pa_id", "status"])[["n_pix", "n_defor", "n_degr", "n_prior"]].sum()
    j = u.merge(st, on="cell_id")
    agg = {}
    for m in metrics:
        g = j.groupby(["pa_id", "status", "k", "epoch"])[[f"n_{m}", f"s_{m}"]].sum()
        g.columns = ["size", "sum"]
        agg[m] = g[g["size"] > 0]
    return px, agg


def decompose(px, agg, metric, pa_ids, min_shots):
    """Country-level decomposition for a set of PA ids (pooling their units). pa_ids may repeat (a
    bootstrap draw): each PA's sums are counted as many times as it was drawn."""
    w = pd.Series(pa_ids).value_counts()
    pw = px.index.get_level_values("pa_id").map(w).fillna(0).to_numpy()
    pxs = px.mul(pw, axis=0)[pw > 0].groupby("status").sum()
    g = agg[metric]
    gw = g.index.get_level_values("pa_id").map(w).fillna(0).to_numpy()
    g = g.mul(gw, axis=0)[gw > 0].groupby(["status", "k", "epoch"]).sum()
    out = {}
    for st in (True, False):
        if st not in pxs.index:
            return None
        p = pxs.loc[st]
        sh = {"defor": p.n_defor / p.n_pix, "degr": p.n_degr / p.n_pix, "recovering": p.n_prior / p.n_pix}
        sh["undisturbed"] = 1 - sum(sh.values())

        def delta(ks):
            try:
                t2 = sum(g.loc[(st, k, "T2")]["sum"] for k in ks if (st, k, "T2") in g.index)
                n2 = sum(g.loc[(st, k, "T2")]["size"] for k in ks if (st, k, "T2") in g.index)
                t1 = sum(g.loc[(st, k, "T1")]["sum"] for k in ks if (st, k, "T1") in g.index)
                n1 = sum(g.loc[(st, k, "T1")]["size"] for k in ks if (st, k, "T1") in g.index)
            except KeyError:
                return np.nan, 0, 0
            if n1 < min_shots or n2 < min_shots:
                return np.nan, n1, n2
            return t2 / n2 - t1 / n1, n1, n2

        d, n = {}, {}
        for k in ("undisturbed", "recovering"):
            d[k], *n[k] = delta([k])
        pooled, *n["disturbed"] = delta(["defor", "degr"])
        for k in ("defor", "degr"):
            dk, *n[k] = delta([k])
            d[k] = dk if np.isfinite(dk) else pooled
        out[st] = dict(share=sh, delta=d, n=n)
    return out


def summarise(res):
    rows = []
    P, C = res[True], res[False]
    for grp, r in (("protected", P), ("counterfactual", C)):
        tot = 0.0
        for k in KS:
            c = r["share"][k] * r["delta"][k] if np.isfinite(r["delta"][k]) else (0.0 if r["share"][k] == 0 else np.nan)
            tot += c
            rows.append(dict(group=grp, component=k, share=r["share"][k], delta=r["delta"][k], contribution=c,
                             n_t1=r["n"].get(k, [0, 0])[0], n_t2=r["n"].get(k, [0, 0])[1]))
        rows.append(dict(group=grp, component="total", share=1.0, delta=np.nan, contribution=tot))
    comp = sum((P["share"][k] - C["share"][k]) * P["delta"][k] for k in KS)
    within = sum(C["share"][k] * (P["delta"][k] - C["delta"][k]) for k in KS)
    rows += [dict(group="DiD", component="composition", contribution=comp),
             dict(group="DiD", component="within", contribution=within),
             dict(group="DiD", component="total", contribution=comp + within)]
    for k in KS:
        rows.append(dict(group="DiD", component=f"composition_{k}",
                         contribution=(P["share"][k] - C["share"][k]) * P["delta"][k]))
        rows.append(dict(group="DiD", component=f"within_{k}",
                         contribution=C["share"][k] * (P["delta"][k] - C["delta"][k])))
    return pd.DataFrame(rows)


def run_country(a):
    m = add_cell_id(read_matches(a.matches, a.iso3))
    st, pix, metrics, cls = load(a.dist_dir, m.cell_id.to_numpy(), a.metrics)
    print(f"{a.iso3}: {sum(cls.values()):,} labelled footprints in matched cells; {cls}")
    px, agg = unit_stats(m, st, pix, metrics)
    attrs = read_attrs(a.attributes)
    ci = attrs[attrs.iso3 == a.iso3]
    area, pa_area = ci.forest_area_ha.sum(), ci.pa_area_ha.sum()
    pa_ids = m.pa_id.unique()
    rng = np.random.default_rng(0)
    os.makedirs(a.out, exist_ok=True)
    allres, draws = [], []
    for metric in metrics:
        res = decompose(px, agg, metric, pa_ids, a.min_shots)
        if res is None:
            continue
        s = summarise(res)
        s["contribution_Tg"] = s.contribution * area / 1e6
        s["contribution_Tg_pa_area"] = s.contribution * pa_area / 1e6
        bt = []
        for b in range(a.n_boot):
            r = decompose(px, agg, metric, rng.choice(pa_ids, len(pa_ids)), a.min_shots)
            if r is not None:
                bt.append(summarise(r)[["group", "component", "contribution"]].assign(draw=b))
        if bt:
            bt = pd.concat(bt)
            q = bt.groupby(["group", "component"]).contribution.quantile([0.025, 0.975]).unstack()
            q.columns = ["lo", "hi"]
            s = s.merge(q.reset_index(), on=["group", "component"], how="left")
            draws.append(bt.assign(metric=metric, iso3=a.iso3, contribution_Tg=bt.contribution * area / 1e6,
                                   contribution_Tg_pa_area=bt.contribution * pa_area / 1e6))
        s.insert(0, "metric", metric)
        allres.append(s)
    out = pd.concat(allres).assign(iso3=a.iso3, forest_area_ha=area, pa_area_ha=pa_area)
    out.to_csv(os.path.join(a.out, f"attribution_{a.iso3}.csv"), index=False)
    if draws:
        pd.concat(draws).to_parquet(os.path.join(a.out, f"attribution_draws_{a.iso3}.parquet"), index=False)
    with pd.option_context("display.width", 180, "display.float_format", "{:.3f}".format):
        print(out[out.metric == metrics[0]][["group", "component", "share", "delta", "contribution",
                                             "lo", "hi", "contribution_Tg", "contribution_Tg_pa_area"]].to_string(index=False))
    print(f"wrote {a.out}/attribution_{a.iso3}.csv")


def run_combine(a):
    files = glob.glob(os.path.join(a.out, "attribution_???.csv"))
    res = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    attrs = read_attrs(a.attributes)
    cont = attrs.dropna(subset=["region"]).groupby("iso3").apply(
        lambda d: d.groupby("region").pa_area_ha.sum().idxmax(), include_groups=False).map(REGIONS)
    res["continent"] = res.iso3.map(cont)
    rows = []
    for level, keys in (("continent", ["continent"]), ("global", [])):
        for key, g in (res.groupby(keys + ["metric", "group", "component"]) if keys
                       else res.groupby(["metric", "group", "component"])):
            key = key if isinstance(key, tuple) else (key,)
            r = dict(zip(keys + ["metric", "group", "component"], key), level=level)
            ok = g.contribution.notna()
            r["contribution"] = np.average(g.contribution[ok], weights=g.forest_area_ha[ok]) if ok.any() else np.nan
            r["contribution_Tg"] = g.contribution_Tg.sum(min_count=1)
            r["contribution_Tg_pa_area"] = g.contribution_Tg_pa_area.sum(min_count=1)
            r["forest_area_ha"] = g.forest_area_ha.sum()
            r["pa_area_ha"] = g.pa_area_ha.sum()
            rows.append(r)
    summ = pd.DataFrame(rows)
    dfiles = glob.glob(os.path.join(a.out, "attribution_draws_???.parquet"))
    if dfiles:
        d = pd.concat([pd.read_parquet(f) for f in dfiles])
        d["continent"] = d.iso3.map(cont)
        for level, keys in (("continent", ["continent"]), ("global", [])):
            for col, lo, hi in (("contribution_Tg", "Tg_lo", "Tg_hi"),
                                ("contribution_Tg_pa_area", "Tg_pa_area_lo", "Tg_pa_area_hi")):
                tot = d.groupby(keys + ["metric", "group", "component", "draw"])[col].sum()
                q = tot.groupby(keys + ["metric", "group", "component"]).quantile([0.025, 0.975]).unstack()
                q.columns = [lo, hi]
                q = q.reset_index().assign(level=level)
                summ = summ.merge(q, on=["level"] + keys + ["metric", "group", "component"], how="left",
                                  suffixes=("", "_new"))
                for c in (lo, hi):
                    if f"{c}_new" in summ:
                        summ[c] = summ[c].fillna(summ.pop(f"{c}_new"))
    summ.to_csv(os.path.join(a.out, "attribution_summary.csv"), index=False)
    res.to_csv(os.path.join(a.out, "attribution_countries.csv"), index=False)
    print(f"combined {len(files)} countries -> attribution_summary.csv, attribution_countries.csv")


def read_attrs(path):
    """PA attributes: output/totals_pa_attrs.parquet (totals.py attrs + forest) -> iso3, region,
    pa_area_ha (dissolved, overlaps removed) and forest_area_ha."""
    at = pd.read_parquet(path) if path.endswith(".parquet") else pd.read_csv(path)
    if "area_scaled_ha" not in at or "forest_area_ha" not in at:
        raise SystemExit(f"{path}: needs area_scaled_ha and forest_area_ha (totals.py attrs, then totals.py forest)")
    return at.rename(columns={"area_scaled_ha": "pa_area_ha"})


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("country")
    c.add_argument("--iso3", required=True)
    c.add_argument("--matches", required=True)
    c.add_argument("--dist-dir", required=True, help="folder with shots_dist_* and cells_dist_* parquet")
    c.add_argument("--attributes", required=True)
    c.add_argument("--out", required=True)
    c.add_argument("--metrics", nargs="+", default=["agbd_c", "agbd", "rh98_c"])
    c.add_argument("--min-shots", type=int, default=30)
    c.add_argument("--n-boot", type=int, default=200)
    k = sub.add_parser("combine")
    k.add_argument("--out", required=True)
    k.add_argument("--attributes", required=True)
    a = ap.parse_args()
    run_country(a) if a.cmd == "country" else run_combine(a)


if __name__ == "__main__":
    main()
