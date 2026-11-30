#!/usr/bin/env python
"""
Footprint-level disturbance labels on DPS (label_tile/, CLAUDE.md "Disturbance attribution"):
one job per tile, reading that tile's drift-v1 shot file.

  python dps/submit_labels.py submit --process-id <id> --tiles S03_W060 S13_E028   # test
  python dps/submit_labels.py submit --process-id <id> --limit 100                  # ramp up
  python dps/submit_labels.py submit --process-id <id>                              # everything left
  python dps/submit_labels.py status
  python dps/submit_labels.py collect --out /home/jovyan/GEDI/results/disturbance  # download outputs

Tiles = every tile with a drift-v1 shot file (latest file per tile). A tile is done when its
dist_summary_<tile>.json exists under --done-dir. Tiles already in dps/label_jobs.csv are skipped
unless --resubmit (with --tiles) is given. Never resubmit finished tiles.
"""
import argparse
import csv
import os
import time

import boto3

SHOTS = "s3://maap-ops-workspace/lduncanson/dps_output/gedi-pa-change-extract-tile_14/drift-v1/"
DONE = "s3://maap-ops-workspace/lduncanson/dps_output/gedi-pa-change-label-tile"
JOBS = "dps/label_jobs.csv"
QUEUE = "maap-dps-worker-16gb"


def listing(prefix, name_prefix, suffix):
    """{tile: s3 url} of files <name_prefix><tile><suffix> under prefix (latest key wins)."""
    bucket, key = prefix[5:].split("/", 1)
    out = {}
    for page in boto3.client("s3").get_paginator("list_objects_v2").paginate(Bucket=bucket, Prefix=key):
        for o in page.get("Contents", []):
            base = o["Key"].rsplit("/", 1)[-1]
            if base.startswith(name_prefix) and base.endswith(suffix):
                t = base[len(name_prefix):-len(suffix)]
                url = f"s3://{bucket}/{o['Key']}"
                if t not in out or url > out[t]:
                    out[t] = url
    return out


def jobs():
    if not os.path.exists(JOBS):
        return []
    with open(JOBS) as f:
        return list(csv.DictReader(f))


def submit(a):
    shots = listing(SHOTS, "shots_", ".parquet")
    done = listing(a.done_dir, "dist_summary_", ".json")
    tiles = a.tiles or sorted(shots)
    missing = [t for t in tiles if t not in shots]
    if missing:
        print(f"no drift-v1 shot file for {len(missing)} tile(s): {missing[:10]}")
    submitted = set() if a.resubmit else {r["tile"] for r in jobs()}
    if a.resubmit and not a.tiles:
        raise SystemExit("--resubmit needs --tiles (never resubmit everything)")
    local = set()
    if a.skip_local:  # tiles labelled on the Hub (run_local.py), e.g. Brazil
        import glob
        local = {os.path.basename(f)[len("dist_summary_"):-len(".json")]
                 for f in glob.glob(os.path.join(a.skip_local, "dist_summary_*.json"))}
        print(f"{len(local)} tiles already labelled locally in {a.skip_local}: skipped")
    todo = [t for t in tiles if t in shots and t not in done and t not in submitted and t not in local]
    if a.random:
        import random
        random.Random(a.random).shuffle(todo)
    if a.limit:
        todo = todo[:a.limit]
    print(f"{len(shots)} tiles with shot files; {len(done)} done; {len(submitted)} already submitted; "
          f"submitting {len(todo)}")
    if a.dry_run or not todo:
        print("first few:", todo[:10]); return
    from maap.maap import MAAP
    maap = MAAP()
    new = not os.path.exists(JOBS)
    with open(JOBS, "a", newline="") as f:
        w = csv.writer(f)
        if new:
            w.writerow(["tile", "job_id", "http_status", "submitted_at"])
        for i, t in enumerate(todo, 1):
            r = maap.submit_job(process_id=a.process_id, queue=a.queue, tag=a.tag,
                                inputs={"tile": t, "shots": shots[t]})
            body = r.json() if r.status_code in (200, 201, 202) else {}
            jid = body.get("jobID") or body.get("id") or ""
            if not jid:
                print(f"  {t}: http {r.status_code} {r.text[:150]}")
            w.writerow([t, jid, r.status_code, time.strftime("%Y-%m-%dT%H:%M:%S")]); f.flush()
            if i % 100 == 0:
                print(f"  {i}/{len(todo)}", flush=True)
            time.sleep(0.2)


def status(a):
    from maap.maap import MAAP
    maap = MAAP()
    rows = {r["tile"]: r for r in jobs() if r["job_id"]}  # latest job per tile
    st = {}
    for t, r in rows.items():
        try:
            resp = maap.get_job_status(r["job_id"])
            st[t] = resp.json().get("status", "unknown") if resp.status_code == 200 else "unknown"
        except Exception:
            st[t] = "unknown"
    counts = {}
    for v in st.values():
        counts[v] = counts.get(v, 0) + 1
    done = listing(a.done_dir, "dist_summary_", ".json")
    print(f"{len(rows)} tiles submitted: {counts}; {len(done)} with dist_summary on S3")
    bad = sorted(t for t, v in st.items() if v in ("failed", "dismissed"))
    if bad:
        print("failed:", " ".join(bad))


def collect(a):
    """Copy shots_dist / cells_dist / dist_summary files of finished tiles to --out (skips existing)."""
    s3 = boto3.client("s3")
    bucket, key = a.done_dir[5:].split("/", 1)
    os.makedirs(a.out, exist_ok=True)
    n = 0
    for page in s3.get_paginator("list_objects_v2").paginate(Bucket=bucket, Prefix=key):
        for o in page.get("Contents", []):
            base = o["Key"].rsplit("/", 1)[-1]
            if base.startswith(("shots_dist_", "cells_dist_", "dist_summary_")):
                dst = os.path.join(a.out, base)
                if not os.path.exists(dst):
                    s3.download_file(bucket, o["Key"], dst); n += 1
    print(f"downloaded {n} files into {a.out}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--done-dir", default=DONE)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("submit")
    s.add_argument("--process-id", required=True)
    s.add_argument("--queue", default=QUEUE)
    s.add_argument("--tag", default="gedi-pa-change-label-v1")
    s.add_argument("--tiles", nargs="*")
    s.add_argument("--limit", type=int)
    s.add_argument("--resubmit", action="store_true")
    s.add_argument("--dry-run", action="store_true")
    s.add_argument("--random", type=int, default=None, help="seed: pick --limit tiles at random")
    s.add_argument("--skip-local", default=None,
                   help="folder of dist_summary_<tile>.json labelled on the Hub; those tiles are not submitted")
    sub.add_parser("status")
    c = sub.add_parser("collect")
    c.add_argument("--out", default="/home/jovyan/GEDI/results/disturbance")
    a = ap.parse_args()
    {"submit": submit, "status": status, "collect": collect}[a.cmd](a)


if __name__ == "__main__":
    main()
