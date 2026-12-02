#!/usr/bin/env python
"""
Submit one DPS job per tile, skipping tiles that already have output.

  python dps/submit_tiles.py --process-id 123 --queue <queue> --tiles S13_E028 N11_W005   # test
  python dps/submit_tiles.py --process-id 123 --queue <queue> --limit 100                  # ramp up
  python dps/submit_tiles.py --process-id 123 --queue <queue>                              # everything left

Safe to re-run: finished tiles are skipped, and tiles already submitted (in dps/jobs.csv)
are skipped unless --resubmit is given. Use --dry-run to see what would be submitted.
"""
import argparse
import csv
import os
import time

import common as C


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--process-id", required=True, help="MAAP process id of the registered algorithm")
    ap.add_argument("--queue", required=True)
    ap.add_argument("--tag", default="gedi-pa-change-v1")
    ap.add_argument("--tiles", nargs="*", help="specific tile ids (default: all tiles in the manifest)")
    ap.add_argument("--limit", type=int, help="submit at most this many")
    ap.add_argument("--manifest", default=C.MANIFEST)
    ap.add_argument("--done-dir", default=C.DPS_OUTPUT)
    ap.add_argument("--resubmit", action="store_true", help="also submit tiles already in jobs.csv")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--leafoff-rule", choices=["eq0", "keep_fill"],
                    help="pass leafoff_rule to the job (algorithm versions from leafoff-v1 on need it)")
    ap.add_argument("--jobs-csv", default=C.JOBS_CSV, help="job log (default dps/jobs.csv)")
    a = ap.parse_args()

    tiles = a.tiles or C.all_tiles(a.manifest)
    done = C.done_tiles(a.done_dir)
    submitted = set()
    if os.path.exists(a.jobs_csv) and not a.resubmit:
        with open(a.jobs_csv) as f:
            submitted = {r["tile"] for r in csv.DictReader(f)}
    todo = [t for t in tiles if t not in done and t not in submitted]
    if a.limit:
        todo = todo[:a.limit]
    print(f"{len(tiles)} tiles; {len(done)} done; {len(submitted)} already submitted; submitting {len(todo)}")
    if a.dry_run or not todo:
        print("first few:", todo[:10])
        return

    from maap.maap import MAAP
    maap = MAAP()
    new = not os.path.exists(a.jobs_csv)
    os.makedirs(os.path.dirname(a.jobs_csv), exist_ok=True)
    with open(a.jobs_csv, "a", newline="") as f:
        w = csv.writer(f)
        if new:
            w.writerow(["tile", "job_id", "http_status", "submitted_at"] + (["leafoff_rule"] if a.leafoff_rule else []))
        for i, t in enumerate(todo, 1):
            r = maap.submit_job(process_id=a.process_id, inputs={"tile": t, **({"leafoff_rule": a.leafoff_rule} if a.leafoff_rule else {})}, queue=a.queue,
                                dedup=True, tag=a.tag)
            # OGC execution responses call it "jobID"; keep "id" as a fallback.
            body = r.json() if r.status_code in (200, 201, 202) else {}
            job_id = body.get("jobID") or body.get("id") or ""
            if r.status_code == 202 and not job_id:
                print(f"  {t}: accepted (202) but no job id in response; find it with maap.list_jobs()")
            elif not job_id:
                print(f"  {t}: submission failed ({r.status_code}) {r.text[:200]}")
            w.writerow([t, job_id, r.status_code, time.strftime("%Y-%m-%dT%H:%M:%S")] + ([a.leafoff_rule] if a.leafoff_rule else []))
            f.flush()
            if i % 50 == 0:
                print(f"  submitted {i}/{len(todo)}")
            time.sleep(0.2)
    print(f"done; job ids recorded in {a.jobs_csv}")


if __name__ == "__main__":
    main()
