# 00_fetch_chirps3_gee.py
# ==============================================================================
# 🌧️ Purpose: daily CHIRPS v3 rainfall at each of Leandro's 20 Campo Grande
#    pond coordinates, 1991-01-01 to 2024-06-30, from Google Earth Engine.
#    Called by analysis/00_fetch_climate.R (or run on its own).
#    Product: UCSB-CHC/CHIRPS/V3/DAILY_RNL (0.05°; pentad CHIRPS v3 totals split
#    into days with ERA5 daily precipitation; starts 1981). DAILY_SAT (IMERG
#    split) starts only in 1998, so it cannot give the 1991–2020 normal.
#    The value is the 0.05° cell under each pond (reducer "first" at the
#    product's native scale); ponds in the same cell get the same value.
# Inputs : data/raw/leandro_2023/ponds_coord.txt (lon, lat, Ponds; WGS84)
# Outputs: data/raw/climate/chirps3_daily_ponds_1991_2024.csv
#          (date, pond, pr in mm/day; a missing image or value stays empty = NA)
#          per-month checkpoints in data/raw/climate/chirps3_parts/ (kept;
#          a rerun skips months already written)
# Usage  : python3 analysis/00_fetch_chirps3_gee.py --project <GEE cloud project>
# ==============================================================================

# %% ⚙️ Settings
# ==============================================================================
import argparse
import csv
import os
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import date, datetime
from zoneinfo import ZoneInfo

import ee

DATE_START = date(1991, 1, 1)
DATE_END = date(2024, 6, 30)   # last day included
ASSET = "UCSB-CHC/CHIRPS/V3/DAILY_RNL"
WORKERS = 4                   # parallel GEE requests (I/O bound, threads)
RETRIES = 3

# %% 📁 Paths (anchored to the project root, one level above analysis/)
# ==============================================================================
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
COORDS = os.path.join(ROOT, "data", "raw", "leandro_2023", "ponds_coord.txt")
OUT_DIR = os.path.join(ROOT, "data", "raw", "climate")
PARTS = os.path.join(OUT_DIR, "chirps3_parts")
OUT = os.path.join(OUT_DIR, "chirps3_daily_ponds_1991_2024.csv")


def stamp(*msg):
    now = datetime.now(ZoneInfo("America/Campo_Grande")).strftime("%Y-%m-%d %H:%M:%S %Z")
    print(now, "|", *msg, flush=True)


# %% 1. 📍 Ponds
# ==============================================================================
with open(COORDS, newline="") as f:
    ponds = [r for r in csv.DictReader(f, delimiter="\t") if r["Ponds"].endswith("_cg")]
stamp("📍 Ponds:", len(ponds),
      "| lon", min(float(p["lon"]) for p in ponds), "to", max(float(p["lon"]) for p in ponds),
      "| lat", min(float(p["lat"]) for p in ponds), "to", max(float(p["lat"]) for p in ponds))
assert len(ponds) == 20


# %% 2. 🛰️ One request per month
# ==============================================================================
def fetch_month(y, m, fc, ic, scale):
    """Values for every day of one month at every pond; returns rows or raises."""
    start = ee.Date.fromYMD(y, m, 1)
    imgs = ic.filterDate(start, start.advance(1, "month"))

    def per_image(img):
        d = img.date().format("YYYY-MM-dd")
        return img.reduceRegions(collection=fc, reducer=ee.Reducer.first(), scale=scale) \
                  .map(lambda ft: ft.set("date", d))

    feats = imgs.map(per_image).flatten().getInfo()["features"]
    rows = [(ft["properties"]["date"], ft["properties"]["pond"], ft["properties"].get("first"))
            for ft in feats]
    return rows


def run_month(y, m, fc, ic, scale):
    part = os.path.join(PARTS, f"{y}-{m:02d}.csv")
    if os.path.exists(part):
        return "skip"
    for attempt in range(1, RETRIES + 1):
        try:
            rows = fetch_month(y, m, fc, ic, scale)
            tmp = part + ".tmp"
            with open(tmp, "w", newline="") as f:
                w = csv.writer(f)
                w.writerow(["date", "pond", "pr"])
                # None (no value) is written empty -> NA in R, never 0
                w.writerows((d, p, "" if v is None else v) for d, p, v in rows)
            os.replace(tmp, part)  # atomic
            return len(rows)
        except Exception as e:  # report and retry; the month stays missing if all attempts fail
            stamp(f"⚠️ {y}-{m:02d} attempt {attempt}: {str(e)[:150]}")
            time.sleep(10 * attempt)
    return "failed"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", required=True, help="Google Cloud project registered for Earth Engine")
    a = ap.parse_args()
    ee.Initialize(project=a.project)
    ic = ee.ImageCollection(ASSET).select("precipitation")
    scale = ic.first().projection().nominalScale().getInfo()
    fc = ee.FeatureCollection([ee.Feature(ee.Geometry.Point(float(p["lon"]), float(p["lat"])), {"pond": p["Ponds"]})
                               for p in ponds])
    os.makedirs(PARTS, exist_ok=True)
    months = [(y, m) for y in range(DATE_START.year, DATE_END.year + 1) for m in range(1, 13)
              if date(y, m, 1) <= DATE_END]
    stamp(f"🛰️ {ASSET} at {scale:.0f} m | {len(months)} months | {WORKERS} workers")
    status = {}
    with ThreadPoolExecutor(WORKERS) as ex:
        futs = {ex.submit(run_month, y, m, fc, ic, scale): (y, m) for y, m in months}
        for i, fut in enumerate(futs, 1):
            status[futs[fut]] = fut.result()
            if i % 24 == 0:
                stamp(f"… {i}/{len(months)} months")
    failed = [k for k, v in status.items() if v == "failed"]
    if failed:
        stamp("❌ Failed months (rerun to retry):", failed)
        raise SystemExit(1)

    # %% 3. 💾 Combine, check, write atomically
    # ==========================================================================
    rows = []
    for y, m in months:
        with open(os.path.join(PARTS, f"{y}-{m:02d}.csv"), newline="") as f:
            rows += [r for r in csv.DictReader(f) if r["date"] <= DATE_END.isoformat()]
    n_days = (DATE_END - DATE_START).days + 1
    n_na = sum(r["pr"] == "" for r in rows)
    n_neg = sum(r["pr"] != "" and float(r["pr"]) < 0 for r in rows)
    stamp(f"🧾 rows {len(rows)} (expected {n_days * 20}) | NA {n_na} | negative {n_neg}")
    tmp = OUT + ".tmp"
    with open(tmp, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["date", "pond", "pr"])
        w.writeheader()
        w.writerows(sorted(rows, key=lambda r: (r["date"], r["pond"])))
    os.replace(tmp, OUT)
    stamp("✅ Written", OUT)


if __name__ == "__main__":
    main()
