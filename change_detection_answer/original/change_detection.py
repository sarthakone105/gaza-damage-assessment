"""
SAR change detection for damage mapping.

Compares Sentinel-1 VV backscatter before and after an event and flags pixels
with a large change. Results are aggregated to a grid and written out as a
GeoTIFF mask, a GeoJSON of damaged grid cells and a short JSON summary.

Input: a folder of single-band VV GeoTIFFs in dB, all on the same grid, named
S1_<ASC|DSC>_<relative orbit>_<YYYYMMDD>.tif, for example S1_ASC_087_20230815.tif.

Usage:
    python change_detection.py <input_folder> <event_date YYYY-MM-DD> <output_folder>
"""
import json
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
import rasterio

PERCENTILE = 95        # pixels above this percentile of change are flagged
CELL_SIZE = 10         # grid cell size, in pixels
CELL_FRACTION = 0.3    # share of flagged pixels needed to call a cell damaged


def list_scenes(folder):
    scenes = []
    for path in sorted(Path(folder).glob("S1_*.tif")):
        _, orbit_pass, track, date_str = path.stem.split("_")
        date = datetime.strptime(date_str, "%Y%d%m")
        scenes.append({"path": path, "pass": orbit_pass, "track": track, "date": date})
    return scenes


def split_scenes(scenes, event_date):
    orbits = sorted({(s["pass"], s["track"]) for s in scenes})
    print("Orbits found:", ", ".join(f"{p} track {t}" for p, t in orbits))

    before = [s for s in scenes if s["date"] < event_date]
    after = [s for s in scenes if s["date"] >= event_date]
    return before, after


def read_stack(scenes):
    arrays = []
    for scene in scenes:
        with rasterio.open(scene["path"]) as src:
            arrays.append(src.read(1).astype(np.float64))
            profile = src.profile
    return np.stack(arrays), profile


def change_index(before, after):
    # Average each period to reduce noise, then compare the two periods.
    before_mean = before.mean(axis=0)
    after_mean = after.mean(axis=0)
    return after_mean / before_mean


def flag_changes(index):
    index = np.nan_to_num(index)
    threshold = np.percentile(index, PERCENTILE)
    return index > threshold, threshold


def aggregate(mask):
    rows = mask.shape[0] // CELL_SIZE
    cols = mask.shape[1] // CELL_SIZE
    cells = mask[: rows * CELL_SIZE, : cols * CELL_SIZE]
    return cells.reshape(rows, CELL_SIZE, cols, CELL_SIZE).mean(axis=(1, 3))


def damaged_area_ha(mask, transform):
    # Pixel area in square metres.
    pixel_area_m2 = abs(transform.a * transform.e)
    return float(mask.sum() * pixel_area_m2 / 10_000)


def write_mask(mask, profile, path):
    profile = profile.copy()
    profile.update(dtype="uint8", count=1, nodata=None, compress="lzw")
    with rasterio.open(path, "w", **profile) as dst:
        dst.write(mask.astype("uint8"), 1)


def write_geojson(fraction, transform, path):
    features = []
    for row, col in zip(*np.where(fraction >= CELL_FRACTION)):
        x, y = transform * (col * CELL_SIZE, row * CELL_SIZE)
        features.append({
            "type": "Feature",
            "geometry": {"type": "Point", "coordinates": [y, x]},
            "properties": {"damaged_fraction": round(float(fraction[row, col]), 3)},
        })
    with open(path, "w") as f:
        json.dump({"type": "FeatureCollection", "features": features}, f)
    return len(features)


def main():
    if len(sys.argv) != 4:
        print(__doc__)
        sys.exit(1)

    folder, event, out_folder = sys.argv[1:]
    event_date = datetime.strptime(event, "%Y-%m-%d")
    out = Path(out_folder)
    out.mkdir(parents=True, exist_ok=True)

    scenes = list_scenes(folder)
    before_scenes, after_scenes = split_scenes(scenes, event_date)
    if not before_scenes or not after_scenes:
        sys.exit("Need at least one scene before and one after the event.")
    print(f"Scenes: {len(before_scenes)} before, {len(after_scenes)} after")

    before, profile = read_stack(before_scenes)
    after, _ = read_stack(after_scenes)

    index = change_index(before, after)
    mask, threshold = flag_changes(index)
    fraction = aggregate(mask)

    write_mask(mask, profile, out / "change_mask.tif")
    n_cells = write_geojson(fraction, profile["transform"], out / "damaged_cells.geojson")

    summary = {
        "before_scenes": [s["path"].name for s in before_scenes],
        "after_scenes": [s["path"].name for s in after_scenes],
        "threshold": float(threshold),
        "flagged_pixels": int(mask.sum()),
        "damaged_area_ha": round(damaged_area_ha(mask, profile["transform"]), 2),
        "damaged_cells": n_cells,
    }
    with open(out / "summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
