"""
Validate SAR built-up damage against UNOSAT Comprehensive Damage Assessment (CDA) points.

Unit of comparison: 100 m grid cells in UTM 36N (EPSG:32636), the same grid the GEE
script used for `damaged_cells_100m`.
  predicted damaged = cell is covered by a damaged-cell polygon from GEE
  reference damaged = cell contains >= MIN_POINTS UNOSAT sites that were in an accepted
                      damage class on any UNOSAT date up to the cut-off date (cumulative)
Evaluation area = 100 m cells inside the AOI (Gaza Strip boundary, or the convex hull of
all UNOSAT sites if no AOI file is given).

Usage: edit the paths in the SETTINGS block below, then run
  python validate_builtup.py

If PREDICTED is a GeoTIFF (10 m damage mask from GEE) it is aggregated here to 100 m cells:
a cell is predicted damaged if >= CELL_FRACTION of its 10 m pixels are damaged
(the same rule as the GEE vector export, without its memory cost).
"""
import json
import re
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio import features
from rasterio.warp import reproject, Resampling
from rasterio.transform import from_origin
from shapely.geometry import shape as to_geom


UNOSAT_FILE   = "/home/sarthak-sharma/Projects/1001/GalaxEye_Damage_Assessment_Task/gpkg/unosat_dec2024.gpkg"   
UNOSAT_LAYER  = None                         
PREDICTED     = "/home/sarthak-sharma/Projects/1001/GalaxEye_Damage_Assessment_Task/tif/damage_12m.tif"  
AOI_FILE      = None                         
OUT_DIR       = "/home/sarthak-sharma/Projects/1001/GalaxEye_Damage_Assessment_Task/findings/builtup_damage"   
CUTOFF        = "2024-10-31"                 
CLASSES       = ["destroyed", "severe", "moderate"]  
MIN_POINTS    = 1                            
CELL_FRACTION = 0.3                          


CLASS_CODES = {1: "destroyed", 2: "severe", 3: "moderate", 4: "possible"}  

CELL = 100
CRS = "EPSG:32636"


def damage_columns(df):
    """Pair SensorDate[_N] with Damage_Site_Class[_N] by suffix."""
    dates, classes = {}, {}
    for c in df.columns:
        m = re.fullmatch(r"SensorDate(_\d+)?", c, re.I)
        if m:
            dates[m.group(1) or ""] = c
        m = re.fullmatch(r"Damage_Site_Class(_\d+)?", c, re.I) or \
            re.fullmatch(r"Main_Damage_Site_Class(_\d+)?", c, re.I)
        if m:
            classes[m.group(1) or ""] = c
    pairs = [(dates[k], classes[k]) for k in dates if k in classes]
    if not pairs:
        raise SystemExit(f"No SensorDate/Damage_Site_Class columns found. Columns: {list(df.columns)}")
    return pairs


def reference_damaged(gdf, cutoff, accepted):
    pairs = damage_columns(gdf)
    hit = np.zeros(len(gdf), dtype=bool)
    used = []
    for dcol, ccol in pairs:
        d = pd.to_datetime(gdf[dcol], errors="coerce", utc=True).dt.tz_localize(None)
        col = gdf[ccol]
        if pd.api.types.is_numeric_dtype(col):          # UNOSAT GDB stores coded classes
            col = col.map(CLASS_CODES)
        cls = col.fillna("").astype(str).str.lower()
        ok = cls.str.contains("|".join(map(re.escape, accepted)), regex=True) & (d <= cutoff)
        if ok.any():
            used.append((dcol, ccol, str(d[d.notna()].min().date()) if d.notna().any() else "?"))
        hit |= ok.fillna(False).to_numpy()
    return hit, used


def grid_for(bounds):
    minx, miny, maxx, maxy = bounds
    minx, miny = np.floor(minx / CELL) * CELL, np.floor(miny / CELL) * CELL
    maxx, maxy = np.ceil(maxx / CELL) * CELL, np.ceil(maxy / CELL) * CELL
    w, h = int((maxx - minx) / CELL), int((maxy - miny) / CELL)
    return from_origin(minx, maxy, CELL, CELL), (h, w)


def kappa(tp, fp, fn, tn):
    n = tp + fp + fn + tn
    po = (tp + tn) / n
    pe = ((tp + fp) * (tp + fn) + (fn + tn) * (fp + tn)) / n**2
    return (po - pe) / (1 - pe) if pe != 1 else float("nan")


def main():
    out = Path(OUT_DIR)
    out.mkdir(parents=True, exist_ok=True)

    ref = gpd.read_file(UNOSAT_FILE, layer=UNOSAT_LAYER) if UNOSAT_LAYER else gpd.read_file(UNOSAT_FILE)
    ref = ref[ref.geometry.notna()].to_crs(CRS)
    pred_is_raster = PREDICTED.lower().endswith((".tif", ".tiff"))
    pred = None if pred_is_raster else gpd.read_file(PREDICTED).to_crs(CRS)
    cutoff = pd.Timestamp(CUTOFF)
    accepted = [c.strip().lower() for c in CLASSES]

    hit, used = reference_damaged(ref, cutoff, accepted)
    print(f"UNOSAT sites: {len(ref)}; damaged ({'/'.join(accepted)}) by {CUTOFF}: {hit.sum()}")
    for dcol, ccol, d in used:
        print(f"  used {ccol} (date {d})")

    def union(gdf):  # union_all() in geopandas >= 1.0, unary_union before
        return gdf.union_all() if hasattr(gdf, "union_all") else gdf.unary_union
    aoi = union(gpd.read_file(AOI_FILE).to_crs(CRS)) if AOI_FILE else union(ref).convex_hull
    transform, shape = grid_for(aoi.bounds)

    in_aoi = features.rasterize([(aoi, 1)], out_shape=shape, transform=transform, dtype="uint8").astype(bool)
    if pred_is_raster:
        frac = np.zeros(shape, dtype="float32")
        with rasterio.open(PREDICTED) as src:
            band = src.read(1).astype("float32")
            if src.nodata is not None:
                band[band == src.nodata] = np.nan
            reproject(band, frac, src_transform=src.transform, src_crs=src.crs,
                      dst_transform=transform, dst_crs=CRS, src_nodata=np.nan,
                      dst_nodata=0, resampling=Resampling.average)
        pred_r = frac >= CELL_FRACTION
    else:
        pred_r = features.rasterize([(g, 1) for g in pred.geometry if g is not None], out_shape=shape,
                                    transform=transform, dtype="uint8").astype(bool)
    # count UNOSAT points per cell and call a cell damaged if >= MIN_POINTS
    pts = ref[hit]
    col = ((pts.geometry.x - transform.c) // CELL).astype(int).to_numpy()
    row = ((transform.f - pts.geometry.y) // CELL).astype(int).to_numpy()
    keep = (row >= 0) & (row < shape[0]) & (col >= 0) & (col < shape[1])
    counts = np.zeros(shape, dtype=int)
    np.add.at(counts, (row[keep], col[keep]), 1)
    ref_r = counts >= MIN_POINTS

    p, r = pred_r[in_aoi], ref_r[in_aoi]
    tp, fp = int((p & r).sum()), int((p & ~r).sum())
    fn, tn = int((~p & r).sum()), int((~p & ~r).sum())
    precision = tp / (tp + fp) if tp + fp else float("nan")
    recall = tp / (tp + fn) if tp + fn else float("nan")
    f1 = 2 * tp / (2 * tp + fp + fn) if tp else 0.0
    res = {
        "cutoff": CUTOFF, "classes": accepted, "min_points_per_cell": MIN_POINTS,
        "cells_evaluated": int(in_aoi.sum()),
        "confusion_matrix": {"TP": tp, "FP": fp, "FN": fn, "TN": tn},
        "precision": round(precision, 3), "recall": round(recall, 3), "f1": round(f1, 3),
        "overall_accuracy": round((tp + tn) / (tp + fp + fn + tn), 3),
        "kappa": round(kappa(tp, fp, fn, tn), 3),
        "predicted_damaged_cells": int(p.sum()), "reference_damaged_cells": int(r.sum()),
    }
    print(json.dumps(res, indent=2))
    (out / "validation_builtup.json").write_text(json.dumps(res, indent=2))
    # Same results as a flat CSV for the findings folder / report table
    flat = {k: v for k, v in res.items() if k != "confusion_matrix"}
    flat.update(res["confusion_matrix"])
    flat["classes"] = "/".join(flat["classes"])
    flat["unosat_sites_total"] = int(len(ref))
    flat["unosat_sites_damaged_by_cutoff"] = int(hit.sum())
    pd.DataFrame(list(flat.items()), columns=["metric", "value"]).to_csv(
        out / "builtup_validation_summary.csv", index=False)

    # Agreement layer for a map: 1 TP, 2 FP, 3 FN
    agree = np.zeros(shape, dtype="uint8")
    agree[pred_r & ref_r] = 1
    agree[pred_r & ~ref_r] = 2
    agree[~pred_r & ref_r] = 3
    agree[~in_aoi] = 0
    shapes = features.shapes(agree, mask=agree > 0, transform=transform)
    labels = {1: "TP", 2: "FP", 3: "FN"}
    g = gpd.GeoDataFrame([{"class": labels[int(v)], "geometry": to_geom(s)}
                          for s, v in shapes], crs=CRS)
    g.to_crs("EPSG:4326").to_file(out / "validation_agreement.geojson", driver="GeoJSON")
    print(f"Wrote to {out}: validation_builtup.json, builtup_validation_summary.csv, "
          "validation_agreement.geojson")


if __name__ == "__main__":
    main()