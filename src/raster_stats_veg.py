"""
Statistics from the GEE GeoTIFF exports (Sentinel-1 built-up damage and
Sentinel-2 vegetation damage), written to the findings folder.

Outputs
  findings/natural_resource_damage/veg_damage_stats.csv     ha per snapshot month
  findings/natural_resource_damage/veg_damage_persistence.csv  ever / persistent damage
  findings/natural_resource_damage/ndvi_before_after_stats.csv NDVI from S2 composites
  findings/natural_resource_damage/veg_damage_ever.tif        union of all months (GeoTIFF)
  findings/builtup_damage/builtup_damage_12m_stats.csv
  findings/figures/*.png                                       maps for the report

Usage: edit SETTINGS, then  python raster_stats.py
"""
import re
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.warp import reproject, Resampling


BASE     = Path("/home/sarthak-sharma/Projects/1001/GalaxEye_Damage_Assessment_Task")
TIF_DIR  = BASE / "tif"
FINDINGS = BASE / "findings"
VEG_PATTERN = "veg_damage_month*.tif"
BUILTUP_TIF = "damage_12m.tif"
S2_BEFORE   = "S2_before_composite.tif"     # bands: B4, B3, B2, B8, NDVI
S2_AFTER    = "S2_after_composite.tif"
VEG_MIN     = 0.3                            # NDVI for "vegetated" (same as GEE script)
MAKE_FIGURES = True


def read_mask(path):
    """Return (bool damage mask, bool valid mask, profile, pixel area in ha)."""
    with rasterio.open(path) as src:
        a = src.read(1)
        valid = np.ones(a.shape, bool) if src.nodata is None else a != src.nodata
        px_ha = abs(src.transform.a * src.transform.e) / 1e4
        return (a == 1) & valid, valid, src.profile, px_ha


def on_grid(path, ref_profile):
    """Read band 1 of `path` resampled onto the reference grid (for safe overlays)."""
    with rasterio.open(path) as src:
        same = (src.crs == ref_profile["crs"] and src.transform == ref_profile["transform"]
                and src.width == ref_profile["width"] and src.height == ref_profile["height"])
        if same:
            return src.read(1)
        out = np.zeros((ref_profile["height"], ref_profile["width"]), src.dtypes[0])
        reproject(src.read(1), out, src_transform=src.transform, src_crs=src.crs,
                  dst_transform=ref_profile["transform"], dst_crs=ref_profile["crs"],
                  resampling=Resampling.nearest)
        return out


def veg_stats():
    out = FINDINGS / "natural_resource_damage"
    out.mkdir(parents=True, exist_ok=True)
    files = sorted(TIF_DIR.glob(VEG_PATTERN), key=lambda p: int(re.search(r"(\d+)", p.stem.split("month")[-1]).group(1)))
    if not files:
        print("No vegetation damage files found");  return None
    rows, ever, always, ref = [], None, None, None
    for f in files:
        m = int(re.search(r"month(\d+)", f.stem).group(1))
        dmg, valid, prof, px_ha = read_mask(f)
        if ref is None:
            ref = prof
            ever, always = np.zeros_like(dmg), np.ones_like(dmg)
        else:
            dmg = on_grid(f, ref) == 1
        ever |= dmg
        always &= dmg
        rows.append({"file": f.name, "month_after_event": m,
                     "damaged_pixels": int(dmg.sum()),
                     "damaged_ha": round(dmg.sum() * px_ha, 1)})
    df = pd.DataFrame(rows)
    df.to_csv(out / "veg_damage_stats.csv", index=False)
    print("\nVegetation damage per snapshot:\n", df.to_string(index=False))

    pers = pd.DataFrame([
        {"metric": "damaged_in_any_snapshot_ha (ever damaged)", "value": round(ever.sum() * px_ha, 1)},
        {"metric": "damaged_in_all_snapshots_ha (persistent)", "value": round(always.sum() * px_ha, 1)},
        {"metric": "snapshots_used", "value": ", ".join(f"month {r['month_after_event']}" for r in rows)},
    ])
    pers.to_csv(out / "veg_damage_persistence.csv", index=False)
    print("\n", pers.to_string(index=False))

    p = ref.copy(); p.update(dtype="uint8", count=1, nodata=None, compress="lzw")
    with rasterio.open(out / "veg_damage_ever.tif", "w", **p) as dst:
        dst.write(ever.astype("uint8"), 1)
    return ref, ever, px_ha


def ndvi_stats(ref, ever, px_ha):
    out = FINDINGS / "natural_resource_damage"
    b, a = TIF_DIR / S2_BEFORE, TIF_DIR / S2_AFTER
    if not (b.exists() and a.exists()):
        print("S2 composites not found, skipping NDVI stats");  return None
    with rasterio.open(b) as sb, rasterio.open(a) as sa:
        nb = sb.read(5).astype("float32"); na = sa.read(5).astype("float32")   # band 5 = NDVI
        s2_ha = abs(sb.transform.a * sb.transform.e) / 1e4
        s2_prof = sb.profile
    ok = np.isfinite(nb) & np.isfinite(na) & (nb != 0) & (na != 0)
    veg_b, veg_a = ok & (nb >= VEG_MIN), ok & (na >= VEG_MIN)
    rows = [
        {"metric": "mean_NDVI_before (Jun-Oct 2023)", "value": round(float(nb[ok].mean()), 3)},
        {"metric": "mean_NDVI_after (Jun-Sep 2024)", "value": round(float(na[ok].mean()), 3)},
        {"metric": f"area_NDVI>={VEG_MIN}_before_ha", "value": round(veg_b.sum() * s2_ha, 1)},
        {"metric": f"area_NDVI>={VEG_MIN}_after_ha", "value": round(veg_a.sum() * s2_ha, 1)},
        {"metric": "vegetated_area_change_ha", "value": round((veg_a.sum() - veg_b.sum()) * s2_ha, 1)},
        {"metric": "vegetated_area_change_pct",
         "value": round((veg_a.sum() - veg_b.sum()) / max(veg_b.sum(), 1) * 100, 1)},
    ]
    if ever is not None:
        e = on_grid_from_array(ever, ref, s2_prof)
        sel = ok & e
        if sel.any():
            rows += [{"metric": "mean_NDVI_before_in_damaged_pixels", "value": round(float(nb[sel].mean()), 3)},
                     {"metric": "mean_NDVI_after_in_damaged_pixels", "value": round(float(na[sel].mean()), 3)}]
    df = pd.DataFrame(rows)
    df.to_csv(out / "ndvi_before_after_stats.csv", index=False)
    print("\nNDVI before/after (S2 composites):\n", df.to_string(index=False))
    return nb, na


def on_grid_from_array(arr, src_prof, dst_prof):
    if (src_prof["crs"] == dst_prof["crs"] and src_prof["transform"] == dst_prof["transform"]
            and src_prof["width"] == dst_prof["width"] and src_prof["height"] == dst_prof["height"]):
        return arr.astype(bool)
    out = np.zeros((dst_prof["height"], dst_prof["width"]), "uint8")
    reproject(arr.astype("uint8"), out, src_transform=src_prof["transform"], src_crs=src_prof["crs"],
              dst_transform=dst_prof["transform"], dst_crs=dst_prof["crs"], resampling=Resampling.nearest)
    return out.astype(bool)


def builtup_stats():
    f = TIF_DIR / BUILTUP_TIF
    if not f.exists():
        return None
    out = FINDINGS / "builtup_damage"; out.mkdir(parents=True, exist_ok=True)
    dmg, valid, prof, px_ha = read_mask(f)
    df = pd.DataFrame([{"file": f.name, "damaged_pixels": int(dmg.sum()),
                        "damaged_ha": round(dmg.sum() * px_ha, 1)}])
    df.to_csv(out / "builtup_damage_12m_stats.csv", index=False)
    print("\nBuilt-up damage (12 months):\n", df.to_string(index=False))
    return dmg, prof


def figures(nb, na, veg, built):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    fig_dir = FINDINGS / "figures"; fig_dir.mkdir(parents=True, exist_ok=True)

    if nb is not None:
        fig, ax = plt.subplots(1, 3, figsize=(15, 6))
        for a_, img, t in [(ax[0], nb, "NDVI before (Jun–Oct 2023)"), (ax[1], na, "NDVI after (Jun–Sep 2024)")]:
            im = a_.imshow(np.where(img == 0, np.nan, img), cmap="RdYlGn", vmin=0, vmax=0.7)
            a_.set_title(t); a_.axis("off")
        d = np.where((nb == 0) | (na == 0), np.nan, na - nb)
        im2 = ax[2].imshow(d, cmap="BrBG", vmin=-0.4, vmax=0.4)
        ax[2].set_title("NDVI change (after − before)"); ax[2].axis("off")
        fig.colorbar(im, ax=ax[:2], shrink=0.6, label="NDVI")
        fig.colorbar(im2, ax=ax[2], shrink=0.6, label="ΔNDVI")
        fig.savefig(fig_dir / "ndvi_before_after.png", dpi=150, bbox_inches="tight"); plt.close(fig)

    if veg is not None:
        ref, ever, _ = veg
        fig, ax = plt.subplots(figsize=(7, 8))
        ax.imshow(np.where(ever, 1, np.nan), cmap=ListedColormap(["#c0392b"]), interpolation="nearest")
        ax.set_title("Vegetation damaged in any snapshot (months 1, 3, 6, 12)"); ax.axis("off")
        fig.savefig(fig_dir / "veg_damage_ever.png", dpi=150, bbox_inches="tight"); plt.close(fig)

    if built is not None:
        dmg, _ = built
        fig, ax = plt.subplots(figsize=(7, 8))
        ax.imshow(np.where(dmg, 1, np.nan), cmap=ListedColormap(["#c0392b"]), interpolation="nearest")
        ax.set_title("Built-up damage, cumulative to Oct 2024 (Sentinel-1)"); ax.axis("off")
        fig.savefig(fig_dir / "builtup_damage_12m.png", dpi=150, bbox_inches="tight"); plt.close(fig)
    print(f"\nFigures written to {fig_dir}")


def main():
    veg = veg_stats()
    nd = ndvi_stats(*veg) if veg else ndvi_stats(None, None, None)
    built = builtup_stats()
    if MAKE_FIGURES:
        figures(nd[0] if nd else None, nd[1] if nd else None, veg, built)
    print(f"\nAll outputs in {FINDINGS}")


if __name__ == "__main__":
    main()