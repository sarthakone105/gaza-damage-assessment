# Gaza Strip damage assessment with satellite data

This project measures damage in the Gaza Strip after 7 October 2023 using free satellite data.

- **Buildings:** Sentinel-1 radar shows damage on 6,064 ha (44% of built-up land) by October 2024.
- **Farmland and green areas:** Sentinel-2 shows 10,788 ha lost vegetation during the year.
- **Checked against UN data:** the building damage map is right 91% of the time and finds 43% of damaged areas.

The full write-up is in `report/`.

## What is in each folder

| Folder | What it holds |
| --- | --- |
| `gee/` | Google Earth Engine scripts that download the satellite data and find the damage |
| `src/` | Python scripts that check the results and make summary tables |
| `change_detection_answer/` | The code comprehension task: the original script, the fixed script and notes |
| `tif/` | Damage maps as GeoTIFF files |
| `findings/` | Tables (CSV), the validation layer (GeoJSON) and all figures |
| `gpkg/` | Gaza boundary (the UNOSAT reference file is not included; see below) |
| `qgis/` | QGIS project used to make the maps |
| `report/` | Technical report and one-page customer brief (PDF) |

## How to run it

### 1. Earth Engine scripts

1. Open https://code.earthengine.google.com and sign in.
2. Create a new script, paste in `gee/01_builtup_damage_sar.js` and click **Run**.
3. Open the **Tasks** tab and click **Run** on each export. Files are saved to your Google Drive in a folder called `gaza_damage`.
4. Do the same with `gee/02_natural_resource_damage_optical.js`.
5. Download the exported files from Drive into `tif/` and `findings/`.

Settings such as dates and thresholds are at the top of each script.

### 2. Python scripts

Install the packages:

```bash
pip install -r requirements.txt
```

Download the UNOSAT reference data (it is not stored here because it belongs to the UN):

- Go to the UNOSAT Gaza Strip Comprehensive Damage Assessment, product 4047: https://unosat.org/products/4047
- Download the GDB file, open it in QGIS and save the damage points as `gpkg/unosat_dec2024.gpkg`.

Then run, from the project folder:

```bash
python src/validate_builtup.py     # compares our damage map with UNOSAT
python src/raster_stats_veg.py     # vegetation statistics and figures
```

File paths are set at the top of each script. Change them if your folder is in a different place.

Results are written to `findings/`.

### 3. Code comprehension task

```bash
cd change_detection_answer
python make_test_data.py data
python original/change_detection.py data/set_B 2023-10-07 out/original
python change_detection.py data/set_B 2023-10-07 out/fixed
```

The notes in `code_comprehension_notes.md` explain the script, the 8 defects found and how the results change.

## Large files not included

The Sentinel-2 composites (`S2_before_composite.tif`, `S2_after_composite.tif`, about 70 MB each) are too large for this repository. Run `gee/02_natural_resource_damage_optical.js` to create them again.

## Data sources

All data is free and open.

- Sentinel-1 and Sentinel-2 satellite images (ESA / Copernicus), through Google Earth Engine
- ESA WorldCover 2021 land cover map
- Gaza boundary: US State Department LSIB dataset
- UNOSAT Gaza Strip Comprehensive Damage Assessment (for checking building damage)
- FAO / UNOSAT agricultural damage assessment (for checking farmland damage)
