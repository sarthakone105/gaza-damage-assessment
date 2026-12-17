**Code comprehension: change_detection.py**  
**What the script does**  
1. Reads Sentinel-1 radar images from a folder and gets the date from each file name.  
2. Splits them into "before" and "after" the event date.  
3. Averages each group into one image.  
4. Compares the two averages pixel by pixel.  
5. Marks the 5% of pixels with the biggest change as damaged.  
6. Groups pixels into 100 m squares and marks a square damaged if 30% of it is damaged.  
7. Saves a damage map, a list of damaged squares and a summary.  
**What it assumes**  
- Images are radar brightness in dB, already cleaned and on the same grid.  
- File names look like `S1_ASC_087_20230815.tif`.  
- The map is in metres, so areas can be worked out.  
- Damage only makes pixels brighter.  
**Mistakes found and fixed**  
  
|  |  |  |  |  
| - | - | - | - |  
| **#** |  **Mistake** |  **Why it matters** |  **Fix** |  
| F1 |  Date read as year-day-month |  Crashes, or puts images in the wrong period |  Read as year-month-day |  
| F2 |  Mixes images from different orbits |  Different viewing angles look like damage |  Use one orbit only |  
| F3 |  Averages and divides dB values |  dB is a log scale, so the maths is wrong |  Average in normal units, compare as a dB difference |  
| F4 |  Empty pixels counted as zero |  Map edges look like damage |  Ignore empty pixels |  
| F5 |  Always flags the top 5% |  Finds "damage" even when nothing changed; misses darker pixels |  Fixed threshold on change in either direction |  
| F6 |  Map points have x and y swapped and wrong coordinates |  Points show up in the wrong place |  Correct order, square centre, latitude/longitude |  
| F7 |  No check that images line up or use metres |  Wrong results with no warning |  Added both checks |  
| F8 |  No noise filter |  Radar speckle shows up as damage |  Smooth each image before comparing |  
  
   
