/**** Gaza Strip – built-up damage from Sentinel-1 backscatter (Tasks 1–2)
 * Method: pixel-wise Welch t-test of VV and VH backscatter (dB),
 * before period vs. each monthly after window, inside built-up areas.
 * Damage = significant change (|t| > T_CRIT) in VV or VH.
 * Run in the GEE Code Editor. Edit the SETTINGS block only.
 ****/

// ---------------- SETTINGS ----------------
var EVENT       = '2023-10-07';
var BEFORE      = ['2023-05-01', '2023-10-06'];   // ~5 months, gives many acquisitions
var AFTER_START = '2023-10-07';
var N_MONTHS    = 12;                              // monthly after windows
var ORBIT_PASS  = 'DESCENDING';                    // set after checking the printout below
var REL_ORBIT   = null;                            // e.g. 160; null = most frequent track
var T_CRIT      = 3;                               // t-statistic threshold
var EXPORT_FOLDER = 'gaza_damage';
// ------------------------------------------

// AOI: Gaza Strip boundary from GEE's built-in US State Dept LSIB dataset.
// If 'AOI features' prints 0, switch USE_GAUL to true.
var USE_GAUL = false;
var aoiFc = USE_GAUL
  ? ee.FeatureCollection('FAO/GAUL/2015/level0').filter(ee.Filter.eq('ADM0_NAME', 'Gaza Strip'))
  : ee.FeatureCollection('USDOS/LSIB_SIMPLE/2017').filter(ee.Filter.eq('country_na', 'Gaza Strip'));
print('AOI features (expect 1):', aoiFc.size());
print('AOI area km² (expect ~360-365):', aoiFc.geometry().area(10).divide(1e6));
var aoi = aoiFc.geometry();
Map.centerObject(aoi, 11);
Map.addLayer(ee.Image().paint(aoi, 0, 2), {palette: 'yellow'}, 'AOI');

// ---- 1. Sentinel-1 collection, one orbit only ----
var s1all = ee.ImageCollection('COPERNICUS/S1_GRD')
  .filterBounds(aoi)
  .filter(ee.Filter.eq('instrumentMode', 'IW'))
  .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VV'))
  .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VH'))
  .filterDate(BEFORE[0], ee.Date(AFTER_START).advance(N_MONTHS, 'month'));

print('Scenes per pass/track (pick one):',
  s1all.aggregate_histogram('orbitProperties_pass'),
  s1all.filter(ee.Filter.eq('orbitProperties_pass', ORBIT_PASS))
       .aggregate_histogram('relativeOrbitNumber_start'));

var s1pass = s1all.filter(ee.Filter.eq('orbitProperties_pass', ORBIT_PASS));
var track = REL_ORBIT !== null ? ee.Number(REL_ORBIT) : ee.Number(
  ee.List(s1pass.aggregate_array('relativeOrbitNumber_start')).reduce(ee.Reducer.mode()));
var s1 = s1pass.filter(ee.Filter.eq('relativeOrbitNumber_start', track))
               .select(['VV', 'VH']);
print('Using relative orbit:', track);

// Speckle reduction: 3x3 focal mean (in dB, adequate for t-test on stacks)
s1 = s1.map(function (img) {
  return img.focalMean(1.5, 'square', 'pixels').copyProperties(img, ['system:time_start']);
});

// ---- Record of inputs (Task 1: source, dates, IDs) ----
var record = s1.map(function (img) {
  return ee.Feature(null, {
    id: img.get('system:index'),
    date: img.date().format('YYYY-MM-dd'),
    period: ee.Algorithms.If(img.date().millis().lt(ee.Date(EVENT).millis()), 'before', 'after')
  });
});
print('Scenes used:', record);
Export.table.toDrive({collection: record, description: 'S1_scene_list',
  folder: EXPORT_FOLDER, fileFormat: 'CSV'});

// ---- 2. Built-up mask (ESA WorldCover 2021, class 50) ----
var built = ee.ImageCollection('ESA/WorldCover/v200').first().eq(50).clip(aoi).rename('built');
var builtHa = built.multiply(ee.Image.pixelArea()).divide(1e4).reduceRegion({
  reducer: ee.Reducer.sum(), geometry: aoi, scale: 10, maxPixels: 1e10, tileScale: 4
}).get('built');
print('Built-up area (ha):', builtHa);
Map.addLayer(built.selfMask(), {palette: 'grey'}, 'Built-up (WorldCover)', false);

// ---- 3. Pixel-wise Welch t-test ----
var pre = s1.filterDate(BEFORE[0], BEFORE[1]);
print('Before scenes:', pre.size());
var preMean = pre.mean(), preVar = pre.reduce(ee.Reducer.variance()).rename(['VV', 'VH']);
var nPre = pre.size();

function tTest(post) {
  var nPost = post.size();
  var postMean = post.mean();
  var postVar = post.reduce(ee.Reducer.variance()).rename(['VV', 'VH']);
  var se = preVar.divide(nPre).add(postVar.divide(nPost)).sqrt();
  return postMean.subtract(preMean).divide(se);       // t for VV and VH
}

function damageFor(start, end) {
  var post = s1.filterDate(start, end);
  var t = tTest(post);
  var dmg = t.abs().gt(T_CRIT).reduce(ee.Reducer.anyNonZero()).and(built);
  return dmg.rename('damage');
}

// Cumulative: after period from event to end of each month
var months = ee.List.sequence(1, N_MONTHS);
var series = ee.FeatureCollection(months.map(function (m) {
  var end = ee.Date(AFTER_START).advance(m, 'month');
  var post = s1.filterDate(AFTER_START, end);
  var dmg = ee.Image(ee.Algorithms.If(post.size().gte(3),
      damageFor(AFTER_START, end), ee.Image(0).rename('damage')));
  var ha = dmg.multiply(ee.Image.pixelArea()).divide(1e4).reduceRegion({
    reducer: ee.Reducer.sum(), geometry: aoi, scale: 10, maxPixels: 1e10, tileScale: 4
  }).get('damage');
  return ee.Feature(null, {
    month_end: end.format('YYYY-MM'),
    after_scenes: post.size(),
    damaged_ha: ha,
    damaged_pct_of_built: ee.Number(ha).divide(builtHa).multiply(100)
  });
}));
print('Damage over time:', series);

print(ui.Chart.feature.byFeature(series, 'month_end', ['damaged_pct_of_built'])
  .setOptions({title: 'Gaza: built-up area flagged as damaged (cumulative)',
               vAxis: {title: '% of built-up area'}, hAxis: {title: 'Month'},
               pointSize: 4, lineWidth: 2}));

Export.table.toDrive({collection: series, description: 'builtup_damage_timeseries',
  folder: EXPORT_FOLDER, fileFormat: 'CSV'});

// ---- 4. Maps + GIS outputs ----
var lastEnd = ee.Date(AFTER_START).advance(N_MONTHS, 'month');
var dmgFinal = damageFor(AFTER_START, lastEnd).clip(aoi);
Map.addLayer(dmgFinal.selfMask(), {palette: 'red'}, 'Damage (cumulative, final)');

// Snapshots for "develops over time": 1, 3, 6 and 12 months
[1, 3, 6, 12].forEach(function (m) {
  var end = ee.Date(AFTER_START).advance(m, 'month');
  var d = damageFor(AFTER_START, end).clip(aoi).toByte();
  Map.addLayer(d.selfMask(), {palette: 'orange'}, 'Damage +' + m + ' months', false);
  Export.image.toDrive({image: d, description: 'damage_' + m + 'm',
    folder: EXPORT_FOLDER, region: aoi, scale: 10, crs: 'EPSG:32636', maxPixels: 1e10});
});

// Before/after VV composites for visual comparison
Map.addLayer(preMean.select('VV').clip(aoi), {min: -20, max: 5}, 'VV before', false);
Map.addLayer(s1.filterDate(AFTER_START, lastEnd).mean().select('VV').clip(aoi),
  {min: -20, max: 5}, 'VV after', false);

// Vector output: damage aggregated to a 100 m grid (GeoJSON)
var grid = dmgFinal.reduceResolution({reducer: ee.Reducer.mean(), maxPixels: 1024})
  .reproject({crs: 'EPSG:32636', scale: 100});
var cells = grid.gt(0.3).selfMask().reduceToVectors({
  geometry: aoi, scale: 100, crs: 'EPSG:32636', geometryType: 'polygon',
  eightConnected: false, maxPixels: 1e10});
Export.table.toDrive({collection: cells, description: 'damaged_cells_100m',
  folder: EXPORT_FOLDER, fileFormat: 'GeoJSON'});
  
print('Months:', series.aggregate_array('month'));
print('After imgs:', series.aggregate_array('after_images'));
print('Baseline imgs:', series.aggregate_array('baseline_images'));
print('Damaged ha:', series.aggregate_array('damaged_ha'));