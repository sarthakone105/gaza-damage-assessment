/**** Gaza Strip – natural resource damage from Sentinel-2 (Task 3, + optical part of Task 1)
 * Method: monthly NDVI compared with the SAME month one year earlier (removes the
 * crop season effect), inside cropland / tree cover / grassland from ESA WorldCover.
 * Damage = pixel was vegetated in the baseline (NDVI >= VEG_MIN) and NDVI dropped by
 * more than DROP (absolute) compared with the same month before the event.
 * Run in the GEE Code Editor. Edit the SETTINGS block only.
 ****/

// ---------------- SETTINGS ----------------
var EVENT       = '2023-10-07';
var AFTER_START = '2023-10-01';   // month windows start on the 1st
var N_MONTHS    = 12;
var VEG_MIN     = 0.3;            // baseline NDVI needed to count as "vegetated"
var DROP        = 0.15;           // NDVI decrease that counts as damage
var CLOUD_MAX   = 40;             // scene-level cloud % filter
var EXPORT_FOLDER = 'gaza_damage';
// ------------------------------------------

var aoi = ee.FeatureCollection('USDOS/LSIB_SIMPLE/2017')
  .filter(ee.Filter.eq('country_na', 'Gaza Strip')).geometry();
Map.centerObject(aoi, 11);
Map.addLayer(ee.Image().paint(aoi, 0, 2), {palette: 'yellow'}, 'AOI');

var csPlus = ee.ImageCollection('GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED');
var s2 = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterBounds(aoi)
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', CLOUD_MAX))
  .linkCollection(csPlus, ['cs'])
  .map(function (img) {
    var clear = img.select('cs').gte(0.6);
    var ndvi = img.normalizedDifference(['B8', 'B4']).rename('NDVI');
    return img.select(['B2', 'B3', 'B4', 'B8']).divide(10000)
      .addBands(ndvi).updateMask(clear)
      .copyProperties(img, ['system:time_start', 'system:index']);
  });

var wc = ee.ImageCollection('ESA/WorldCover/v200').first().clip(aoi);
var natural = wc.eq(10).or(wc.eq(30)).or(wc.eq(40)).rename('natural');
var naturalHa = natural.multiply(ee.Image.pixelArea()).divide(1e4).reduceRegion({
  reducer: ee.Reducer.sum(), geometry: aoi, scale: 10, maxPixels: 1e10, tileScale: 4
}).get('natural');
print('Vegetated land-cover area (ha):', naturalHa);
Map.addLayer(natural.selfMask(), {palette: 'green'}, 'Cropland/trees/grass (WorldCover)', false);

function monthly(start) {
  var s = ee.Date(start), e = s.advance(1, 'month');
  var col = s2.filterDate(s, e);
  return {img: col.median().clip(aoi), n: col.size(), ids: col.aggregate_array('system:index')};
}

function damageForMonth(m) {
  var after = ee.Date(AFTER_START).advance(m, 'month');
  var base = after.advance(-1, 'year');
  var a = monthly(after), b = monthly(base);
  var ndviA = a.img.select('NDVI'), ndviB = b.img.select('NDVI');
  var dmg = ndviB.gte(VEG_MIN).and(ndviB.subtract(ndviA).gt(DROP)).and(natural)
    .rename('damage');
  return {dmg: dmg, after: after, base: base, nA: a.n, nB: b.n, idsA: a.ids, idsB: b.ids};
}

var months = ee.List.sequence(0, N_MONTHS - 1);
var series = ee.FeatureCollection(months.map(function (m) {
  var r = damageForMonth(m);
  var ha = r.dmg.unmask(0).multiply(ee.Image.pixelArea()).divide(1e4).reduceRegion({
    reducer: ee.Reducer.sum(), geometry: aoi, scale: 10, maxPixels: 1e10, tileScale: 4
  }).get('damage');
  return ee.Feature(null, {
    month: r.after.format('YYYY-MM'),
    baseline_month: r.base.format('YYYY-MM'),
    after_images: r.nA, baseline_images: r.nB,
    damaged_ha: ha,
    damaged_pct_of_vegetated: ee.Number(ha).divide(naturalHa).multiply(100)
  });
}));
print('Natural resource damage over time:', series);

print(ui.Chart.feature.byFeature(series, 'month', ['damaged_ha'])
  .setChartType('ColumnChart')
  .setOptions({title: 'Gaza: vegetated land with NDVI loss vs same month a year earlier',
               vAxis: {title: 'Hectares'}, hAxis: {title: 'Month'}, legend: {position: 'none'}}));

Export.table.toDrive({collection: series, description: 'natural_damage_timeseries',
  folder: EXPORT_FOLDER, fileFormat: 'CSV'});

var s2Record = s2.filterDate(ee.Date(AFTER_START).advance(-1, 'year'),
                             ee.Date(AFTER_START).advance(N_MONTHS, 'month'))
  .map(function (img) {
    return ee.Feature(null, {id: img.get('system:index'),
      date: img.date().format('YYYY-MM-dd'),
      period: ee.Algorithms.If(img.date().millis().lt(ee.Date(EVENT).millis()), 'before', 'after')});
  });
Export.table.toDrive({collection: s2Record, description: 'S2_scene_list',
  folder: EXPORT_FOLDER, fileFormat: 'CSV'});

var preComp  = s2.filterDate('2023-06-01', '2023-10-06').median().clip(aoi);
var postComp = s2.filterDate('2024-06-01', '2024-10-01').median().clip(aoi);
var rgb = {bands: ['B4', 'B3', 'B2'], min: 0, max: 0.3};
var ndviVis = {bands: ['NDVI'], min: 0, max: 0.7, palette: ['brown', 'yellow', 'green']};
Map.addLayer(preComp, rgb, 'S2 before (Jun–Oct 2023)', false);
Map.addLayer(postComp, rgb, 'S2 after (Jun–Sep 2024)', false);
Map.addLayer(preComp, ndviVis, 'NDVI before', false);
Map.addLayer(postComp, ndviVis, 'NDVI after', false);

[0, 2, 5, 11].forEach(function (m) {
  var r = damageForMonth(m);
  var d = r.dmg.unmask(0).clip(aoi).toByte();
  Map.addLayer(d.selfMask(), {palette: 'red'}, 'Vegetation damage month ' + (m + 1), m === 11);
  Export.image.toDrive({image: d, description: 'veg_damage_month' + (m + 1),
    folder: EXPORT_FOLDER, region: aoi, scale: 10, crs: 'EPSG:32636', maxPixels: 1e10});
});

Export.image.toDrive({image: preComp.select(['B4', 'B3', 'B2', 'B8', 'NDVI']).toFloat(),
  description: 'S2_before_composite', folder: EXPORT_FOLDER, region: aoi, scale: 10,
  crs: 'EPSG:32636', maxPixels: 1e10});
Export.image.toDrive({image: postComp.select(['B4', 'B3', 'B2', 'B8', 'NDVI']).toFloat(),
  description: 'S2_after_composite', folder: EXPORT_FOLDER, region: aoi, scale: 10,
  crs: 'EPSG:32636', maxPixels: 1e10});