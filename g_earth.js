/**** Bangladesh Upazila-level VCI & fAPAR Change (SAFE VERSION with ADM2+ADM3) ****/

// ---------- SHAPEFILE ----------
var table = ee.FeatureCollection('projects/eeeeeee-ibrahim/assets/ADM3_BCDK');  
var DISTRICT_PROP = 'ADM2_EN';  // District name column
var UPAZILA_PROP  = 'ADM3_EN';  // Upazila name column

// ---------- SELECT BATCH RANGE ----------
var startIndex = 0;   // For next batches, change to 20, 40, etc.
var batchSize  = 345;

var features = table.toList(table.size());
var sublist   = features.slice(startIndex, startIndex + batchSize);
var subset    = ee.FeatureCollection(sublist);

print('Processing upazilas', startIndex, 'to', startIndex + batchSize, subset.size());

// ---------- PARAMETERS ----------
var DATE1 = '2023-05-1';   // Before cyclone
var DATE2 = '2023-05-20';   // After cyclone
var SCALE = 100;
var MAX_CLOUD_PCT = 80;
var WINDOW_DAYS = 20;
var NDVI_MIN = -0.2;
var NDVI_MAX = 0.8;

// ---------- HELPER FUNCTIONS ----------
function maskS2(img) {
  var scl = img.select('SCL');
  var mask = scl.neq(3).and(scl.neq(8))
               .and(scl.neq(9)).and(scl.neq(10)).and(scl.neq(11));
  return img.updateMask(mask);
}

function ndviComposite(dateStr, geom) {
  var start = ee.Date(dateStr).advance(-WINDOW_DAYS, 'day');
  var end   = ee.Date(dateStr).advance(WINDOW_DAYS, 'day');
  var ic = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
      .filterDate(start, end)
      .filterBounds(geom)
      .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', MAX_CLOUD_PCT))
      .map(maskS2);
  var count = ic.size();
  print('🛰️ Scenes around ' + dateStr + ':', count);

  var empty = ee.Image.constant(0).rename('NDVI').clip(geom);
  var median = ee.Image(ee.Algorithms.If(count.gt(0), ic.median(), empty));

  var bandNames = ee.List(ee.Algorithms.If(count.gt(0), median.bandNames(), ee.List([])));
  var hasB8 = bandNames.contains('B8');
  var nirBand = ee.String(ee.Algorithms.If(hasB8, 'B8', 'B8A'));

  var ndvi = ee.Image(ee.Algorithms.If(
    count.gt(0),
    median.normalizedDifference([nirBand, 'B4']).rename('NDVI'),
    empty
  ));
  return ndvi.clip(geom);
}

function fAPARfromNDVI(ndvi) {
  return ndvi.subtract(NDVI_MIN)
             .divide(NDVI_MAX - NDVI_MIN)
             .clamp(0, 1)
             .rename('fAPAR');
}

function vciFromTwo(ndvi1, ndvi2) {
  var ndviMin = ee.ImageCollection([ndvi1, ndvi2]).reduce(ee.Reducer.min());
  var ndviMax = ee.ImageCollection([ndvi1, ndvi2]).reduce(ee.Reducer.max());
  var denom = ndviMax.subtract(ndviMin);

  var vci1 = ndvi1.subtract(ndviMin).divide(denom)
                 .where(denom.eq(0), 0).clamp(0, 1).rename('VCI1');
  var vci2 = ndvi2.subtract(ndviMin).divide(denom)
                 .where(denom.eq(0), 0).clamp(0, 1).rename('VCI2');
  return {vci1: vci1, vci2: vci2};
}

// ---------- MAIN PROCESS ----------
var ndvi1 = ndviComposite(DATE1, subset.geometry());
var ndvi2 = ndviComposite(DATE2, subset.geometry());
var fapar1 = fAPARfromNDVI(ndvi1);
var fapar2 = fAPARfromNDVI(ndvi2);
var vci = vciFromTwo(ndvi1, ndvi2);
var vci1 = vci.vci1;
var vci2 = vci.vci2;

Map.centerObject(subset, 7);
Map.addLayer(vci2, {min: 0, max: 1, palette: ['red', 'yellow', 'green']}, 'VCI_' + DATE2);

// ---------- PER-UPAZILA STATS (SAFE) ----------
var stats = subset.map(function(f) {
  var g = f.geometry();

  var vciMean1 = vci1.reduceRegion({
    reducer: ee.Reducer.mean(), geometry: g, scale: SCALE, maxPixels: 1e13
  }).get('VCI1');
  var vciMean2 = vci2.reduceRegion({
    reducer: ee.Reducer.mean(), geometry: g, scale: SCALE, maxPixels: 1e13
  }).get('VCI2');
  var faparMean1 = fapar1.reduceRegion({
    reducer: ee.Reducer.mean(), geometry: g, scale: SCALE, maxPixels: 1e13
  }).get('fAPAR');
  var faparMean2 = fapar2.reduceRegion({
    reducer: ee.Reducer.mean(), geometry: g, scale: SCALE, maxPixels: 1e13
  }).get('fAPAR');

  // --- Safe numeric conversion ---
  var v1 = ee.Number(ee.Algorithms.If(vciMean1, vciMean1, 0));
  var v2 = ee.Number(ee.Algorithms.If(vciMean2, vciMean2, 0));
  var f1 = ee.Number(ee.Algorithms.If(faparMean1, faparMean1, 0));
  var f2 = ee.Number(ee.Algorithms.If(faparMean2, faparMean2, 0));

  // --- Safe name retrieval (avoid null crash) ---
  var upzilaName   = ee.String(ee.Algorithms.If(f.get(UPAZILA_PROP), f.get(UPAZILA_PROP), 'Unknown'));
  var districtName = ee.String(ee.Algorithms.If(f.get(DISTRICT_PROP), f.get(DISTRICT_PROP), 'Unknown'));

  // --- % change ---
  var vci_pct_change = ee.Number(
    ee.Algorithms.If(v1.neq(0), v2.subtract(v1).divide(v1).multiply(100), 0)
  );
  var fapar_pct_change = ee.Number(
    ee.Algorithms.If(f1.neq(0), f2.subtract(f1).divide(f1).multiply(100), 0)
  );

  // --- Mark invalid data ---
  var noData = v1.eq(0).and(v2.eq(0)).and(f1.eq(0)).and(f2.eq(0));
  print(ee.String('⚠️ Checking ').cat(upzilaName).cat(' in ').cat(districtName).cat(': No data → ').cat(noData));

  return f.set({
    ADM2_EN: districtName,
    ADM3_EN: upzilaName,
    date1: DATE1,
    date2: DATE2,
    vci_mean_1: v1,
    vci_mean_2: v2,
    vci_change_abs: v2.subtract(v1),
    vci_change_pct: vci_pct_change,
    fapar_mean_1: f1,
    fapar_mean_2: f2,
    fapar_change_abs: f2.subtract(f1),
    fapar_change_pct: fapar_pct_change,
    valid_data: noData.not()
  });
});

// ---------- EXPORT SAFE CSV ----------
var batchTag = 'Upazila_Batch_' + startIndex + '_' + (startIndex + batchSize);
Export.table.toDrive({
  collection: stats.map(function(f){ return f.setGeometry(null); }),
  description: 'Bangladesh_Upazila_VCI_FAPAR_' + batchTag,
  fileFormat: 'CSV'
});

print('✅ Task ready for export — open the Tasks tab to Run.');