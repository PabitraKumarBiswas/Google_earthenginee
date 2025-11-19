/**** Zila-wise VCI & fAPAR % change between two dates (optimized 30 m) ****/

// var RAW_BOUNDARY = ee.FeatureCollection('projects/hale-dynamo-465206-e7/assets/bgd_adm2');
var DISTRICT_PROP = 'ADM2_EN';  // change if different (e.g. NAME_2, DIST_NAME)

/* ---- Dates ---- */
var DATE1 = '2023-09-15';   // earlier
var DATE2 = '2023-11-15';   // later

/* ---- Parameters ---- */
var SCALE = 30;               // <-- adjust to 50 if needed
var MAX_CLOUD_PCT = 70;
var WINDOW_DAYS = 10;         // ± days for compositing
var VCI_THRESHOLD = 0.4;
var FAPAR_THRESHOLD = 0.4;
var NDVI_MIN = -0.2;
var NDVI_MAX =  0.8;

/* ---------- Dissolve to one district each ---------- */
var districtNames = ee.List(table.aggregate_array(DISTRICT_PROP)).distinct();
var BOUNDARY = ee.FeatureCollection(
  districtNames.map(function(name) {
    name = ee.String(name);
    var fc = table.filter(ee.Filter.eq(DISTRICT_PROP, name));
    var unioned = fc.union(1);
    var geom = ee.Feature(unioned.first()).geometry();
    return ee.Feature(geom, ee.Dictionary.fromLists([DISTRICT_PROP], [name]));
  })
);

/* ---------- Cloud mask (SCL) ---------- */
function maskS2(img) {
  var scl = img.select('SCL');
  var mask = scl.neq(3).and(scl.neq(8)).and(scl.neq(9)).and(scl.neq(10)).and(scl.neq(11));
  return img.updateMask(mask);
}

/* ---------- NDVI composite around date ---------- */
function ndviComposite(dateStr) {
  var start = ee.Date(dateStr).advance(-WINDOW_DAYS, 'day');
  var end   = ee.Date(dateStr).advance( WINDOW_DAYS, 'day');
  var ic = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
      .filterDate(start, end)
      .filterBounds(BOUNDARY)
      .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', MAX_CLOUD_PCT))
      .map(maskS2);
  print('Scenes around ' + dateStr, ic.size());
  var median = ic.median();
  return median.normalizedDifference(['B8','B4']).rename('NDVI').toFloat();
}

/* ---------- fAPAR from NDVI ---------- */
function fAPARfromNDVI(ndvi) {
  return ndvi.subtract(NDVI_MIN)
             .divide(ee.Number(NDVI_MAX).subtract(NDVI_MIN))
             .clamp(0,1)
             .rename('fAPAR')
             .toFloat();
}

/* ---------- VCI from two NDVI images ---------- */
function vciFromTwo(ndvi1, ndvi2) {
  var ndviMin = ee.ImageCollection([ndvi1, ndvi2]).reduce(ee.Reducer.min());
  var ndviMax = ee.ImageCollection([ndvi1, ndvi2]).reduce(ee.Reducer.max());
  var denom = ndviMax.subtract(ndviMin);
  var vci1 = ndvi1.subtract(ndviMin).divide(denom).where(denom.eq(0),0).clamp(0,1).rename('VCI1');
  var vci2 = ndvi2.subtract(ndviMin).divide(denom).where(denom.eq(0),0).clamp(0,1).rename('VCI2');
  return {vci1:vci1, vci2:vci2};
}

/* ---------- % area helper ---------- */
function percentArea(maskImg, geom) {
  var total = ee.Image.pixelArea().reduceRegion({
    reducer: ee.Reducer.sum(), geometry: geom, scale: SCALE, maxPixels: 1e13
  }).get('area');
  total = ee.Number(ee.Algorithms.If(total, total, 0));
  var pos = ee.Image.pixelArea().updateMask(maskImg).reduceRegion({
    reducer: ee.Reducer.sum(), geometry: geom, scale: SCALE, maxPixels: 1e13
  }).get('area');
  pos = ee.Number(ee.Algorithms.If(pos, pos, 0));
  return ee.Number(ee.Algorithms.If(total.gt(0), pos.divide(total).multiply(100), 0));
}

/* ---------- Build inputs ---------- */
var ndvi1 = ndviComposite(DATE1);
var ndvi2 = ndviComposite(DATE2);
var fapar1 = fAPARfromNDVI(ndvi1);
var fapar2 = fAPARfromNDVI(ndvi2);
var vciPair = vciFromTwo(ndvi1, ndvi2);
var vci1 = vciPair.vci1;
var vci2 = vciPair.vci2;
var vciMask1 = vci1.gte(VCI_THRESHOLD);
var vciMask2 = vci2.gte(VCI_THRESHOLD);
var faparMask1 = fapar1.gte(FAPAR_THRESHOLD);
var faparMask2 = fapar2.gte(FAPAR_THRESHOLD);

/* ---------- District-wise stats ---------- */
var perDistrict = function(f) {
  var g = f.geometry();
  var vciPct1 = percentArea(vciMask1, g);
  var vciPct2 = percentArea(vciMask2, g);
  var faPct1  = percentArea(faparMask1, g);
  var faPct2  = percentArea(faparMask2, g);

  return f.set({
    district: f.get(DISTRICT_PROP),
    date1: DATE1, date2: DATE2,
    vci_threshold: VCI_THRESHOLD,
    fapar_threshold: FAPAR_THRESHOLD,
    vci_pct_1: vciPct1,
    vci_pct_2: vciPct2,
    vci_change: vciPct2.subtract(vciPct1),
    fapar_pct_1: faPct1,
    fapar_pct_2: faPct2,
    fapar_change: faPct2.subtract(faPct1)
  });
};

var results = BOUNDARY.map(perDistrict);

/* ---------- Export ---------- */
var exportFC = results.map(function(f){ return f.setGeometry(null); }).select([
  'district','date1','date2',
  'vci_threshold','fapar_threshold',
  'vci_pct_1','vci_pct_2','vci_change',
  'fapar_pct_1','fapar_pct_2','fapar_change'
]);

Export.table.toDrive({
  collection: exportFC,
  description: 'ZilaWise_VCI_fAPAR_Change_'+DATE1+'_vs_'+DATE2+'_scale'+SCALE,
  fileFormat: 'CSV'
});

/* No map layers (avoids visualization errors) */