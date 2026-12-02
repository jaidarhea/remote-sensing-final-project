//Final project for GEOG383 Introduction to Remote Sensing
//November 30, 2026
//Authors: Jaida Rhea (Clark M.S.'26) & Derek Fino (Clark M.S.'26)

//Data: Harmonized Landsat Sentinel-2 (HLS)

//This code estimates start (SOS), peak (POS), end (EOS), and length (LOS)
//of the growing season for each 30m pixel, then calculates per-pixel trends (days per year)
//using ordinary least squares (OLS) linear regression

//The user must manually define a polygon named 'roi'.
//Draw polygon with geometry tools or define it here:

//var roi = ee.Geometry.Polygon([[coordinates]]);

//SECTION 1
//this section defines parameters
var vegIndex = 'ndvi'; //user can define either ndvi, evi, gcc, or ndpi
var th = 0.5; //threshold as fraction of seasonal amplitude (halfway between min and max)
var threshMin = 0.2; //baseline VI value
var maxCloud = 70;//maximum scene cloud cover allowed
var years = [2016, 2017, 2018, 2019, 2020, 2021, 2022, 2023, 2024, 2025] //user can change years included in analysis

//SECTION 2
//this section harmonizes sensor bands
var commonNames = ['blue', 'green', 'red', 'nir', 'swir2', 'Fmask']; //shared band names for both sensors
var prepS30 = function(im) { 
  return im.select(['B2', 'B3', 'B4', 'B8A', 'B12', 'Fmask'], commonNames).set('sensor', 'S30'); //renames Sentinel-2 (S30) bands to commonNames
};
var prepL30 = function(im) { 
  return im.select(['B2', 'B3', 'B4', 'B5', 'B7', 'Fmask'], commonNames).set('sensor', 'L30'); //renames Landsat (L30) bands to commonNames
};

//SECTION 3
//mask quality issues, calculate VIs, add DOY
var computeVI = function(im) { //HLS reflectance in GEE already scaled 0-1 so no scale factor needed
  var fmask = im.select('Fmask'); //each bit flags a condition
  var cloud = fmask.bitwiseAnd(1 << 1).neq(0); //cloud
  var adjacent = fmask.bitwiseAnd(1 << 2).neq(0); //adjacent to cloud/shadow
  var shadow = fmask.bitwiseAnd(1 << 3).neq(0); //cloud shadow
  var snowMask = fmask.bitwiseAnd(1 << 4).neq(0); //snow/ice (kept but set to threshMin below)
  var water = fmask.bitwiseAnd(1 << 5).neq(0); //water
  var validMask = cloud.or(adjacent).or(shadow).or(water).not(); //1 = clear land or snow. clouds, shadows, water removed
    
  var blue = im.select('blue'); 
  var green = im.select('green'); 
  var red = im.select('red'); 
  var nir = im.select('nir'); 
  var swir = im.select('swir2'); 
    
  //calculate ndvi, evi, gcc, and ndpi
  var ndvi = nir.subtract(red).divide(nir.add(red)).rename('ndvi');
  var evi = nir.subtract(red).multiply(2.5) 
    .divide(nir.add(red.multiply(6)).subtract(blue.multiply(7.5)).add(1)) 
    .rename('evi'); //rename band to evi
  var gcc = green.divide(green.add(red).add(blue)).rename('gcc'); 
  var alpha = 0.51; 
  var mix = red.multiply(alpha).add(swir.multiply(1 - alpha)); 
  var ndpi = nir.subtract(mix).divide(nir.add(mix)).rename('ndpi'); 

  var bio = ndvi.addBands(evi).addBands(ndpi).addBands(gcc)  //stack all four indices
    .select(vegIndex).rename('bio') //keep chosen index and call it 'bio'
    .where(ndvi.select(0).lt(-999), 0) //keep band as float, does not change values
    ;
  bio = bio.where(bio.lt(threshMin), threshMin) //values below threshMin set to threshMin (winter baseline)
    .where(snowMask, threshMin);  //snow pixels set to threshMin
    
  var doy = ee.Image(ee.Date(im.get('system:time_start')).getRelative('day', 'year').add(1)) //DOY of the image
    .toFloat().rename('doy'); //as a band so it can be masked and reduced like the VI

  return bio.addBands(doy)
    .updateMask(validMask) //apply quality mask
    .set('system:time_start', im.get('system:time_start')) //keep image date
    .set('sensor', im.get('sensor')); //keep sensor tag
};
    
//SECTION 4
//build one year of imagery
var processYear = function(year) {
  var start = ee.Date.fromYMD(year, 4, 15); //season window start (april 15)
  var end = ee.Date.fromYMD(year, 12, 20); //season window end (december 20)
  var s30 = ee.ImageCollection('NASA/HLS/HLSS30/v002') //HLS Sentinel-2
    .filterBounds(roi).filterDate(start, end) //study area and date window
    .filter(ee.Filter.lt('CLOUD_COVERAGE', maxCloud)) //scene cloud cover filter
    .map(prepS30); //harmonize band names
  var l30 = ee.ImageCollection('NASA/HLS/HLSL30/v002') //HLS Landsat
    .filterBounds(roi).filterDate(start, end)
    .filter(ee.Filter.lt('CLOUD_COVERAGE', maxCloud))
    .map(prepL30);
  return s30.merge(l30).map(computeVI).sort('system:time_start'); //merge sensors, mask, compute VI, and sort by date
};

//SECTION 5
//phenology metrics per pixel for one year
var phenoYear = function(year) {
  var col = processYear(year); //all images for this year
  var bio = col.select('bio'); //VI only
  var minV = bio.min(); //seasonal minimum VI
  var maxV = bio.max(); //seasonal maximum VI
  var amp = maxV.subtract(minV); //seasonal amplitude
  var thresh = minV.add(amp.multiply(th)); //threshold = min + amp * th

  var above = col.map(function(im) {
    return im.select('doy').updateMask(im.select('bio').gte(thresh));
  });

  var sos = above.min().rename('SOS'); //SOS first DOY above threshold
  var eos = above.max().rename('EOS'); //EOS last DOY above threshold
  var pos = col.qualityMosaic('bio').select('doy').rename('POS'); //POS DOY of highest VI
  var los = eos.subtract(sos).rename('LOS'); //LOS EOS-SOS (days)
  var nObs = bio.count().rename('nObs'); //number of valid observations

  return sos.addBands(pos).addBands(eos).addBands(los)
    .addBands(maxV.rename('peakVI')).addBands(amp.rename('amp')).addBands(nObs) //peak VI value, amplitude, observation count
    .updateMask(amp.gt(0.05)) //mask pixels with no seasonal signal
    .clip(roi)
    .set('year', year) //year property
    .set('system:time_start', ee.Date.fromYMD(year, 1, 1).millis()); //date stamp for the image
};

var pheno = ee.ImageCollection(years.map(phenoYear)); //one image per year with markers
print('Phenology collection:', pheno);

//SECTION 6
//example year for inspection (can comment this out if memory usage issues)
Map.centerObject(roi, 12);
var doyVis = {min: 150, max: 260, palette: ['blue', 'cyan', 'yellow', 'orange', 'red']};
var exampleYear = pheno.filter(ee.Filter.eq('year', 2020)).first();
Map.addLayer(exampleYear.select('SOS'), doyVis, 'SOS 2020'); 
Map.addLayer(exampleYear.select('POS'), doyVis, 'POS 2020'); 
Map.addLayer(exampleYear.select('EOS'), doyVis, 'EOS 2020');

//SECTION 7
//time series chart
print(ui.Chart.image.series({
  imageCollection: pheno.select(['SOS', 'POS', 'EOS']),
  region: roi,
  reducer: ee.Reducer.mean(), //averages all pixels in the study area
  scale: 30,
  xProperty: 'system:time_start'
}).setOptions({title: 'Mean phenology dates, ' + vegIndex, vAxis: {title: 'Day of year'}}));

//SECTION 8
//trend maps
var getTrend = function(bandName) { //per-pixel trend for one metric
  return pheno.map(function(im) {
    var t = ee.Image.constant(im.get('year')).toFloat().rename('t')
      .updateMask(im.select(bandName).mask()); //skip years with no valid value for this pixel
    return t.addBands(im.select(bandName));
  }).reduce(ee.Reducer.linearFit()).select('scale').rename(bandName + '_trend'); //ordinary least squares (OLS) linear regression per pixel
};

var trendVis = {min: -2, max: 2, palette: ['blue', 'white', 'red']}; //symmetric around 0; red = earlier/shorter, blue = later/longer (this can be changed in ArcGIS Pro too)

Map.addLayer(getTrend('SOS'), trendVis, 'SOS trend (days/yr)', false);
Map.addLayer(getTrend('POS'), trendVis, 'POS trend (days/yr)', false);
Map.addLayer(getTrend('EOS'), trendVis, 'EOS trend (days/yr)', false);
Map.addLayer(getTrend('LOS'), trendVis, 'LOS trend (days/yr)', false);

//SECTION 9
//exports
var table = pheno.map(function(im) { //study area mean of each band for each year
  var stats = im.reduceRegion({
    reducer: ee.Reducer.mean(),
    geometry: roi,
    scale: 30,
    maxPixels: 1e9
  });
  return ee.Feature(null, stats).set('year', im.get('year')); //one row per year
});
Export.table.toDrive({ //.csv of yearly means (this will appear in Tasks tab on GEE)
  collection: table,
  description: 'HLS_' + vegIndex + '_phenology_2015_2025',
  fileFormat: 'CSV',
  selectors: ['year', 'SOS', 'POS', 'EOS', 'LOS', 'peakVI', 'amp', 'nObs']
});

Export.image.toDrive({ //trend GeoTiff for additional mapping and analysis in ArcGIS Pro
  image: getTrend('EOS'), //change to SOS (30 min runtimm), POS (45 min runtime), EOS (30 min runtime) or LOS (2 hr runtime)
  description: 'EOS_Trend_NDVI', //change to SOS_Trend_VI, POS_Trend_VI, EOS_Trend_VI, or LOS_Trend_VI
  scale: 30, //30m pixels 
  region: roi,
  maxPixels: 1e13,
  fileFormat: 'GeoTIFF', //exports in WGS84 (EPSG:4326), add crs:'EPSG:3338' for Alaska Albers (can also change in ArcGIS Pro once exported)
});

//SECTION 10
//trend over satellite imagery (helpful for comparisons with microtopographic features)
Map.setOptions('SATELLITE');
Map.centerObject(roi, 12);

var posVis = {min: -6, max: 6, palette: ['red', 'white', 'blue']}; 

Map.addLayer(getTrend('POS'), posVis, 'POS trend (faded)', true, 0.5); 

