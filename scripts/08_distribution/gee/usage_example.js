// usage_example.js - reading the root maps in Earth Engine
//
// Three public ImageCollections, one per map (max_rooting_depth, d95,
// root_shoot_ratio), each with 12 strips of about 30 degrees of longitude
// (EPSG:4326, 0.00225 degrees, about 250 m at the equator). A map is read
// with .mosaic(); the bands arrive as b1 to b9 with the stored 16-bit
// integers, so rename them and multiply each by its scale factor, given by
// the property scale_factors of the collection (comma-separated text, in
// band order). Reference copy (EPSG:8857) and documentation:
// https://doi.org/10.5281/zenodo.24489411
//
// Bands: median, sd_log (standard deviation on the natural-log scale), q05,
// q25, q75, q95, aoa (area of applicability: 1 inside, 0 outside), di
// (dissimilarity index), lpd (local training data point density).
// Units after the scale: max_rooting_depth and d95 in m; root_shoot_ratio
// dimensionless; sd_log and di dimensionless; lpd a count of training sites.

var root = 'projects/ee-cassiomoquedace/assets/root_systems/';
var bands = ['median', 'sd_log', 'q05', 'q25', 'q75', 'q95', 'aoa', 'di', 'lpd'];

// a map with its bands named and in its units: the scale factors parsed
// from the property scale_factors of the collection
function roots(name) {
  var col = ee.ImageCollection(root + name);
  var scale = ee.Image.constant(ee.String(col.get('scale_factors')).split(',')
    .map(function(x) { return ee.Number.parse(x); }));
  return col.mosaic().rename(bands).multiply(scale.rename(bands));
}

// maximum rooting depth: median, and the median within the area of
// applicability
var depth = roots('max_rooting_depth');
var inside = depth.select('median').updateMask(depth.select('aoa').eq(1));
// width of the 90% prediction interval relative to the median
var relw90 = depth.select('q95').subtract(depth.select('q05')).divide(depth.select('median')).rename('relw90');

Map.setCenter(-55, -10, 4);
Map.addLayer(depth.select('median'), {min: 0, max: 10, palette: ['f7f4ea', 'd9b77e', 'b0651b', '5e3209']},
  'Maximum rooting depth, median (m)');
Map.addLayer(inside, {min: 0, max: 10, palette: ['f7f4ea', 'd9b77e', 'b0651b', '5e3209']},
  'Maximum rooting depth, median within the AOA (m)', false);

// The mosaic of a collection has no native projection (Earth Engine falls
// back to 1 degree): in reduceRegion, sample or Export, pass the grid of the
// strips to work on the 250 m cells.
var crs = 'EPSG:4326';
var crsTransform = [0.00225, 0, -180, 0, -0.00225, 90];

var region = ee.Geometry.Rectangle([-60, -15, -45, -5]);
var means = depth.select('median').addBands(relw90).reduceRegion({
  reducer: ee.Reducer.mean(),
  geometry: region,
  crs: crs,
  crsTransform: crsTransform,
  maxPixels: 1e10
});
print('Maximum rooting depth (m) and relative width of the 90% interval, means over the region', means);

// Export.image.toDrive({
//   image: depth.select('median'),
//   description: 'max_rooting_depth_median',
//   region: region,
//   crs: crs,
//   crsTransform: crsTransform,
//   maxPixels: 1e10
// });
