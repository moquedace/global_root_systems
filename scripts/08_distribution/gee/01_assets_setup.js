// 01_assets_setup.js - folder and image collections of the three root maps
// in the Earth Engine assets
//
// The Earth Engine copy (scripts/08_distribution/01_distribution_copy.R)
// cuts each of the three maps into 12 strips of about 30 degrees of
// longitude in EPSG:4326 (0.00225 degrees; largest strip about 3.9 GB),
// because the Code Editor takes at most 10 GB per upload. Each map becomes
// one ImageCollection holding its 12 strips (s01 to s12), read back as one
// image with .mosaic().
//
// Steps:
// 1. run this script once in the Code Editor (an existing asset gives an
//    error and is kept). The root below is the folder of the published
//    assets; to reproduce the deposit, set it to a folder of your own Cloud
//    project;
// 2. upload each strip roots_<map>_4326_sNN.tif (Assets > NEW > GeoTIFF)
//    with the asset id <root>/<map>/sNN, keeping the no-data value of the
//    file (-32768), so those cells are masked;
// 3. run 02_assets_finalize.js.

var root = 'projects/ee-cassiomoquedace/assets/root_systems';
var maps = ['max_rooting_depth', 'd95', 'root_shoot_ratio'];

ee.data.createFolder(root, false, function(res, err) {
  print('folder', root, err ? err : 'ok');
  maps.forEach(function(m) {
    ee.data.createAsset({type: 'ImageCollection'}, root + '/' + m, false, {},
      function(res2, err2) { print('collection', m, err2 ? err2 : 'ok'); });
  });
});
