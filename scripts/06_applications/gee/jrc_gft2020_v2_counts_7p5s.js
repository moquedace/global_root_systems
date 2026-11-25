// JRC global map of forest types 2020 V2: forest and planted pixel counts on
// a 7.5 arc-second grid, for the origin (natural or planted) of the IPCC
// Tier 1 strata of the forest root carbon
//
// Table 4.4 of the IPCC 2019 Refinement splits natural and planted forest.
// The origin of each 250 m cell comes from the JRC global map of forest
// types 2020 V2 (Bourgoin et al., doi:10.2905/JRC.NP3B8MG; Earth Engine
// asset JRC/GFC2020_subtypes/V2, band Map: 1 naturally regenerating, 10
// primary, 20 planted or plantation; 10 m). Earth Engine aggregates the 10 m
// map and only the counts come out; the step to the 250 m Equal Earth grid
// (average of the counts) is in R (02_carbon_layers.R), because Earth
// Engine cannot write EPSG:8857.
//
// grid: the native pixels are EPSG:4326 at 1/12000 degree (0.3 arc-second),
// origin -180, 80. An output cell is 25 x 25 whole native pixels = 1/480
// degree (7.5 arc-seconds, 232 m north-south), the grid nearest to 250 m
// that holds whole native pixels: no resampling in Earth Engine.
//
// bands (uint16; 0 is a real zero):
//   forest_n   native pixels of forest (classes 1, 10 and 20) in the cell
//   planted_n  native pixels of planted or plantation forest (class 20)
// both 0-625 (the fraction of the cell is count / 625; the 625 pixels of a
// cell have the same area to 1e-5). Decoding: one band through
// reduceResolution with the code 0 no forest, 1 forest not planted, 626
// planted; 625 x the mean code of a cell = x = natural_n + 626 planted_n,
// decoded exactly because natural_n + planted_n <= 625. reduceResolution
// weighs each input pixel by the fraction of the output cell it covers
// (1/625), so the mean of a 0/1 image times 625 gives the count (the sum of
// a 1/masked image would give the fraction, rounded by the integer type).
//
// Only the 355 tiles of 10 x 10 degrees of the JRC map are computed (the
// tile grid of https://forobs.jrc.ec.europa.eu/GFT, read on 2026-11-17):
// the counts are clipped to them, so the ocean and the land with no tile
// cost nothing. Seven export tasks, one per band of 20 degrees (two rows of
// tiles), from 80 N (the top of the asset) to 60 S, each on the box from its
// westmost to its eastmost tile. Earth Engine wrote six of the seven bands
// on longitudes outside -180 to 180 (the shortest span over the tiles of the
// band, across the antimeridian) and one cell of 0 around each region; the
// cells are right, only moved by whole turns of 360 degrees, and R moves
// them back (jrc_gee_vrt() of scripts/functions/carbon.R).
//
// switches:
//   run_checks   console checks in 0.1 x 0.1 degree boxes (cheap): each
//                prints one line "label = json"
//   export_mode  'none' or 'full' (the seven tasks; they start only by hand
//                in the Tasks tab)
// Start the tasks only if every "3 counts" line shows native_px equal to
// cells_sum. The exports go to the Google Drive folder outFolder, as files
// jrc_gft2020_v2_counts_7p5s_<band>*.tif (<band> = n80_n60 ... s40_s60, the
// label that R reads in the file name); put them in
// data/roots_raw/jrc_gft2020_v2_gee/ (paths$roots_raw). The export is large
// (the land between 80 N and 60 S at 7.5 arc-seconds) and spends Earth Engine
// compute: a box of 0.5 x 0.5 degree cost ~35 EECU-seconds before the
// clip to the tiles and the one-band decoding, which roughly halved it.
//
// What to expect from the checks is at the end of the script.

// settings --------------------------------------------------------------------

var outFolder = 'your_drive_folder';   // Google Drive folder of the exports
var run_checks = true;
var export_mode = 'none';              // 'none' or 'full'

var gft = ee.Image('JRC/GFC2020_subtypes/V2').select('Map');
var proj_native = gft.projection();

// 25 native pixels of 1/12000 degree = 1/480 degree, origin on whole
// degrees: every output cell holds whole native pixels
var out_crs = 'EPSG:4326';
var out_transform = [1 / 480, 0, -180, 0, -1 / 480, 90];
var proj_out = ee.Projection(out_crs, out_transform);

var product = 'jrc_gft2020_v2_counts_7p5s';

// the 355 tiles of the JRC (tile grid of https://forobs.jrc.ec.europa.eu/GFT,
// read on 2026-11-17), named by the north-west corner
var tile_ids = ('N0_E0,N0_E10,N0_E100,N0_E110,N0_E120,N0_E130,N0_E140,N0_E150,N0_E160,' +
  'N0_E170,N0_E20,N0_E30,N0_E40,N0_E50,N0_E70,N0_E90,N0_W100,N0_W140,N0_W150,N0_W160,' +
  'N0_W170,N0_W180,N0_W20,N0_W40,N0_W50,N0_W60,N0_W70,N0_W80,N0_W90,N10_E0,N10_E10,' +
  'N10_E100,N10_E110,N10_E120,N10_E130,N10_E140,N10_E150,N10_E160,N10_E170,N10_E20,' +
  'N10_E30,N10_E40,N10_E50,N10_E70,N10_E80,N10_E90,N10_W10,N10_W100,N10_W160,N10_W170,' +
  'N10_W180,N10_W20,N10_W30,N10_W50,N10_W60,N10_W70,N10_W80,N10_W90,N20_E0,N20_E10,' +
  'N20_E100,N20_E110,N20_E120,N20_E130,N20_E140,N20_E160,N20_E170,N20_E20,N20_E30,' +
  'N20_E40,N20_E50,N20_E70,N20_E80,N20_E90,N20_W10,N20_W100,N20_W110,N20_W120,N20_W160,' +
  'N20_W170,N20_W20,N20_W30,N20_W60,N20_W70,N20_W80,N20_W90,N30_E0,N30_E10,N30_E100,' +
  'N30_E110,N30_E120,N30_E130,N30_E140,N30_E150,N30_E20,N30_E30,N30_E40,N30_E50,N30_E60,' +
  'N30_E70,N30_E80,N30_E90,N30_W10,N30_W100,N30_W110,N30_W120,N30_W160,N30_W170,N30_W180,' +
  'N30_W20,N30_W80,N30_W90,N40_E0,N40_E10,N40_E100,N40_E110,N40_E120,N40_E130,N40_E140,' +
  'N40_E20,N40_E30,N40_E40,N40_E50,N40_E60,N40_E70,N40_E80,N40_E90,N40_W10,N40_W100,' +
  'N40_W110,N40_W120,N40_W130,N40_W20,N40_W30,N40_W40,N40_W70,N40_W80,N40_W90,N50_E0,' +
  'N50_E10,N50_E100,N50_E110,N50_E120,N50_E130,N50_E140,N50_E150,N50_E20,N50_E30,N50_E40,' +
  'N50_E50,N50_E60,N50_E70,N50_E80,N50_E90,N50_W10,N50_W100,N50_W110,N50_W120,N50_W130,' +
  'N50_W60,N50_W70,N50_W80,N50_W90,N60_E0,N60_E10,N60_E100,N60_E110,N60_E120,N60_E130,' +
  'N60_E140,N60_E150,N60_E160,N60_E170,N60_E20,N60_E30,N60_E40,N60_E50,N60_E60,N60_E70,' +
  'N60_E80,N60_E90,N60_W10,N60_W100,N60_W110,N60_W120,N60_W130,N60_W140,N60_W150,' +
  'N60_W160,N60_W170,N60_W180,N60_W20,N60_W50,N60_W60,N60_W70,N60_W80,N60_W90,N70_E0,' +
  'N70_E10,N70_E100,N70_E110,N70_E120,N70_E130,N70_E140,N70_E150,N70_E160,N70_E170,' +
  'N70_E20,N70_E30,N70_E40,N70_E50,N70_E60,N70_E70,N70_E80,N70_E90,N70_W10,N70_W100,' +
  'N70_W110,N70_W120,N70_W130,N70_W140,N70_W150,N70_W160,N70_W170,N70_W180,N70_W20,' +
  'N70_W30,N70_W40,N70_W50,N70_W60,N70_W70,N70_W80,N70_W90,N80_E10,N80_E100,N80_E110,' +
  'N80_E120,N80_E130,N80_E140,N80_E150,N80_E160,N80_E170,N80_E20,N80_E30,N80_E40,' +
  'N80_E50,N80_E60,N80_E70,N80_E80,N80_E90,N80_W10,N80_W100,N80_W110,N80_W120,N80_W130,' +
  'N80_W140,N80_W150,N80_W160,N80_W170,N80_W180,N80_W20,N80_W30,N80_W40,N80_W50,' +
  'N80_W60,N80_W70,N80_W80,N80_W90,S10_E10,S10_E100,S10_E110,S10_E120,S10_E130,S10_E140,' +
  'S10_E150,S10_E160,S10_E170,S10_E20,S10_E30,S10_E40,S10_E50,S10_E60,S10_E90,S10_W10,' +
  'S10_W140,S10_W150,S10_W160,S10_W170,S10_W180,S10_W40,S10_W50,S10_W60,S10_W70,' +
  'S10_W80,S20_E10,S20_E110,S20_E120,S20_E130,S20_E140,S20_E150,S20_E160,S20_E170,' +
  'S20_E20,S20_E30,S20_E40,S20_E50,S20_W110,S20_W130,S20_W140,S20_W150,S20_W160,' +
  'S20_W180,S20_W30,S20_W50,S20_W60,S20_W70,S20_W80,S20_W90,S30_E10,S30_E110,S30_E120,' +
  'S30_E130,S30_E140,S30_E150,S30_E170,S30_E20,S30_E30,S30_E70,S30_W180,S30_W20,' +
  'S30_W60,S30_W70,S30_W80,S30_W90,S40_E140,S40_E160,S40_E170,S40_E30,S40_E50,S40_E60,' +
  'S40_E70,S40_W10,S40_W180,S40_W20,S40_W70,S40_W80,S50_E0,S50_E160,S50_E70,S50_W30,' +
  'S50_W40,S50_W50,S50_W60,S50_W70,S50_W80').split(',');

// one line per check: "label = json"
function show(label, obj) {
  obj.evaluate(function(value, error) {
    print(label + ' = ' + (error ? 'ERROR: ' + error : JSON.stringify(value)));
  });
}

function pad(x, width) {
  var s = String(x);
  while (s.length < width) {
    s = '0' + s;
  }
  return s;
}

// tiles and bands of tiles ----------------------------------------------------

// [west, south, east, north] of a tile from its id (north-west corner)
function tile_box(id) {
  var p = id.split('_');
  var north = (p[0].charAt(0) === 'N' ? 1 : -1) * Number(p[0].slice(1));
  var west = (p[1].charAt(0) === 'E' ? 1 : -1) * Number(p[1].slice(1));
  return [west, north - 10, west + 10, north];
}

// polygon coordinates of a box (one ring)
function box_polygon(b) {
  return [[[b[0], b[1]], [b[2], b[1]], [b[2], b[3]], [b[0], b[3]], [b[0], b[1]]]];
}

var tile_boxes = tile_ids.map(tile_box);
var tiles_all = ee.Geometry.MultiPolygon(tile_boxes.map(box_polygon), null, false);

// one export task per band of 20 degrees (two rows of tiles), north to
// south; the region is the box from the westmost to the eastmost tile of
// the band, and only its tiles are computed
function lat_label(lat) {
  return (lat >= 0 ? 'n' : 's') + pad(Math.abs(lat), 2);
}
var bands = [];
for (var lat_n = 80; lat_n > -60; lat_n -= 20) {
  var lat_s = lat_n - 20;
  var in_band = tile_boxes.filter(function(b) { return b[3] <= lat_n && b[1] >= lat_s; });
  if (in_band.length === 0) {
    continue;
  }
  var west = Math.min.apply(null, in_band.map(function(b) { return b[0]; }));
  var east = Math.max.apply(null, in_band.map(function(b) { return b[2]; }));
  bands.push({
    label: lat_label(lat_n) + '_' + lat_label(lat_s),
    lat_n: lat_n,
    lat_s: lat_s,
    n_tiles: in_band.length,
    west: west,
    east: east,
    region: ee.Geometry.Rectangle([west, lat_s, east, lat_n], null, false),
    tiles: ee.Geometry.MultiPolygon(in_band.map(box_polygon), null, false)
  });
}
var bands_wanted = ['n80_n60', 'n60_n40', 'n40_n20', 'n20_n00', 'n00_s20', 's20_s40', 's40_s60'];

// counts on the output grid ---------------------------------------------------

// one band for the two classes: 0 no forest, 1 forest not planted (classes
// 1 and 10), 626 planted (class 20). The non-forest is masked in Earth
// Engine, so unmask(0); with sameFootprint false the zeros also cover what
// lies outside the footprint of the asset, so no cell is cut by the
// footprint (the mean below would count only the covered part of such a
// cell)
var g0 = gft.unmask(0, false);
var code = g0.gt(0).add(g0.eq(20).multiply(625)).toFloat();

// 625 x the mean code of a cell = x = natural_n + 626 planted_n. The mean
// comes out in float32: at most ~0.02 from a whole number at the largest x
// (391250), checked as max_dev_x
var x_raw = code
  .reduceResolution({reducer: ee.Reducer.mean(), maxPixels: 1024})
  .reproject(proj_out)
  .multiply(625);
var x = x_raw.round();
var planted_n = x.divide(626).floor();
var forest_n = x.subtract(planted_n.multiply(626)).add(planted_n);
var counts = forest_n.rename('forest_n')
  .addBands(planted_n.rename('planted_n'))
  .toUint16();

// only inside the tiles (Earth Engine does not compute the rest)
var counts_tiles = counts.clip(tiles_all);

// native pixels of each class as 1/masked, only for the native totals of
// check 3
var forest_px = gft.gt(0).selfMask().rename('forest_n');
var planted_px = gft.eq(20).selfMask().rename('planted_n');

// boxes for the checks --------------------------------------------------------
// 0.1 x 0.1 degree on multiples of 0.05 degree: whole output cells (48 x 48)
// and whole native pixels (1200 x 1200); the ocean box is outside every tile

var boxes = {
  paragominas: [-47.4, -3.05, -47.3, -2.95],
  acailandia: [-47.55, -5.0, -47.45, -4.9],
  amazon: [-59.9, -5.1, -59.8, -5.0],
  braganca_coast: [-46.8, -1.0, -46.7, -0.9],
  kaingaroa_pine: [176.55, -38.6, 176.65, -38.5],
  georgia_pine: [-82.45, 31.25, -82.35, 31.35],
  black_forest: [8.15, 48.35, 8.25, 48.45],
  finland_boreal: [25.95, 62.95, 26.05, 63.05],
  sahara: [9.95, 22.95, 10.05, 23.05],
  pacific_ocean: [-120.05, -40.05, -119.95, -39.95]
};

// checks ----------------------------------------------------------------------

if (run_checks) {

  // 1 band and grid of the asset; number of tiles
  show('1a bands', gft.bandNames());
  show('1b native projection', proj_native);
  print('1c tiles = ' + tile_ids.length + ', export bands = ' + bands.length);

  Object.keys(boxes).forEach(function(nm) {
    var g = ee.Geometry.Rectangle(boxes[nm], null, false);

    // 3 native pixels of forest and planted against the sum of the decoded
    //   cells (equal); distance of x to whole numbers; final values;
    //   planted > forest (0); cells inside the tiles (2304, ocean 0)
    var native_n = forest_px.addBands(planted_px).reduceRegion({
      reducer: ee.Reducer.count(), geometry: g, crs: proj_native, maxPixels: 1e8
    });
    var cells_sum = counts.reduceRegion({
      reducer: ee.Reducer.sum().unweighted(), geometry: g, crs: proj_out, maxPixels: 1e8
    });
    var max_dev_x = x_raw.subtract(x).abs().reduceRegion({
      reducer: ee.Reducer.max(), geometry: g, crs: proj_out, maxPixels: 1e8
    }).values().get(0);
    var final_range = counts.reduceRegion({
      reducer: ee.Reducer.minMax(), geometry: g, crs: proj_out, maxPixels: 1e8
    });
    var bad = counts.select('planted_n').gt(counts.select('forest_n')).rename('n')
      .reduceRegion({
        reducer: ee.Reducer.sum().unweighted(), geometry: g, crs: proj_out, maxPixels: 1e8
      }).get('n');
    var n_cells = counts.select('forest_n').reduceRegion({
      reducer: ee.Reducer.count(), geometry: g, crs: proj_out, maxPixels: 1e8
    }).get('forest_n');
    var n_tiles = counts_tiles.select('forest_n').reduceRegion({
      reducer: ee.Reducer.count(), geometry: g, crs: proj_out, maxPixels: 1e8
    }).get('forest_n');
    show('3 counts ' + nm, ee.Dictionary({
      native_px: native_n,
      cells_sum: cells_sum,
      max_dev_x: max_dev_x,
      cells: n_cells,
      cells_in_tiles: n_tiles,
      final_range: final_range,
      planted_gt_forest: bad
    }));
  });

  // 4 bands of the export (client side, no computation)
  bands.forEach(function(r) {
    print('4 band ' + r.label + ' = ' + JSON.stringify({
      lat: [r.lat_n, r.lat_s], tiles: r.n_tiles, lon: [r.west, r.east],
      cols: (r.east - r.west) * 480, rows: (r.lat_n - r.lat_s) * 480
    }));
  });
}

// exports ---------------------------------------------------------------------

// shardSize 128 (default 256): each shard reads 3200 x 3200 native pixels
// instead of 6400 x 6400, so no shard runs out of memory

if (export_mode === 'full') {
  bands.forEach(function(r) {
    if (bands_wanted.indexOf(r.label) < 0) {
      return;
    }
    var name = product + '_' + r.label;
    Export.image.toDrive({
      image: counts.clip(r.tiles),
      description: name,
      folder: outFolder,
      fileNamePrefix: name,
      region: r.region,
      crs: out_crs,
      crsTransform: out_transform,
      maxPixels: 1e13,
      shardSize: 128,
      fileFormat: 'GeoTIFF',
      skipEmptyTiles: true
    });
  });
}

// what to expect --------------------------------------------------------------
// 1a ["Map"]; 1b EPSG:4326, transform [0.00008333333333333333, 0, -180, 0,
//    -0.00008333333333333333, 80]; 1c tiles = 355, export bands = 7
// 3  native_px equal to cells_sum in every box, as whole numbers (counts of
//    the 10 m tiles of the JRC download service, forest_n and planted_n):
//      paragominas     199266 and 27616
//      acailandia      198392 and 1662
//      amazon          1405681 and 0
//      braganca_coast  848197 and 0
//      kaingaroa_pine  1397773 and 1385695
//      georgia_pine    891473 and 439080
//      black_forest    1291250 and 1032477
//      finland_boreal  647261 and 600739
//      sahara and pacific_ocean 0 and 0
//    max_dev_x below 0.05; cells 2304; cells_in_tiles 2304 (pacific_ocean
//    0); final_range within 0-625; planted_gt_forest 0
// 4  7 bands, n80_n60 to s40_s60, 9600 rows each, 355 tiles in all
// tasks (export_mode 'full'): 7 in the Tasks tab, _n80_n60 ... _s40_s60
