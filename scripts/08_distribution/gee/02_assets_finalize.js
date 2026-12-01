// 02_assets_finalize.js - properties of the three image collections
//
// Run once in the Code Editor after the 36 strips are uploaded
// (01_assets_setup.js). It:
//   1. checks that each collection holds the 12 strips s01-s12; if any is
//      missing or unexpected, it stops and changes nothing;
//   2. writes the properties of each collection: title, definition, unit,
//      band order, scale factors (a comma-separated text, scale_factors,
//      and one number per band, scale_b1 to scale_b9), nodata, DOI of the
//      Zenodo record, license, crs, reference copy, citation, description
//      and a usage line;
//   3. reads the properties back and parses scale_factors as a user does
//      (text -> split(',') -> ee.Number.parse -> ee.Image.constant),
//      comparing the numbers with the scales and counting the bands of the
//      constant image.
// scale_factors is a text, not a list: Earth Engine refuses list properties
// ("List properties are not supported"). Rerunning is harmless: the same
// properties are set again.
//
// Earth Engine keeps the stored integers and names the bands b1 to b9,
// ignoring the band names and the scales of the GeoTIFF; the properties make
// each collection self-describing (value = stored integer x scale factor of
// the band). The bands are not renamed nor scaled inside the assets (an
// image cannot be renamed after ingestion; floats would double the size;
// the stored integers are the deposited values).
//
// Public access is set by hand, in the Assets panel: each collection >
// SHARE > "Anyone can read" (the strips follow their collection). The
// ee.data ACL calls fail in the Code Editor.

var root = 'projects/ee-cassiomoquedace/assets/root_systems';
var DOI = '10.5281/zenodo.24489411';
var DATASET = 'Global maps of maximum rooting depth, D95 and root:shoot ratio at 250 m, with the field measurements';
var CITATION = 'Moquedace, C.M.; Baldi, C.G.O.; Gomes, L.C.; Siqueira, R.G.; Minasny, B.; Schaefer, C.E.G.R.; Francelino, M.R.; Cerri, C.E.P.; Poppiel, R.R.; Pelegrino, M.H.P.; Dematt\u00ea, J.A.M.; Fernandes-Filho, E.I.';
var BAND_ORDER = ['median', 'sd_log', 'q05', 'q25', 'q75', 'q95', 'aoa', 'di', 'lpd'];

var spec = [
  {name: 'max_rooting_depth', unit: 'm',
   scales: [0.01, 0.001, 0.01, 0.01, 0.01, 0.01, 1, 0.001, 1],
   title: 'Maximum rooting depth',
   def: 'greatest depth at which roots of a plant were recorded; the value of a site is the median ' +
        'of the plants measured there'},
  {name: 'd95', unit: 'm',
   scales: [0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 1, 0.001, 1],
   title: 'D95: depth above which 95% of roots occur',
   def: 'depth above which 95% of the roots of the profile occur, from the logistic dose-response ' +
        'curve fitted to the cumulative root fraction along the profile'},
  {name: 'root_shoot_ratio', unit: 'dimensionless',
   scales: [0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 1, 0.001, 1],
   title: 'Root:shoot ratio',
   def: 'biomass of roots, coarse and fine, divided by the live aboveground biomass of the same stand'}
];

var strips = [];
for (var n = 1; n <= 12; n++) strips.push('s' + (n < 10 ? '0' : '') + n);

function usage_line(s) {
  return "ee.ImageCollection('" + root + '/' + s.name + "').mosaic()" +
    ".rename(['" + BAND_ORDER.join("','") + "']).multiply([" + s.scales.join(', ') + '])';
}

function props(s) {
  var p = {
    title: s.title,
    definition: s.def,
    unit: s.unit,
    description: s.title + ' (' + s.def + '). Global prediction at 250 m by quantile regression ' +
      'forest, with the median and 5, 25, 75 and 95% quantiles of the predictive distribution, its ' +
      'standard deviation on the natural-log scale (sd_log) and the area of applicability of the ' +
      'model (mask, dissimilarity index and local training data point density). Value = stored ' +
      'integer x scale factor of the band (property scale_factors), in ' + s.unit + '; NoData ' +
      '-32768. Reprojected to EPSG:4326 at 0.00225 degrees by nearest neighbour from the reference ' +
      'copy in Equal Earth (EPSG:8857) at https://doi.org/' + DOI + '.',
    dataset: DATASET,
    band_order: BAND_ORDER.join(', '),
    scale_factors: s.scales.join(','),
    nodata: -32768,
    doi: DOI,
    doi_url: 'https://doi.org/' + DOI,
    license: 'CC-BY-4.0',
    crs: 'EPSG:4326, 0.00225 degrees',
    crs_transform: '0.00225, 0, -180, 0, -0.00225, 90',
    reference_copy: 'Zenodo, EPSG:8857, https://doi.org/' + DOI,
    citation: CITATION + ' (2026). ' + DATASET + ' (Version 1.0) [Data set]. Zenodo. https://doi.org/' + DOI,
    usage: usage_line(s)
  };
  for (var k = 0; k < BAND_ORDER.length; k++) p['scale_b' + (k + 1)] = s.scales[k];
  return p;
}

// 1. check of the strips ----------------------------------------------------

var n_back = 0;
var problems = [];
spec.forEach(function(s) {
  ee.data.listAssets(root + '/' + s.name, {}, function(res, err) {
    if (err) {
      problems.push(s.name + ': ' + err);
    } else {
      var have = (res.assets || []).map(function(a) { return (a.id || a.name).split('/').pop(); });
      var missing = strips.filter(function(x) { return have.indexOf(x) < 0; });
      var extra = have.filter(function(x) { return strips.indexOf(x) < 0; });
      if (missing.length || extra.length) {
        problems.push(s.name + ': missing ' + (missing.join(' ') || 'none') +
          ', unexpected ' + (extra.join(' ') || 'none'));
      }
    }
    n_back++;
    if (n_back === spec.length) {
      if (problems.length) {
        print('STOPPED, nothing changed. Problems:', problems);
      } else {
        print('1. check ok: 3 collections with s01-s12');
        finalize();
      }
    }
  });
});

// 2. properties and 3. read back -------------------------------------------

function finalize() {
  spec.forEach(function(s) {
    ee.data.setAssetProperties(root + '/' + s.name, props(s), function(res, err) {
      print('2. ' + s.name + ': properties ' + (err ? 'ERROR ' + err : 'ok'));
      if (err) return;
      var col = ee.ImageCollection(root + '/' + s.name);
      // the route of the README of the Zenodo record, server side
      var parsed = ee.String(col.get('scale_factors')).split(',')
        .map(function(x) { return ee.Number.parse(x); });
      ee.Dictionary({
        sf: col.get('scale_factors'),
        parsed: parsed,
        n_bands: ee.Image.constant(parsed).bandNames().length(),
        usage: col.get('usage')
      }).evaluate(function(d, err2) {
        if (err2) { print('3. ' + s.name + ': read back ERROR', err2); return; }
        var same = d.parsed.length === s.scales.length && d.parsed.every(function(v, i) {
          return Math.abs(v - s.scales[i]) < 1e-12;
        });
        print('3. ' + s.name + ': scale_factors "' + d.sf + '" | parsed ' +
          (same ? 'equal to the scales' : 'DIFFERENT ' + JSON.stringify(d.parsed)) +
          ' | constant image ' + d.n_bands + ' bands | ' +
          (same && d.n_bands === 9 ? 'ok' : 'PROBLEM'), d.usage);
      });
    });
  });
  print('Public access: by hand, Assets > each collection > SHARE > Anyone can read');
}
