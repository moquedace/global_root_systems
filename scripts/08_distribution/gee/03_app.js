// 03_app.js - Earth Engine App "Global root systems": interactive viewer of
// the three maps of the article
//
// What the app does:
// - shows maximum rooting depth, D95 and the root:shoot ratio as the
//   predicted median, the lower and upper bounds of the 90% prediction
//   interval (5% and 95% quantiles) and the relative width of that
//   interval, with the classes and colours of Figure 2 and Extended Data
//   Fig. 7 of the article;
// - shows the area of applicability of each model (mask, dissimilarity
//   index and local training data point density), with the colours of
//   Extended Data Fig. 3;
// - on a click, reads the three maps at that point (median, 90% interval and
//   whether the point is inside the area of applicability of each model);
// - compares two maps side by side with a swipe;
// - gives definitions, notes for users, links (Zenodo, code) and the
//   citation.
//
// How to publish (Code Editor, account that can create apps in a Cloud
// project registered for Earth Engine), after the assets are public:
// 1. paste this script, Run, and test it in the Code Editor;
// 2. Apps > New App: project, App name global-root-systems, Source code
//    "Current contents of editor", access "Anyone"; logo
//    global_root_systems_gee_logo_400x50.png (Publication and Viewers >
//    Logo); Publish;
// 3. URL: https://<project>.projects.earthengine.app/view/global-root-systems
//
// Choices:
// - reads the assets of 01_assets_setup.js and 02_assets_finalize.js
//   (EPSG:4326, 0.00225 degrees, 12 strips per map, NoData masked; bands
//   stored as integers b1 to b9, renamed and scaled here with the scale
//   factors of the collection properties); the app adds no data, and the
//   Zenodo files (EPSG:8857) stay the reference copy;
// - classes and colours copied from the map figures (fig04_05_map_scales.csv
//   and the palettes of scripts/07_figures_tables/02_maps_fig2_ed3_ed7.R),
//   so the app shows the same maps as the paper; the 5% and 95% quantiles
//   use the classes of the median (same units, directly comparable);
// - the uncertainty is shown as the relative width of the 90% interval,
//   (q95 - q05) / median, with the common classes of Extended Data Fig. 7,
//   instead of the standard deviation of the natural logarithm (sd_log, a
//   band of the deposit), which has no classes in the article;
// - the dissimilarity index in classes relative to the threshold of each
//   model (above 1 x threshold: outside the area of applicability);
// - light computing: map tiles and point queries only, no regional
//   statistics and no downloads (the files are on Zenodo);
// - the field sites are not shown: they are in the Zenodo record, with the
//   terms of use of each row.
// Discarded: a continuous colour stretch (would not match the figures).

// settings -------------------------------------------------------------------

var ROOT = 'projects/ee-cassiomoquedace/assets/root_systems/';
var BANDS = ['median', 'sd_log', 'q05', 'q25', 'q75', 'q95', 'aoa', 'di', 'lpd'];
// grid of the strips: point queries read the 250 m cell itself
var CRS = 'EPSG:4326';
var CRS_TRANSFORM = [0.00225, 0, -180, 0, -0.00225, 90];

var URL_MAPS = 'https://doi.org/10.5281/zenodo.24489411';
// authors in the citation format of the group: all authors, surname and
// initials, separated by semicolons (roots/docs/authors.json, include true)
var AUTHORS = 'Moquedace, C.M.; Baldi, C.G.O.; Gomes, L.C.; Siqueira, R.G.; Pelegrino, M.H.P.; Poppiel, R.R.; Minasny, B.; Schaefer, C.E.G.R.; Francelino, M.R.; Cerri, C.E.P.; Dematt\u00ea, J.A.M.; Fernandes-Filho, E.I.';
var URL_CODE = 'https://github.com/moquedace/global_root_systems';

var EN = '\u2013';     // en dash
var GE = '\u2265';     // greater than or equal to
var MINUS = '\u2212';  // minus sign

// relative width of the 90% interval (Extended Data Fig. 7): one ramp and
// the same classes for the three properties
var PAL_RELW = ['FFF5D9', 'FDDCA0', 'FBB46A', 'F2843F', 'D9542F', 'AE2E2C', '6E1527'];
var RELW_BREAKS = [1, 2, 3, 4, 6, 9];
// area of applicability (Extended Data Fig. 3)
var COL_OUT = 'C9661E';
var COL_IN = '2B679C';
var PAL_LPD = ['EFE3CC', 'CDD8DD', '9FB7C1', '718FA0', '45697F', '244757'];
var LPD_BREAKS = [1, 5, 15, 40, 100];
var LPD_LABELS = ['0', '1 ' + EN + ' 4', '5 ' + EN + ' 14', '15 ' + EN + ' 39', '40 ' + EN + ' 99', GE + ' 100'];
// dissimilarity index relative to the threshold of each model
var PAL_DI = ['2B679C', '5F8FBA', 'A9C9E2', 'DCE8F1', 'F3C99B', 'C9661E'];
var DI_REL = [0.25, 0.5, 0.75, 1, 1.5];

// the three maps, in the order of the article; scale factors of the bands
// (scale_factors of the collections), breaks of the median (Figure 2) in the
// units after the scale, DI threshold of each model
var PROPS = [
  {name: 'max_rooting_depth', label: 'Maximum rooting depth', unit: 'm', digits: 2,
   scales: [0.01, 0.001, 0.01, 0.01, 0.01, 0.01, 1, 0.001, 1],
   breaks: [0.6, 1.0, 1.2, 1.4, 1.8, 2.2], labelDigits: 1,
   colors: ['F9E3D4', 'E8C5AA', 'D7A781', 'C68957', 'B46B28', '8C4B00', '622C00'],
   diThreshold: 0.497780045156008,
   note: 'The typical plant of each site, not the deepest-rooted one.',
   def: 'the greatest depth at which roots of a plant were recorded; the value of a site is the ' +
        'median of the plants measured there.'},
  {name: 'd95', label: 'D95: depth above which 95% of roots occur', short: 'D95', unit: 'm', digits: 2,
   scales: [0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 1, 0.001, 1],
   breaks: [0.4, 1.0, 1.2, 1.3, 1.4, 1.5], labelDigits: 1,
   colors: ['DCE9FB', 'ADC3E0', '7F9DC5', '5379AA', '27558E', '0E3A6E', '00234E'],
   diThreshold: 0.529923036039807,
   note: 'From root profiles excavated to at least 1 m or documented as complete.',
   def: 'the depth above which 95% of the roots of the profile occur.'},
  {name: 'root_shoot_ratio', label: 'Root:shoot ratio', unit: 'dimensionless', digits: 2,
   scales: [0.001, 0.001, 0.001, 0.001, 0.001, 0.001, 1, 0.001, 1],
   breaks: [0.22, 0.23, 0.25, 0.28, 0.32, 0.48], labelDigits: 2,
   colors: ['D9EEE0', 'B3D6BF', '8CBE9F', '65A67F', '398F61', '166C43', '004827'],
   diThreshold: 0.508579264608273,
   note: 'Measured almost only in forests and tundra; an extrapolation in grasslands and deserts.',
   def: 'the biomass of roots, coarse and fine, divided by the live aboveground biomass of the ' +
        'same stand.'}
];

var BAND_ITEMS = [
  {label: 'Predicted median', value: 'median'},
  {label: 'Lower bound of the 90% interval (5% quantile)', value: 'q05'},
  {label: 'Upper bound of the 90% interval (95% quantile)', value: 'q95'},
  {label: 'Relative width of the 90% interval', value: 'relw90'},
  {label: 'Area of applicability', value: 'aoa'},
  {label: 'Dissimilarity index', value: 'di'},
  {label: 'Local training data point density', value: 'lpd'}
];
var BAND_TITLE = {
  median: 'predicted median',
  q05: 'lower bound of the 90% interval (5% quantile)',
  q95: 'upper bound of the 90% interval (95% quantile)',
  relw90: 'relative width of the 90% interval',
  aoa: 'area of applicability',
  di: 'dissimilarity index',
  lpd: 'local training data point density'
};
var NOTE_GREY = 'Grey land: no prediction (Antarctica, permanent ice, open water and cells without ' +
  'covariates).';

var PROP_ITEMS = PROPS.map(function(d) {
  return {label: d.label + (d.unit === 'dimensionless' ? '' : ' (' + d.unit + ')'), value: d.name};
});

// light basemap: land in light grey, so grey land reads as "no prediction"
var LIGHT = [
  {elementType: 'geometry', stylers: [{color: '#eceeef'}]},
  {elementType: 'labels.icon', stylers: [{visibility: 'off'}]},
  {elementType: 'labels.text.fill', stylers: [{color: '#6b7378'}]},
  {elementType: 'labels.text.stroke', stylers: [{color: '#ffffff'}]},
  {featureType: 'administrative', elementType: 'geometry.stroke', stylers: [{color: '#b5bfc3'}]},
  {featureType: 'poi', stylers: [{visibility: 'off'}]},
  {featureType: 'road', stylers: [{visibility: 'off'}]},
  {featureType: 'transit', stylers: [{visibility: 'off'}]},
  {featureType: 'water', elementType: 'geometry', stylers: [{color: '#fafbfc'}]}
];

var COL_TEXT = '#364047';
var COL_SOFT = '#586166';
var S_TEXT = {fontSize: '12px', color: COL_TEXT, margin: '2px 0'};
var S_NOTE = {fontSize: '11px', color: COL_SOFT, margin: '4px 0'};
var S_HEAD = {fontSize: '13px', fontWeight: 'bold', color: COL_TEXT, margin: '12px 0 4px 0'};
var S_LEG = {fontSize: '12px', fontWeight: 'bold', color: COL_TEXT, margin: '6px 0 4px 0'};

// data -----------------------------------------------------------------------

function propOf(name) {
  for (var i = 0; i < PROPS.length; i++) if (PROPS[i].name === name) return PROPS[i];
  return null;
}
function shortOf(d) { return d.short || d.label; }

// a map: the 12 strips as one image, bands renamed, stored integers x scale
var cache = {};
function roots(name) {
  if (!cache[name]) {
    cache[name] = ee.ImageCollection(ROOT + name).mosaic()
      .rename(BANDS)
      .multiply(propOf(name).scales);
  }
  return cache[name];
}

// class of each cell: 0 below the first break, n at or above the last
// (findInterval of the figures), masked where the map has no data
function classify(img, breaks) {
  var cls = ee.Image(0);
  for (var i = 0; i < breaks.length; i++) cls = cls.add(img.gte(breaks[i]));
  return cls.updateMask(img.mask());
}

// rendered image of a choice {prop, band}
function visImage(choice) {
  var d = propOf(choice.prop);
  var img = roots(d.name);
  if (choice.band === 'median' || choice.band === 'q05' || choice.band === 'q95') {
    return classify(img.select(choice.band), d.breaks)
      .visualize({min: 0, max: d.breaks.length, palette: d.colors});
  }
  if (choice.band === 'relw90') {
    var relw = img.select('q95').subtract(img.select('q05')).divide(img.select('median'));
    return classify(relw, RELW_BREAKS).visualize({min: 0, max: RELW_BREAKS.length, palette: PAL_RELW});
  }
  if (choice.band === 'aoa') {
    return img.select('aoa').visualize({min: 0, max: 1, palette: [COL_OUT, COL_IN]});
  }
  if (choice.band === 'di') {
    var cuts = DI_REL.map(function(r) { return r * d.diThreshold; });
    return classify(img.select('di'), cuts).visualize({min: 0, max: cuts.length, palette: PAL_DI});
  }
  return classify(img.select('lpd'), LPD_BREAKS).visualize({min: 0, max: LPD_BREAKS.length, palette: PAL_LPD});
}

function layerName(choice) {
  return shortOf(propOf(choice.prop)) + ', ' + BAND_TITLE[choice.band];
}

// the three maps at a point: median, 90% interval and the AOA mask
var pointStack = null;
function stack() {
  if (pointStack === null) {
    PROPS.forEach(function(d) {
      var b = roots(d.name).select(['median', 'q05', 'q95', 'aoa'],
        [d.name + '_median', d.name + '_q05', d.name + '_q95', d.name + '_aoa']);
      pointStack = pointStack === null ? b : pointStack.addBands(b);
    });
  }
  return pointStack;
}

// legends --------------------------------------------------------------------

function labelsFor(breaks, digits) {
  var f = function(b) { return b.toFixed(digits); };
  var out = ['< ' + f(breaks[0])];
  for (var i = 1; i < breaks.length; i++) out.push(f(breaks[i - 1]) + ' ' + EN + ' ' + f(breaks[i]));
  out.push(GE + ' ' + f(breaks[breaks.length - 1]));
  return out;
}

function classLegend(title, colors, labels, notes) {
  var p = ui.Panel({style: {margin: '0'}});
  p.add(ui.Label(title, S_LEG));
  for (var i = 0; i < colors.length; i++) {
    p.add(ui.Panel([
      ui.Label('', {backgroundColor: '#' + colors[i], padding: '7px 12px', margin: '1px 8px 1px 0'}),
      ui.Label(labels[i], {fontSize: '12px', color: COL_TEXT, margin: '3px 0'})
    ], ui.Panel.Layout.flow('horizontal')));
  }
  notes.forEach(function(n) { if (n) p.add(ui.Label(n, S_NOTE)); });
  return p;
}

function legendFor(choice) {
  var d = propOf(choice.prop);
  var title = shortOf(d) + ', ' + BAND_TITLE[choice.band];
  var b = choice.band;
  if (b === 'median' || b === 'q05' || b === 'q95') {
    var notes = [];
    if (b !== 'median') notes.push('Same classes as the predicted median, so the three maps compare directly.');
    notes.push(d.note, NOTE_GREY);
    return classLegend(title + (d.unit === 'dimensionless' ? '' : ' (' + d.unit + ')'), d.colors,
                       labelsFor(d.breaks, d.labelDigits), notes);
  }
  if (b === 'relw90') {
    return classLegend(title, PAL_RELW, labelsFor(RELW_BREAKS, 0),
      ['Relative width of the 90% interval: the difference between the 95% and 5% quantiles divided by ' +
       'the median.', NOTE_GREY]);
  }
  if (b === 'aoa') {
    return classLegend(title, [COL_IN, COL_OUT],
      ['Inside', 'Outside'],
      ['Inside: environment similar to that of the training sites, where the validation error applies. ' +
       'Outside: environment unlike that of the training sites.', NOTE_GREY]);
  }
  if (b === 'di') {
    var cuts = DI_REL.map(function(r) { return r * d.diThreshold; });
    var labs = labelsFor(cuts, 2);
    labs[labs.length - 2] = labs[labs.length - 2] + ' (above the threshold)';
    labs[labs.length - 1] = labs[labs.length - 1] + ' (above the threshold)';
    return classLegend(title, PAL_DI, labs,
      ['Distance to the nearest training site in the predictor space, relative to the mean distance ' +
       'between training sites; above the threshold (' + d.diThreshold.toFixed(2) + ' for this model), ' +
       'the cell is outside the area of applicability.', NOTE_GREY]);
  }
  return classLegend(title + ' (training sites)', PAL_LPD, LPD_LABELS,
    ['Number of training sites with an environment similar to that of the cell.', NOTE_GREY]);
}

// maps -----------------------------------------------------------------------

// three maps linked in position and zoom: one for the single view and two
// for the swipe, so no map is ever moved between panels
function makeMap() {
  var m = ui.Map();
  m.setOptions('Light', {Light: LIGHT}, ['Light', 'SATELLITE']);
  m.setControlVisibility({all: false, zoomControl: true, mapTypeControl: true, scaleControl: true});
  m.style().set('cursor', 'crosshair');
  return m;
}
var mapSingle = makeMap();
var mapLeft = makeMap();
var mapRight = makeMap();
ui.Map.Linker([mapSingle, mapLeft, mapRight]);
var swipe = ui.SplitPanel({firstPanel: mapLeft, secondPanel: mapRight, wipe: true,
                           style: {stretch: 'both'}});

var state = {
  left: {prop: 'max_rooting_depth', band: 'median'},
  right: {prop: 'max_rooting_depth', band: 'aoa'},
  opacity: 0.9
};

// the data layer is always layer 0 of a map; the clicked point, layer 1
function setLayer(map, choice) {
  var layer = ui.Map.Layer(visImage(choice), {}, layerName(choice), true, state.opacity);
  if (map.layers().length() > 0) map.layers().set(0, layer); else map.layers().add(layer);
}

// panel ----------------------------------------------------------------------

var panel = ui.Panel({style: {width: '370px', padding: '10px 14px'}});

panel.add(ui.Label('Global root systems',
  {fontSize: '22px', fontWeight: 'bold', color: COL_TEXT, margin: '4px 0 0 0'}));
panel.add(ui.Label('Maximum rooting depth, D95 and root:shoot ratio at 250 m',
  {fontSize: '13px', color: COL_SOFT, margin: '2px 0 8px 0'}));
panel.add(ui.Label('Maximum rooting depth, the depth above which 95% of roots occur (D95) and the ' +
  'root:shoot ratio, mapped worldwide at 250 m by quantile regression forests from field ' +
  'measurements at 1,843, 202 and 701 sites, each with the uncertainty of the prediction and the ' +
  'area where its model applies. Choose a map and click on it to read the three properties with ' +
  'their 90% prediction interval.', S_TEXT));

var linkStyle = {fontSize: '12px', margin: '4px 12px 0 0'};
panel.add(ui.Panel([
  ui.Label('Maps and field sites on Zenodo', linkStyle, URL_MAPS),
  ui.Label('Code on GitHub', linkStyle, URL_CODE)
], ui.Panel.Layout.flow('horizontal')));

// map choice
panel.add(ui.Label('Map', S_HEAD));
var legendLeft = ui.Panel({style: {margin: '0'}});
var bandLeft = ui.Select({items: BAND_ITEMS, value: state.left.band, style: {stretch: 'horizontal'},
  onChange: function(v) { state.left.band = v; refreshLeft(); }});
var propLeft = ui.Select({items: PROP_ITEMS, value: state.left.prop, style: {stretch: 'horizontal'},
  onChange: function(v) { state.left.prop = v; refreshLeft(); }});
panel.add(propLeft);
panel.add(bandLeft);
panel.add(legendLeft);

panel.add(ui.Label('Opacity', {fontSize: '12px', color: COL_SOFT, margin: '10px 0 0 0'}));
panel.add(ui.Slider({min: 0, max: 1, value: state.opacity, step: 0.05, style: {stretch: 'horizontal'},
  onChange: function(v) {
    state.opacity = v;
    [mapSingle, mapLeft, mapRight].forEach(function(m) {
      if (m.layers().length() > 0) m.layers().get(0).setOpacity(v);
    });
  }}));

// swipe
var legendRight = ui.Panel({style: {margin: '0'}});
var bandRight = ui.Select({items: BAND_ITEMS, value: state.right.band, style: {stretch: 'horizontal'},
  onChange: function(v) { state.right.band = v; refreshRight(); }});
var propRight = ui.Select({items: PROP_ITEMS, value: state.right.prop, style: {stretch: 'horizontal'},
  onChange: function(v) { state.right.prop = v; refreshRight(); }});
var comparePanel = ui.Panel([
  ui.Label('Right side of the swipe', {fontSize: '12px', color: COL_SOFT, margin: '6px 0 2px 0'}),
  propRight, bandRight, legendRight
], ui.Panel.Layout.flow('vertical'), {shown: false, margin: '0'});

panel.add(ui.Checkbox({label: 'Compare two maps (swipe)', value: false,
  style: {fontSize: '13px', margin: '12px 0 0 0'},
  onChange: function(on) {
    comparePanel.style().set('shown', on);
    ui.root.widgets().set(1, on ? swipe : mapSingle);
  }}));
panel.add(comparePanel);

// values at a point
panel.add(ui.Label('Values at a point', S_HEAD));
var inspectPanel = ui.Panel([ui.Label('Click on the map.', S_NOTE)], ui.Panel.Layout.flow('vertical'), {margin: '0'});
panel.add(inspectPanel);

// about
var about = ui.Panel([], ui.Panel.Layout.flow('vertical'), {shown: false, margin: '0'});
function para(t) { about.add(ui.Label(t, S_TEXT)); }
function head(t) { about.add(ui.Label(t, S_HEAD)); }

head('The maps');
para('Maximum rooting depth is the greatest depth at which roots of a plant were recorded, and the ' +
     'value of a site is the median of the plants measured there. D95 is the depth above which 95% ' +
     'of the roots of the profile occur. The root:shoot ratio is the biomass of roots, coarse and ' +
     'fine, divided by the live aboveground biomass of the same stand. The maps were predicted with ' +
     'quantile regression forests from field measurements at 1,843, 202 and 701 sites and 147 ' +
     'environmental covariates.');

head('Uncertainty and area of applicability');
para('Each map gives, in every cell, the median and the 5% and 95% quantiles of the predictive ' +
     'distribution, which bound the 90% prediction interval, and the standard deviation. The area ' +
     'of applicability marks where the environment resembles that of the training sites and the ' +
     'error estimated in validation applies. The area of applicability covers about nine-tenths of ' +
     'the land for rooting depth and D95, and about half for the ratio.');

head('This copy');
para('Earth Engine copy in geographic coordinates at 0.00225 degrees (about 250 m) by nearest ' +
     'neighbour; the Zenodo files in Equal Earth (EPSG:8857) are the reference copy.');

head('How to cite');
para('Article: ' + AUTHORS + ' The global geography of plant roots and its implications for water ' +
     'and carbon. Manuscript under review.');
para('Maps: ' + AUTHORS + ' (2026). Global maps of maximum rooting depth, D95 and root:shoot ratio ' +
     'at 250 m, with the field measurements (Version 1.0) [Data set]. Zenodo. ' + URL_MAPS);
para('Code: ' + URL_CODE);

head('Links');
about.add(ui.Panel([
  ui.Label('Maps and field sites', linkStyle, URL_MAPS),
  ui.Label('Code', linkStyle, URL_CODE)
], ui.Panel.Layout.flow('horizontal')));

panel.add(ui.Button({label: 'About these maps', style: {margin: '14px 0 0 0'},
  onClick: function() { about.style().set('shown', !about.style().get('shown')); }}));
panel.add(about);

// updates --------------------------------------------------------------------

function refreshLeft() {
  setLayer(mapSingle, state.left);
  setLayer(mapLeft, state.left);
  legendLeft.widgets().reset([legendFor(state.left)]);
}

function refreshRight() {
  setLayer(mapRight, state.right);
  legendRight.widgets().reset([legendFor(state.right)]);
}

// point query: the three maps at the clicked cell; an older answer arriving
// after a newer click is ignored
var clickId = 0;
function fmt(x, digits) {
  return (x === null || x === undefined) ? 'n/a' : Number(x).toFixed(digits);
}

function inspect(coords) {
  clickId += 1;
  var id = clickId;
  var pt = ee.Geometry.Point([coords.lon, coords.lat]);
  [mapSingle, mapLeft, mapRight].forEach(function(m) {
    var mark = ui.Map.Layer(pt, {color: '000000'}, 'Clicked point');
    if (m.layers().length() > 1) m.layers().set(1, mark); else m.layers().add(mark);
  });
  var where = 'Lat ' + coords.lat.toFixed(3) + ', lon ' + coords.lon.toFixed(3);
  inspectPanel.widgets().reset([ui.Label(where + ': reading the maps' + '\u2026', S_NOTE)]);
  stack().reduceRegion({
    reducer: ee.Reducer.first(), geometry: pt, crs: CRS, crsTransform: CRS_TRANSFORM
  }).evaluate(function(v, err) {
    if (id !== clickId) return;
    var rows = [ui.Label(where, {fontSize: '12px', fontWeight: 'bold', color: COL_TEXT, margin: '2px 0 4px 0'})];
    if (err) {
      rows.push(ui.Label('Could not read the maps: ' + err, S_NOTE));
    } else if (v === null || v[PROPS[0].name + '_median'] === null) {
      rows.push(ui.Label('No prediction here (Antarctica, permanent ice, open water or a cell ' +
                         'without covariates).', S_NOTE));
    } else {
      PROPS.forEach(function(d) {
        var med = v[d.name + '_median'];
        var unit = d.unit === 'dimensionless' ? '' : ' ' + d.unit;
        var txt;
        if (med === null || med === undefined) {
          txt = 'no prediction';
        } else {
          txt = fmt(med, d.digits) + unit + ' (90% interval ' + fmt(v[d.name + '_q05'], d.digits) + ' to ' +
            fmt(v[d.name + '_q95'], d.digits) + ')';
        }
        var aoa = v[d.name + '_aoa'];
        var inside = (aoa === null || aoa === undefined) ? '' :
          (aoa === 1 ? 'inside the area of applicability' : 'outside the area of applicability');
        rows.push(ui.Label(shortOf(d) + ': ' + txt, {fontSize: '12px', color: COL_TEXT, margin: '4px 0 0 0'}));
        if (inside) rows.push(ui.Label(inside, {fontSize: '11px', color: COL_SOFT, margin: '0 0 2px 10px'}));
      });
      rows.push(ui.Label('Predicted median (90% prediction interval).', S_NOTE));
    }
    inspectPanel.widgets().reset(rows);
  });
}

// start ----------------------------------------------------------------------

[mapSingle, mapLeft, mapRight].forEach(function(m) { m.onClick(inspect); });
refreshLeft();
refreshRight();
mapSingle.setCenter(10, 20, 2);

ui.root.clear();
ui.root.add(panel);
ui.root.add(mapSingle);
