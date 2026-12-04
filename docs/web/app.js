'use strict';

/* Braided parabolics — case explorer.
 *
 * Static page: no server. Data for known cases comes from data/cases.json; unknown
 * cases can be computed in the browser with Pyodide, which loads the same engine the
 * command line uses (docs/web/engine is a copy made by `bp.py webbuild`).
 */

var RANKS = {
  A: [1, 2, 3, 4, 5, 6, 7, 8],
  B: [2, 3, 4, 5, 6, 7, 8],
  C: [2, 3, 4, 5, 6, 7, 8],
  D: [4, 5, 6, 7, 8],
  E: [6, 7, 8],
  F: [4],
  G: [2]
};

var DATA = { cases: {} };
var LAST = null;
var PYODIDE = null;
var SVGNS = 'http://www.w3.org/2000/svg';
var DX = 78, DY = 78, R = 17, OX = 52, OY = 72;

var state = { family: 'A', rank: 4, deleted: [1, 4] };

function blackNodes(family, rank) {
  if (family === 'A') { return rank === 1 ? [1] : [1, rank]; }
  if (family === 'B') { return [2]; }
  if (family === 'C') { return [1]; }
  if (family === 'D') { return [2]; }
  if (family === 'E') { return rank === 6 ? [2] : (rank === 7 ? [1] : [8]); }
  if (family === 'F') { return [1]; }
  if (family === 'G') { return [2]; }
  return [];
}

function layout(family, rank) {
  var nodes = [], edges = [];
  function put(i, x, y) { nodes.push({ i: i, x: x, y: y }); }
  function link(a, b, n) { edges.push({ a: a, b: b, n: n || 1 }); }
  var i, k;
  if (family === 'A') {
    for (i = 1; i <= rank; i++) { put(i, i - 1, 0); }
    for (i = 1; i < rank; i++) { link(i, i + 1); }
  } else if (family === 'B' || family === 'C') {
    for (i = 1; i <= rank; i++) { put(i, i - 1, 0); }
    for (i = 1; i < rank; i++) { link(i, i + 1, i === rank - 1 ? 2 : 1); }
  } else if (family === 'D') {
    for (i = 1; i <= rank - 2; i++) { put(i, i - 1, 0); }
    put(rank - 1, rank - 2, -1);
    put(rank, rank - 2, 1);
    for (i = 1; i < rank - 2; i++) { link(i, i + 1); }
    link(rank - 2, rank - 1);
    link(rank - 2, rank);
  } else if (family === 'E') {
    var chain = rank === 6 ? [1, 3, 4, 5, 6] : (rank === 7 ? [1, 3, 4, 5, 6, 7] : [1, 3, 4, 5, 6, 7, 8]);
    for (k = 0; k < chain.length; k++) { put(chain[k], k, 0); }
    put(2, 2, -1);
    for (k = 0; k + 1 < chain.length; k++) { link(chain[k], chain[k + 1]); }
    link(4, 2);
  } else if (family === 'F') {
    for (i = 1; i <= 4; i++) { put(i, i - 1, 0); }
    link(1, 2); link(2, 3, 2); link(3, 4);
  } else if (family === 'G') {
    put(1, 0, 0); put(2, 1, 0); link(1, 2, 3);
  }
  return { nodes: nodes, edges: edges };
}

function caseKey() {
  var d = state.deleted.slice().sort(function (a, b) { return a - b; });
  return state.family + state.rank + '-' + d.join('');
}

function toggle(node) {
  var at = state.deleted.indexOf(node);
  if (at >= 0) { state.deleted.splice(at, 1); } else { state.deleted.push(node); }
  render();
}

function drawDiagram() {
  var svg = document.getElementById('dynkin');
  while (svg.firstChild) { svg.removeChild(svg.firstChild); }
  var L = layout(state.family, state.rank);
  var pos = {};
  L.nodes.forEach(function (n) { pos[n.i] = { x: OX + n.x * DX, y: OY + n.y * DY }; });

  L.edges.forEach(function (e) {
    var a = pos[e.a], b = pos[e.b];
    var dx = b.x - a.x, dy = b.y - a.y;
    var len = Math.sqrt(dx * dx + dy * dy) || 1;
    var ux = dx / len, uy = dy / len, px = -uy, py = ux;
    var offs = e.n === 1 ? [0] : (e.n === 2 ? [-4, 4] : [-6, 0, 6]);
    offs.forEach(function (o) {
      var line = document.createElementNS(SVGNS, 'line');
      line.setAttribute('x1', a.x + ux * R + px * o);
      line.setAttribute('y1', a.y + uy * R + py * o);
      line.setAttribute('x2', b.x - ux * R + px * o);
      line.setAttribute('y2', b.y - uy * R + py * o);
      line.setAttribute('stroke', '#333');
      line.setAttribute('stroke-width', '2');
      svg.appendChild(line);
    });
  });

  L.nodes.forEach(function (n) {
    var p = pos[n.i];
    var gone = state.deleted.indexOf(n.i) >= 0;
    var c = document.createElementNS(SVGNS, 'circle');
    c.setAttribute('cx', p.x); c.setAttribute('cy', p.y); c.setAttribute('r', R);
    c.setAttribute('fill', gone ? '#1a4d8f' : '#ffffff');
    c.setAttribute('stroke', '#1a4d8f');
    c.setAttribute('stroke-width', '2');
    c.setAttribute('tabindex', '0');
    c.setAttribute('role', 'button');
    c.setAttribute('aria-label', 'node ' + n.i);
    c.addEventListener('click', function () { toggle(n.i); });
    c.addEventListener('keydown', function (ev) {
      if (ev.key === 'Enter' || ev.key === ' ') { ev.preventDefault(); toggle(n.i); }
    });
    svg.appendChild(c);
    var t = document.createElementNS(SVGNS, 'text');
    t.setAttribute('x', p.x); t.setAttribute('y', p.y + 5);
    t.setAttribute('text-anchor', 'middle');
    t.setAttribute('font-size', '14');
    t.setAttribute('fill', gone ? '#ffffff' : '#1a4d8f');
    t.setAttribute('pointer-events', 'none');
    t.textContent = String(n.i);
    svg.appendChild(t);
  });
}

function spectrumText(spec) {
  var keys = Object.keys(spec).sort();
  return keys.map(function (k) {
    return spec[k] > 1 ? k + ' (' + spec[k] + ')' : k;
  }).join(', ');
}

function tableRows(entry) {
  var rows = [];
  rows.push(['dim B<sub>1</sub>', String(entry.dim_B1)]);
  rows.push(['deleted nodes', '{' + entry.deleted.join(', ') + '}']);
  rows.push(['weights', entry.weights.map(function (w) { return '(' + w.join(',') + ')'; }).join(', ')]);
  rows.push(['braiding spectrum', spectrumText(entry.spectrum)]);
  if (entry.quadratic_relations !== null && entry.quadratic_relations !== undefined) {
    rows.push(['quadratic relations', String(entry.quadratic_relations)]);
    rows.push(['dim B<sub>2</sub>', String(entry.dim_B2)]);
  } else {
    rows.push(['quadratic relations', 'not computed (dim B<sub>1</sub> too large)']);
  }
  if (entry.ker_agrees !== undefined) {
    rows.push(['ker m = ker(1+&Psi;)',
      entry.ker_agrees ? 'yes, in degree two' : 'no &mdash; see cases/computed-cases.md']);
  }
  if (entry.provenance) {
    rows.push(['provenance', entry.provenance]);
  }
  if (entry.summand_dims && entry.summand_dims.length) {
    rows.push(['tensor-square summands', '[' + entry.summand_dims.join(', ') + ']']);
  }
  if (entry.dual) {
    var d = entry.dual;
    if (d.perfect_pairing !== undefined) {
      rows.push(['graded dual B<sup>*</sup>',
        'dim B<sup>*</sup><sub>1</sub> = ' + d.dim_Bstar1 + ' = dim B<sub>1</sub>; ' +
        'the evaluation pairing is perfect (&#10216;f<sub>i</sub>, b<sub>j</sub>&#10217; = &delta;<sub>ij</sub>)' +
        (d.spectrum_Bstar ? '; spectrum of B<sup>*</sup> on B<sub>1</sub>&otimes;B<sub>1</sub> = ' +
          JSON.stringify(d.spectrum_Bstar) : '')]);
    }
    if (d.nichols) {
      var nich = Object.keys(d.nichols)
        .sort(function (a, b) { return parseInt(a, 10) - parseInt(b, 10); })
        .map(function (n) {
          var r = d.nichols[n];
          return 'n=' + n + ': ' + r[0] + (r[1] ? '/' + r[1] : '');
        }).join(', ');
      rows.push(['B<sup>*</sup> generated in degree one',
        '(B<sup>*</sup><sub>1</sub>)<sup>n</sup> &rarr; B<sup>*</sup><sub>n</sub> ranks ' + nich]);
    }
    if (d.axioms_B && d.axioms_Bstar) {
      var okStar = Object.keys(d.axioms_Bstar).every(function (k) { return d.axioms_Bstar[k]; });
      var okB = Object.keys(d.axioms_B).every(function (k) { return d.axioms_B[k]; });
      rows.push(['dual axioms', (okB && okStar ? 'all eight braided-Hopf axioms hold for B and for B<sup>*</sup>'
        : 'some axiom fails: see the recorded data')]);
    }
  }
  if (entry.degree_dims && Object.keys(entry.degree_dims).length) {
    var parts = Object.keys(entry.degree_dims).sort().map(function (d) {
      return 'B<sub>' + d + '</sub> = ' + entry.degree_dims[d];
    });
    rows.push(['higher degrees', parts.join(', ')]);
  }
  return rows;
}

function render() {
  drawDiagram();
  document.getElementById('key').textContent = caseKey();
  var entry = DATA.cases ? DATA.cases[caseKey()] : null;
  var box = document.getElementById('result');
  box.innerHTML = '';
  document.getElementById('download').disabled = true;
  LAST = null;

  if (entry) {
    var h = document.createElement('h2');
    h.textContent = 'Known case: ' + entry.case;
    box.appendChild(h);
    var tbl = document.createElement('table');
    tableRows(entry).forEach(function (r) {
      var tr = document.createElement('tr');
      var th = document.createElement('th'); th.innerHTML = r[0];
      var td = document.createElement('td'); td.className = 'num'; td.innerHTML = r[1];
      tr.appendChild(th); tr.appendChild(td); tbl.appendChild(tr);
    });
    box.appendChild(tbl);
  } else {
    var miss = document.createElement('div');
    miss.className = 'missing';
    miss.innerHTML = '<strong>' + caseKey() + ' has not been computed.</strong> ' +
      'Press “Compute this case in the browser”. It will run the same engine as the ' +
      'command line, in this tab.';
    box.appendChild(miss);
  }
}

function loadScript(src) {
  return new Promise(function (resolve, reject) {
    var s = document.createElement('script');
    s.src = src;
    s.onload = resolve;
    s.onerror = function () { reject(new Error('could not load ' + src)); };
    document.head.appendChild(s);
  });
}

async function ensurePyodide() {
  if (PYODIDE) { return PYODIDE; }
  var base = 'https://cdn.jsdelivr.net/pyodide/v0.29.5/full/';
  await loadScript(base + 'pyodide.js');
  var py = await loadPyodide({ indexURL: base });
  await py.loadPackage('sympy');
  var files = [
    'braided_parabolics/__init__.py',
    'braided_parabolics/exact.py',
    'braided_parabolics/borel.py',
    'braided_parabolics/model.py',
    'websupport.py'
  ];
  py.FS.mkdirTree('/engine/braided_parabolics');
  for (var i = 0; i < files.length; i++) {
    var resp = await fetch('engine/' + files[i]);
    if (!resp.ok) { throw new Error('missing engine file ' + files[i]); }
    py.FS.writeFile('/engine/' + files[i], await resp.text());
  }
  py.runPython("import sys; sys.path.insert(0, '/engine')");
  PYODIDE = py;
  return py;
}

async function compute() {
  var status = document.getElementById('status');
  var btn = document.getElementById('compute');
  btn.disabled = true;
  status.className = 'status';
  try {
    status.textContent = 'loading Python (about 10 MB, once per session)…';
    var py = await ensurePyodide();
    status.textContent = 'computing ' + caseKey() + '…';
    var code = 'import json\n' +
      'from websupport import compute\n' +
      'json.dumps(compute(' + JSON.stringify(state.family) + ', ' + state.rank + ', ' +
      JSON.stringify(state.deleted) + ', summands=False))';
    var text = py.runPython(code);
    LAST = JSON.parse(text.toString());
    var entry = LAST;
    var box = document.getElementById('result');
    box.innerHTML = '';
    var h = document.createElement('h2');
    h.textContent = 'Computed in the browser: ' + entry.case;
    box.appendChild(h);
    var tbl = document.createElement('table');
    tableRows(entry).forEach(function (r) {
      var tr = document.createElement('tr');
      var th = document.createElement('th'); th.innerHTML = r[0];
      var td = document.createElement('td'); td.className = 'num'; td.innerHTML = r[1];
      tr.appendChild(th); tr.appendChild(td); tbl.appendChild(tr);
    });
    box.appendChild(tbl);
    document.getElementById('download').disabled = false;
    status.textContent = 'done. Download the JSON and run “bp.py merge” to keep it.';
  } catch (err) {
    status.className = 'status err';
    status.textContent = 'could not compute here: ' + err.message +
      '. The page still works offline for the cases already in the table.';
  } finally {
    btn.disabled = false;
  }
}

function download() {
  if (!LAST) { return; }
  var blob = new Blob([JSON.stringify(LAST, null, 2)], { type: 'application/json' });
  var a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = LAST.case + '.json';
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  URL.revokeObjectURL(a.href);
}

function fillRanks() {
  var sel = document.getElementById('rank');
  sel.innerHTML = '';
  RANKS[state.family].forEach(function (r) {
    var o = document.createElement('option');
    o.value = String(r); o.textContent = String(r);
    if (r === state.rank) { o.selected = true; }
    sel.appendChild(o);
  });
}

function init() {
  var fam = document.getElementById('family');
  Object.keys(RANKS).forEach(function (f) {
    var o = document.createElement('option');
    o.value = f; o.textContent = f;
    if (f === state.family) { o.selected = true; }
    fam.appendChild(o);
  });
  fillRanks();

  fam.addEventListener('change', function () {
    state.family = fam.value;
    if (RANKS[state.family].indexOf(state.rank) < 0) {
      state.rank = RANKS[state.family][0];
    }
    fillRanks();
    state.deleted = blackNodes(state.family, state.rank);
    render();
  });

  document.getElementById('rank').addEventListener('change', function (ev) {
    state.rank = parseInt(ev.target.value, 10);
    state.deleted = blackNodes(state.family, state.rank);
    render();
  });

  document.getElementById('reset').addEventListener('click', function () {
    state.deleted = blackNodes(state.family, state.rank);
    render();
  });

  document.getElementById('compute').addEventListener('click', compute);
  document.getElementById('download').addEventListener('click', download);

  fetch('data/cases.json').then(function (r) {
    if (!r.ok) { throw new Error('data/cases.json not found'); }
    return r.json();
  }).then(function (d) {
    DATA = d;
    document.getElementById('engine').textContent = d.engine || 'unknown';
    render();
  }).catch(function (err) {
    document.getElementById('engine').textContent = 'unavailable';
    var box = document.getElementById('result');
    box.innerHTML = '<div class="missing">Could not load <code>data/cases.json</code> (' +
      err.message + '). If you opened this file directly from disk, serve the folder instead: ' +
      '<code>python3 -m http.server</code> in <code>docs/web</code>.</div>';
  });

  render();
}

document.addEventListener('DOMContentLoaded', init);
