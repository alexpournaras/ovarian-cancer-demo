let T, cur;
const CUT = m => m ? 29.9 : 11.4, pct = x => Math.round(x * 100);

function model(p) { const f = T.formula; return 1 / (1 + Math.exp(-(f.intercept + f.Age * p.age + f.Menopause * p.meno + f.CA125 * Math.log(p.ca) + f.HE4 * Math.log(p.he)))); }
function roma(p) { const c = Math.log(p.ca), h = Math.log(p.he), i = p.meno ? -8.09 + 1.04 * h + .732 * c : -12 + 2.38 * h + .0626 * c; return 100 / (1 + Math.exp(-i)); }

function swarm() {
  const el = $('#swarm'), W = Math.max(300, el.clientWidth), R = W < 560 ? 3 : 4, L = 8, X = s => L + s * (W - 2 * L), top = 34;
  // dots are grouped into score bins and fill each bin row by row
  const bins = W < 560 ? 10 : 25, bw = (W - 2 * L) / bins, across = Math.max(1, Math.floor((bw - 2) / (2 * R)));
  const groups = [0, 1].map(cls => {
    const count = Array(bins).fill(0);
    const placed = T.patients.map((p, i) => [p, i]).filter(([p]) => p[0] === cls).sort((a, b) => a[0][5] - b[0][5]).map(([p, i]) => {
      const b = Math.min(bins - 1, Math.floor(p[5] * bins)), k = count[b]++;
      return [L + b * bw + (bw - across * 2 * R) / 2 + R + (k % across) * 2 * R, R + Math.floor(k / across) * 2 * R, i]; });
    return {placed, band: Math.max(...placed.map(q => q[1])) + R + top}; });
  const H = groups[0].band + groups[1].band + 40; let o = '', labels = '', base = 0;
  const seg = x => `M${x} ${top - 4}V${groups[0].band}M${x} ${groups[0].band + top - 4}V${H - 28}`;  // skips the label strips
  for (const t of [0, .25, .5, .75, 1]) o += `<path class="g" d="${seg(X(t))}"/><text class="s" x="${X(t)}" y="${H - 8}" text-anchor="${t === 0 ? 'start' : t === 1 ? 'end' : 'middle'}">${t * 100}</text>`;
  groups.forEach((g, cls) => {
    labels += `<text x="${cls ? X(0) + 4 : X(1) - 4}" y="${base + 24}" text-anchor="${cls ? 'start' : 'end'}" font-weight="650">${cls ? 'Cancer' : 'Benign tumour'}, ${g.placed.length} patients</text>`;
    base += g.band;
    for (const [x, h, i] of g.placed) o += `<circle data-i="${i}" cx="${x.toFixed(1)}" cy="${(base - h).toFixed(1)}" r="${R}" fill="var(${cls ? '--high' : '--low'})" stroke="var(--bg)" stroke-width=".8"/>`;
  });
  $('#binw').textContent = 100 / bins;
  o += `<path id="now" stroke="var(--teal)" stroke-width="3" pointer-events="none"/>` + labels;
  draw(el, `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Model scores of patients with benign tumours and with cancer">${o}</svg>`);
  el.X = X; el.seg = seg;
  const svg = el.firstChild, of = e => T.patients[e.target.dataset?.i];
  svg.onpointermove = e => { const p = of(e); tip(e, p && `${p[0] ? 'Cancer' : 'Benign tumour'}<br>Age ${p[2]}, ${p[1] ? 'after' : 'before'} menopause<br>CA125 ${p[3]}, HE4 ${p[4]}<br>Score ${pct(p[5])}, ROMA ${p[6]}%`); };
  svg.onpointerleave = () => tip();
  svg.onclick = e => { const p = of(e); if (p) { set({age: p[2], meno: p[1], ca: p[3], he: p[4]}); } };
}

function set(p) { cur = p; $('#age').value = p.age; $('#meno').checked = !!p.meno; $('#ca').value = Math.log(p.ca); $('#he').value = Math.log(p.he); show(); }
function show() {
  const s = model(cur), r = roma(cur), num = x => x < 100 ? x.toFixed(1) : Math.round(x).toLocaleString('en');
  $('#oAge').textContent = cur.age; $('#oCa').textContent = num(cur.ca) + ' U/ml'; $('#oHe').textContent = num(cur.he) + ' pmol/L';
  $('#heRef').textContent = `Common limit ${cur.meno ? 'after' : 'before'} menopause: ${cur.meno ? 140 : 70} pmol/L`;
  $('#vM').textContent = `${pct(s)} of 100`;
  const ben = T.patients.filter(p => !p[0]), hi = ben.filter(p => p[5] < s).length;
  $('#vMt').textContent = `Higher than ${pct(hi / ben.length)}% of the benign group`;
  $('#vR').textContent = r.toFixed(1) + '%';
  $('#vRt').textContent = `${r >= CUT(cur.meno) ? 'Above' : 'Below'} the ${CUT(cur.meno)}% high-risk cut-off`;
  const w = $('#swarm'); $('#now').setAttribute('d', w.seg(w.X(s)));
}

function charts() {
  const M = T.models, N = {all_trees: 'All 47 tests', roma: 'ROMA', small: 'Four inputs', ca125: 'CA125 alone'};
  const row = (name, a, muted) => ({name, v: a.auc, ci: a.ci, n: a.pos + a.neg, label: f3(a.auc), muted});
  const ax = {lo: .74, hi: 1.005, ref: 0, ticks: [.75, .8, .85, .9, .95, 1], fmt: (x, d = 2) => x.toFixed(d)};
  dots($('#auc'), ['all_trees', 'roma', 'small', 'ca125'].map(k => row(N[k], M[k].cv, k !== 'all_trees')), ax);
  dots($('#batch'), [row('Four inputs', T.batch.small, true), row('Blood count', T.batch.count), row('Blood chemistry', T.batch.chemistry)],
    {...ax, lo: .36, hi: 1, ref: .5, ticks: [.4, .5, .6, .7, .8, .9, 1]});
  dots($('#cross'), [['g1_to_g2', 'group 1 to 2'], ['g2_to_g1', 'group 2 to 1']].flatMap(([d, t]) => ['all_trees', 'roma', 'small'].map(k =>
    row(`${N[k]}, ${k === 'roma' ? `group ${d.slice(-1)}` : t}`, M[k][d], k !== 'all_trees'))), ax);
}

fetch('triage.json').then(r => { if (!r.ok) throw Error(r.status); return r.json(); }).then(d => {
  T = d;
  const a = d.models.all_trees, s = d.models.small, ro = d.models.roma, g = d.small_vs_roma, sg = x => (x < 0 ? '\u2212' : '+') + Math.abs(x).toFixed(3);
  $('#lede').textContent = `A model with four inputs separates the two well, about as well as ROMA, an index already used in some clinics. These are ${d.n} patients whose diagnosis is known. Change the values and see where a patient would land.`;
  $('#batchText').textContent = `The dataset comes in two parts, here called group 1 and group 2. Take only the patients with benign tumours and ask a model which group each one is in. A fair test should fail, since the diagnosis is the same. Blood chemistry gets it right with an AUC of ${f3(d.batch.chemistry.auc)}. The neutrophil value is missing for ${d.neu_missing.n} patients, and ${d.neu_missing.benign} of them are benign, so for the all-tests model an empty neutrophil cell almost means "benign".`;
  $('#crossText').textContent = `Training on one group and testing on the other removes that shortcut. The all-tests model then scores ${f3(a.g1_to_g2.auc)} and ${f3(a.g2_to_g1.auc)}, against ${f3(s.g1_to_g2.auc)} and ${f3(s.g2_to_g1.auc)} for four inputs. The four-input model is no better than ROMA either: the difference in cross-validation is ${sg(g.delta)} (95% interval ${sg(g.ci[0])} to ${sg(g.ci[1])}).`;
  swarm(); charts();
  set({age: 52, meno: 1, ca: 120, he: 95});
  $('#form').oninput = () => { cur = {age: +$('#age').value, meno: +$('#meno').checked, ca: Math.exp($('#ca').value), he: Math.exp($('#he').value)}; show(); };
  let t; addEventListener('resize', () => { clearTimeout(t); t = setTimeout(() => { swarm(); charts(); show(); }, 120); });
}).catch(e => { $('#lede').textContent = 'The data file did not load. Open this page through a web server, not as a local file.'; console.error(e); });
