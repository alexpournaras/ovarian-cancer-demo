const $ = s => document.querySelector(s);
const NAMES = {clinical: 'Clinical', mutation: 'Mutations', cna: 'Copy number', rna: 'RNA', protein: 'Protein'};
const FEAT = {age: 'Age', grade3: 'Grade 3 tumour', log_burden: 'Number of mutations', altered_fraction: 'Share of genome altered', aneuploidy: 'Chromosome-arm changes'};
let D, on, order, sel, pinned;

const css = v => getComputedStyle(document.documentElement).getPropertyValue(v).trim();
const f3 = x => x.toFixed(3), sgn = x => (x > 0 ? '+' : x < 0 ? '−' : '') + Math.abs(x).toFixed(2);
const fused = p => {
  let s = 0, n = 0;
  D.layers.forEach((k, i) => { if (on.has(k) && p.r[i] !== null) { s += p.r[i]; n++; } });
  return n ? s : null;
};
const hex = h => [1, 3, 5].map(i => parseInt(h.slice(i, i + 2), 16));
const mix = (a, b, t) => `rgb(${a.map((x, i) => Math.round(x + (b[i] - x) * t))})`;

function tip(e, html) { const t = $('#tip'); if (!html) { t.hidden = true; return; } t.innerHTML = html; t.hidden = false;
  t.style.left = Math.min(e.clientX + 14, innerWidth - t.offsetWidth - 8) + 'px'; t.style.top = e.clientY + 16 + 'px'; }

function strip() {
  const c = $('#cv'), W = Math.max(c.clientWidth, 569), H = 74 + 4 + 42 * 5 + 22, r = devicePixelRatio || 1;
  c.width = W * r; c.height = H * r; c.style.height = H + 'px';
  const g = c.getContext('2d'); g.scale(r, r);
  const w = W / order.length, lo = hex(css('--low')), hi = hex(css('--high')), mid = hex(css('--mid'));
  const col = v => mix(mid, v < 0 ? lo : hi, Math.min(1, Math.sqrt(Math.abs(v) / .6)));
  const max = Math.max(...order.map(p => Math.abs(p.f)), .01);
  order.forEach((p, i) => {
    const x = i * w, ww = w + .3, h = p.f / max * 34;
    g.fillStyle = css(p.f < 0 ? '--low' : '--high'); g.fillRect(x, 37 - Math.max(h, 0), ww, Math.abs(h));
    D.layers.forEach((k, j) => { if (p.r[j] === null) return;
      g.globalAlpha = on.has(k) ? 1 : .15; g.fillStyle = col(p.r[j]); g.fillRect(x, 78 + 42 * j, ww, 38); });
    g.globalAlpha = 1;
    g.fillStyle = css(p.t >= 60 ? '--alive' : p.e ? '--died' : '--mid'); g.fillRect(x, 78 + 210, ww, 22);
  });
  g.fillStyle = css('--soft'); g.fillRect(0, 37, W, .75);
  const i = order.indexOf(sel);
  if (i >= 0) { g.strokeStyle = css('--ink'); g.lineWidth = 2; g.strokeRect(Math.max(1, i * w - 2), 1, w + 4, H - 2); }
}

function patient() {
  const p = sel, i = order.indexOf(p), y = (p.t / 12).toFixed(1);
  const cn = Object.entries(p.cn).map(([g, v]) => `${g} ${v > 0 ? 'amplified' : 'deleted'}`);
  const M = 1.2;
  $('#patient').innerHTML = `<h2>Patient ${p.id}</h2>
    <p class="sub">Ranked ${i + 1} of ${order.length} by predicted risk. ${p.e ? `Died ${y} years after diagnosis.` : `Alive at last contact, ${y} years after diagnosis.`}</p>
    <div class="bars">${D.layers.map((k, j) => { const v = p.r[j], o = on.has(k) ? '' : ' class="off"';
      const w = v === null ? 0 : Math.min(50, Math.abs(v) / M * 50);
      return `<span${o}>${NAMES[k]}</span><span class="b">${v === null ? '' : `<i style="width:${w}%;${v < 0 ? 'right' : 'left'}:50%;background:var(${v < 0 ? '--low' : '--high'});opacity:${on.has(k) ? 1 : .25}"></i>`}</span><span class="v${v === null || !on.has(k) ? ' off' : ''}">${v === null ? 'no data' : on.has(k) ? sgn(v) : 'off'}</span>`; }).join('')}</div>
    <dl><dt>Age</dt><dd>${p.age ?? 'Not recorded'}</dd><dt>Tumour grade</dt><dd>${p.grade ?? 'Not recorded'}</dd>
    <dt>Mutated genes</dt><dd>${p.r[1] === null ? 'Not measured' : p.mut.join(', ') || 'None of the 7 tracked'}</dd>
    <dt>Copy number</dt><dd>${p.r[2] === null ? 'Not measured' : cn.join(', ') || 'No strong change in the 8 tracked genes'}</dd>
    <dt>Hospital</dt><dd>${p.site}</dd></dl>
    <p class="sub" style="margin-top:1rem">Bars are log-hazards. Positive values raise the predicted risk.</p>`;
  $('#pick').value = i;
  $('#pick').setAttribute('aria-valuetext', `Patient ${p.id}, rank ${i + 1} of ${order.length}`);
}

function kaplan(ps) {
  const s = [...ps].sort((a, b) => a.t - b.t), out = [[0, 1]]; let S = 1, n = s.length, i = 0;
  while (i < s.length) { let d = 0, m = 0; const t = s[i].t; while (i < s.length && s[i].t === t) { d += s[i].e; m++; i++; }
    if (d) { S *= 1 - d / n; out.push([t, S]); } n -= m; }
  return out;
}
const at = (c, t) => { let v = 1; for (const [x, y] of c) if (x <= t) v = y; return v; };
const median = c => { const m = c.find(q => q[1] <= .5); return m ? m[0] : null; };

function km() {
  const h = Math.floor(order.length / 2), G = [['Lower predicted risk', order.slice(0, h), '--low'], ['Higher predicted risk', order.slice(h), '--high']];
  const W = Math.max(300, Math.min(640, $('#km').clientWidth)), H = 350, L = 44, R = 12, T = 12, B = 92, X = t => L + t / 120 * (W - L - R), Y = s => T + (1 - s) * (H - T - B);
  let o = '';
  for (const s of [0, .25, .5, .75, 1]) o += `<line class="g" x1="${L}" x2="${W - R}" y1="${Y(s)}" y2="${Y(s)}"/><text class="s" x="${L - 8}" y="${Y(s) + 4}" text-anchor="end">${s * 100}%</text>`;
  for (let y = 0; y <= 10; y += 2) o += `<text class="s" x="${X(y * 12)}" y="${H - B + 20}" text-anchor="middle">${y}</text>`;
  o += `<text class="s" x="${W - R}" y="${H - B + 38}" text-anchor="end">Years since diagnosis</text><text class="s" x="${L}" y="${H - B + 46}">Still followed</text>`;
  const C = G.map(([n, ps, c], gi) => { const k = kaplan(ps); let d = 'M' + X(0) + ' ' + Y(1), last = 1;
    const end = Math.min(120, Math.max(...ps.map(p => p.t)));
    for (const [t, s] of k) { if (t > 120) break; d += `H${X(t).toFixed(1)}V${Y(s).toFixed(1)}`; last = s; }
    o += `<path d="${d}H${X(end)}" fill="none" stroke="var(${c})" stroke-width="2.5"/>`;
    for (let y = 0; y <= 10; y += 2) o += `<text class="s" x="${X(y * 12)}" y="${H - 22 + gi * 18}" text-anchor="middle">${ps.filter(p => p.t >= y * 12).length}</text>`;
    o += `<circle cx="${L - 28}" cy="${H - 27 + gi * 18}" r="5" fill="var(${c})"/>`;
    o += `<circle cx="${W - 180}" cy="${T + 12 + gi * 20}" r="5" fill="var(${c})"/><text x="${W - 168}" y="${T + 17 + gi * 20}">${n}</text>`;
    return k; });
  o += `<line id="cross" y1="${T}" y2="${H - B}" stroke="var(--soft)" visibility="hidden"/><rect id="hit" x="${L}" y="${T}" width="${W - L - R}" height="${H - T - B}" fill="transparent"/>`;
  $('#km').innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Survival curves for the lower and higher risk halves">${o}</svg>`;
  const hit = $('#hit'), cr = $('#cross');
  hit.onpointermove = e => { const b = hit.getBoundingClientRect(), t = (e.clientX - b.left) / b.width * 120;
    cr.setAttribute('x1', X(t)); cr.setAttribute('x2', X(t)); cr.setAttribute('visibility', 'visible');
    tip(e, `${(t / 12).toFixed(1)} years<br>Lower risk: ${Math.round(at(C[0], t) * 100)}% alive<br>Higher risk: ${Math.round(at(C[1], t) * 100)}% alive`); };
  hit.onpointerleave = () => { tip(); cr.setAttribute('visibility', 'hidden'); };
  const m = C.map(median), yr = x => x ? (x / 12).toFixed(1) + ' years' : 'not reached';
  $('#kmText').textContent = `Splitting at the median risk, half of the lower-risk group had died by ${yr(m[0])}, against ${yr(m[1])} in the higher-risk group.`;
}

function dots(el, rows, {lo, hi, ref, ticks, fmt}) {
  const N = el.clientWidth < 560, W = Math.max(320, el.clientWidth), L = N ? 8 : 300, R = 64, rh = N ? 54 : 36, H = rows.length * rh + 34;
  const X = v => L + (v - lo) / (hi - lo) * (W - L - R); let o = '';
  for (const t of ticks) o += `<line class="g" x1="${X(t)}" x2="${X(t)}" y1="0" y2="${H - 28}" ${t === ref ? 'style="stroke:var(--soft)"' : ''}/><text class="s" x="${X(t)}" y="${H - 8}" text-anchor="middle">${fmt(t)}</text>`;
  rows.forEach((r, i) => { const y = i * rh + (N ? 36 : 20), c = r.muted ? '--soft' : '--teal';
    o += `<g data-i="${i}"><rect x="0" y="${i * rh}" width="${W}" height="${rh}" fill="transparent"/><text x="${N ? 0 : 0}" y="${N ? y - 17 : y + 5}" ${r.muted ? '' : 'font-weight="650"'}>${r.name}</text>
    <line x1="${X(Math.max(lo, r.ci[0]))}" x2="${X(Math.min(hi, r.ci[1]))}" y1="${y}" y2="${y}" stroke="var(${c})" stroke-width="2.5"/><circle cx="${X(r.v)}" cy="${y}" r="6" fill="var(${c})" stroke="var(--bg)" stroke-width="2"/>
    <text x="${W}" y="${y + 5}" text-anchor="end">${r.label}</text></g>`; });
  el.innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${rows.map(r => `${r.name}: ${r.label}`).join('; ')}">${o}</svg>`;
  el.querySelectorAll('g').forEach(g => { const r = rows[g.dataset.i]; g.onpointermove = e => tip(e, `${r.name}<br>${r.label} (95% interval ${fmt(r.ci[0], 3)} to ${fmt(r.ci[1], 3)})<br>${r.n} patients`); g.onpointerleave = () => tip(); });
}

function scores() {
  const C = D.results.combos, key = D.layers.filter(k => on.has(k)).join('+'), now = C[key];
  const row = (name, s, muted) => ({name, v: s.c, ci: s.ci, n: s.n, label: f3(s.c), muted});
  dots($('#ci'), [row('Your selection', now.all), row('Your selection, unseen hospitals', now.site), row('Your selection, complete records only', now.complete),
    ...D.layers.map(k => row(`${NAMES[k]} alone`, C[k].all, true))], {lo: .46, hi: .74, ref: .5, ticks: [.5, .55, .6, .65, .7], fmt: (x, d = 2) => x.toFixed(d)});
  $('#ciNote').textContent = `Your selection scores the ${now.all.n} patients who have at least one of the chosen layers. Rows cover different groups of patients, so small differences between them mean little. Only ${D.results.cohort.complete} patients have all five layers.`;
}

function gain() {
  const g = D.results.gain_over_clinical, r = (name, s) => ({name, v: s.delta, ci: s.ci, n: s.n, label: '+' + f3(s.delta)});
  $('#gainText').textContent = `In the same ${g.cv.n} patients, adding the four molecular layers to clinical data raised the C-index from ${f3(g.cv.clinical)} to ${f3(g.cv.all)} when patients from every hospital were mixed together. With each hospital held out in turn, it went from ${f3(g.site.clinical)} to ${f3(g.site.all)}, and the interval includes no gain at all. Some of the first improvement may reflect differences between hospitals.`;
  dots($('#gain'), [r('Hospitals mixed', g.cv), r('Unseen hospitals', g.site)], {lo: -.03, hi: .08, ref: 0, ticks: [-.02, 0, .02, .04, .06], fmt: (x, d = 2) => (x < 0 ? '−' : x > 0 ? '+' : '') + Math.abs(x).toFixed(d)});
}

function learned() {
  $('#learned').innerHTML = Object.entries(D.learned).map(([k, v]) => `<div><h3>${NAMES[k]}</h3><table>${v.slice(0, 6).map(([f, h]) => {
    const p = (h - 1) * 100; return `<tr><td><i style="background:var(${p < 0 ? '--low' : '--high'})"></i>${FEAT[f] || f}</td><td>${p < 0 ? '−' : '+'}${Math.abs(p).toFixed(1)}%</td></tr>`; }).join('')}</table></div>`).join('');
}

function update() {
  D.patients.forEach(p => p.f = fused(p));
  order = D.patients.filter(p => p.f !== null).sort((a, b) => a.f - b.f);
  $('#pick').max = order.length - 1;
  if (!order.includes(sel)) sel = order[order.length - 1];
  document.querySelectorAll('#rows button').forEach(b => b.setAttribute('aria-pressed', on.has(b.dataset.k)));
  strip(); patient(); km(); scores();
}

fetch('data.json').then(r => { if (!r.ok) throw Error(r.status); return r.json(); }).then(d => {
  D = d; on = new Set(D.layers);
  $('#rows').innerHTML = `<div class="head">Predicted risk</div>` + D.layers.map(k => `<button data-k="${k}">${NAMES[k]}<span>${D.results.cohort.layers[k]}</span></button>`).join('') + `<div class="out">Outcome</div>`;
  $('#rows').onclick = e => { const b = e.target.closest('button'); if (!b) return; const k = b.dataset.k;
    if (on.has(k)) { if (on.size === 1) { tip(e, 'Keep at least one layer on'); setTimeout(tip, 1500); return; } on.delete(k); } else on.add(k); update(); };
  const c = $('#cv'), who = e => { const b = c.getBoundingClientRect(); return order[Math.max(0, Math.min(order.length - 1, Math.floor((e.clientX - b.left) / b.width * order.length)))]; };
  const show = p => { if (p !== sel) { sel = p; strip(); patient(); } };
  c.onpointermove = e => { const p = who(e); tip(e, `${p.id}<br>${p.e ? 'Died' : 'Last contact'} at ${(p.t / 12).toFixed(1)} years${pinned ? '' : '<br>Click to keep selected'}`); if (!pinned) show(p); };
  c.onpointerleave = () => tip();
  c.onclick = e => { pinned = true; show(who(e)); };
  $('#pick').oninput = e => { pinned = true; show(order[+e.target.value]); };
  // open on a high-risk patient with every layer measured
  D.patients.forEach(p => p.f = fused(p));
  sel = D.patients.filter(p => p.r.every(x => x !== null)).sort((a, b) => b.f - a.f)[0];
  update(); gain(); learned();
  let t; addEventListener('resize', () => { clearTimeout(t); t = setTimeout(() => { strip(); km(); scores(); gain(); }, 120); });
  matchMedia('(prefers-color-scheme: dark)').addEventListener('change', strip);
}).catch(e => { $('#rows').textContent = 'The data file did not load. Open this page through a web server, not as a local file.'; console.error(e); });
