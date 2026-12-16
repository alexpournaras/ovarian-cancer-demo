// Helpers shared by both pages.
const $ = s => document.querySelector(s);
const css = v => getComputedStyle(document.documentElement).getPropertyValue(v).trim();
const f3 = x => x.toFixed(3);

function tip(e, html) { const t = $('#tip'); if (!html) { t.hidden = true; return; } t.innerHTML = html; t.hidden = false;
  t.style.left = Math.min(e.clientX + 14, innerWidth - t.offsetWidth - 8) + 'px'; t.style.top = e.clientY + 16 + 'px'; }

// Draw an SVG, then turn its labels into HTML text: browser and extension dark themes recolour HTML text but not SVG text.
function draw(el, svg) {
  el.innerHTML = svg;
  const [, , W, H] = el.firstChild.getAttribute('viewBox').split(' ').map(Number);
  el.querySelectorAll('text').forEach(t => {
    const s = document.createElement('span'), a = t.getAttribute('text-anchor');
    s.className = 'lbl' + (t.classList.contains('s') ? ' soft' : '');
    s.textContent = t.textContent; s.setAttribute('aria-hidden', 'true');
    s.style.cssText = `left:${t.getAttribute('x') / W * 100}%;top:${t.getAttribute('y') / H * 100}%;font-weight:${t.getAttribute('font-weight') || 400};transform:translate(${a === 'end' ? -100 : a === 'middle' ? -50 : 0}%,-.82em)`;
    el.append(s); t.remove();
  });
}

function dots(el, rows, {lo, hi, ref, ticks, fmt}) {
  const N = el.clientWidth < 560, W = Math.max(320, el.clientWidth), L = N ? 8 : 300, R = 64, rh = N ? 54 : 36, H = rows.length * rh + 34;
  const X = v => L + (v - lo) / (hi - lo) * (W - L - R); let o = '';
  for (const t of ticks) o += `<path class="g" d="${N ? rows.map((_, i) => `M${X(t)} ${i * rh + 26}v22`).join('') : `M${X(t)} 0V${H - 28}`}" ${t === ref ? 'style="stroke:var(--soft)"' : ''}/><text class="s" x="${X(t)}" y="${H - 8}" text-anchor="middle">${fmt(t)}</text>`;
  rows.forEach((r, i) => { const y = i * rh + (N ? 36 : 20), c = r.muted ? '--soft' : '--teal';
    o += `<g data-i="${i}"><rect x="0" y="${i * rh}" width="${W}" height="${rh}" fill="transparent"/><text x="${N ? 0 : 0}" y="${N ? y - 17 : y + 5}" ${r.muted ? '' : 'font-weight="650"'}>${r.name}</text>
    <line x1="${X(Math.max(lo, r.ci[0]))}" x2="${X(Math.min(hi, r.ci[1]))}" y1="${y}" y2="${y}" stroke="var(${c})" stroke-width="2.5"/><circle cx="${X(r.v)}" cy="${y}" r="6" fill="var(${c})" stroke="var(--bg)" stroke-width="2"/>
    <text x="${W}" y="${y + 5}" text-anchor="end">${r.label}</text></g>`; });
  draw(el, `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${rows.map(r => `${r.name}: ${r.label}`).join('; ')}">${o}</svg>`);
  el.querySelectorAll('g').forEach(g => { const r = rows[g.dataset.i]; g.onpointermove = e => tip(e, `${r.name}<br>${r.label} (95% interval ${fmt(r.ci[0], 3)} to ${fmt(r.ci[1], 3)})<br>${r.n} patients`); g.onpointerleave = () => tip(); });
}
