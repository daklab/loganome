{
// Loganome portal: static, reads data/summary.json and data/sp_<prod>.json (one record per line).
const PAL = ['#2f5fd0', '#e0115f', '#14a38b', '#f29d0c', '#7a4fd6', '#d9480f', '#0b8bd9', '#9c27b0', '#5c940d', '#c2255c', '#1098ad', '#a87b05'];
const OTHER = '#b8bed3';
const esc = s => String(s ?? '').replace(/[&<>"']/g, c => ({'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;'}[c]));
const fmt = n => Number(n).toLocaleString('en-US');
const pct = (a, b) => b ? Math.round(100 * a / b) + '%' : '–';
const slug = p => p.replace(/_/g, '-');
const view = document.getElementById('view');
// Data: relative files in local or artifact builds; the Hugging Face dataset on the public site.
const HF = 'https://huggingface.co/datasets/Knowles-Lab/loganome/resolve/main/';
const PUBLIC = /(^|\.)daklab\.org$|github\.io$/.test(location.hostname);
const DATA = PUBLIC ? HF + 'portal/' : 'data/';
const GB = HF + 'browser/';
const IGV_JS = 'https://cdn.jsdelivr.net/npm/igv@3.8.10/dist/igv.min.js';
let S = null;
const cache = {};

async function getJSON(url, onProgress) {
  const r = await fetch(url);
  if (!r.ok) throw new Error(url + ' ' + r.status);
  const rd = r.body.getReader(); const parts = []; let n = 0;
  for (;;) { const {done, value} = await rd.read(); if (done) break; parts.push(value); n += value.length; onProgress && onProgress(n); }
  const buf = new Uint8Array(n); let o = 0; for (const p of parts) { buf.set(p, o); o += p.length; }
  return JSON.parse(new TextDecoder().decode(buf));
}

function header(title, lede, figs) {
  document.getElementById('title').textContent = title;
  // lede is plain text; the word Logan links to the Logan project
  document.getElementById('lede').innerHTML = esc(lede).replace(/\bLogan\b/, '<a href="https://github.com/IndexThePlanet/Logan">Logan</a>');
  document.getElementById('figs').innerHTML = figs.map(([v, l]) => `<div class="fig1"><b>${esc(v)}</b><span>${esc(l)}</span></div>`).join('');
}

function overview() {
  const sp = S.species;
  const runs = sp.reduce((a, s) => a + s.runs, 0), pass = sp.reduce((a, s) => a + (s.qc_pass || 0), 0);
  const agg = sp.filter(s => s.aggregated);
  header('Loganome: public RNA-seq across vertebrates',
    `Bulk RNA-seq runs of ${sp.length} vertebrate species, aligned from Logan unitigs.`,
    [[fmt(runs), 'runs'], [sp.length, 'species'], [fmt(S.bioprojects), 'BioProjects'], [agg.length ? pct(pass, agg.reduce((a, s) => a + s.runs, 0)) : '–', 'pass QC (summarised species)']]);
  const max = Math.max(...sp.map(s => s.runs));
  const bars = sp.map(s => {
    const p = s.aggregated ? s.qc_pass : 0, f = s.aggregated ? s.runs - s.qc_pass : 0, u = s.aggregated ? 0 : s.runs;
    const w = v => (100 * v / max).toFixed(2) + '%';
    return `<div class="lab"><a href="#sp-${slug(s.prod)}">${esc(s.name)}</a></div>
      <div class="bar" title="${esc(s.name)}"><i style="width:${w(p)};background:var(--pass)"></i><i style="width:${w(f)};background:var(--fail)"></i><i style="width:${w(u)};background:var(--quiet);opacity:.45"></i></div>
      <div class="val">${fmt(s.runs)}</div>`;
  }).join('');
  const rows = sp.map(s => `<tr class="click" data-p="${esc(slug(s.prod))}"><td><i>${esc(s.name)}</i></td><td>${esc(s.clade)}</td>
      <td class="n">${fmt(s.runs)}</td><td class="n">${s.aggregated ? pct(s.qc_pass, s.runs) : '–'}</td>
      <td class="n">${fmt(s.bioprojects)}</td><td class="n">${s.aggregated ? fmt(s.tissues_labelled) : '–'}</td><td>${esc(s.assembly)}</td></tr>`).join('');
  view.innerHTML = `
    <div class="row two">
      <section><h2>Runs per species</h2>
        <div class="key"><span><i style="background:var(--pass)"></i>Pass QC</span><span><i style="background:var(--fail)"></i>Fail QC</span>${sp.some(x => !x.aggregated) ? '<span><i style="background:var(--quiet);opacity:.45"></i>Not yet summarised</span>' : ''}</div>
        <div class="bars">${bars}</div></section>
      <section><h2>Tissue groups</h2><div class="scroll"><table><thead><tr><th>Group</th><th class="n">Runs passing QC</th><th class="n">Species</th></tr></thead>
        <tbody>${(S.groups || []).slice(0, 30).map(t => `<tr><td>${esc(t.group)}</td><td class="n">${fmt(t.pass)}</td><td class="n">${t.species}</td></tr>`).join('')}</tbody></table></div>
        <p class="note">Free-text BioSample labels (tissue, else cell type, else source name) mapped to UBERON and Cell Ontology terms, then rolled up to broad groups through the ontology's is_a and part_of relations.</p></section>
    </div>
    ${heat(agg)}
    <section id="species" style="margin-top:32px"><h2>Species</h2><div class="scroll"><table><thead><tr><th>Species</th><th>Group</th><th class="n">Runs</th><th class="n">Pass QC</th><th class="n">BioProjects</th><th class="n">Tissue labels</th><th>Assembly</th></tr></thead><tbody>${rows}</tbody></table></div></section>
    ${about(S.excluded)}`;
  view.querySelectorAll('tr.click').forEach(tr => tr.addEventListener('click', () => { location.hash = 'sp-' + tr.dataset.p; }));
}

function heat(agg) {
  const G = (S.groups || []).slice(0, 24).map(g => g.group);
  if (!G.length) return '';
  const cell = (s, g) => { const r = (s.groups || []).find(x => x.group === g); return r ? r.pass : 0; };
  const mx = Math.log10(1 + Math.max(...agg.flatMap(s => G.map(g => cell(s, g)))));
  const td = (s, g) => { const v = cell(s, g), f = v ? Math.log10(1 + v) / mx : 0;
    return `<td class="hm" title="${esc(s.name)} · ${esc(g)}: ${fmt(v)} runs passing QC" style="background:${v ? `rgba(11,31,75,${(0.08 + 0.92 * f).toFixed(2)})` : 'transparent'};color:${f > 0.55 ? '#fff' : 'var(--ink)'}">${v ? fmt(v) : ''}</td>`; };
  return `<section style="margin-top:32px"><h2>Runs passing QC by species and tissue group</h2><div class="scroll"><table class="heat"><thead><tr><th>Species</th>${G.map(g => `<th class="rot"><span>${esc(g)}</span></th>`).join('')}</tr></thead>
    <tbody>${agg.map(s => `<tr><td><a href="#sp-${slug(s.prod)}"><i>${esc(s.name)}</i></a></td>${G.map(g => td(s, g)).join('')}</tr>`).join('')}</tbody></table></div>
    <p class="note">Shading is log scale. Runs without a label or with a label that did not map to a group are not shown.</p></section>`;
}

function exclNote(ex) {
  const n = (ex || []).reduce((a, e) => a + e.runs, 0);
  if (!n) return '';
  return `Not shown: ${fmt(n)} runs from projects of other assays submitted as RNA-seq (${ex.map(e => `${esc(e.assay)} ${fmt(e.runs)}`).join(', ')}).`;
}

function about(ex) {
  return `<section id="about" style="margin-top:32px"><h2>About</h2><p>Each run's Logan unitigs were aligned to its species' Ensembl genome without annotation (minimap2 for unitigs of at least 100 bp, STAR for shorter ones). Junction weights are summed k-mer abundance. Expression for the embedding is the per-gene sum of junction weights (log CPM, 2,000 most variable genes, PCA then UMAP), computed on runs passing QC. QC flags: under 30% of abundance-weighted sequence aligned, under 1,000 annotated introns detected with weight at least 5, or annotated junction weight per aligned base under a tenth of the species median. Junction counts and the annotated fraction are not used, because annotation-free alignment of short unitigs produces spurious junctions. Runs from BioProjects whose title or description identifies another assay (single-cell, 3′-end, targeted panels, ribosome profiling, spatial, small RNA, metatranscriptomics, immune repertoires), or that were assigned manually, are excluded from all summaries.</p>${ex ? `<p>${exclNote(ex)}</p>` : ''}</section>`;
}

// ---------------------------------------------------------------- species page: profiles, expression map and genome browser
let igvLoad = null, gbBrowser = null;
const loadIgv = () => igvLoad || (igvLoad = new Promise((ok, bad) => {
  const sc = document.createElement('script'); sc.src = IGV_JS; sc.onload = ok; sc.onerror = () => bad(new Error('igv.js did not load')); document.head.appendChild(sc);
}));
const shortName = n => n.replace(/^[^:]*: /, '');
const headName = n => n.split(':')[0];

async function species(prod) {
  const s = S.species.find(x => x.prod === prod);
  if (!s) { overview(); return; }
  document.body.classList.add('wide');
  header(s.name, `${s.common || ''}${s.common ? ' · ' : ''}${s.assembly}.${s.aggregated ? '' : ' Summaries for this species are still being computed.'}`,
    [[fmt(s.runs), 'runs'], [s.aggregated ? pct(s.qc_pass, s.runs) : '–', 'pass QC'], [fmt(s.bioprojects), 'BioProjects'], [s.aggregated ? fmt((s.profiles || []).length) : '–', 'profiles']]);
  if (!s.aggregated) { view.innerHTML = `<p><a href="#overview">Back to overview</a></p>${about()}`; return; }
  view.innerHTML = `<p class="load" id="prog">Loading runs…</p>`;
  if (!cache[prod]) cache[prod] = await getJSON(`${DATA}sp_${prod}.json`, n => { const p = document.getElementById('prog'); if (p) p.textContent = `Loading runs… ${(n / 1e6).toFixed(1)} MB`; });
  const R = cache[prod];
  const P = s.profiles || [];
  const byId = Object.fromEntries(P.map(p => [p.id, p]));
  // default selection: the largest profile of each of the four largest tissue groups
  const sel = new Map(), free = [...PAL];
  let extra = 0;  // colours beyond the palette: golden-angle hues
  const nextColour = () => free.shift() || hslHex((extra++ * 137.508 + 20) % 360, 0.62, 0.5);
  const pick = id => { if (!sel.has(id)) sel.set(id, nextColour()); };
  const unpick = id => { if (sel.has(id)) { free.unshift(sel.get(id)); sel.delete(id); } };
  const seen = new Set();
  for (const p of [...P].sort((a, b) => b.n_runs - a.n_runs)) { if (!seen.has(p.group) && seen.size < 4) { seen.add(p.group); pick(p.id); } }
  view.innerHTML = `
    <section><h2>Profiles, expression map and genome browser</h2>
      <p class="note" style="margin:0 0 12px">A profile is a tissue group of bulk runs passing QC, split into expression clusters when large, with outlier runs removed. Selecting profiles colours their runs in the map and adds their mean coverage and splice junctions to the browser; clicking a run in the map selects its profile.</p>
      <div class="explore">
        <div class="plist">
          <div class="ctl"><input id="pf" placeholder="Filter profiles" aria-label="Filter profiles"><button type="button" id="pall" class="ghost">All</button><button type="button" id="pclear" class="ghost">Clear</button></div>
          <div id="profiles" role="list"></div>
        </div>
        <div>
          <div class="ctl"><label for="col">Colour by</label><select id="col"><option value="k">Selected profiles</option><option value="g">Tissue group</option><option value="t">Tissue label</option><option value="s">Sample type</option><option value="p">BioProject</option><option value="a">Fraction aligned</option><option value="j">Annotated introns (weight ≥ 5)</option></select>
            <input id="q" placeholder="Find run or tissue" aria-label="Find run or tissue"></div>
          <div class="umap"><canvas id="cv"></canvas><div class="tip" id="tip"></div></div>
          <div class="legend" id="leg"></div>
          <p class="note">${fmt(R.filter(r => r.x !== null).length)} runs passing QC; each point is a run.</p>
        </div>
      </div>
      <div class="ctl gbctl" style="margin-top:20px"><label for="gbq">Gene or locus</label><input id="gbq" placeholder="e.g. ACTB or 1:1000000-1100000" aria-label="Gene or locus">
        <button id="gbgo" type="button">Go</button>
        <label class="chk"><input type="checkbox" id="gbscale"> Same coverage scale</label>
        <label for="gbmin">Min junction depth</label><input id="gbmin" type="number" min="1" value="1" style="width:6em"></div>
      <div id="igv" class="gbigv"><p class="load" style="padding:16px">Loading genome browser…</p></div>
      <p class="note" id="gbnote"></p>
    </section>
    <div class="row two" style="margin-top:28px">
      <section><h2>Tissue labels</h2><div class="scroll" style="max-height:420px;overflow-y:auto"><table><thead><tr><th>Tissue</th><th class="n">Runs</th><th class="n">Pass</th><th class="n">Projects</th></tr></thead>
        <tbody>${s.tissue_top.map(t => `<tr><td>${esc(t.tissue)}</td><td class="n">${fmt(t.runs)}</td><td class="n">${fmt(t.pass)}</td><td class="n">${fmt(t.bioprojects)}</td></tr>`).join('')}</tbody></table></div></section>
      <section><h2>Quality control</h2><div class="hist">${s.flags.map(f => `<div class="panel flag"><b>${fmt(f.n)}</b>${esc(f.label)}</div>`).join('')}</div></section>
    </div>
    <p class="note" style="margin-top:24px">${exclNote(s.excluded)}</p>
    <p><a href="#overview">Back to overview</a></p>`;

  const list = document.getElementById('profiles'), pf = document.getElementById('pf');
  const drawList = () => {
    const term = pf.value.trim().toLowerCase();
    list.innerHTML = P.filter(p => !term || p.name.toLowerCase().includes(term)).map(p => `
      <label class="prow" role="listitem"><input type="checkbox" data-id="${p.id}" ${sel.has(p.id) ? 'checked' : ''}>
        <i class="sw" style="background:${sel.get(p.id) || 'transparent'}"></i>
        <span><b>${esc(headName(p.name))}</b><br><span class="q">${esc(shortName(p.name))}</span></span>
        <span class="n">${fmt(p.n_runs)}</span></label>`).join('') || '<p class="note">No profiles match.</p>';
  };
  drawList();
  const grp = (s.groups || []).map(t => t.group).filter(g => g !== 'no label' && g !== 'unmapped');
  const st = (s.sample_types || []).map(t => t.type).filter(t => t !== 'unknown');
  const tis = s.tissue_top.map(t => t.tissue).filter(t => t !== 'unknown');
  const map = umap(R, { t: tis, g: grp, s: st }, sel, byId, id => toggle(id));
  const gb = await browser(prod, s, P, sel);
  function toggle(id, on) {
    const want = on === undefined ? !sel.has(id) : on;
    if (want) pick(id); else unpick(id);
    drawList(); map.draw(); gb.sync();
  }
  list.addEventListener('change', e => { const id = Number(e.target.dataset.id); if (!Number.isNaN(id)) toggle(id, e.target.checked); });
  pf.addEventListener('input', drawList);
  document.getElementById('pclear').addEventListener('click', () => { [...sel.keys()].forEach(unpick); free.splice(0, free.length, ...PAL); extra = 0; drawList(); map.draw(); gb.sync(); });
  document.getElementById('pall').addEventListener('click', () => {
    const term = pf.value.trim().toLowerCase();
    P.filter(p => !term || p.name.toLowerCase().includes(term)).forEach(p => pick(p.id));
    drawList(); map.draw(); gb.sync();
  });
}

function umap(R, cats, sel, byId, onPick) {
  const cv = document.getElementById('cv'), tip = document.getElementById('tip'), colSel = document.getElementById('col'), q = document.getElementById('q');
  const pts = R.filter(r => r.x !== null);
  const xs = pts.map(r => r.x), ys = pts.map(r => r.y);
  const x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys);
  const projCount = {}; pts.forEach(r => projCount[r.p] = (projCount[r.p] || 0) + 1);
  const projTop = Object.entries(projCount).sort((a, b) => b[1] - a[1]).slice(0, PAL.length).map(e => e[0]);
  let px = [];
  const colour = r => {
    const m = colSel.value;
    if (m === 'k') return r.k != null && !r.ol && sel.has(r.k) ? sel.get(r.k) : null;
    if (cats[m]) { const i = cats[m].indexOf(r[m]); return i >= 0 && i < PAL.length ? PAL[i] : OTHER; }
    if (m === 'p') { const i = projTop.indexOf(r.p); return i >= 0 ? PAL[i] : OTHER; }
    const v = m === 'a' ? r.a : Math.min(1, Math.log10(1 + r.j) / 5.3);
    return `hsl(${225 - 225 * v},70%,${55 - 10 * v}%)`;
  };
  const draw = () => {
    const W = cv.clientWidth, H = cv.clientHeight, d = devicePixelRatio || 1, m = 14;
    cv.width = W * d; cv.height = H * d;
    const g = cv.getContext('2d'); g.scale(d, d);
    const sx = v => m + (v - x0) / (x1 - x0 || 1) * (W - 2 * m), sy = v => H - m - (v - y0) / (y1 - y0 || 1) * (H - 2 * m);
    const term = q.value.trim().toLowerCase();
    const rad = pts.length > 20000 ? 1.6 : pts.length > 3000 ? 2.2 : 3;
    px = pts.map(r => [sx(r.x), sy(r.y), r]);
    // unselected / grey points first, coloured on top
    g.globalAlpha = term ? 0.15 : 0.5;
    g.fillStyle = OTHER;
    const later = [];
    for (const p of px) { const c = colour(p[2]); if (c === null || c === OTHER) g.fillRect(p[0] - rad / 2, p[1] - rad / 2, rad, rad); else later.push([p, c]); }
    g.globalAlpha = term ? 0.15 : 0.85;
    for (const [[X, Y], c] of later) { g.fillStyle = c; g.fillRect(X - rad / 2, Y - rad / 2, rad + 0.6, rad + 0.6); }
    if (term) {
      g.globalAlpha = 1;
      for (const [X, Y, r] of px) if (r.acc.toLowerCase().includes(term) || r.t.toLowerCase().includes(term) || (r.g || '').includes(term) || (r.o || '').toLowerCase().includes(term)) { g.fillStyle = colour(r) || OTHER; g.beginPath(); g.arc(X, Y, rad + 1.5, 0, 7); g.fill(); }
    }
    const leg = document.getElementById('leg');
    if (colSel.value === 'k') leg.innerHTML = [...sel].slice(0, 12).map(([id, c]) => `<span><i style="background:${c}"></i>${esc(headName(byId[id]?.name || ''))}</span>`).join('') + (sel.size > 12 ? `<span>and ${sel.size - 12} more selected</span>` : '') + `<span><i style="background:${OTHER}"></i>other runs</span>`;
    else if (cats[colSel.value]) leg.innerHTML = cats[colSel.value].slice(0, PAL.length).map((t, i) => `<span><i style="background:${PAL[i]}"></i>${esc(t)}</span>`).join('') + `<span><i style="background:${OTHER}"></i>other / unlabelled</span>`;
    else if (colSel.value === 'p') leg.innerHTML = projTop.map((p, i) => `<span><i style="background:${PAL[i]}"></i>${esc(p)}</span>`).join('') + `<span><i style="background:${OTHER}"></i>other</span>`;
    else leg.innerHTML = `<span><i style="background:hsl(225,70%,55%)"></i>low</span><span><i style="background:hsl(0,70%,45%)"></i>high</span>`;
  };
  const nearest = e => {
    const b = cv.getBoundingClientRect(), X = e.clientX - b.left, Y = e.clientY - b.top;
    let best = null, bd = 64;
    for (const p of px) { const dd = (p[0] - X) ** 2 + (p[1] - Y) ** 2; if (dd < bd) { bd = dd; best = p[2]; } }
    return [best, X, Y, b];
  };
  cv.addEventListener('mousemove', e => {
    const [best, X, Y, b] = nearest(e);
    if (!best) { tip.style.display = 'none'; cv.style.cursor = ''; return; }
    const pr = best.k != null && byId[best.k] ? ` · ${headName(byId[best.k].name)}${best.ol ? ' (outlier)' : ''}` : '';
    tip.textContent = `${best.acc} · ${best.t}${best.o && best.o !== best.t ? ' → ' + best.o : ''}${pr} · ${best.p} · ${Math.round(100 * best.a)}% aligned`;
    tip.style.display = 'block'; tip.style.left = Math.min(X + 12, b.width - 270) + 'px'; tip.style.top = (Y + 12) + 'px';
    cv.style.cursor = best.k != null ? 'pointer' : '';
  });
  cv.addEventListener('click', e => { const [best] = nearest(e); if (best && best.k != null) onPick(best.k); });
  cv.addEventListener('mouseleave', () => { tip.style.display = 'none'; });
  colSel.addEventListener('change', draw); q.addEventListener('input', draw);
  const ro = new ResizeObserver(draw); ro.observe(cv);
  return { draw };
}

// HSL (degrees, 0-1, 0-1) to hex
const hslHex = (h, sat, l) => {
  const a = sat * Math.min(l, 1 - l), f = n => { const k = (n + h / 30) % 12; return Math.round(255 * (l - a * Math.max(-1, Math.min(k - 3, 9 - k, 1)))).toString(16).padStart(2, '0'); };
  return '#' + f(0) + f(8) + f(4);
};
// lighter shade of a hex colour (mix with white), for junction arcs drawn over coverage of the same colour
const tint = (hex, f) => '#' + [1, 3, 5].map(i => Math.round(parseInt(hex.slice(i, i + 2), 16) * (1 - f) + 255 * f).toString(16).padStart(2, '0')).join('');

// igv.js colours a junction arc from the feature's `color` attribute only; give each junction track's
// features its profile colour (config.arcColor) by wrapping the track class's getFeatures once.
let arcPatched = false;
function patchArcs(track) {
  if (arcPatched) return false;
  const jt = (track.tracks || []).find(t => typeof t.getFeatures === 'function' && t.config?.arcColor);
  if (!jt) return false;
  const proto = Object.getPrototypeOf(jt), orig = proto.getFeatures;
  proto.getFeatures = async function (...a) {
    const fs = await orig.apply(this, a);
    if (this.config?.arcColor) for (const f of fs || []) (f.attributes ||= {}).color = this.config.arcColor;
    return fs;
  };
  arcPatched = true;
  return true;
}

// Hugging Face counts every request to a /resolve/ URL against a per-IP limit (3,000 per 5 minutes), and
// igv makes one per byte-range read. Resolve each file once to its signed CDN URL (valid about an hour,
// CORS open) and reuse it; links are refreshed after 45 minutes.
const CDN_TTL = 45 * 60e3, cdnCache = new Map();
async function cdn(u) {
  const c = cdnCache.get(u);
  if (c && Date.now() - c.t < CDN_TTL) return c.url;
  let url = u;
  try { const r = await fetch(u, {method: 'HEAD'}); if (r.ok && r.url) url = r.url; } catch (e) { /* fall back to the resolve URL */ }
  cdnCache.set(u, {url, t: Date.now()});
  return url;
}

async function profileTrack(base, p, name, color, compact = false) {
  const t = {type: 'merged', name: `${name} (${p.n_runs} runs)`, height: compact ? 60 : 110, order: 10 + p.id, pid: p.id, tracks: []};
  if (p.coverage) t.tracks.push({type: 'wig', format: 'bigwig', url: await cdn(base + p.coverage), color, autoscaleGroup: document.getElementById('gbscale')?.checked ? 'cov' : undefined});
  if (p.junctions) t.tracks.push({type: 'spliceJunctions', format: 'bed', url: await cdn(base + p.junctions), indexURL: await cdn(base + p.junctions + '.tbi'),
    arcColor: tint(color, 0.3), thicknessBasedOn: 'numUniqueReads', bounceHeightBasedOn: 'thickness', labelUniqueReadCount: true,
    labelMultiMappedReadCount: false, minUniquelyMappedReads: Number(document.getElementById('gbmin')?.value || 1)});
  return t;
}

async function browser(prod, s, P, sel) {
  const box = document.getElementById('igv'), note = document.getElementById('gbnote');
  const none = { sync() {} };
  const say = html => { box.innerHTML = `<p style="padding:16px;margin:0">${html}</p>`; };
  if (!PUBLIC && location.protocol !== 'http:') { say(`The genome browser loads its tracks from Hugging Face and runs on the public site, <a href="https://daklab.org/loganome/#sp-${slug(prod)}">daklab.org/loganome</a>.`); return none; }
  const base = `${GB}${prod}/`;
  let man, genes;
  try { [man] = await Promise.all([getJSON(base + 'manifest.json'), loadIgv()]); }
  catch (e) { say('Genome browser tracks for this species are not available yet.'); return none; }
  const files = Object.fromEntries(man.profiles.map(p => [p.id, p]));
  const nameOf = id => (P.find(p => p.id === id) || files[id]).name;
  if (gbBrowser) { igv.removeBrowser(gbBrowser); gbBrowser = null; }
  box.innerHTML = '';
  const [twoBit, sizes, gtf, gtfi] = await Promise.all(['genome.2bit', 'chrom.sizes', 'genes.gtf.gz', 'genes.gtf.gz.tbi'].map(f => cdn(base + f)));
  gbBrowser = await igv.createBrowser(box, {
    reference: {id: prod, name: s.name, twoBitURL: twoBit, chromSizesURL: sizes},
    locus: man.default_locus, showSampleNames: false,
    tracks: [{name: 'Genes', type: 'annotation', format: 'gtf', url: gtf, indexURL: gtfi,
              displayMode: 'EXPANDED', visibilityWindow: 3000000, height: 120, order: 1, nameField: 'gene_name'}]});
  const shown = () => gbBrowser.trackViews.map(v => v.track).filter(t => t.type === 'merged');
  const loading = new Set();
  const add = async (id, c) => {
    loading.add(id);
    try {
      const compact = sel.size > 12;
      let t = await gbBrowser.loadTrack(await profileTrack(base, files[id], nameOf(id), c, compact));
      if (t && patchArcs(t)) { gbBrowser.removeTrack(t); t = await gbBrowser.loadTrack(await profileTrack(base, files[id], nameOf(id), c, compact)); }
      if (!sel.has(id) || sel.get(id) !== c) gbBrowser.removeTrack(t);   // deselected or recoloured while loading
    } finally { loading.delete(id); }
  };
  // load at most 4 tracks at a time: selecting all profiles otherwise exhausts the browser's connections
  const queue = [];
  let running = 0;
  const pump = () => {
    while (running < 4 && queue.length) {
      const id = queue.shift();
      if (!sel.has(id)) { loading.delete(id); continue; }
      running++;
      add(id, sel.get(id)).finally(() => { running--; pump(); });
    }
  };
  const sync = (rebuild = false) => {
    for (const t of shown()) if (rebuild || !sel.has(t.config?.pid)) gbBrowser.removeTrack(t);
    const have = new Set(shown().map(t => t.config?.pid));
    for (const [id] of sel) if (!have.has(id) && !loading.has(id) && files[id]?.coverage) { loading.add(id); queue.push(id); }
    pump();
  };
  // patch junction colouring with the first track before loading the rest
  const first = [...sel].find(([id]) => files[id]?.coverage);
  if (first) await add(...first);
  sync();
  note.innerHTML = `Mean coverage and splice junctions (arcs, labelled with depth) in units of depth per 10 Gbases aligned; ${fmt(man.profiles.reduce((a, p) => a + p.n_outliers, 0))} outlier runs excluded. Data: <a href="https://huggingface.co/datasets/Knowles-Lab/loganome/tree/main/browser/${prod}">Hugging Face</a>.`;
  const go = async () => {
    const q = document.getElementById('gbq').value.trim(); if (!q) return;
    if (!genes) { try { genes = await getJSON(base + 'genes.json'); } catch (e) { genes = {}; } }
    const loc = genes[q.toUpperCase()] || genes[q] || q;
    try { await gbBrowser.search(loc); } catch (e) { const el = document.getElementById('gbq'); el.setCustomValidity('Not found'); el.reportValidity(); }
  };
  document.getElementById('gbgo').addEventListener('click', go);
  document.getElementById('gbq').addEventListener('keydown', e => { e.target.setCustomValidity(''); if (e.key === 'Enter') go(); });
  document.getElementById('gbscale').addEventListener('change', () => sync(true));
  clearInterval(window.__cdnRefresh);
  window.__cdnRefresh = setInterval(() => { if (document.body.contains(box)) sync(true); else clearInterval(window.__cdnRefresh); }, CDN_TTL);
  document.getElementById('gbmin').addEventListener('change', () => sync(true));
  return { sync: () => sync(false) };
}

function route() {
  const h = location.hash.slice(1);
  document.body.classList.remove('wide');
  if (h.startsWith('sp-')) species(h.slice(3).replace(/-/g, '_'));
  else if (h.startsWith('gb-')) { location.replace('#sp-' + h.slice(3)); }
  else { overview(); if (h === 'species' || h === 'about') document.getElementById(h)?.scrollIntoView(); }
}

getJSON(DATA + 'summary.json').then(d => { S = d; route(); window.addEventListener('hashchange', route); })
  .catch(e => { view.innerHTML = `<p>Could not load data: ${esc(e.message)}</p>`; });
}
