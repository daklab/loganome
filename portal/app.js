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
      ${hmBlock('he', 'Differentially expressed genes', 'Genes', true)}
      ${hmBlock('hs', 'Differentially spliced introns', 'Clusters', false)}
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
  const heat = heatmap('he', exprSource(prod), byId, sel, loc => gb.goto(loc));
  const heatS = heatmap('hs', spliceSource(prod), byId, sel, loc => gb.goto(loc));
  const gb = await browser(prod, s, P, sel);
  const changed = () => { drawList(); map.draw(); gb.sync(); heat.update(); heatS.update(); };
  function toggle(id, on) {
    const want = on === undefined ? !sel.has(id) : on;
    if (want) pick(id); else unpick(id);
    changed();
  }
  list.addEventListener('change', e => { const id = Number(e.target.dataset.id); if (!Number.isNaN(id)) toggle(id, e.target.checked); });
  pf.addEventListener('input', drawList);
  document.getElementById('pclear').addEventListener('click', () => { [...sel.keys()].forEach(unpick); free.splice(0, free.length, ...PAL); extra = 0; changed(); });
  document.getElementById('pall').addEventListener('click', () => {
    const term = pf.value.trim().toLowerCase();
    P.filter(p => !term || p.name.toLowerCase().includes(term)).forEach(p => pick(p.id));
    changed();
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

// ---------------------------------------------------------------- differential expression heatmap
// Per-profile mean and SD of log(1 + CPM) for every gene, and up to 20 subsampled runs per profile, are
// precomputed (expr/ on Hugging Face). Genes are ranked by the variance of the selected profiles' means over
// their mean within-profile variance (one profile: against all others pooled); rows and columns are clustered
// by average linkage on Euclidean distance.
const exprCache = {};
async function loadExpr(prod) {
  if (exprCache[prod]) return exprCache[prod];
  const base = `${GB}${prod}/expr/`;
  const meta = await getJSON(await cdn(base + 'meta.json'));
  const buf = new Uint8Array(await (await fetch(await cdn(base + 'stats.bin'))).arrayBuffer());
  const P = meta.profiles.length, G = meta.genes.length;
  return (exprCache[prod] = {meta, P, G, base, k: 1 / meta.scale, pidx: Object.fromEntries(meta.profiles.map((p, i) => [p, i])),
                             mean: buf.subarray(0, P * G), sd: buf.subarray(P * G, 2 * P * G), runs: {}});
}
const profileRuns = async (E, pid) => E.runs[pid] || (E.runs[pid] = new Uint8Array(await (await fetch(await cdn(`${E.base}runs_p${pid}.bin`))).arrayBuffer()));

const hmBlock = (pre, title, unit, zdef) => `
      <h3 style="margin:28px 0 6px">${title}</h3>
      <div class="ctl"><label for="${pre}n">${unit}</label><select id="${pre}n"><option>25</option><option selected>50</option><option>100</option></select>
        <label for="${pre}col">Columns</label><select id="${pre}col"><option value="auto">Automatic</option><option value="runs">Runs (up to 20 per profile)</option><option value="avg">Profile averages</option></select>
        <label class="chk"><input type="checkbox" id="${pre}z" ${zdef ? 'checked' : ''}> Scale rows (z-score)</label></div>
      <div class="hmwrap"><canvas id="${pre}cv"></canvas><div class="tip" id="${pre}tip"></div></div>
      <p class="note" id="${pre}note"></p>`;

function deGenes(E, ids, nTop) {
  const {G, mean, sd, k, meta, pidx} = E;
  const sel = ids.filter(id => id in pidx).map(id => pidx[id]);
  const groups = sel.map(i => ({m: g => mean[i * G + g] * k, v: g => (sd[i * G + g] * k) ** 2}));
  if (sel.length === 1) {  // one profile against all others pooled (weighted by runs)
    const others = meta.profiles.map((_, j) => j).filter(j => j !== sel[0]);
    const N = others.reduce((a, j) => a + meta.n[j], 0) || 1;
    const rm = new Float32Array(G), rv = new Float32Array(G);
    for (let g = 0; g < G; g++) {
      let s1 = 0, s2 = 0;
      for (const j of others) { const m = mean[j * G + g] * k, v = (sd[j * G + g] * k) ** 2; s1 += meta.n[j] * m; s2 += meta.n[j] * (v + m * m); }
      rm[g] = s1 / N; rv[g] = Math.max(s2 / N - rm[g] ** 2, 0);
    }
    groups.push({m: g => rm[g], v: g => rv[g]});
  }
  const score = new Float32Array(G);
  for (let g = 0; g < G; g++) {
    let mu = 0, mx = 0, wv = 0;
    for (const q of groups) { const m = q.m(g); mu += m; mx = Math.max(mx, m); wv += q.v(g); }
    mu /= groups.length; wv /= groups.length;
    let bv = 0; for (const q of groups) bv += (q.m(g) - mu) ** 2;
    score[g] = mx >= 1 ? (bv / groups.length) / (wv + 0.05) : -1;
  }
  return [...score.keys()].sort((a, b) => score[b] - score[a]).slice(0, nTop).filter(g => score[g] > 0);
}

function hclust(V) {  // average linkage on Euclidean distance; returns leaf order and merges [a, b, height] (nodes >= n are merges)
  const n = V.length;
  if (n < 2) return {order: [...Array(n).keys()], merges: []};
  const D = new Float64Array(n * n);
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
    let d = 0; const a = V[i], b = V[j]; for (let t = 0; t < a.length; t++) d += (a[t] - b[t]) ** 2;
    D[i * n + j] = D[j * n + i] = Math.sqrt(d);
  }
  const size = new Array(n).fill(1), on = new Array(n).fill(true), node = [...Array(n).keys()], nn = new Int32Array(n), nd = new Float64Array(n);
  const near = i => { let b = -1, bd = Infinity; for (let j = 0; j < n; j++) if (on[j] && j !== i && D[i * n + j] < bd) { bd = D[i * n + j]; b = j; } nn[i] = b; nd[i] = bd; };
  for (let i = 0; i < n; i++) near(i);
  const merges = [], kids = {};
  for (let step = 0; step < n - 1; step++) {
    let i = -1, bd = Infinity;
    for (let a = 0; a < n; a++) if (on[a] && nd[a] < bd) { bd = nd[a]; i = a; }
    const j = nn[i];
    for (let t = 0; t < n; t++) if (on[t] && t !== i && t !== j) { const d = (size[i] * D[i * n + t] + size[j] * D[j * n + t]) / (size[i] + size[j]); D[i * n + t] = D[t * n + i] = d; }
    on[j] = false; size[i] += size[j];
    const id = n + merges.length; merges.push([node[i], node[j], bd]); kids[id] = [node[i], node[j]]; node[i] = id;
    near(i);
    for (let t = 0; t < n; t++) if (on[t] && t !== i && (nn[t] === i || nn[t] === j)) near(t);
  }
  const order = [], walk = x => { if (x < n) order.push(x); else { walk(kids[x][0]); walk(kids[x][1]); } };
  walk(n + merges.length - 1);
  return {order, merges};
}

// Generic clustered heatmap over the selected profiles. `src` supplies: load() -> data, rank(data, ids, n) -> rows,
// values(data, rows, ids, mode) -> {cols, X} (NaN = missing), label(row), locus(row), describe(...).
function heatmap(pre, src, byId, sel, goto) {
  const $ = id => document.getElementById(pre + id);
  const cv = $('cv'), tip = $('tip'), note = $('note');
  let data = null, model = null, timer = null, token = 0;
  const say = t => { note.textContent = t; };
  const draw = () => {
    const g = cv.getContext('2d'), d = devicePixelRatio || 1;
    if (!model) { cv.width = cv.clientWidth * d; cv.height = 40 * d; cv.style.height = '40px'; return; }
    const {rows, cols, X, rowTree, colTree, z} = model;
    g.font = `12px "Red Hat Text",sans-serif`;
    const nameW = Math.min(260, 12 + Math.max(...rows.map(r => g.measureText(src.label(r)).width))), dendW = 50, dendH = 48, barH = 10, cellH = rows.length > 60 ? 11 : 14;
    const W = cv.clientWidth, H = dendH + barH + 4 + rows.length * cellH + 6;
    cv.style.height = H + 'px'; cv.width = W * d; cv.height = H * d; g.setTransform(d, 0, 0, d, 0, 0);
    const x0 = dendW, cw = Math.max(1, (W - dendW - nameW - 6) / cols.length), y0 = dendH + barH + 4;
    g.clearRect(0, 0, W, H);
    const col = v => {
      if (Number.isNaN(v)) return '#c8ccd8';
      if (z) { const t = Math.max(-1, Math.min(1, v / 2.5)); return t >= 0 ? `rgb(255,${Math.round(255 - 200 * t)},${Math.round(255 - 215 * t)})` : `rgb(${Math.round(255 + 215 * t)},${Math.round(255 + 160 * t)},255)`; }
      const t = Math.max(0, Math.min(1, v / model.vmax)); return `rgb(${Math.round(255 - 244 * t)},${Math.round(255 - 224 * t)},${Math.round(255 - 180 * t)})`;
    };
    rowTree.order.forEach((r, ri) => colTree.order.forEach((c, ci) => { g.fillStyle = col(X[r][c]); g.fillRect(x0 + ci * cw, y0 + ri * cellH, Math.ceil(cw), cellH); }));
    colTree.order.forEach((c, ci) => { g.fillStyle = sel.get(cols[c].pid) || OTHER; g.fillRect(x0 + ci * cw, dendH, Math.ceil(cw), barH); });
    g.fillStyle = '#10183a'; g.font = `${cellH > 11 ? 12 : 10}px "Red Hat Text",sans-serif`; g.textBaseline = 'middle';
    rowTree.order.forEach((r, ri) => g.fillText(src.label(rows[r]), x0 + cols.length * cw + 6, y0 + ri * cellH + cellH / 2));
    const dend = (tree, n, pos, horizontal) => {
      const hmax = Math.max(...tree.merges.map(m => m[2]), 1e-9), at = {}, ht = {};
      tree.order.forEach((leaf, i) => { at[leaf] = pos(i); ht[leaf] = 0; });
      g.strokeStyle = '#8a93b5'; g.lineWidth = 1; g.beginPath();
      const L = v => (horizontal ? dendH - 2 - (v / hmax) * (dendH - 6) : dendW - 2 - (v / hmax) * (dendW - 6));
      tree.merges.forEach(([a, b, h], k) => {
        const id = n + k, ha = ht[a], hb = ht[b];
        at[id] = (at[a] + at[b]) / 2; ht[id] = h;
        if (horizontal) { g.moveTo(at[a], L(ha)); g.lineTo(at[a], L(h)); g.lineTo(at[b], L(h)); g.lineTo(at[b], L(hb)); }
        else { g.moveTo(L(ha), at[a]); g.lineTo(L(h), at[a]); g.lineTo(L(h), at[b]); g.lineTo(L(hb), at[b]); }
      });
      g.stroke();
    };
    if (cols.length > 1) dend(colTree, cols.length, i => x0 + (i + 0.5) * cw, true);
    if (rows.length > 1) dend(rowTree, rows.length, i => y0 + (i + 0.5) * cellH, false);
    model.geom = {x0, y0, cw, cellH, nameX: x0 + cols.length * cw};
  };
  const update = () => { clearTimeout(timer); timer = setTimeout(run, 250); };
  async function run() {
    const my = ++token;
    if (!data) {
      say('Loading…');
      try { data = await src.load(); } catch (e) { model = null; draw(); say(src.unavailable); return; }
    }
    const ids = [...sel.keys()].filter(id => src.has(data, id));
    if (!ids.length) { model = null; draw(); say('Select one or more profiles.'); return; }
    const n = Number($('n').value), z = $('z').checked;
    const rows = src.rank(data, ids, n);
    if (!rows.length) { model = null; draw(); say('No rows pass the filters for this selection.'); return; }
    let mode = $('col').value;
    const nRuns = ids.reduce((a, id) => a + (data.meta.runs[id] || []).length, 0);
    if (mode === 'auto') mode = ids.length >= 2 && nRuns <= 600 ? 'runs' : 'avg';
    const v = await src.values(data, rows, ids, mode);
    if (my !== token) return;
    const raw = v.X;
    let X = raw.map(r => Float32Array.from(r));
    if (z) X = X.map(r => { const ok = r.filter(x => !Number.isNaN(x)), m = ok.reduce((a, b) => a + b, 0) / (ok.length || 1), sdv = Math.sqrt(ok.reduce((a, b) => a + (b - m) ** 2, 0) / (ok.length || 1)); return r.map(x => (x - m) / Math.max(sdv, src.minSd)); });
    const fill = X.map(r => { const ok = r.filter(x => !Number.isNaN(x)), m = ok.length ? ok.reduce((a, b) => a + b, 0) / ok.length : 0; return r.map(x => (Number.isNaN(x) ? m : x)); });
    const rowTree = hclust(fill), colTree = hclust(v.cols.map((_, c) => Float32Array.from(fill, r => r[c])));
    model = {rows, cols: v.cols, X, raw, rowTree, colTree, z, vmax: src.vmax ?? Math.max(...raw.map(r => Math.max(...r.filter(x => !Number.isNaN(x)), 0)), 1)};
    draw();
    say(src.describe(rows.length, ids.length, mode, v.cols.length, z));
  }
  const hit = e => {
    if (!model?.geom) return null;
    const b = cv.getBoundingClientRect(), X = e.clientX - b.left, Y = e.clientY - b.top, {x0, y0, cw, cellH, nameX} = model.geom;
    const ri = Math.floor((Y - y0) / cellH), ci = Math.floor((X - x0) / cw);
    if (ri < 0 || ri >= model.rows.length || X < x0) return null;
    return {r: model.rowTree.order[ri], c: X < nameX && ci < model.cols.length ? model.colTree.order[ci] : null, X, Y, b};
  };
  cv.addEventListener('mousemove', e => {
    const h = hit(e);
    if (!h) { tip.style.display = 'none'; cv.style.cursor = ''; return; }
    const row = model.rows[h.r], c = h.c == null ? null : model.cols[h.c], v = c ? model.raw[h.r][h.c] : NaN;
    const what = c ? `${c.acc ? c.acc + ' · ' : ''}${headName(byId[c.pid]?.name || '')} · ${Number.isNaN(v) ? 'not covered' : v.toFixed(2)}` : 'click to show in the browser';
    tip.textContent = `${src.label(row)} · ${what}`;
    tip.style.display = 'block'; tip.style.left = Math.min(h.X + 12, h.b.width - 270) + 'px'; tip.style.top = (h.Y + 12) + 'px';
    cv.style.cursor = 'pointer';
  });
  cv.addEventListener('mouseleave', () => { tip.style.display = 'none'; });
  cv.addEventListener('click', e => { const h = hit(e); if (h) goto(src.locus(model.rows[h.r])); });
  ['n', 'col', 'z'].forEach(id => $(id).addEventListener('change', update));
  new ResizeObserver(() => draw()).observe(cv);
  update();
  return {update};
}

const fetchBytes = async u => new Uint8Array(await (await fetch(await cdn(u))).arrayBuffer());

function exprSource(prod) {
  return {
    unavailable: 'Expression summaries for this species are not available yet.', minSd: 0.1,
    load: () => loadExpr(prod),
    has: (E, id) => id in E.pidx,
    rank: (E, ids, n) => deGenes(E, ids, n).map(g => ({g, name: E.meta.names[g], locus: E.meta.loci[g]})),
    label: r => r.name, locus: r => r.locus,
    async values(E, rows, ids, mode) {
      const G = E.G, k = E.k;
      if (mode === 'runs') {
        const bufs = await Promise.all(ids.map(id => profileRuns(E, id)));
        const cols = []; ids.forEach((id, i) => (E.meta.runs[id] || []).forEach((acc, j) => cols.push({pid: id, acc, buf: bufs[i], j, m: E.meta.runs[id].length})));
        return {cols, X: rows.map(r => Float32Array.from(cols, c => c.buf[r.g * c.m + c.j] * k))};
      }
      const cols = (ids.length === 1 ? E.meta.profiles : ids).map(id => ({pid: id}));
      return {cols, X: rows.map(r => Float32Array.from(cols, c => E.mean[E.pidx[c.pid] * G + r.g] * k))};
    },
    describe: (nr, ns, mode, nc, z) => `${nr} genes with the most variable expression between the selected profiles${ns === 1 ? ' (one profile: against all others)' : ''}; ` +
      `${mode === 'runs' ? `${nc} runs (up to 20 per profile, across projects)` : `${nc} profile averages`}. Expression is log(1 + CPM) of per-gene junction sums${z ? ', scaled per gene' : ''}. Click a gene to show it in the genome browser.`,
  };
}

// ---- splicing: leafcutter-style intron clusters, PSI = intron weight / cluster weight
const spliceCache = {};
async function loadSplice(prod) {
  if (spliceCache[prod]) return spliceCache[prod];
  const base = `${GB}${prod}/splice/`;
  const meta = await getJSON(await cdn(base + 'meta.json'));
  const buf = await fetchBytes(base + 'stats.bin');
  const P = meta.profiles.length, I = meta.start.length, C = meta.n_clusters;
  const span = {};  // cluster span for browsing
  meta.cluster.forEach((c, i) => { const s = span[c]; if (!s) span[c] = [meta.chrom[i], meta.start[i], meta.end[i]]; else { s[1] = Math.min(s[1], meta.start[i]); s[2] = Math.max(s[2], meta.end[i]); } });
  return (spliceCache[prod] = {meta, P, I, C, base, span, pidx: Object.fromEntries(meta.profiles.map((p, i) => [p, i])),
    mean: buf.subarray(0, P * I), sd: buf.subarray(P * I, 2 * P * I), ncov: buf.subarray(2 * P * I, 2 * P * I + P * C), runs: {}});
}

function dsIntrons(Sd, ids, nTop) {
  const {I, C, mean, sd, ncov, meta, pidx} = Sd, k = 1 / meta.scale, MISS = meta.missing;
  const sel = ids.filter(id => id in pidx).map(id => pidx[id]);
  // a profile's PSI counts only if its cluster is covered in >= 25% (and >= 3) of the profile's runs
  const ok = (i, t) => mean[i * I + t] !== MISS && ncov[i * C + meta.cluster[t]] >= Math.max(3, 0.25 * (meta.n?.[i] || 0));
  const groups = sel.map(i => ({m: t => (ok(i, t) ? mean[i * I + t] * k : NaN), v: t => (ok(i, t) ? (sd[i * I + t] * k) ** 2 : NaN)}));
  if (sel.length === 1) {  // one profile against all others pooled (weighted by covered runs)
    const others = meta.profiles.map((_, j) => j).filter(j => j !== sel[0]);
    const rm = new Float32Array(I).fill(NaN), rv = new Float32Array(I).fill(NaN);
    for (let t = 0; t < I; t++) {
      const c = meta.cluster[t]; let N = 0, s1 = 0, s2 = 0;
      for (const j of others) { if (!ok(j, t)) continue; const w = ncov[j * C + c], m = mean[j * I + t] * k, v = (sd[j * I + t] * k) ** 2; N += w; s1 += w * m; s2 += w * (v + m * m); }
      if (N >= 3) { rm[t] = s1 / N; rv[t] = Math.max(s2 / N - rm[t] ** 2, 0); }
    }
    groups.push({m: t => rm[t], v: t => rv[t]});
  }
  const best = new Map();  // cluster -> [score, intron]
  for (let t = 0; t < I; t++) {
    let n = 0, mu = 0, mn = 1, mx = 0, wv = 0;
    const ms = [];
    for (const q of groups) { const m = q.m(t); if (Number.isNaN(m)) continue; ms.push(m); mu += m; mn = Math.min(mn, m); mx = Math.max(mx, m); wv += q.v(t); n++; }
    if (n < 2 || mx - mn < 0.1) continue;
    mu /= n; wv /= n;
    let bv = 0; for (const m of ms) bv += (m - mu) ** 2;
    const sc = (bv / n) / (wv + 0.01), c = meta.cluster[t];
    if (!best.has(c) || best.get(c)[0] < sc) best.set(c, [sc, t]);
  }
  return [...best.values()].sort((a, b) => b[0] - a[0]).slice(0, nTop).map(x => x[1]);
}

function spliceSource(prod) {
  return {
    unavailable: 'Splicing summaries for this species are not available yet.', minSd: 0.02, vmax: 1,
    load: () => loadSplice(prod),
    has: (Sd, id) => id in Sd.pidx,
    rank: (Sd, ids, n) => dsIntrons(Sd, ids, n).map(t => ({t, c: Sd.meta.cluster[t], gene: Sd.meta.gene[t], chrom: Sd.meta.chrom[t], start: Sd.meta.start[t], end: Sd.meta.end[t], span: Sd.span[Sd.meta.cluster[t]], annot: Sd.meta.annotated[t]})),
    label: r => `${r.gene || '–'} ${r.chrom}:${r.start + 1}-${r.end}${r.annot ? '' : ' *'}`,
    locus: r => { const [c, a, b] = r.span, pad = Math.max(200, Math.round((b - a) * 0.15)); return `${c}:${Math.max(1, a - pad)}-${b + pad}`; },
    async values(Sd, rows, ids, mode) {
      const k = 1 / Sd.meta.scale, MISS = Sd.meta.missing, I = Sd.I;
      if (mode === 'runs') {
        const bufs = await Promise.all(ids.map(id => Sd.runs[id] || (Sd.runs[id] = fetchBytes(`${Sd.base}runs_p${id}.bin`))));
        const cols = []; ids.forEach((id, i) => (Sd.meta.runs[id] || []).forEach((acc, j) => cols.push({pid: id, acc, buf: bufs[i], j, m: Sd.meta.runs[id].length})));
        return {cols, X: rows.map(r => Float32Array.from(cols, c => { const v = c.buf[r.t * c.m + c.j]; return v === MISS ? NaN : v * k; }))};
      }
      const cols = (ids.length === 1 ? Sd.meta.profiles : ids).map(id => ({pid: id}));
      return {cols, X: rows.map(r => Float32Array.from(cols, c => { const v = Sd.mean[Sd.pidx[c.pid] * I + r.t]; return v === MISS ? NaN : v * k; }))};
    },
    describe: (nr, ns, mode, nc, z) => `${nr} intron clusters with the most variable splicing between the selected profiles${ns === 1 ? ' (one profile: against all others)' : ''}, showing the most variable intron of each; ` +
      `${mode === 'runs' ? `${nc} runs` : `${nc} profile averages`}. Values are PSI, the intron's share of its cluster's junction weight${z ? ', scaled per intron' : ''}; grey means the cluster is not covered; * marks an unannotated intron. Click an intron to show its cluster in the genome browser.`,
  };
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

async function profileTrack(base, p, name, color, compact = false, idx = '.tbi') {
  const t = {type: 'merged', name: `${name} (${p.n_runs} runs)`, height: compact ? 60 : 110, order: 10 + p.id, pid: p.id, tracks: []};
  if (p.coverage) t.tracks.push({type: 'wig', format: 'bigwig', url: await cdn(base + p.coverage), color, autoscaleGroup: document.getElementById('gbscale')?.checked ? 'cov' : undefined});
  if (p.junctions) t.tracks.push({type: 'spliceJunctions', format: 'bed', url: await cdn(base + p.junctions), indexURL: await cdn(base + p.junctions + (idx || '.tbi')),
    arcColor: tint(color, 0.3), thicknessBasedOn: 'numUniqueReads', bounceHeightBasedOn: 'thickness', labelUniqueReadCount: true,
    labelMultiMappedReadCount: false, minUniquelyMappedReads: Number(document.getElementById('gbmin')?.value || 1)});
  return t;
}

async function browser(prod, s, P, sel) {
  const box = document.getElementById('igv'), note = document.getElementById('gbnote');
  const none = { sync() {}, goto() {} };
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
  const [twoBit, sizes, gtf, gtfi] = await Promise.all(['genome.2bit', 'chrom.sizes', 'genes.gtf.gz', 'genes.gtf.gz' + (man.index_ext || '.tbi')].map(f => cdn(base + f)));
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
      let t = await gbBrowser.loadTrack(await profileTrack(base, files[id], nameOf(id), c, compact, man.index_ext));
      if (t && patchArcs(t)) { gbBrowser.removeTrack(t); t = await gbBrowser.loadTrack(await profileTrack(base, files[id], nameOf(id), c, compact, man.index_ext)); }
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
  return { sync: () => sync(false), goto: loc => { gbBrowser.search(loc); box.scrollIntoView({behavior: 'smooth', block: 'start'}); } };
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
