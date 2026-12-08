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
  document.getElementById('lede').textContent = lede;
  document.getElementById('figs').innerHTML = figs.map(([v, l]) => `<div class="fig1"><b>${esc(v)}</b><span>${esc(l)}</span></div>`).join('');
}

function overview() {
  const sp = S.species;
  const runs = sp.reduce((a, s) => a + s.runs, 0), pass = sp.reduce((a, s) => a + (s.qc_pass || 0), 0);
  const agg = sp.filter(s => s.aggregated);
  header('Loganome: public RNA-seq across vertebrates',
    `Bulk RNA-seq runs of ${sp.length} vertebrate species, aligned from Logan unitigs. ${exclNote(S.excluded)}`,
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
        <div class="key"><span><i style="background:var(--pass)"></i>Pass QC</span><span><i style="background:var(--fail)"></i>Fail QC</span><span><i style="background:var(--quiet);opacity:.45"></i>Not yet summarised</span></div>
        <div class="bars">${bars}</div></section>
      <section><h2>Tissue groups</h2><div class="scroll"><table><thead><tr><th>Group</th><th class="n">Runs passing QC</th><th class="n">Species</th></tr></thead>
        <tbody>${(S.groups || []).slice(0, 30).map(t => `<tr><td>${esc(t.group)}</td><td class="n">${fmt(t.pass)}</td><td class="n">${t.species}</td></tr>`).join('')}</tbody></table></div>
        <p class="note">Free-text BioSample labels (tissue, else cell type, else source name) mapped to UBERON and Cell Ontology terms, then rolled up to broad groups through the ontology's is_a and part_of relations.</p></section>
    </div>
    ${heat(agg)}
    <section id="species" style="margin-top:32px"><h2>Species</h2><div class="scroll"><table><thead><tr><th>Species</th><th>Group</th><th class="n">Runs</th><th class="n">Pass QC</th><th class="n">BioProjects</th><th class="n">Tissue labels</th><th>Assembly</th></tr></thead><tbody>${rows}</tbody></table></div></section>
    ${about()}`;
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
  return `Not shown: ${fmt(n)} runs from projects of other assays submitted as RNA-seq (${ex.map(e => `${e.assay} ${fmt(e.runs)}`).join(', ')}).`;
}

function about() {
  return `<section id="about" style="margin-top:32px"><h2>About</h2><p style="max-width:75ch">Each run's Logan unitigs were aligned to its species' Ensembl genome without annotation (minimap2 for unitigs of at least 100 bp, STAR for shorter ones). Junction weights are summed k-mer abundance. Expression for the embedding is the per-gene sum of junction weights (log CPM, 2,000 most variable genes, PCA then UMAP), computed on runs passing QC. QC flags: under 30% of abundance-weighted sequence aligned, under 1,000 annotated introns detected with weight at least 5, or annotated junction weight per aligned base under a tenth of the species median. Junction counts and the annotated fraction are not used, because annotation-free alignment of short unitigs produces spurious junctions. Runs from BioProjects whose title or description identifies another assay (single-cell, 3′-end, targeted panels, ribosome profiling, spatial, small RNA, metatranscriptomics, immune repertoires), or that were assigned manually, are excluded from all summaries.</p></section>`;
}

async function species(prod) {
  const s = S.species.find(x => x.prod === prod);
  if (!s) { overview(); return; }
  header(s.name, `${s.common || ''}${s.common ? ' · ' : ''}${s.assembly}. ${s.aggregated ? exclNote(s.excluded) : 'Summaries for this species are still being computed.'}`,
    [[fmt(s.runs), 'runs'], [s.aggregated ? pct(s.qc_pass, s.runs) : '–', 'pass QC'], [fmt(s.bioprojects), 'BioProjects'], [s.aggregated ? fmt(s.tissues_labelled) : '–', 'tissue labels']]);
  if (!s.aggregated) { view.innerHTML = `<p><a href="#overview">Back to overview</a></p>${about()}`; return; }
  view.innerHTML = `<p class="load" id="prog">Loading runs…</p>`;
  if (!cache[prod]) cache[prod] = await getJSON(`${DATA}sp_${prod}.json`, n => { const p = document.getElementById('prog'); if (p) p.textContent = `Loading runs… ${(n / 1e6).toFixed(1)} MB`; });
  const R = cache[prod];
  const tis = s.tissue_top.map(t => t.tissue).filter(t => t !== 'unknown');  // unknown is drawn grey with other
  view.innerHTML = `
    <div class="row two">
      <section><h2>Expression map</h2>
        <div class="ctl"><label for="col">Colour by</label><select id="col"><option value="g">Tissue group</option><option value="t">Tissue label</option><option value="s">Sample type</option><option value="p">BioProject</option><option value="a">Fraction aligned</option><option value="j">Annotated introns (weight ≥ 5)</option></select>
          <input id="q" placeholder="Find run or tissue" aria-label="Find run or tissue"></div>
        <div class="umap"><canvas id="cv"></canvas><div class="tip" id="tip"></div></div>
        <div class="legend" id="leg"></div>
        <p class="note">${fmt(R.filter(r => r.x !== null).length)} runs passing QC; each point is a run.</p></section>
      <section><h2>Tissue groups</h2><div class="scroll" style="max-height:300px;overflow-y:auto"><table><thead><tr><th>Group</th><th class="n">Runs</th><th class="n">Pass</th></tr></thead>
        <tbody>${(s.groups || []).map(t => `<tr><td>${esc(t.group)}</td><td class="n">${fmt(t.runs)}</td><td class="n">${fmt(t.pass)}</td></tr>`).join('')}</tbody></table></div>
        <h2 style="margin-top:20px">Tissue labels</h2><div class="scroll" style="max-height:400px;overflow-y:auto"><table><thead><tr><th>Tissue</th><th class="n">Runs</th><th class="n">Pass</th><th class="n">Projects</th></tr></thead>
        <tbody>${s.tissue_top.map(t => `<tr><td>${esc(t.tissue)}</td><td class="n">${fmt(t.runs)}</td><td class="n">${fmt(t.pass)}</td><td class="n">${fmt(t.bioprojects)}</td></tr>`).join('')}</tbody></table></div></section>
    </div>
    <section style="margin-top:28px"><h2>Quality control</h2><div class="hist">${s.flags.map(f => `<div class="panel flag"><b>${fmt(f.n)}</b>${esc(f.label)}</div>`).join('')}</div></section>
    <p style="margin-top:24px"><a href="#gb-${slug(prod)}">Genome browser</a> · <a href="#overview">Back to overview</a></p>`;
  const grp = (s.groups || []).map(t => t.group).filter(g => g !== 'no label' && g !== 'unmapped');
  const st = (s.sample_types || []).map(t => t.type).filter(t => t !== 'unknown');
  umap(R, { t: tis, g: grp, s: st });
}

function umap(R, cats) {
  const cv = document.getElementById('cv'), tip = document.getElementById('tip'), sel = document.getElementById('col'), q = document.getElementById('q');
  const pts = R.filter(r => r.x !== null);
  const xs = pts.map(r => r.x), ys = pts.map(r => r.y);
  const x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys);
  const projCount = {}; pts.forEach(r => projCount[r.p] = (projCount[r.p] || 0) + 1);
  const projTop = Object.entries(projCount).sort((a, b) => b[1] - a[1]).slice(0, PAL.length).map(e => e[0]);
  let px = [];
  const colour = r => {
    const m = sel.value;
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
    const rad = pts.length > 20000 ? 1.4 : pts.length > 3000 ? 2 : 3;
    px = pts.map(r => [sx(r.x), sy(r.y), r]);
    g.globalAlpha = term ? 0.15 : 0.75;
    for (const [X, Y, r] of px) { g.fillStyle = colour(r); g.fillRect(X - rad / 2, Y - rad / 2, rad, rad); }
    if (term) {
      g.globalAlpha = 1;
      for (const [X, Y, r] of px) if (r.acc.toLowerCase().includes(term) || r.t.toLowerCase().includes(term) || (r.g || '').includes(term) || (r.o || '').toLowerCase().includes(term)) { g.fillStyle = colour(r); g.beginPath(); g.arc(X, Y, rad + 1.5, 0, 7); g.fill(); }
    }
    const leg = document.getElementById('leg');
    if (cats[sel.value]) leg.innerHTML = cats[sel.value].slice(0, PAL.length).map((t, i) => `<span><i style="background:${PAL[i]}"></i>${esc(t)}</span>`).join('') + `<span><i style="background:${OTHER}"></i>other / unlabelled</span>`;
    else if (sel.value === 'p') leg.innerHTML = projTop.map((p, i) => `<span><i style="background:${PAL[i]}"></i>${esc(p)}</span>`).join('') + `<span><i style="background:${OTHER}"></i>other</span>`;
    else leg.innerHTML = `<span><i style="background:hsl(225,70%,55%)"></i>low</span><span><i style="background:hsl(0,70%,45%)"></i>high</span>`;
  };
  cv.addEventListener('mousemove', e => {
    const b = cv.getBoundingClientRect(), X = e.clientX - b.left, Y = e.clientY - b.top;
    let best = null, bd = 64;
    for (const p of px) { const dd = (p[0] - X) ** 2 + (p[1] - Y) ** 2; if (dd < bd) { bd = dd; best = p[2]; } }
    if (!best) { tip.style.display = 'none'; return; }
    tip.textContent = `${best.acc} · ${best.t}${best.o && best.o !== best.t ? ' → ' + best.o : ''} · ${best.p} · ${Math.round(100 * best.a)}% aligned`;
    tip.style.display = 'block'; tip.style.left = Math.min(X + 12, b.width - 270) + 'px'; tip.style.top = (Y + 12) + 'px';
  });
  cv.addEventListener('mouseleave', () => { tip.style.display = 'none'; });
  sel.addEventListener('change', draw); q.addEventListener('input', draw);
  const ro = new ResizeObserver(draw); ro.observe(cv);
}

// ---------------------------------------------------------------- genome browser
let igvLoad = null, gbBrowser = null;
const loadIgv = () => igvLoad || (igvLoad = new Promise((ok, bad) => {
  const sc = document.createElement('script'); sc.src = IGV_JS; sc.onload = ok; sc.onerror = () => bad(new Error('igv.js did not load')); document.head.appendChild(sc);
}));

function browserIndex() {
  header('Genome browser', 'Average coverage and splice junctions of bulk runs, by species, tissue group and expression cluster. Choose a species.', []);
  view.innerHTML = `<div class="gbsp">${S.species.filter(s => s.aggregated).map(s => `<a class="panel" href="#gb-${slug(s.prod)}"><i>${esc(s.name)}</i><span>${esc(s.common || '')} · ${fmt(s.qc_pass)} runs</span></a>`).join('')}</div>`;
}

function profileTrack(base, p, color) {
  const t = {type: 'merged', name: `${p.name} (${p.n_runs} runs)`, height: 110, order: 10 + p.id, pid: p.id, tracks: []};
  if (p.coverage) t.tracks.push({type: 'wig', format: 'bigwig', url: base + p.coverage, color, autoscaleGroup: document.getElementById('gbscale')?.checked ? 'cov' : undefined});
  if (p.junctions) t.tracks.push({type: 'spliceJunctions', format: 'bed', url: base + p.junctions, indexURL: base + p.junctions + '.tbi',
    colorBy: 'strand', thicknessBasedOn: 'numUniqueReads', bounceHeightBasedOn: 'thickness', labelUniqueReadCount: true,
    labelMultiMappedReadCount: false, minUniquelyMappedReads: Number(document.getElementById('gbmin')?.value || 1)});
  return t;
}

async function genomeBrowser(prod) {
  const s = S.species.find(x => x.prod === prod);
  if (!s) { browserIndex(); return; }
  header(`${s.name}: genome browser`, 'Mean coverage (bigWig) and splice junctions (arcs, labelled with depth) per profile, in units of depth per 10 Gbases aligned. Profiles are tissue groups of bulk runs passing QC, split into expression clusters when large, with outlier runs removed.', []);
  if (!PUBLIC && location.protocol !== 'http:') {
    view.innerHTML = `<p>The genome browser loads its tracks from Hugging Face and runs on the public site, <a href="https://daklab.org/loganome/#gb-${slug(prod)}">daklab.org/loganome</a>.</p>`;
    return;
  }
  view.innerHTML = `<p class="load" id="prog">Loading browser…</p>`;
  const base = `${GB}${prod}/`;
  let man, genes;
  try { [man] = await Promise.all([getJSON(base + 'manifest.json'), loadIgv()]); }
  catch (e) { view.innerHTML = `<p>Could not load the browser: ${esc(e.message)}</p>`; return; }
  const byGroup = {};
  man.profiles.filter(p => p.coverage).forEach(p => (byGroup[p.tissue_group] = byGroup[p.tissue_group] || []).push(p));
  const groups = Object.keys(byGroup).sort();
  const big = man.profiles.filter(p => p.coverage).sort((a, b) => b.n_runs - a.n_runs);
  const def = []; const seen = new Set();
  for (const p of big) { if (!seen.has(p.tissue_group)) { def.push(p.id); seen.add(p.tissue_group); } if (def.length >= 4) break; }
  view.innerHTML = `
    <div class="ctl gbctl"><label for="gbq">Gene or locus</label><input id="gbq" placeholder="e.g. ACTB or 1:1000000-1100000" aria-label="Gene or locus">
      <button id="gbgo" type="button">Go</button>
      <label><input type="checkbox" id="gbscale"> Same coverage scale</label>
      <label for="gbmin">Min junction depth</label><input id="gbmin" type="number" min="1" value="1" style="width:5em">
      <a href="#sp-${slug(prod)}">Species summary</a></div>
    <div class="gbwrap"><aside class="gbpick" aria-label="Profiles">${groups.map(g => `<details ${byGroup[g].some(p => def.includes(p.id)) ? 'open' : ''}><summary>${esc(g)} <span>${byGroup[g].length}</span></summary>
      ${byGroup[g].map(p => `<label title="${esc(p.name)}"><input type="checkbox" data-id="${p.id}" ${def.includes(p.id) ? 'checked' : ''}> ${esc(p.name.replace(/^[^:]*: /, ''))} <span>${p.n_runs}</span></label>`).join('')}</details>`).join('')}</aside>
      <div id="igv" class="gbigv"></div></div>
    <p class="note">${man.profiles.length} profiles from ${fmt(man.profiles.reduce((a, p) => a + p.n_runs, 0))} runs (${fmt(man.profiles.reduce((a, p) => a + p.n_outliers, 0))} outlier runs removed). Data: <a href="https://huggingface.co/datasets/Knowles-Lab/loganome/tree/main/browser/${prod}">Hugging Face</a>.</p>`;
  const color = id => PAL[id % PAL.length];
  if (gbBrowser) { igv.removeBrowser(gbBrowser); gbBrowser = null; }
  gbBrowser = await igv.createBrowser(document.getElementById('igv'), {
    reference: {id: prod, name: s.name, twoBitURL: base + 'genome.2bit', chromSizesURL: base + 'chrom.sizes'},
    locus: man.default_locus, showSampleNames: false,
    tracks: [{name: 'Genes', type: 'annotation', format: 'gtf', url: base + 'genes.gtf.gz', indexURL: base + 'genes.gtf.gz.tbi',
              displayMode: 'EXPANDED', visibilityWindow: 3000000, height: 120, order: 1, nameField: 'gene_name'},
             ...def.map(id => profileTrack(base, man.profiles.find(p => p.id === id), color(id)))]});
  const go = async () => {
    const q = document.getElementById('gbq').value.trim(); if (!q) return;
    if (!genes) { try { genes = await getJSON(base + 'genes.json'); } catch (e) { genes = {}; } }
    const loc = genes[q.toUpperCase()] || genes[q] || q;
    try { await gbBrowser.search(loc); } catch (e) { document.getElementById('gbq').setCustomValidity('Not found'); document.getElementById('gbq').reportValidity(); }
  };
  document.getElementById('gbgo').addEventListener('click', go);
  document.getElementById('gbq').addEventListener('keydown', e => { document.getElementById('gbq').setCustomValidity(''); if (e.key === 'Enter') go(); });
  const reload = () => {
    for (const t of gbBrowser.trackViews.map(v => v.track).filter(t => t.type === 'merged')) gbBrowser.removeTrack(t);
    for (const cb of view.querySelectorAll('.gbpick input:checked')) { const p = man.profiles.find(x => x.id === Number(cb.dataset.id)); gbBrowser.loadTrack(profileTrack(base, p, color(p.id))); }
  };
  view.querySelectorAll('.gbpick input').forEach(cb => cb.addEventListener('change', () => {
    const p = man.profiles.find(x => x.id === Number(cb.dataset.id));
    if (cb.checked) gbBrowser.loadTrack(profileTrack(base, p, color(p.id)));
    else { const t = gbBrowser.trackViews.map(v => v.track).find(t => t.type === 'merged' && t.config?.pid === p.id); if (t) gbBrowser.removeTrack(t); }
  }));
  document.getElementById('gbscale').addEventListener('change', reload);
  document.getElementById('gbmin').addEventListener('change', reload);
}

function route() {
  const h = location.hash.slice(1);
  if (h.startsWith('sp-')) species(h.slice(3).replace(/-/g, '_'));
  else if (h.startsWith('gb-')) genomeBrowser(h.slice(3).replace(/-/g, '_'));
  else if (h === 'browser') browserIndex();
  else { overview(); if (h === 'species' || h === 'about') document.getElementById(h)?.scrollIntoView(); }
}

getJSON(DATA + 'summary.json').then(d => { S = d; route(); window.addEventListener('hashchange', route); })
  .catch(e => { view.innerHTML = `<p>Could not load data: ${esc(e.message)}</p>`; });
}
