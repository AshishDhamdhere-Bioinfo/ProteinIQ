let currentResult = null;
let currentAnalysisId = null;
let familyChart = null, ssChart = null, hydroChart = null, compChart = null;

const EXAMPLES = {
  fasta: `>P04637|P53_HUMAN Cellular tumor antigen p53\nMEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGPDEAPRMPEAAPPVAPAPAAPTPAAPAPAPSWPLSSS`,
  pdb: `ATOM      1  N   MET A   1       8.902  -5.224  -0.302  1.00 20.00           N\nATOM      2  CA  MET A   1       8.130  -4.055   0.180  1.00 20.00           C\nATOM      3  C   MET A   1       6.727  -4.256   0.739  1.00 20.00           C`
};

function loadExample(type) {
  switchInput('paste', document.querySelector('.itab:first-child'));
  document.getElementById('seq-input').value = EXAMPLES[type];
  updateSeqMeta(EXAMPLES[type]);
}

function switchInput(mode, el) {
  document.querySelectorAll('.itab').forEach(t => t.classList.remove('active'));
  el.classList.add('active');
  document.getElementById('inp-paste').style.display = mode === 'paste' ? '' : 'none';
  document.getElementById('inp-upload').style.display = mode === 'upload' ? '' : 'none';
}

document.getElementById('seq-input').addEventListener('input', function() { updateSeqMeta(this.value); });

function updateSeqMeta(val) {
  const cleaned = val.replace(/[^ACDEFGHIKLMNPQRSTVWY]/gi, '');
  const el = document.getElementById('seq-meta');
  if (!cleaned) { el.textContent = 'No sequence entered'; return; }
  el.textContent = `${cleaned.length} amino acids · ~${(cleaned.length * 110 / 1000).toFixed(1)} kDa estimated`;
}

function handleFile(input) {
  const file = input.files[0];
  if (file) document.getElementById('file-name').textContent = `✓ ${file.name} (${(file.size/1024).toFixed(1)} KB)`;
}

function handleDrop(e) {
  e.preventDefault();
  const file = e.dataTransfer.files[0];
  if (file) {
    const dt = new DataTransfer();
    dt.items.add(file);
    document.getElementById('file-inp').files = dt.files;
    handleFile(document.getElementById('file-inp'));
  }
}

function showTab(name) {
  ['input','history'].forEach(t => {
    document.getElementById(`tab-${t}`).style.display = t === name ? '' : 'none';
    const navEl = document.getElementById(`nav-${t}`);
    if (navEl) navEl.classList.toggle('active', t === name);
  });
  if (name === 'history') loadHistory();
}

function showRTab(name, el) {
  document.querySelectorAll('.rtab-content').forEach(c => c.style.display = 'none');
  document.querySelectorAll('.rtab').forEach(t => t.classList.remove('active'));
  document.getElementById(`rtab-${name}`).style.display = '';
  el.classList.add('active');
  if (name === 'structure') drawMock3D();
}

async function analyze() {
  const btn = document.getElementById('analyze-btn');
  const btnText = document.getElementById('btn-text');
  const spinner = document.getElementById('btn-spinner');
  const fileInput = document.getElementById('file-inp');
  const seqInput = document.getElementById('seq-input').value.trim();
  if (!seqInput && (!fileInput.files || !fileInput.files[0])) {
    showNotif('Please enter a sequence or upload a file', 'error'); return;
  }
  btnText.textContent = 'Analyzing...'; spinner.style.display = ''; btn.disabled = true;
  const formData = new FormData();
  if (fileInput.files && fileInput.files[0]) formData.append('file', fileInput.files[0]);
  if (seqInput) formData.append('sequence', seqInput);
  try {
    const resp = await fetch('/analyze', { method: 'POST', body: formData });
    const data = await resp.json();
    if (data.error) { showNotif(data.error, 'error'); return; }
    currentResult = data;
    currentAnalysisId = data.analysis_id;
    renderResults(data);
  } catch (e) {
    showNotif('Analysis failed. Please check your input.', 'error');
  } finally {
    btnText.textContent = 'Run Analysis'; spinner.style.display = 'none'; btn.disabled = false;
  }
}

function renderResults(d) {
  document.getElementById('results').style.display = '';
  document.getElementById('results').scrollIntoView({ behavior: 'smooth', block: 'start' });
  const f = d.function_prediction, p = d.physicochemical;
  document.getElementById('res-family').textContent = f.predicted_family;
  document.getElementById('res-confidence').textContent = `${f.confidence.toFixed(1)}% confidence`;
  document.getElementById('res-length').textContent = d.length.toLocaleString();
  document.getElementById('res-mw').textContent = (p.molecular_weight / 1000).toFixed(2) + ' kDa';
  document.getElementById('res-pi').textContent = p.isoelectric_point;
  document.getElementById('res-gravy').textContent = p.gravy_score;
  setTimeout(() => {
    renderFamilyChart(f.family_scores);
    renderSSChart(d.secondary_structure);
    renderHydroChart(d.hydrophobicity_profile);
    renderCompChart(d.composition);
  }, 50);
  renderProps(p);
  renderFuncAnnotation(f);
  renderMotifs(d.motifs, d.active_sites);
  renderSeqMap(d.sequence);
  renderLigands(d.ligand_interactions);
  renderTM(d.transmembrane_regions);
  document.getElementById('blast-table').innerHTML = '<p style="color:var(--text3);font-size:13px;padding:12px;">Click "BLAST Search" to find similar proteins.</p>';
}

function renderFamilyChart(scores) {
  if (familyChart) familyChart.destroy();
  const ctx = document.getElementById('family-chart').getContext('2d');
  const labels = Object.keys(scores), values = Object.values(scores);
  familyChart = new Chart(ctx, {
    type: 'bar',
    data: { labels, datasets: [{ data: values, backgroundColor: values.map((_,i) => i===0?'rgba(0,212,170,0.8)':'rgba(0,212,170,0.2)'), borderColor: values.map((_,i) => i===0?'#00D4AA':'#1E3354'), borderWidth: 1, borderRadius: 4 }] },
    options: { responsive: true, indexAxis: 'y', plugins: { legend: { display: false } }, scales: { x: { grid:{color:'#1E3354'}, ticks:{color:'#8BA6CC',font:{family:'IBM Plex Mono',size:10}}, max:100 }, y: { grid:{display:false}, ticks:{color:'#8BA6CC',font:{family:'IBM Plex Mono',size:10}} } } }
  });
}

function renderSSChart(ss) {
  if (ssChart) ssChart.destroy();
  const ctx = document.getElementById('ss-chart').getContext('2d');
  ssChart = new Chart(ctx, {
    type: 'doughnut',
    data: { labels:['α-Helix','β-Sheet','Random Coil'], datasets:[{ data:[ss.helix,ss.sheet,ss.coil], backgroundColor:['#00D4AA','#3B82F6','#6B7280'], borderColor:'#0F1D33', borderWidth:3 }] },
    options: { responsive:true, cutout:'65%', plugins:{legend:{display:false}} }
  });
  const colors = ['#00D4AA','#3B82F6','#6B7280'];
  document.getElementById('ss-legend').innerHTML = [['α-Helix',ss.helix],['β-Sheet',ss.sheet],['Coil',ss.coil]].map((l,i) => `<div class="ss-item"><div class="ss-swatch" style="background:${colors[i]}"></div>${l[0]}: <strong style="color:var(--text)">${l[1]}%</strong></div>`).join('');
}

function renderHydroChart(profile) {
  if (hydroChart) hydroChart.destroy();
  const ctx = document.getElementById('hydro-chart').getContext('2d');
  hydroChart = new Chart(ctx, {
    type: 'line',
    data: { labels: profile.map((_,i)=>i+1), datasets: [{ data:profile, borderColor:'#00D4AA', borderWidth:1.5, backgroundColor:'rgba(0,212,170,0.05)', fill:true, pointRadius:0, tension:0.3 }, { data:profile.map(()=>1.6), borderColor:'rgba(239,68,68,0.5)', borderWidth:1, borderDash:[4,4], pointRadius:0, fill:false }] },
    options: { responsive:true, plugins:{legend:{display:false}}, scales:{ x:{grid:{color:'#1E3354'},ticks:{color:'#8BA6CC',font:{size:9},maxTicksLimit:10}}, y:{grid:{color:'#1E3354'},ticks:{color:'#8BA6CC',font:{size:9}}} } }
  });
}

function renderCompChart(comp) {
  if (compChart) compChart.destroy();
  const ctx = document.getElementById('comp-chart').getContext('2d');
  const aas = Object.keys(comp).sort((a,b)=>comp[b]-comp[a]).slice(0,15);
  compChart = new Chart(ctx, {
    type:'bar',
    data:{ labels:aas, datasets:[{data:aas.map(a=>comp[a]), backgroundColor:'rgba(59,130,246,0.7)', borderRadius:3}] },
    options:{ responsive:true, plugins:{legend:{display:false}}, scales:{ x:{grid:{display:false},ticks:{color:'#8BA6CC',font:{family:'IBM Plex Mono',size:10}}}, y:{grid:{color:'#1E3354'},ticks:{color:'#8BA6CC',font:{size:10}}} } }
  });
}

function renderProps(p) {
  document.getElementById('props-grid').innerHTML = [
    ['Mol. Weight',`${(p.molecular_weight/1000).toFixed(2)} kDa`],
    ['pI',p.isoelectric_point],['GRAVY',p.gravy_score],
    ['Instability Idx',p.instability_index],['Aliphatic Idx',p.aliphatic_index],
    ['Net Charge pH7',p.net_charge_ph7],
    ['Ext. Coefficient',`${p.extinction_coefficient?.toLocaleString()} M⁻¹cm⁻¹`],
  ].map(([l,v])=>`<div class="prop-item"><div class="prop-label">${l}</div><div class="prop-value">${v}</div></div>`).join('');
}

function renderFuncAnnotation(f) {
  let html = [
    ['Location', f.subcellular_location],
    ['Membrane Protein', f.is_membrane_protein?'<span class="badge badge-yes">Yes</span>':'<span class="badge badge-no">No</span>'],
    ['Secreted', f.is_secreted?'<span class="badge badge-yes">Yes</span>':'<span class="badge badge-no">No</span>'],
    ['Keywords', (f.keywords||[]).map(k=>`<span class="go-tag">${k}</span>`).join('')],
  ].map(([k,v])=>`<div class="annot-row"><span class="annot-key">${k}</span><span class="annot-val">${v}</span></div>`).join('');
  if (f.go_terms?.length) html += `<div style="margin-top:10px;"><div class="annot-key" style="margin-bottom:6px;">GO Terms</div><div>${f.go_terms.map(g=>`<span class="go-tag">${g[0]}: ${g[1]}</span>`).join('')}</div></div>`;
  document.getElementById('func-annotation').innerHTML = html;
}

function renderMotifs(motifs, sites) {
  const el = document.getElementById('motifs-list');
  el.innerHTML = motifs?.length ? motifs.map(m=>`<div class="motif-card"><div style="flex:1"><div class="motif-name">${m.name}</div><div class="motif-pos">Position: ${m.position}</div><div class="conf-bar"><div class="conf-fill" style="width:${m.confidence}%"></div></div></div><div class="motif-conf" style="color:var(--teal)">${m.confidence}%</div></div>`).join('') : '<p style="color:var(--text3)">No significant motifs detected.</p>';
  const sel = document.getElementById('active-sites-list');
  sel.innerHTML = sites?.length ? sites.map(s=>`<div class="site-card"><div class="site-name">${s.residue}</div><div class="site-pos">Positions: ${s.positions}</div><div class="site-func">${s.function}</div></div>`).join('') : '<p style="color:var(--text3)">No active sites predicted.</p>';
}

const AA_COLORS = { H:'#818CF8', K:'#60A5FA', R:'#60A5FA', D:'#EF4444', E:'#EF4444', C:'#F59E0B', W:'#00D4AA', Y:'#00D4AA', F:'#00D4AA', G:'#9CA3AF', P:'#9CA3AF' };

function renderSeqMap(seq) {
  if (!seq) return;
  let html = '';
  for (let i = 0; i < Math.min(seq.length, 300); i++) {
    const aa = seq[i];
    html += `<span style="color:${AA_COLORS[aa]||'#E2EBF8'}" title="${aa}${i+1}">${aa}</span>`;
  }
  if (seq.length > 300) html += `<span style="color:var(--text3)"> ...+${seq.length-300} more</span>`;
  document.getElementById('seq-map').innerHTML = html;
}

function renderLigands(ligands) {
  const el = document.getElementById('ligands-list');
  el.innerHTML = ligands?.length ? ligands.map(l=>`<div class="ligand-row"><div><div class="ligand-name">${l.name}</div><div class="ligand-meta"><div class="ligand-tag">Binding: <span>${l.binding_type}</span></div><div class="ligand-tag">Affinity: <span>${l.affinity_estimate}</span></div></div></div><div class="score-circle" style="border-color:${l.score>0.7?'var(--teal)':l.score>0.5?'var(--gold)':'#6B7280'}"><div class="score-num" style="color:${l.score>0.7?'var(--teal)':l.score>0.5?'var(--gold)':'#9CA3AF'}">${l.score.toFixed(2)}</div><div class="score-lbl">score</div></div></div>`).join('') : '<p style="color:var(--text3)">No ligands predicted.</p>';
}

function renderTM(regions) {
  const el = document.getElementById('tm-regions');
  el.innerHTML = regions?.length ? regions.map((r,i)=>`<div class="tm-card"><div><div style="font-size:11px;color:var(--text3);margin-bottom:2px;">TM Helix ${i+1}</div><div class="tm-span">Residues ${r.start} – ${r.end}</div></div><div class="tm-score">Hydrophobicity: ${r.score}</div></div>`).join('') : '<p class="no-tm">No transmembrane regions predicted.</p>';
}

async function runBlast() {
  if (!currentResult) return;
  showNotif('Running BLAST against UniProtKB/Swiss-Prot...', 'info');
  try {
    const resp = await fetch('/blast', { method:'POST', headers:{'Content-Type':'application/json'}, body:JSON.stringify({sequence:currentResult.sequence}) });
    const data = await resp.json();
    document.getElementById('blast-meta').textContent = `Database: ${data.database} · ${data.total_hits} total hits`;
    document.getElementById('blast-table').innerHTML = data.hits?.length ? `<table class="blast-table"><thead><tr><th>Accession</th><th>Description</th><th>Organism</th><th>Identity</th><th>E-value</th><th>Score</th></tr></thead><tbody>${data.hits.map(h=>`<tr><td><span class="blast-acc">${h.accession}</span></td><td>${h.description}</td><td style="color:var(--text3);font-size:11px;font-style:italic">${h.organism}</td><td><span class="blast-pct" style="color:${h.identity>80?'var(--teal)':h.identity>50?'var(--gold)':'#9CA3AF'}">${h.identity}%</span></td><td><span class="blast-eval">${h.evalue}</span></td><td><span style="font-family:var(--mono);font-size:12px">${h.score}</span></td></tr>`).join('')}</tbody></table>` : '<p style="color:var(--text3)">No hits found.</p>';
    document.querySelectorAll('.rtab').forEach((t,i) => t.classList.toggle('active', i===4));
    document.querySelectorAll('.rtab-content').forEach(c => c.style.display = 'none');
    document.getElementById('rtab-blast-results').style.display = '';
  } catch(e) { showNotif('BLAST search failed.','error'); }
}

async function downloadReport() {
  if (!currentAnalysisId) return;
  showNotif('Generating PDF report...','info');
  window.open(`/download_report/${currentAnalysisId}`, '_blank');
}

async function loadHistory() {
  const el = document.getElementById('history-list');
  try {
    const resp = await fetch('/history');
    const data = await resp.json();
    el.innerHTML = data.length ? data.map(h=>`<div class="history-item"><div><span class="history-id">#${h.id}</span><span class="history-seq" style="margin-left:12px;">${h.sequence}</span></div><span class="history-date">${new Date(h.created_at).toLocaleDateString()}</span></div>`).join('') : '<p style="color:var(--text3);padding:12px;">No analyses yet.</p>';
  } catch { el.innerHTML = '<p style="color:var(--red)">Failed to load history.</p>'; }
}

function drawMock3D() {
  const canvas = document.getElementById('mock-3d');
  if (!canvas) return;
  const ctx = canvas.getContext('2d');
  canvas.width = canvas.offsetWidth || 560; canvas.height = 280;
  ctx.fillStyle = '#0D1B2E'; ctx.fillRect(0,0,canvas.width,canvas.height);
  const cx = canvas.width/2, cy = canvas.height/2;
  const seq = currentResult?.sequence || 'MKTIIALSYIFCLVFADYK';
  const n = Math.min(seq.length, 60);
  for (let i = 0; i < n-1; i++) {
    const t1=i/n, t2=(i+1)/n;
    const a1=t1*Math.PI*6, a2=t2*Math.PI*6;
    const r1=40+t1*80, r2=40+t2*80;
    const z1=Math.sin(t1*Math.PI*4)*30, z2=Math.sin(t2*Math.PI*4)*30;
    const x1=cx+Math.cos(a1)*r1, y1=cy+Math.sin(a1)*r1*0.5+z1;
    const x2=cx+Math.cos(a2)*r2, y2=cy+Math.sin(a2)*r2*0.5+z2;
    const aa = seq[i];
    let color = '#00D4AA44';
    if ('KRH'.includes(aa)) color='#3B82F688'; else if ('DE'.includes(aa)) color='#EF444488'; else if ('ILVM'.includes(aa)) color='#F59E0B88'; else if (aa==='C') color='#A78BFA88';
    ctx.strokeStyle=color; ctx.lineWidth=2.5; ctx.beginPath(); ctx.moveTo(x1,y1); ctx.lineTo(x2,y2); ctx.stroke();
    ctx.fillStyle=color.replace('88','CC'); ctx.beginPath(); ctx.arc(x1,y1,3,0,Math.PI*2); ctx.fill();
  }
  ctx.fillStyle='#8BA6CC'; ctx.font='11px IBM Plex Mono';
  ctx.fillText('Schematic backbone — Upload PDB for full 3D view', 12, canvas.height-10);
}

function showNotif(msg, type='info') {
  const existing = document.getElementById('notif');
  if (existing) existing.remove();
  const el = document.createElement('div');
  el.id = 'notif';
  el.style.cssText = `position:fixed;bottom:24px;right:24px;padding:12px 20px;border-radius:8px;font-size:13px;font-family:sans-serif;z-index:999;max-width:320px;border:1px solid;`;
  el.style.background = type==='error'?'#1A0A0A':'#0A1F1A';
  el.style.borderColor = type==='error'?'#EF4444':'rgba(0,212,170,0.4)';
  el.style.color = type==='error'?'#FCA5A5':'#00D4AA';
  el.textContent = msg;
  document.body.appendChild(el);
  setTimeout(()=>el.remove(), 3000);
}

