/* ChromoSort assembly investigation. One selection owns every evidence request. */
(() => {
  'use strict';
  const $ = id => document.getElementById(id);
  const esc = value => String(value ?? '').replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
  const launch = new URLSearchParams(location.hash.slice(1));
  const token = launch.get('token') || sessionStorage.getItem('chromosort-local-token') || '';
  if(token)sessionStorage.setItem('chromosort-local-token',token);
  history.replaceState(null, '', location.pathname + location.search);
  const state = {sources: [], source: null, unitig: null, node: '', event: null, orientation: '+',
    intervals: [], view: 'connections', rail: 'overview', epoch: 0, request: 0, railRequest:0, graph: null,
    result: null, evidence: [], curation: {}, findings: [], readset: null, copyArgs: null,
    comparison: '', flank:20000, filter:'all', offset:0, overviewGroup:null, overviewOffset:0, importFiles:null, sites: [{position:0,base:'C'},{position:1,base:'T'}], job: null};
  function message(text, error = false) { $('message').textContent = text; $('message').classList.toggle('error', error); }
  const sleep = ms => new Promise(resolve => setTimeout(resolve, ms));
  async function api(operation, args = {}) {
    let response = await fetch('/api/call', {method:'POST', headers:{'Content-Type':'application/json',Authorization:'Bearer '+token}, body:JSON.stringify({operation,arguments:args})});
    let envelope = await response.json();
    if (envelope.job_id) {
      const job = envelope.job_id;
      do { await sleep(350); response = await fetch('/api/jobs/'+encodeURIComponent(job), {headers:{Authorization:'Bearer '+token}}); envelope = await response.json(); } while (envelope.pending);
    }
    if (!envelope.ok) throw new Error(envelope.error?.message || 'The local operation failed.');
    return envelope.result;
  }
  const currentSource = () => state.sources.find(s => s.id === state.source);
  const currentUnitig = () => state.sources.find(s => s.id === state.unitig);
  function invalidate(preserveReads=false) { state.epoch++; state.request++; state.result=null; state.evidence=[]; if(!preserveReads)state.readset=null; state.copyArgs=null; $('evidence').innerHTML='<p class="empty">Selection changed. Run an evidence query for these source intervals.</p>'; }
  function selection() { const source=currentSource(); return {source_id:state.source,source_revision:source?.revision,context_revision:source?.context_revision,node_ids:state.node?[...new Set([state.node,...state.intervals.filter(i=>i.source_id===state.source).map(i=>i.segment)])]:[],intervals:state.intervals.map(i=>{const s=state.sources.find(s=>s.id===i.source_id);return {...i,source_revision:s?.revision,context_revision:s?.context_revision};}),projection:state.projection||null,workspace:{unitig_source_id:state.unitig,comparison_contig:state.comparison,sites:structuredClone(state.sites),flank_bases:state.flank,filter:state.filter,view:state.view},...(state.event?{event_id:state.event}:{})}; }
  function binding() {
    const source=currentSource(), unitig=currentUnitig();
    if (!source || !unitig || source.id===unitig.id) throw new Error('Choose distinct contig and unitig sources from the same sample and declared run.');
    return {source_id:source.id,unitig_source_id:unitig.id,expected_source_revision:source.revision,expected_unitig_source_revision:unitig.revision,expected_context_revision:source.context_revision,expected_unitig_context_revision:unitig.context_revision};
  }
  function sourceOptions(selected, blank=false) { return (blank?'<option value="">Choose source</option>':'')+state.sources.map(s=>`<option value="${esc(s.id)}" ${s.id===selected?'selected':''}>${esc([s.context?.sample_id,s.context?.product,s.name].filter(Boolean).join(' / '))}</option>`).join(''); }
  function header() {
    const source=currentSource(); $('selection-title').textContent=state.node||'Choose an assembly contig';
    $('selection-meta').textContent=source?[source.name,'revision '+source.revision.slice(0,12),state.event?'decision '+state.event:'',state.intervals.length+' selected interval(s)',state.projection?.method||''].filter(Boolean).join(' · '):'';
    $('source-context').textContent=source?([source.context?.sample_id||'Sample undeclared',source.context?.assembly_run_id||'Run undeclared',source.context?.product||'Product undeclared'].join(' · ')):'';
    $('seed').value=state.node; $('orientation').value=state.orientation;
  }
  async function refreshProject() {
    const result=await api('inspect_project'); state.sources=(result.sources||[]).filter(s=>s.mode==='assembly');
    if(!state.sources.some(s=>s.id===state.source)) state.source=state.sources[0]?.id||null;
    if(!state.sources.some(s=>s.id===state.unitig)) state.unitig=state.sources.find(s=>/utg|unitig/i.test(s.context?.product||s.name))?.id||null;
    $('source').innerHTML=sourceOptions(state.source); $('setup-unitig').innerHTML=sourceOptions(state.unitig,true); header();
  }
  async function selectNode(node, options={}) {
    invalidate(); state.node=node; state.projection=options.projection||null; state.event=options.event||null; state.orientation=options.orientation||'+';
    state.intervals=options.intervals||[]; header(); renderControls();
    if(!node||!state.source) return;
    const epoch=state.epoch; message('Loading '+node+' and its physical-end connections…');
    try {
      const graph=await api('query_neighborhood',{source_id:state.source,seed:node,max_nodes:Number($('node-limit').value)||24,max_edges:200});
      if(epoch!==state.epoch)return; state.graph=graph;
      const seed=graph.nodes.find(n=>n.id===node);
      if(!state.intervals.length&&seed?.length)state.intervals=[{source_id:state.source,segment:node,start:0,end:Math.min(2000,Number(seed.length)),orientation:'+'}];
      header(); renderGraph(); renderControls(); if(!options.noEvidence)await runView();return true;
    } catch(error) { if(epoch===state.epoch){$('graph').innerHTML='<p class="empty">'+esc(error.message)+'</p>';message(error.message,true);} }
  }
  function renderGraph() {
    const graph=state.graph;if(!graph)return;const nodes=graph.nodes, W=1000, rowH=52, height=Math.max(145,nodes.length*rowH+30), positions=new Map();
    const max=Math.max(...nodes.map(n=>Number(n.length)||0),1), reverse=state.orientation==='-';
    nodes.forEach((n,i)=>{const width=170+430*Math.sqrt((Number(n.length)||0)/max);positions.set(n.id,{x:260,y:i*rowH+20,width});});
    const ports=(name,side)=>{const p=positions.get(name);return p?{x:p.x+((side==='R')!==reverse?p.width:0),y:p.y+10}:null;};
    const groups=new Map();for(const e of graph.edges||[]){const a={name:e.from,side:e.from_orient==='+'?'R':'L'},b={name:e.to,side:e.to_orient==='+'?'L':'R'};const key=[a.name+':'+a.side,b.name+':'+b.side].sort().join('|');if(!groups.has(key))groups.set(key,{a,b,count:0});groups.get(key).count++;}
    let svg=`<svg viewBox="0 0 ${W} ${height}" role="img" aria-label="Native oriented contig bars and physical end connections"><title>Native ends retained under display reversal; widths use square-root length scaling.</title>`;
    for(const {a,b,count} of groups.values()){const pa=ports(a.name,a.side),pb=ports(b.name,b.side);if(!pa||!pb)continue;const bow=Math.min(pa.x,pb.x)-45;svg+=`<path d="M${pa.x},${pa.y} C${bow},${pa.y} ${bow},${pb.y} ${pb.x},${pb.y}" fill="none" stroke="#a2b8b8" stroke-width="1.6"><title>${esc(a.name+' '+a.side+' ↔ '+b.name+' '+b.side+'; '+count+' original records')}</title></path>`;}
    for(const n of nodes){const p=positions.get(n.id),active=n.id===state.node;svg+=`<g class="node" tabindex="0" role="button" data-node="${esc(n.id)}" aria-label="Investigate ${esc(n.id)}"><text x="8" y="${p.y+14}" font-size="13" fill="#173e43">${esc(n.id)}</text><text x="8" y="${p.y+30}" font-size="10" fill="#617b80">${Number(n.length||0).toLocaleString()} bp · ${n.sequence_available?'sequence':'no sequence'}</text><rect x="${p.x}" y="${p.y}" width="${p.width}" height="20" rx="4" fill="${active?'#087e84':'#d9e8e5'}" stroke="${active?'#087e84':'#b0c7c2'}"/><text x="${p.x+6}" y="${p.y+14}" font-size="11" fill="${active?'white':'#173e43'}">${reverse?'R':'L'}</text><text x="${p.x+p.width-15}" y="${p.y+14}" font-size="11" fill="${active?'white':'#173e43'}">${reverse?'L':'R'}</text><text x="${p.x+p.width/2}" y="${p.y+14}" text-anchor="middle" font-size="16" fill="${active?'white':'#173e43'}">${reverse?'← −':' + →'}</text></g>`;}
    $('graph').innerHTML=svg+'</svg>';$('graph-note').textContent=`${nodes.length} displayed nodes; ${groups.size} physical end connections. ${graph.completeness} view. Bar lengths use square-root scaling. Reciprocal records grouped by native endpoint pair.`;
    if(currentSource()?.topology_available===false)$('graph-note').textContent='FASTA sequence only: topology has not been attached. Zero displayed connections does not establish that this contig is disconnected. Use chromo investigate attach-graph to add verified topology.';
    $('graph').querySelectorAll('[data-node]').forEach(el=>{const act=()=>selectNode(el.dataset.node);el.onclick=act;el.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();act();}};});
  }
  async function rail() {
    const epoch=state.epoch,request=++state.railRequest;document.querySelectorAll('[data-rail]').forEach(b=>b.classList.toggle('active',b.dataset.rail===state.rail));
    try {
      if(state.rail==='overview'){
        if(!state.source){$('navigation').innerHTML='<p>Import an assembly source to begin.</p>';return;}
        const r=await api('query_overview',{source_id:state.source,limit:25,offset:state.overviewOffset,...(state.overviewGroup?{group_id:state.overviewGroup}:{})});if(epoch!==state.epoch||request!==state.railRequest)return;
        $('navigation').innerHTML=`<p class="muted">${r.total_components} components · ${esc(r.reference_status)}</p><label>Reference context<select id="overview-group"><option value="">All components</option>${(r.groups||[]).map(g=>`<option value="${esc(g.id)}" ${g.id===state.overviewGroup?'selected':''}>${esc(g.label)} · ${g.component_count}</option>`).join('')}</select></label><p class="muted">Showing ${state.overviewOffset+1}–${state.overviewOffset+(r.components||[]).length} of ${r.matching_components??r.total_components}</p>`+(r.components||[]).map(c=>`<div class="nav-card"><button data-seed="${esc(c.seed)}">${esc(c.seed||c.id)}</button><div class="muted">${c.node_count} nodes · ${Number(c.total_bases||0).toLocaleString()} bp</div></div>`).join('')+`<div class="toolbar"><button id="overview-prev" ${state.overviewOffset?'':'disabled'}>Previous</button><button id="overview-next" ${r.next_offset===null||r.next_offset===undefined?'disabled':''}>Next</button></div>`;
        $('overview-group').onchange=()=>{state.overviewGroup=$('overview-group').value||null;state.overviewOffset=0;rail();};
        $('overview-prev').onclick=()=>{state.overviewOffset=Math.max(0,state.overviewOffset-25);rail();};
        $('overview-next').onclick=()=>{state.overviewOffset=r.next_offset;rail();};
      }else if(state.rail==='decisions'){
        const r=await api('inspect_curation');if(epoch!==state.epoch||request!==state.railRequest)return;state.curation=r;
        $('navigation').innerHTML=(r.decisions||[]).map(d=>`<div class="nav-card"><button data-seed="${esc(d.target)}" data-event="${esc(d.event_id)}">${esc(d.target)}</button><span class="badge">${esc(d.decision||'pending')}</span><div>${esc(d.action)} · ${esc(d.reason)}</div></div>`).join('')||'<p class="muted">No workflow decisions are bound. Launch with a checked ChromoSort manifest and scan.</p>';
      }else{
        const r=await api('list_findings');if(epoch!==state.epoch||request!==state.railRequest)return;state.findings=r.findings||r;
        $('navigation').innerHTML=state.findings.map((f,i)=>`<div class="nav-card"><button data-finding="${i}">${esc(f.title)}</button><span class="badge">${esc(f.kind)} · ${esc(f.status||'saved')}</span><div class="muted">${esc(f.notes)}</div><button data-review-finding="${i}" ${f.status==='withdrawn'?'disabled':''}>Review finding</button>${f.kind==='proposal'?`<button class="withdraw" data-withdraw="${i}">${f.status==='withdrawn'?'Restore pending':'Withdraw proposal'}</button>`:''}</div>`).join('')||'<p class="muted">No saved findings yet.</p>';
      }
      $('navigation').querySelectorAll('[data-seed]').forEach(b=>b.onclick=()=>{if(b.dataset.event&&state.curation.source_id){state.source=state.curation.source_id;$('source').value=state.source;}selectNode(b.dataset.seed,{event:b.dataset.event});});
      $('navigation').querySelectorAll('[data-finding]').forEach(b=>b.onclick=()=>restoreFinding(state.findings[Number(b.dataset.finding)]));
      $('navigation').querySelectorAll('[data-review-finding]').forEach(b=>b.onclick=safe(()=>openReview(state.findings[Number(b.dataset.reviewFinding)])));
      $('navigation').querySelectorAll('[data-withdraw]').forEach(b=>b.onclick=async()=>{const f=state.findings[Number(b.dataset.withdraw)];try{await api('update_finding',{id:f.id,expected_revision:f.revision,status:f.status==='withdrawn'?'pending':'withdrawn'});await rail();}catch(e){message(e.message,true);}});
    }catch(e){if(epoch===state.epoch){$('navigation').innerHTML='<p class="muted">'+esc(e.message)+'</p>';}}
  }
  async function restoreFinding(f) {
    const s=f.selection,source=state.sources.find(x=>x.id===s.source_id);
    if(!source||source.revision!==s.source_revision||source.context_revision!==s.context_revision){message('Saved source or context revision differs. Reopen the matching source before restoring this landmark.',true);return;}
    for(const interval of s.intervals||[]){const bound=state.sources.find(x=>x.id===(interval.source_id||s.source_id));if(!bound||(interval.source_revision&&bound.revision!==interval.source_revision)||(interval.context_revision!==undefined&&bound.context_revision!==interval.context_revision)){message('Saved comparison source/context differs. Evidence remains a historical snapshot; do not silently upgrade its binding.',true);return;}}
    const w=s.workspace||{};state.unitig=w.unitig_source_id||(s.intervals||[]).find(i=>i.source_id!==s.source_id)?.source_id||state.unitig;state.comparison=w.comparison_contig||'';state.sites=w.sites||state.sites;state.flank=w.flank_bases||20000;state.filter=w.filter||'all';state.view=w.view||state.view;
    state.source=s.source_id;$('source').value=state.source;const pending=selectNode(s.node_ids?.[0]||'',{event:s.event_id,intervals:s.intervals||[],projection:s.projection,noEvidence:true}),restoreEpoch=state.epoch;const restored=await pending;if(!restored||restoreEpoch!==state.epoch||state.source!==s.source_id||state.node!==s.node_ids?.[0])return;
    state.evidence=structuredClone(f.evidence||[]);const saved=state.evidence.at(-1);state.readset=[...state.evidence].reverse().find(e=>e.result?.readset?.reads_sha256)?.result.readset||null;state.copyArgs=[...state.evidence].reverse().find(e=>e.operation==='query_read_copies')?.arguments||null;
    if(saved){state.result=saved;renderResult(saved.operation,saved.result);$('evidence').insertAdjacentHTML('afterbegin','<p class="badge warn">Saved evidence snapshot · '+esc(f.title)+' · rerun to recompute</p>');}message('Restored saved source identities, comparison settings and evidence snapshot.');
  }
  function intervalEditor() {
    return `<details open><summary>Shared native intervals · used by sequence, unitig and read views</summary><div class="table-scroll"><table class="intervals"><thead><tr><th>Source</th><th>Segment</th><th>Start</th><th>End (excluded)</th><th>Strand</th><th></th></tr></thead><tbody>${state.intervals.map((r,i)=>`<tr><td><select data-interval="${i}" data-key="source_id">${sourceOptions(r.source_id)}</select></td><td><input class="segment" data-interval="${i}" data-key="segment" value="${esc(r.segment)}"></td><td><input type="number" min="0" data-interval="${i}" data-key="start" value="${r.start}"></td><td><input type="number" min="1" data-interval="${i}" data-key="end" value="${r.end}"></td><td><select data-interval="${i}" data-key="orientation"><option ${r.orientation!=='-'?'selected':''}>+</option><option ${r.orientation==='-'?'selected':''}>-</option></select></td><td><button data-remove-interval="${i}" aria-label="Remove interval">×</button></td></tr>`).join('')}</tbody></table></div><button id="add-interval">Add comparison interval</button><p class="muted">Dotplots: ≤250,000 bp per row, 6 rows. Local alignment: ≤2,000 bp per row. Original-read hypotheses: matching intervals around one difference, ≤1,000 bp.</p></details>`;
  }
  function renderControls() {
    document.querySelectorAll('[data-view]').forEach(b=>b.classList.toggle('active',b.dataset.view===state.view));
    const v=state.view;let html='';
    if(['sequence','unitigs','reads','copies'].includes(v))html+=intervalEditor();
    if(v==='connections')html+='<div class="toolbar"><button data-op="query_overlaps">Inspect physical connections and verify overlaps</button></div>';
    if(v==='reference')html+='<div class="toolbar"><button data-op="query_reference_evidence">Show linked reference placement</button><label>Reference region (optional)<input id="ref-region" placeholder="Chr:0-100000"></label><button id="query-region">Browse region</button></div>';
    if(v==='sequence')html+='<div class="toolbar"><button data-op="query_sequence_dotplot">Sequence dotplot</button><button data-op="query_selection_alignment">Local alignment</button><button id="crop-local">Crop intervals to 500 bp</button></div>';
    if(['unitigs','reads','copies'].includes(v))html+=`<div class="toolbar"><label>Corresponding unitig source<select id="unitig">${sourceOptions(state.unitig,true)}</select></label>${v==='unitigs'?'<button data-op="query_utg_intervals">Find contributing intervals</button><button data-op="query_unitig_dotplot">Contig ↔ unitig dotplot</button><button data-op="query_unitig_alignment">Local alignment</button>':''}</div>`;
    if(['reads','copies'].includes(v))html+=`<div class="toolbar"><label>Comparison contig<input id="comparison" value="${esc(state.comparison)}" placeholder="Optional third sequence"></label><label>Longer flanks<select id="flank"><option value="20000">20,000 bp</option><option value="5000">5,000 bp</option></select></label>${v==='reads'?'<label>Read subset<select id="flank-filter"><option value="all">All recruited</option><option value="conflicting">Conflicting flanks</option><option value="primary">Primary contig</option><option value="comparison">Comparison contig</option><option value="insufficient">Insufficient evidence</option><option value="unlocalized">Unlocalized</option></select></label><label>Page offset<input id="read-offset" type="number" min="0" value="0"></label><button data-op="query_read_support">Inspect original bases + qualities</button>':''}</div>`;
    if(v==='copies')html+=`<p class="muted">Declare two marker bases in the primary contig’s native coordinates. The conflicting-flank cohort is recomputed across the imported read subset; candidate uniqueness is conditional on the searched products.</p><div class="toolbar">${state.sites.map((s,i)=>`<label>Site ${i+1} position<input id="site-${i}" type="number" min="0" value="${s.position}"></label><label>Base<select id="base-${i}">${['A','C','G','T'].map(b=>`<option ${b===s.base?'selected':''}>${b}</option>`).join('')}</select></label>`).join('')}<button data-op="query_read_copies">Search candidate copies</button><label>Candidate unitig<input id="neighbor-seed" placeholder="Choose a candidate below"></label><button data-op="query_unitig_neighbors">Inspect neighbors</button></div>`;
    $('controls').innerHTML=html;
    $('controls').querySelectorAll('[data-op]').forEach(b=>b.onclick=()=>runOperation(b.dataset.op));
    $('controls').querySelectorAll('[data-interval]').forEach(el=>{el.oninput=()=>{const row=state.intervals[Number(el.dataset.interval)],key=el.dataset.key;row[key]=['start','end'].includes(key)?Number(el.value):el.value;invalidate();header();};el.onchange=el.oninput;});
    $('controls').querySelectorAll('[data-remove-interval]').forEach(b=>b.onclick=()=>{state.intervals.splice(Number(b.dataset.removeInterval),1);invalidate();header();renderControls();});
    if($('add-interval'))$('add-interval').onclick=()=>{state.intervals.push({source_id:state.source,segment:'',start:0,end:500,orientation:'+'});invalidate();renderControls();header();};
    if($('unitig'))$('unitig').onchange=()=>{state.unitig=$('unitig').value;invalidate();};
    if($('comparison'))$('comparison').oninput=()=>{state.comparison=$('comparison').value.trim();invalidate();};if($('comparison'))$('comparison').onchange=$('comparison').oninput;
    for(const [id,key] of [['flank','flank'],['flank-filter','filter'],['read-offset','offset']])if($(id)){
      $(id).value=state[key];$(id).oninput=()=>{state[key]=key==='filter'?$(id).value:Number($(id).value);invalidate(true);};
    }
    state.sites.forEach((site,i)=>{for(const [prefix,key] of [['site-','position'],['base-','base']])if($(prefix+i))$(prefix+i).oninput=()=>{state.sites[i][key]=key==='position'?Number($(prefix+i).value):$(prefix+i).value;invalidate(true);};});
    if($('neighbor-seed'))$('neighbor-seed').oninput=()=>invalidate(true);

    if($('crop-local'))$('crop-local').onclick=()=>{state.intervals.forEach(r=>r.end=Math.min(r.end,r.start+500));invalidate();renderControls();header();};
    if($('query-region'))$('query-region').onclick=()=>{const m=$('ref-region').value.match(/^(.+):(\d+)-(\d+)$/);if(!m){message('Enter reference:start-end using native 0-based coordinates.',true);return;}runOperation('query_reference_evidence',{region:{reference:m[1],start:Number(m[2]),end:Number(m[3])}});};
  }
  function selectedIntervals(withSource,withOrientation=true) {
    if(!state.intervals.length)throw new Error('Select native sequence intervals first.');
    if(state.intervals.some(r=>!r.segment||!Number.isSafeInteger(r.start)||!Number.isSafeInteger(r.end)||r.start<0||r.start>=r.end))throw new Error('Every interval needs a segment and a valid native [start, end).');
    if(!withSource&&state.intervals.some(r=>r.source_id!==state.source))throw new Error('Use the Unitig correspondence tab for comparisons across contig and unitig sources.');
    return state.intervals.map(({source_id,segment,start,end,orientation})=>({...(withSource?{source_id}:{}),segment,start,end,...(withOrientation?{orientation}: {})}));
  }
  function readArgs() {return {...binding(),selections:selectedIntervals(true),...(state.comparison?{comparison_contig:state.comparison,flank_bases:state.flank}:{})};}
  function argsFor(op) {
    if(op==='query_overlaps')return {source_id:state.source,node_ids:[state.node],limit:100,verify:true};
    if(op==='query_reference_evidence')return {source_id:state.source,node_ids:[...new Set([state.node,...state.intervals.filter(r=>r.source_id===state.source).map(r=>r.segment)])],limit:500};
    if(op==='query_utg_intervals')return {source_id:state.source,unitig_source_id:state.unitig,node_ids:[state.node]};
    if(op==='query_sequence_dotplot'||op==='query_selection_alignment')return {source_id:state.source,selections:selectedIntervals(false,op.includes('alignment')),...(op.includes('alignment')?{align:true}:{})};
    if(op==='query_unitig_dotplot'||op==='query_unitig_alignment')return {...binding(),selections:selectedIntervals(true,op.includes('alignment')),...(op.includes('alignment')?{align:true}:{})};
    if(op==='query_read_support')return {...readArgs(),display_limit:20,display_offset:state.offset,flank_filter:state.filter,align:true};
    if(op==='query_read_copies'||op==='query_unitig_neighbors') {
      if(!state.readset?.reads_sha256)throw new Error('Inspect original reads for these exact intervals before searching copies.');
      state.sites=state.sites.map((s,i)=>({position:Number($('site-'+i)?.value??s.position),base:$('base-'+i)?.value||s.base}));
      const args={...readArgs(),expected_reads_sha256:state.readset.reads_sha256,sites:state.sites,cohort_flank_bases:20000};
      if(!args.comparison_contig)throw new Error('Choose a comparison contig for conflicting-flank copy investigation.');
      if(op==='query_unitig_neighbors')args.seed_unitig=$('neighbor-seed').value.trim();return args;
    }
    throw new Error('Unsupported evidence operation.');
  }
  async function prepareSources(sources,epoch=state.epoch,request=state.request) {
    if(sources.some(s=>!s))throw new Error('Choose both the contig and unitig sources first.');
    for(const source of [...new Set(sources)]){
      let job=await api('inspect_graph_evidence',{source_id:source});
      if(epoch!==state.epoch||request!==state.request)return false;
      if(job.state!=='ready')job=await api('prepare_graph_evidence',{source_id:source});
      while(['running','cancelling'].includes(job.state)){
        state.prepJob={source_id:source,job_id:job.job_id};
        if(epoch!==state.epoch||request!==state.request)return false;
        const name=state.sources.find(s=>s.id===source)?.name||source,percent=job.total_bytes?Math.floor(100*job.scanned_bytes/job.total_bytes):0;
        const text=`Preparing ${name}: ${job.phase||job.state} · ${percent}% of source bytes scanned`;
        $('preparation-status').textContent=text;message(text);$('evidence').innerHTML='<p class="loading">'+esc(text)+'</p><button id="cancel-inline-prep">Cancel contribution preparation</button>';
        $('cancel-inline-prep').onclick=()=>cancelPreparation();await sleep(700);job=await api('inspect_graph_evidence',{source_id:source});
      }
      state.prepJob=null;if(epoch!==state.epoch||request!==state.request)return false;
      if(job.state!=='ready')throw new Error(job.error?.message||'Contribution preparation '+job.state+'. Retry preparation when ready.');
    }
    $('preparation-status').textContent='Contig and unitig contribution indexes are ready.';return true;
  }
  async function cancelPreparation(){if(!state.prepJob){message('No active preparation belongs to this browser session.');return;}try{await api('cancel_graph_evidence',state.prepJob);message('Contribution preparation cancellation requested.');}catch(e){message(e.message,true);}}
  async function runOperation(op,extra={}) {
    const epoch=state.epoch,request=++state.request;
    try {
      const args={...argsFor(op),...extra};if(op==='query_utg_intervals'&&!await prepareSources([state.source,state.unitig],epoch,request))return;$('evidence').innerHTML='<p class="loading">Computing bounded evidence… You can change selection while this runs.</p>';message('Running '+op.replaceAll('_',' ')+'…');
      const result=await api(op,args);if(epoch!==state.epoch||request!==state.request)return;
      state.result={operation:op,arguments:args,result};state.evidence.push(state.result);state.evidence=state.evidence.slice(-8);
      if(result.readset?.reads_sha256)state.readset=result.readset;if(op==='query_read_copies')state.copyArgs=args;
      renderResult(op,result);message('Evidence ready'+(result.status?' · '+result.status:'')+'. Source data unchanged.');
    }catch(error){if(epoch===state.epoch&&request===state.request){$('evidence').innerHTML='<p class="empty">'+esc(error.message)+'</p>';message(error.message,true);}}
  }
  async function runView() { if(!state.node)return; if(state.view==='connections')await runOperation('query_overlaps');else if(state.view==='reference')await runOperation('query_reference_evidence');else{$('evidence').innerHTML='<p class="empty">Choose intervals and run the analysis above. Deeper evidence is computed only on request.</p>';}}
  function details(value,label='Provenance, bounds and raw evidence') {return `<details><summary>${esc(label)}</summary><pre>${esc(JSON.stringify(value,null,2))}</pre></details>`;}
  function limitations(r){return `<div class="limits">${r.message?'<p>'+esc(r.message)+'</p>':''}${r.status?'<p>Status: <strong>'+esc(r.status)+'</strong></p>':''}<ul>${(r.limitations||[]).map(x=>'<li>'+esc(x)+'</li>').join('')}</ul></div>`;}
  function table(rows,columns) {return '<div class="table-scroll"><table><thead><tr>'+columns.map(([label])=>'<th>'+esc(label)+'</th>').join('')+'</tr></thead><tbody>'+rows.map(r=>'<tr>'+columns.map(([,fn])=>'<td>'+fn(r)+'</td>').join('')+'</tr>').join('')+'</tbody></table></div>';}
  function renderResult(op,r) {
    let html=limitations(r);
    if(op==='query_overlaps')html+=overlapView(r);
    else if(op==='query_reference_evidence')html+=referenceView(r);
    else if(op.includes('dotplot'))html+=dotplotView(r);
    else if(op==='query_utg_intervals')html+=unitigView(r);
    else if(op==='query_read_support')html+=readView(r);
    else if(op==='query_read_copies')html+=copiesView(r);
    else if(op==='query_unitig_neighbors')html+=neighborsView(r);
    else html+=sequenceView(r.rows||r.alignment?.rows||[])+((r.missing_rows||[]).map(x=>'<p class="muted">'+esc(x.role+': '+x.message)+'</p>').join(''));
    html+=details(r);$('evidence').innerHTML=html;bindEvidence(op,r);
  }
  function overlapView(r) {return (r.connections||[]).map((c,i)=>`<article class="card ${c.overlap_conflict?'warn':''}"><h3>${c.endpoints.map(e=>esc(e.segment)+' <span class="badge">native '+esc(e.side)+'</span>').join(' ↔ ')}</h3><p>${c.record_count} original record(s) · ${c.overlap_conflict?'Conflicting overlap claims':esc(c.declared_overlap_bp??'unknown')+' bp declared'} · ${esc(c.verification.status)}</p>${c.verification.reason?'<p>'+esc(c.verification.reason)+'</p>':''}${c.verification.status==='checked'?`<p>${c.verification.matches} matching bases / ${c.verification.bases}; ${c.verification.mismatches} mismatches. Exact overlap equality is not a scaffold validation.</p><button data-overlap="${i}">Inspect these sequence intervals</button>`:''}${table(c.records,[['Source record',x=>esc(x.line_number!==undefined?'line '+x.line_number:x.line!==undefined?'line '+x.line:'record '+x.record_id)],['Oriented record',x=>esc(x.from+' '+x.from_orient+' → '+x.to+' '+x.to_orient)],['Original CIGAR',x=>esc(x.overlap)]])}</article>`).join('')||'<p class="empty">No physical connections were found in this bounded view.</p>';}
  function referenceView(r) {
    const blocks=r.blocks||[], refs=r.references||[];let svg='';
    if(blocks.length){const rows=[...new Set(blocks.map(b=>b.segment))],width=950,height=rows.length*50+50;const used=refs.filter(ref=>blocks.some(b=>b.reference===ref.name));let cursor=0;const offsets={};used.forEach(ref=>{offsets[ref.name]=cursor;cursor+=Number(ref.length);});const x=p=>160+Number(p)/Math.max(1,cursor)*760;
      svg=`<svg viewBox="0 0 ${width} ${height}" aria-label="Linked reference placements">`+used.map(ref=>`<text x="${x(offsets[ref.name])}" y="16" font-size="11">${esc(ref.name)}</text>`).join('');
      rows.forEach((name,i)=>{const y=45+i*50;svg+=`<text x="5" y="${y}" font-size="12">${esc(name)}</text><line x1="160" x2="920" y1="${y}" y2="${y}" stroke="#d4e1de"/>`;blocks.filter(b=>b.segment===name).forEach(b=>{const index=blocks.indexOf(b);svg+=`<line class="plot-link" data-reference-block="${index}" x1="${x(offsets[b.reference]+b.target_start)}" x2="${x(offsets[b.reference]+b.target_end)}" y1="${y}" y2="${y}" stroke="${b.strand==='-'?'#bb783b':'#087e84'}" stroke-width="10"><title>${esc(b.reference+' ['+b.target_start+', '+b.target_end+') '+b.strand+'; click to select native query interval')}</title></line>`;});});svg+='</svg>';}
    return svg+table(r.nodes||[],[['Segment',x=>esc(x.segment)],['Processing assignment',x=>esc(JSON.stringify(x.assignment))]])+table(blocks,[['Sequence → reference',x=>esc(x.segment+' → '+x.reference)],['Native sequence interval',x=>'['+x.query_start+', '+x.query_end+')'],['Reference interval',x=>'['+x.target_start+', '+x.target_end+')'],['Strand / MAPQ',x=>esc(x.strand+' / '+x.mapq)]]);
  }
  function dotplotView(r) {
    return (r.pairs||[]).map((pair,i)=>{const q=r.rows[pair.query_index],t=r.rows[pair.target_index],size=440;const x=p=>55+(p-t.start)/(t.end-t.start)*350,y=p=>385-(p-q.start)/(q.end-q.start)*330;return `<div class="card"><h3>${esc(q.segment)} against ${esc(t.segment)}</h3><p class="muted">Click a reported alignment block to open a bounded 500 bp local alignment window. Orange = reverse strand.</p><svg viewBox="0 0 ${size} ${size}" role="img" aria-label="Sequence dotplot"><path d="M55,45 V385 H405" stroke="#5a7478" fill="none"/><text x="55" y="415" font-size="10">${esc(t.segment)} [${t.start}, ${t.end})</text><text x="58" y="28" font-size="10">${esc(q.segment)} [${q.start}, ${q.end})</text>${pair.blocks.map((b,j)=>`<line class="plot-link" data-pair="${i}" data-block="${j}" x1="${x(b.target_start)}" x2="${x(b.target_end)}" y1="${y(b.strand==='-'?b.query_end:b.query_start)}" y2="${y(b.strand==='-'?b.query_start:b.query_end)}" stroke="${b.strand==='-'?'#be7b40':'#087e84'}" stroke-width="4"><title>${esc(JSON.stringify(b))}</title></line>`).join('')}</svg>${pair.blocks.length?'':'<p>No reported alignment. This does not establish absence of shared sequence.</p>'}</div>`;}).join('');
  }
  function projectTargetBase(block,position) {
    const at=Math.max(block.target_start,Math.min(block.target_end-1,Math.floor(position))),direction=block.strand==='-'?-1:1;
    if(!block.cigar){const fraction=(at-block.target_start)/(block.target_end-block.target_start);return {target_position:at,position:Math.floor(block.strand==='-'?block.query_end-1-fraction*(block.query_end-block.query_start):block.query_start+fraction*(block.query_end-block.query_start)),method:'approximate endpoint interpolation; CIGAR unavailable'};}
    if(!/^(\d+[MID=X])+$/.test(block.cigar))return {target_position:at,position:null,method:'unsupported CIGAR; no base correspondence inferred'};
    let target=block.target_start,query=direction===1?block.query_start:block.query_end-1;
    for(const match of block.cigar.matchAll(/(\d+)([MID=X])/g)){
      const n=Number(match[1]),op=match[2];
      if('M=X'.includes(op)){if(target<=at&&at<target+n)return {target_position:at,position:query+(at-target)*direction,method:'alignment-derived CIGAR projection'};target+=n;query+=n*direction;}
      else if(op==='I')query+=n*direction;
      else if(op==='D'){if(target<=at&&at<target+n)return {target_position:at,position:null,method:'target base lies in a deletion; no corresponding query base'};target+=n;}
    }
    return {target_position:at,position:null,method:'base outside reported CIGAR span'};
  }
  function sequenceView(rows) {
    if(!rows.length)return '<p class="empty">No bounded sequence rows are available.</p>';
    let max=Math.max(...rows.map(r=>(r.aligned_sequence||r.sequence||'').length));const differences=Array.from({length:max},(_,i)=>new Set(rows.map(r=>(r.aligned_sequence||r.sequence||'')[i]).filter(b=>b&&b!=='-')).size>1);
    return '<p class="muted">Original bases; hover a base for native coordinate and available Phred quality. An orange underline marks Q &lt; 20; outlined columns contain differing bases; teal underlines identify the selected marker. Reverse display reverses qualities with their bases. MAFFT gaps have no source quality.</p><div class="sequence">'+rows.map(r=>{const seq=r.aligned_sequence||r.sequence||'',qualities=r.qualities||r.quality;let offset=0;const bases=[...seq].map((base,column)=>{const gap=base==='-',pos=r.orientation==='-'?r.end-1-offset:r.start+offset;const quality=!gap&&qualities?(typeof qualities==='string'?qualities.charCodeAt(offset)-33:qualities[offset]):null;if(!gap)offset++;return `<span class="base ${esc(base)} ${quality!==null&&quality<20?'low':''} ${differences[column]?'difference':''} ${r.marker_mask?.[column]?'marker':''}" title="${esc(gap?'Alignment gap':(r.segment||r.name)+' native '+pos+'; '+(quality!==null?'Phred '+quality:'quality unavailable'))}">${esc(base)}</span>`;}).join('');return `<div class="seq-row"><span class="seq-label">${esc(r.role||'sequence')} · ${esc(r.segment||r.name)} · ${esc(r.orientation||'+')} [${esc(r.start)}, ${esc(r.end)})</span>${bases||esc(r.status||'Sequence unavailable')}</div>`;}).join('')+'</div>'+(max>2000?'<p class="muted">Long rows scroll horizontally.</p>':'');
  }
  function unitigView(r) {return (r.contigs||[]).map((c,ci)=>`<div class="card"><h3>${esc(c.segment||c.contig)} · alignment-derived correspondence</h3><p>${esc(c.coverage===undefined?'':(c.coverage*100).toFixed(1)+'% covered')} · Contributing A records identify candidates; sequence alignment establishes interval correspondence.</p>${(c.candidates||[]).map((u,ui)=>`<div class="card"><strong>${esc(u.unitig||u.segment)}</strong> <span class="badge">${esc(u.status)}</span> ${details(u,'Contribution records, ambiguity and exact matches')} ${(u.blocks||[]).map((b,bi)=>`<button data-utg="${ci},${ui},${bi}">Compare ${esc(u.unitig||u.segment)} [${b.query_start}, ${b.query_end}) ↔ contig [${b.target_start}, ${b.target_end}) ${esc(b.strand)}</button>`).join('')}</div>`).join('')}</div>`).join('');}
  function readView(r) {
    let html=`<p><strong>${r.displayed_reads||0} displayed</strong> / ${r.matching_reads??'?'} matching recruited reads · ${r.remaining_reads??0} remaining. ${esc(r.readset?.scope||'Scope unavailable')}</p>`;
    html+=table(Object.entries(r.counts||{}).map(([category,count])=>({category,count})),[['Local class',x=>esc(x.category)],['Count across imported subset',x=>esc(x.count)]]);
    html+=sequenceView(r.alignment?.rows||[]);
    html+=table(r.read_rows||[],[['Original read',x=>esc(x.name)],['Length / orientation',x=>esc(x.read_length+' / '+(x.orientation||'?'))],['Local / flank class',x=>esc(x.classification+' / '+(x.flank_support?.classification||'unavailable'))],['Phred min / mean',x=>esc((x.quality_min??'?')+' / '+(x.quality_mean?.toFixed(1)??'?'))],['Flank markers',x=>['contig','comparison'].map(role=>(x.flank_support?.evidence?.[role]?.markers||[]).slice(0,12).map((m,i)=>`<button data-marker-read="${esc(x.name)}" data-marker-role="${role}" data-marker-index="${i}">${role} ${m.reference_start}</button>`).join('')).join('')]]);
    return html+details(r.flank_analysis||{},'Longer flank evidence and classifications');
  }
  function copiesView(r) {return `<p><strong>${r.conflicting_reads} conflicting recruited reads.</strong> ${r.scan?.complete?'Completed declared search':'Partial search; no exhaustive uniqueness claim'}.</p>`+table(r.candidates||[],[['Candidate representation',c=>esc(c.segment)+'<br>'+esc(c.kind)],['Native interval / strand',c=>`[${c.start}, ${c.end}) ${esc(c.orientation)}`],['Marker bases',c=>esc(c.site_bases?.join(' / '))],['Evidence',c=>`${c.read_evidence?.length||0} read alignments${c.source_id===state.unitig?`<br><button data-neighbor="${esc(c.segment)}">Inspect neighboring unitigs</button>`:''}`]])+table(r.reads||[],[['Original read',x=>esc(x.name)],['Candidate support',x=>details(x,'View tied candidates, marker qualities and flanks')]])+details(r.long_read_alignment||{},'Full-read candidate alignment evidence');}
  function neighborsView(r) {return `<p>${r.read_count} imported reads; ${(r.conflicting_read_names||[]).length} in the conflicting cohort. Neighbor-only sequence is beyond the declared overlap boundary.</p>`+table(r.segments||[],[['Unitig',s=>esc(s.segment)],['Role / length',s=>esc(s.role+' / '+s.length)],['Reference context',s=>details(s.contig_blocks,'Contig control alignment blocks')],['Original read evidence',s=>details(s.read_alignments,'Read alignments; cohort membership retained')]])+(r.connections||[]).map(c=>`<div class="card"><h3>${c.endpoints.map(e=>esc(e.segment+' '+e.side)).join(' ↔ ')}</h3><p>${c.spanning_reads?.length||0} exact join-anchor spanning reads · ${c.neighbor_boundary_reads?.length||0} reported alignments crossing the overlap boundary</p>${details(c,'Original claims and boundary evidence')}</div>`).join('')+details(r.anchors,'All exact anchor occurrences, quality filters and searched-source uniqueness');}
  function bindEvidence(op,r) {
    if(op==='query_read_copies'||op==='query_unitig_neighbors')candidateNeighborhood(op,r);
    $('evidence').querySelectorAll('[data-overlap]').forEach(b=>b.onclick=()=>{state.intervals=r.connections[Number(b.dataset.overlap)].verification.intervals.map(i=>({...i,source_id:state.source}));invalidate();state.view='sequence';renderControls();header();runOperation('query_sequence_dotplot');});
    $('evidence').querySelectorAll('[data-reference-block]').forEach(b=>b.onclick=()=>{const block=r.blocks[Number(b.dataset.referenceBlock)];const interval={source_id:state.source,segment:block.segment,start:block.query_start,end:Math.min(block.query_end,block.query_start+2000),orientation:block.strand};selectNode(block.segment,{intervals:[interval]});});
    $('evidence').querySelectorAll('[data-pair]').forEach(el=>el.onclick=e=>{const p=r.pairs[Number(el.dataset.pair)],b=p.blocks[Number(el.dataset.block)],q=r.rows[p.query_index],t=r.rows[p.target_index];const rect=el.closest('svg').getBoundingClientRect();const plotX=(e.clientX-rect.left)/rect.width*440;const targetAt=Math.max(b.target_start,Math.min(b.target_end, t.start+(plotX-55)/350*(t.end-t.start)));const projection=projectTargetBase(b,targetAt);if(projection.position===null){message(projection.method+'. Choose a flanking alignment base.',true);return;}const queryAt=projection.position;state.projection={method:projection.method,cigar:b.cigar||null,target_base:projection.target_position,query_base:queryAt};const crop=(row,at,orientation)=>{const start=Math.max(row.start,Math.round(at)-250);return {source_id:row.source_id||state.source,segment:row.segment,start,end:Math.min(row.end,start+500),orientation};};state.intervals=[crop(t,targetAt,'+'),crop(q,queryAt,b.strand)];invalidate();renderControls();header();runOperation(op==='query_unitig_dotplot'?'query_unitig_alignment':'query_selection_alignment');});
    $('evidence').querySelectorAll('[data-utg]').forEach(b=>b.onclick=()=>{const [ci,ui,bi]=b.dataset.utg.split(',').map(Number),c=r.contigs[ci],u=c.candidates[ui],block=u.blocks[bi];state.intervals=[{source_id:state.source,segment:c.segment||c.contig,start:block.target_start,end:Math.min(block.target_end,block.target_start+250000),orientation:'+'},{source_id:state.unitig,segment:u.unitig||u.segment,start:block.query_start,end:Math.min(block.query_end,block.query_start+250000),orientation:block.strand}];invalidate();renderControls();header();runOperation('query_unitig_dotplot');});
    $('evidence').querySelectorAll('[data-neighbor]').forEach(b=>b.onclick=()=>{$('neighbor-seed').value=b.dataset.neighbor;runOperation('query_unitig_neighbors');});
    if(op==='query_read_copies'){
      const box=document.createElement('div');box.className='toolbar';box.innerHTML=`<label>Candidate<select id="copy-candidate">${r.candidates.map(c=>`<option value="${esc(c.id)}">${esc(c.segment)} ${esc(c.orientation)}</option>`).join('')}</select></label><label>Original cohort read<select id="copy-read">${r.reads.map(x=>`<option>${esc(x.name)}</option>`).join('')}</select></label><label>Marker site<select id="copy-site"><option value="0">First site</option><option value="1">Second site</option></select></label><button id="inspect-copy-site">Compare original bases + qualities</button>`;$('evidence').prepend(box);
      $('inspect-copy-site').onclick=()=>customQuery('query_read_copy_alignment',{...state.copyArgs,candidate_id:$('copy-candidate').value,read_name:$('copy-read').value,site_index:Number($('copy-site').value),padding:100});
    }
    if(op==='query_unitig_neighbors'){
      const args=state.result.arguments,box=document.createElement('div');box.className='toolbar';box.innerHTML=`<label>Neighbor sequence<select id="inspect-neighbor">${r.segments.map(s=>`<option>${esc(s.segment)}</option>`).join('')}</select></label><label>Native base position<input id="neighbor-position" type="number" min="0" value="0"></label><label>Original read<select id="neighbor-read">${[...new Set(r.segments.flatMap(s=>s.read_alignments.map(a=>a.name)))].map(n=>`<option>${esc(n)}</option>`).join('')}</select></label><button id="inspect-neighbor-base">Compare local bases + qualities</button>`;$('evidence').prepend(box);
      $('inspect-neighbor-base').onclick=()=>customQuery('query_unitig_neighbor_alignment',{...args,segment:$('inspect-neighbor').value,position:Number($('neighbor-position').value),read_name:$('neighbor-read').value,padding:250});
      const anchors=document.createElement('div');anchors.innerHTML=table((r.anchors||[]).filter(a=>a.reads?.length),[['Neighbor-only anchor',a=>esc(a.segment+' ['+a.start+', '+a.end+')')],['Exact occurrences',a=>esc(JSON.stringify(a.source_occurrences))],['Original reads / minimum quality',a=>a.reads.map(read=>`<button data-anchor-segment="${esc(a.segment)}" data-anchor-position="${a.start}" data-anchor-read="${esc(read.name)}">${esc(read.name)} · Q${esc(read.minimum_quality)}</button>`).join('')]]);box.after(anchors);
      anchors.querySelectorAll('[data-anchor-segment]').forEach(b=>b.onclick=()=>customQuery('query_unitig_neighbor_alignment',{...args,segment:b.dataset.anchorSegment,position:Number(b.dataset.anchorPosition),read_name:b.dataset.anchorRead,padding:250}));
    }
    $('evidence').querySelectorAll('[data-marker-read]').forEach(b=>b.onclick=async()=>{const row=r.read_rows.find(x=>x.name===b.dataset.markerRead),marker=row.flank_support.evidence[b.dataset.markerRole].markers[Number(b.dataset.markerIndex)];const args={...readArgs(),expected_reads_sha256:r.readset.reads_sha256,read_name:row.name,marker_role:b.dataset.markerRole,marker:Object.fromEntries(['reference_start','reference_end','read_start','read_end'].map(k=>[k,marker[k]])),padding:100};await customQuery('query_read_marker_alignment',args);});
  }
  async function candidateNeighborhood(op,result){
    const seed=op==='query_unitig_neighbors'?result.seed_unitig||result.requested_seed_unitig:result.candidates?.find(c=>c.source_id===state.unitig)?.segment;
    if(!seed)return;const epoch=state.epoch,request=state.request,source=state.unitig;
    const container=document.createElement('section');container.className='card';container.id='candidate-neighborhood';container.innerHTML='<h3>Unitig neighborhood · '+esc(seed)+'</h3><p class="muted">Loading source-qualified unitig topology…</p>';$('evidence').prepend(container);
    try{
      const graph=result.candidate_neighborhood||await api('query_neighborhood',{source_id:source,seed,max_nodes:12,max_edges:100});
      if(epoch!==state.epoch||request!==state.request||!container.isConnected)return;
      result.candidate_neighborhood=graph;const positions=new Map(graph.nodes.map((n,i)=>[n.id,i*42+40]));
      const groups=new Map();for(const e of graph.edges){const a=[e.from,e.from_orient==='+'?'R':'L'],b=[e.to,e.to_orient==='+'?'L':'R'],key=[a.join(':'),b.join(':')].sort().join('|');if(!groups.has(key))groups.set(key,{a,b});}
      const x=side=>side==='L'?260:650;let svg=`<svg viewBox="0 0 900 ${graph.nodes.length*42+70}" aria-label="Source-qualified candidate unitig neighborhood">`;
      for(const {a,b} of groups.values()){if(!positions.has(a[0])||!positions.has(b[0]))continue;svg+=`<path d="M${x(a[1])},${positions.get(a[0])+8} C220,${positions.get(a[0])+8} 220,${positions.get(b[0])+8} ${x(b[1])},${positions.get(b[0])+8}" stroke="#a6bfbd" fill="none"/>`;}
      for(const node of graph.nodes){const y=positions.get(node.id);svg+=`<text x="6" y="${y+12}" font-size="12">${esc(node.id)} · ${Number(node.length).toLocaleString()} bp</text><rect x="260" y="${y}" width="390" height="18" rx="4" fill="${node.id===seed?'#087e84':'#dcebe8'}"/><text x="268" y="${y+13}" font-size="11" fill="${node.id===seed?'white':'#173e43'}">L</text><text x="450" y="${y+13}" font-size="13" fill="${node.id===seed?'white':'#173e43'}">+ →</text><text x="633" y="${y+13}" font-size="11" fill="${node.id===seed?'white':'#173e43'}">R</text>`;}svg+='</svg>';
      container.innerHTML='<h3>Unitig neighborhood · '+esc(seed)+'</h3><p class="muted">'+esc(state.sources.find(s=>s.id===source)?.name||source)+' · revision '+esc(graph.source_revision.slice(0,12))+' · native orientation · equal-width bars · '+esc(graph.completeness)+'</p>'+svg;$('evidence').prepend(container);
    }catch(error){if(epoch===state.epoch&&request===state.request&&container.isConnected)container.innerHTML='<p class="muted">Unitig topology unavailable: '+esc(error.message)+'</p>';}
  }
  async function customQuery(op,args){const epoch=state.epoch,request=++state.request;message('Inspecting original read context…');try{const r=await api(op,args);if(epoch!==state.epoch||request!==state.request)return;state.result={operation:op,arguments:args,result:r};state.evidence.push(state.result);state.evidence=state.evidence.slice(-8);renderResult(op,r);message('Original sequence context ready.');}catch(e){if(epoch===state.epoch&&request===state.request)message(e.message,true);}}
  function download(name,value,type='application/json'){const a=document.createElement('a'),url=URL.createObjectURL(new Blob([typeof value==='string'?value:JSON.stringify(value,null,2)],{type}));a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);}
  async function saveFinding(){const title=$('finding-title').value.trim(),notes=$('finding-notes').value.trim(),kind=$('finding-kind').value;if(!title||!notes||!state.node){message('Select a contig and enter a title and rationale.',true);return;}try{await api('save_finding',{title,notes,kind,selection:selection(),evidence:state.evidence,...(kind==='proposal'?{proposal:{action:$('proposal-action').value,decision:'pending',intervals:state.intervals}}:{})});$('save').close();message('Saved evidence with source provenance. No sequence edit was applied.');state.rail='findings';await rail();}catch(e){message(e.message,true);}}
  let reviewedFinding=null;
  async function openReview(finding){
    const curation=await api('inspect_curation');reviewedFinding=finding;
    const bound=curation.status==='ready'&&curation.source_id===finding.selection.source_id;
    const events=bound?(curation.decisions||[]).filter(row=>finding.selection.node_ids.includes(row.target)):[];
    $('review-finding').textContent=finding.title+' · '+finding.id+' · saved revision '+finding.revision;
    $('review-decision').value='defer';$('review-notes').value='';$('review-output').value='';$('review-result').textContent='';
    $('review-scan').value=bound?(curation.scan_dir||''):'';
    $('review-event').value=$('review-scan').value?(finding.selection.event_id||(events.length===1?events[0].event_id:'')):'';
    $('review-position').value='';$('review-position').disabled=true;$('review-decisions').value='';$('review').showModal();
  }
  async function exportReview(){
    const args={output_dir:$('review-output').value.trim(),finding_ids:[reviewedFinding?.id],reviewer:$('review-reviewer').value.trim(),decision:$('review-decision').value,notes:$('review-notes').value.trim()};
    if(!reviewedFinding||!args.output_dir||!args.reviewer||!args.notes){$('review-result').textContent='Enter a reviewer, rationale and new output directory.';return;}
    if($('review-scan').value.trim())args.scan_dir=$('review-scan').value.trim();
    if($('review-event').value.trim())args.event_id=$('review-event').value.trim();
    if($('review-decisions').value.trim())args.decisions=$('review-decisions').value.trim();
    if(args.decision==='refine'){
      args.position=Number($('review-position').value);
      if(!Number.isSafeInteger(args.position)||args.position<1){$('review-result').textContent='Enter an integer native cut boundary inside the contig.';return;}
    }
    if(!args.scan_dir&&(args.decision!=='defer'||args.event_id||args.decisions)){$('review-result').textContent='A checked scan directory is required for an event decision. Clear the event ID and previous decisions to export an unresolved defer review.';return;}
    $('review-export').disabled=true;$('review-result').textContent='Validating source identities and exporting review…';
    try{
      const result=await api('review_findings',args);
      const quote=value=>"'"+String(value).replace(/'/g,"'\\''")+"'";
      const commands=(result.commands||[]).map(command=>command.map(quote).join(' ')).join('\n\n');
      $('review-result').innerHTML='<p>Review exported to '+esc(args.output_dir)+'. No sequence changed.</p>'+(result.pending_event_count?'<p class="badge warn">'+esc(result.pending_event_count)+' other scan event(s) remain pending. Review them and export a new handoff before apply.</p>':'')+(commands?'<p>Review the exported plan before explicit application. Run these commands separately:</p><pre>'+esc(commands)+'</pre>':'<p>Evidence remains unresolved. No executable curation decision was exported.</p>');
      message('Saved explicit investigation review; no sequence edit was applied.');
    }catch(error){$('review-result').textContent=error.message;}finally{$('review-export').disabled=false;}
  }
  const safe=fn=>async(...args)=>{try{await fn(...args);}catch(e){message(e.message,true);}};
  $('source').onchange=safe(async()=>{invalidate();state.source=$('source').value;state.overviewGroup=null;state.overviewOffset=0;state.node='';state.intervals=[];state.event=null;state.graph=null;$('graph').innerHTML='';header();renderControls();await rail();});
  $('locate').onsubmit=e=>{e.preventDefault();selectNode($('seed').value.trim());};
  $('refresh-graph').onclick=()=>selectNode(state.node,{event:state.event,intervals:state.intervals,orientation:state.orientation});
  $('orientation').onchange=()=>{state.orientation=$('orientation').value;renderGraph();};
  document.querySelectorAll('[data-view]').forEach(b=>b.onclick=()=>{state.request++;state.view=b.dataset.view;state.result=null;renderControls();runView();});
  document.querySelectorAll('[data-rail]').forEach(b=>b.onclick=()=>{state.rail=b.dataset.rail;rail();});
  $('setup-open').onclick=()=>{$('setup-source').textContent=currentSource()?.name||'No source selected';$('setup-unitig').innerHTML=sourceOptions(state.unitig,true);const c=currentSource()?.context||{};$('sample').value=c.sample_id||'';$('run').value=c.assembly_run_id||'';$('product').value=c.product||'';$('setup').showModal();};
  $('setup-unitig').onchange=()=>{state.unitig=$('setup-unitig').value;invalidate();renderControls();};
  $('prepare-contributions').onclick=safe(async()=>{await prepareSources([state.source,state.unitig]);});
  $('cancel-preparation').onclick=cancelPreparation;
  const context=()=>({sample_id:$('sample').value.trim(),assembly_run_id:$('run').value.trim(),producer:'hifiasm',...($('product').value.trim()?{product:$('product').value.trim()}:{})});
  const paths=()=>$('import-paths').value.split('\n').map(x=>x.trim()).filter(Boolean);
  async function discover(){const r=await api('discover_local_graphs',{paths:paths()});state.importFiles=r.files||[];$('import-output').innerHTML='<p>'+state.importFiles.length+' discovered graph files. Select the products to index.</p>'+state.importFiles.map((f,i)=>'<label style="flex-direction:row"><input type="checkbox" data-import-file="'+i+'" checked> '+esc(f.path)+'</label>').join('')+details(r,'Discovery provenance');return r;}
  $('discover').onclick=safe(discover);
  $('import-paths').oninput=()=>{state.importFiles=null;};
  $('import').onclick=safe(async()=>{if(!state.importFiles)await discover();const selected=[...$('import-output').querySelectorAll('[data-import-file]:checked')].map(el=>state.importFiles[Number(el.dataset.importFile)].path);if(!selected.length)throw new Error('Select at least one discovered graph file.');const r=await api('start_local_graph_import',{paths:selected,mode:'assembly',context:context()});state.job=r.job_id||r.id;$('import-output').innerHTML=details(r,'Import status');message('Graph indexing started. Refresh import status to inspect progress.');});
  $('import-status').onclick=safe(async()=>{const r=await api('inspect_local_graph_import',state.job?{job_id:state.job}:{});$('import-output').innerHTML=details(r,'Import status');await refreshProject();await rail();});
  $('save-context').onclick=safe(async()=>{const s=currentSource();await api('set_source_context',{source_id:s.id,expected_revision:s.context_revision,context:context()});invalidate();await refreshProject();message('Source context saved. Recompute evidence for the new context revision.');});
  $('import-reference').onclick=safe(async()=>{await api('import_reference_evidence',{source_id:state.source,directory:$('reference-directory').value.trim()});invalidate();message('Reference evidence imported.');await rail();});
  $('import-reads').onclick=safe(async()=>{await api('import_read_evidence',{...binding(),directory:$('reads-directory').value.trim()});invalidate();message('Original reads imported with exact source binding.');});
  $('save-open').onclick=()=>{$('finding-title').value=state.node?'Investigation of '+state.node:'';$('save').showModal();};$('save-finding').onclick=saveFinding;
  $('review-decision').onchange=()=>{$('review-position').disabled=$('review-decision').value!=='refine';};$('review-export').onclick=exportReview;
  $('export').onclick=safe(async()=>{const findings=[];let offset=0;while(true){const r=await api('list_findings',{offset,limit:100});findings.push(...r.findings);if(!r.truncated)break;if(!r.findings.length)throw new Error('Finding pagination returned an empty incomplete page.');offset+=r.findings.length;}download('chromosort-investigation-findings.json',{findings,truncated:false});});
  $('result-export').onclick=()=>{if(state.result)download('chromosort-'+state.result.operation+'.json',state.result);else message('Run an evidence query first.',true);};
  $('popout').onclick=()=>{if(!state.result){message('Run an evidence query first.',true);return;}const pop=window.open('','_blank','width=1100,height=800');if(!pop){message('Allow popups for this local workspace to open the evidence snapshot.',true);return;}pop.document.write('<!doctype html><html><head><meta charset="utf-8"><title>ChromoSort evidence snapshot</title><link rel="stylesheet" href="'+esc(new URL('style.css',location.href).href)+'"></head><body style="padding:24px"><h1>'+esc(state.node)+'</h1><p>Frozen evidence snapshot · source revision '+esc(currentSource()?.revision)+'. Export the result for complete provenance.</p>'+$('evidence').innerHTML+'</body></html>');pop.document.close();};
  // Export only pure helpers/state for deterministic browser regression tests.
  window.ChromoSortInvestigation={state,selectNode,runOperation,selection,api,projectTargetBase};
  safe(async()=>{
    if(!token)throw new Error('Open the authenticated launch URL printed by chromo investigate serve.');
    state.source=launch.get('source');await refreshProject();renderControls();await rail();
    if(launch.get('assembly_sha256')){
      const c=await api('inspect_curation');state.curation=c;
      if(c.status!=='ready'||c.source_id!==state.source||c.assembly_sha256!==launch.get('assembly_sha256')){
        message('The linked manual selection does not match a verified assembly/source binding. Choose the intended source and contig explicitly, or bind the matching manifest.',true);return;
      }
    }
    if(launch.get('contig')){
      const start=Number(launch.get('start')),end=Number(launch.get('end'));
      const intervals=launch.has('start')&&launch.has('end')&&Number.isSafeInteger(start)&&Number.isSafeInteger(end)&&start>=0&&end>start?[{source_id:state.source,segment:launch.get('contig'),start,end,orientation:launch.get('orientation')==='-'?'-':'+'}]:undefined;
      await selectNode(launch.get('contig'),{event:launch.get('event'),intervals});
    }else message(state.sources.length?'Choose a contig or open the Decisions queue from your assembly evaluation.':'Start with chromo eval assembly, then chromo investigate init --evaluation. A graph can be attached later.');
  })();
})();
