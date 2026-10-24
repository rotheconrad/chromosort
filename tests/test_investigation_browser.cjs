/* Run with node; install playwright or set CHROMOSORT_PLAYWRIGHT_MODULE to its module path.
   Synthetic browser contract tests: no biological files or PanSpy runtime are used. */
const {chromium} = require(process.env.CHROMOSORT_PLAYWRIGHT_MODULE || 'playwright');
const http = require('node:http');
const fs = require('node:fs');
const path = require('node:path');
const assert = require('node:assert/strict');
const root = path.join(__dirname, '../src/chromosort/investigation_web');
const sources = [{id:'ctg',name:'Primary contigs',mode:'assembly',revision:'a'.repeat(64),context_revision:1,context:{sample_id:'sample',assembly_run_id:'run',product:'p_ctg'}},{id:'utg',name:'Unitigs',mode:'assembly',revision:'b'.repeat(64),context_revision:1,context:{sample_id:'sample',assembly_run_id:'run',product:'r_utg'}}];
const requests=[],jobs=new Map(),prepared=new Set();let findings=[];
function operation(op,args){
  requests.push({op,args});
  if(op==='inspect_project')return {sources};
  if(op==='query_overview')return {total_components:2,reference_status:'unplaced',groups:[{label:'Unplaced',component_count:2,node_count:3}],components:[{seed:'alpha',node_count:2,total_bases:'12000'},{seed:'beta',node_count:1,total_bases:'4000'}]};
  if(op==='query_neighborhood')return {source_id:'ctg',source_revision:sources[0].revision,completeness:'partial',nodes:[{id:args.seed,length:'8000',sequence_available:true},{id:'neighbor',length:'4000',sequence_available:true}],edges:[{from:args.seed,from_orient:'+',to:'neighbor',to_orient:'-',overlap:'100M'},{from:'neighbor',from_orient:'+',to:args.seed,to_orient:'-',overlap:'100M'}]};
  if(op==='query_overlaps')return {connections:[{endpoints:[{segment:args.node_ids[0],side:'R'},{segment:'neighbor',side:'R'}],record_count:2,overlap_conflict:true,declared_overlap_bp:null,records:[{from:args.node_ids[0],from_orient:'+',to:'neighbor',to_orient:'-',overlap:'100M',record_id:1},{from:'neighbor',from_orient:'+',to:args.node_ids[0],to_orient:'-',overlap:'99M',record_id:2}],verification:{status:'unavailable',reason:'Conflicting source CIGAR claims'}}],limitations:['A connection is not a validated join.']};
  if(op==='query_reference_evidence')return {status:'ready',references:[{name:'Chr1',length:10000}],nodes:[{segment:args.node_ids[0],assignment:{partition:'ambiguous'}}],blocks:[{segment:args.node_ids[0],reference:'Chr1',query_start:100,query_end:600,target_start:1000,target_end:1500,strand:'-',mapq:30}],limitations:[]};
  if(op==='query_selection_alignment'||op==='query_unitig_alignment')return {status:'aligned',rows:[{segment:args.selections[0].segment,start:100,end:103,orientation:'-',sequence:'ACT',aligned_sequence:'AC-T',qualities:'I!D'}],limitations:[]};
  if(op==='inspect_graph_evidence')return {state:prepared.has(args.source_id)?'ready':'not_started'};
  if(op==='prepare_graph_evidence'){prepared.add(args.source_id);return {state:'ready'};}
  if(op==='query_utg_intervals')return {contigs:[],limitations:[]};
  if(op==='discover_local_graphs')return {files:[{path:'/local/sample.p_ctg.gfa'},{path:'/local/sample.p_utg.gfa'}]};
  if(op==='start_local_graph_import')return {job_id:'import-test',state:'running'};
  if(op==='query_read_support')return {status:'ready',readset:{reads_sha256:'c'.repeat(64),scope:'Recruited subset'},read_rows:[],alignment:{rows:[]},counts:{other:15},displayed_reads:0,matching_reads:15,remaining_reads:15,limitations:[]};
  if(op==='query_unitig_dotplot')return {rows:[{source_id:'ctg',segment:'alpha',start:0,end:2000},{source_id:'utg',segment:'unitig1',start:0,end:2000}],pairs:[{target_index:0,query_index:1,blocks:[{target_start:0,target_end:2000,query_start:0,query_end:2000,strand:'-'}]}],limitations:[]};
  if(op==='inspect_curation')return {status:'ready',source_id:'ctg',scan_dir:'/local/evaluation',assembly_sha256:'d'.repeat(64),matched_sources:['ctg'],decisions:[{event_id:'event-alpha',target:'alpha',decision:'pending',action:'inspect',reason:'Conflicting placement'}]};
  if(op==='save_finding'){const record={...args,id:'f'+findings.length,revision:1,status:args.kind==='proposal'?'pending':'saved'};findings.push(record);return record;}
  if(op==='list_findings')return {findings};
  if(op==='update_finding'){const f=findings.find(f=>f.id===args.id);f.status=args.status;f.revision++;return f;}
  if(op==='review_findings')return {state:'awaiting_remaining_reviews',pending_event_count:2,sequence_changed:false,commands:[['chromo','workflow','apply','--plan-only','--investigation-review',args.output_dir+'/handoff.json']]};
  throw new Error('Unexpected operation '+op);
}
const server=http.createServer((req,res)=>{
  if(req.url.startsWith('/api/jobs/')){const job=jobs.get(req.url.split('/').at(-1));res.setHeader('Content-Type','application/json');if(Date.now()<job.ready)res.end(JSON.stringify({ok:true,pending:true}));else res.end(JSON.stringify({ok:true,result:job.result}));return;}
  if(req.url==='/api/call'){let data='';req.on('data',c=>data+=c);req.on('end',()=>{try{assert.equal(req.headers.authorization,'Bearer test-token');const {operation:op,arguments:args}=JSON.parse(data),id=String(jobs.size);jobs.set(id,{ready:Date.now()+(op==='query_neighborhood'&&args.seed==='slow'?900:op==='query_read_support'?750:0),result:operation(op,args)});res.writeHead(202,{'Content-Type':'application/json'});res.end(JSON.stringify({ok:true,job_id:id}));}catch(e){res.writeHead(400,{'Content-Type':'application/json'});res.end(JSON.stringify({ok:false,error:{message:e.message}}));}});return;}
  const file=path.join(root,req.url==='/'?'index.html':req.url);if(!fs.existsSync(file)){res.writeHead(404);res.end();return;}res.setHeader('Content-Type',file.endsWith('.js')?'text/javascript':file.endsWith('.css')?'text/css':'text/html');res.end(fs.readFileSync(file));
});
(async()=>{
  await new Promise(r=>server.listen(0,'127.0.0.1',r));const browser=await chromium.launch({headless:true,...(process.env.CHROMOSORT_CHROMIUM_EXECUTABLE?{executablePath:process.env.CHROMOSORT_CHROMIUM_EXECUTABLE}:{})});const page=await browser.newPage({viewport:{width:1400,height:1000}});const errors=[];page.on('pageerror',e=>errors.push(e.message));
  const url='http://127.0.0.1:'+server.address().port+'/#token=test-token';
  try{
    await page.goto(url);await page.getByRole('button',{name:'alpha',exact:true}).waitFor();
    assert.equal(new URL(page.url()).hash,'');
    await page.getByRole('button',{name:'alpha',exact:true}).click();await page.getByText('Conflicting source CIGAR claims',{exact:true}).waitFor();
    assert.equal(await page.locator('#graph .node').count(),2);assert.match(await page.locator('#graph-note').textContent(),/1 physical end connections/);
    await page.locator('#orientation').selectOption('-');assert.match(await page.locator('#graph').textContent(),/← −/);
    console.log('PASS reciprocal connections, native ends, conflicting original claims and token removal');
    await page.locator('[data-rail="decisions"]').click();await page.locator('[data-event="event-alpha"]').click();await page.getByText('Conflicting source CIGAR claims',{exact:true}).waitFor();assert.match(await page.locator('#selection-meta').textContent(),/event-alpha/);
    await page.locator('#seed').fill('beta');await page.locator('#locate button').click();await page.waitForFunction(()=>window.ChromoSortInvestigation.state.node==='beta'&&window.ChromoSortInvestigation.state.result);assert.doesNotMatch(await page.locator('#selection-meta').textContent(),/event-alpha/);
    console.log('PASS switching contigs clears unrelated decision');
    await page.evaluate(()=>{window.ChromoSortInvestigation.selectNode('slow');window.ChromoSortInvestigation.selectNode('beta');});await page.waitForTimeout(1700);assert.equal(await page.locator('#selection-title').textContent(),'beta');assert.match(await page.locator('#graph').textContent(),/beta/);assert.doesNotMatch(await page.locator('#graph').textContent(),/slow/);
    console.log('PASS stale asynchronous graph response cannot replace selection');
    await page.locator('[data-view="reference"]').click();await page.locator('[data-reference-block]').waitFor({state:'attached'});await page.locator('[data-reference-block]').dispatchEvent('click');await page.waitForFunction(()=>window.ChromoSortInvestigation.state.intervals[0]?.start===100);assert.equal(await page.evaluate(()=>window.ChromoSortInvestigation.state.intervals[0].orientation),'-');
    console.log('PASS reference navigation preserves native interval and orientation');
    await page.locator('[data-view="sequence"]').click();await page.getByRole('button',{name:'Local alignment',exact:true}).click();await page.locator('.base.low').waitFor();assert.match(await page.locator('.base.low').getAttribute('title'),/native 101; Phred 0/);assert.match(await page.locator('.base').first().getAttribute('title'),/native 102; Phred 40/);
    console.log('PASS original reverse-oriented base qualities and gap coordinates');
    await page.locator('[data-view="unitigs"]').click();await page.evaluate(()=>{const s=window.ChromoSortInvestigation.state;s.intervals=[{source_id:'ctg',segment:'alpha',start:0,end:2000,orientation:'+'},{source_id:'utg',segment:'unitig1',start:0,end:2000,orientation:'+'}];});await page.getByRole('button',{name:'Contig ↔ unitig dotplot'}).click();await page.locator('[data-pair]').waitFor();await page.locator('[data-pair]').dispatchEvent('click',{clientX:500,clientY:400});await page.waitForTimeout(500);assert.ok(requests.some(r=>r.op==='query_unitig_alignment'&&r.args.selections.every(s=>s.end-s.start<=500)&&r.args.selections[1].orientation==='-'));
    console.log('PASS reverse dotplot zoom requests bounded native local alignment');
    const projections=await page.evaluate(()=>{const f=window.ChromoSortInvestigation.projectTargetBase,b={target_start:0,target_end:1000,query_start:0,query_end:2000,strand:'+',cigar:'100M1000I900M'};return [f(b,150),f({...b,strand:'-'},150),f({...b,cigar:'100M100D800M'},150),f({...b,cigar:null},150)];});
    assert.equal(projections[0].position,1150);assert.equal(projections[1].position,849);assert.equal(projections[2].position,null);assert.match(projections[3].method,/approximate/);console.log('PASS CIGAR insertion, deletion, reverse and explicit approximate projections');
    await page.getByRole('button',{name:'Find contributing intervals'}).click();await page.waitForFunction(()=>window.ChromoSortInvestigation.state.result?.operation==='query_utg_intervals');assert.deepEqual([...prepared].sort(),['ctg','utg']);console.log('PASS fresh source contribution indexes prepared before correspondence');
    await page.locator('#save-open').click();await page.locator('#finding-kind').selectOption('proposal');await page.locator('#finding-title').fill('Keep ambiguity');await page.locator('#finding-notes').fill('Read origins remain unresolved.');await page.locator('#save-finding').click();await page.getByRole('button',{name:'Withdraw proposal',exact:true}).waitFor();await page.getByRole('button',{name:'Withdraw proposal',exact:true}).click();await page.getByRole('button',{name:'Restore pending',exact:true}).waitFor();assert.equal(findings[0].status,'withdrawn');assert.equal(findings[0].selection.source_revision,'a'.repeat(64));assert.ok(!JSON.stringify(findings).includes('test-token'));
    console.log('PASS reversible proposals preserve source identities and omit token');
    assert.equal(await page.locator('[data-review-finding="0"]').isDisabled(),true);await page.getByRole('button',{name:'Restore pending',exact:true}).click();await page.getByRole('button',{name:'Withdraw proposal',exact:true}).waitFor();
    await page.locator('[data-review-finding="0"]').click();await page.locator('#review').waitFor({state:'visible'});assert.equal(await page.locator('#review-decision').inputValue(),'defer');assert.equal(await page.locator('#review-scan').inputValue(),'/local/evaluation');
    await page.locator('#review-export').click();assert.match(await page.locator('#review-result').textContent(),/Enter a reviewer/);assert.equal(requests.filter(r=>r.op==='review_findings').length,0);
    await page.locator('#review-reviewer').fill('Human review');await page.locator('#review-notes').fill('The neighboring reads do not establish phase.');await page.locator('#review-output').fill('/local/explicit-review');await page.locator('#review-event').fill('event-alpha');await page.locator('#review-decisions').fill('/local/prior-review/decisions.tsv');await page.locator('#review-export').click();await page.getByText('2 other scan event(s) remain pending. Review them and export a new handoff before apply.',{exact:true}).waitFor();
    assert.deepEqual(requests.find(r=>r.op==='review_findings').args,{output_dir:'/local/explicit-review',finding_ids:['f0'],reviewer:'Human review',decision:'defer',notes:'The neighboring reads do not establish phase.',scan_dir:'/local/evaluation',event_id:'event-alpha',decisions:'/local/prior-review/decisions.tsv'});assert.match(await page.locator('#review-result pre').textContent(),/--plan-only/);assert.ok(!requests.some(r=>r.op==='apply'));await page.locator('#review .dialog-header button').click();
    console.log('PASS explicit review handoff requires rationale, carries prior decisions, retains pending events, and never applies sequence edits');
    await page.locator('#setup-open').click();await page.locator('#import-paths').fill('/local/folder');await page.locator('#discover').click();await page.locator('[data-import-file="1"]').waitFor();await page.locator('[data-import-file="1"]').uncheck();await page.locator('#import').click();await page.waitForTimeout(700);assert.deepEqual(requests.find(r=>r.op==='start_local_graph_import').args.paths,['/local/sample.p_ctg.gfa']);await page.locator('#setup .dialog-header button').click();console.log('PASS discovered file selection, not folder path, drives import');
    const raced=structuredClone(findings[0]);raced.id='race';raced.title='Delayed saved snapshot';raced.selection.node_ids=['slow'];raced.selection.intervals=raced.selection.intervals.map(i=>i.source_id==='ctg'?{...i,segment:'slow'}:i);raced.evidence=[{operation:'query_utg_intervals',arguments:{},result:{message:'HISTORICAL_ONLY',contigs:[],limitations:[]}}];findings.push(raced);
    await page.locator('[data-rail="findings"]').click();await page.getByRole('button',{name:'Delayed saved snapshot',exact:true}).click();await page.waitForTimeout(100);await page.evaluate(()=>window.ChromoSortInvestigation.selectNode('beta'));await page.waitForTimeout(1600);assert.equal(await page.locator('#selection-title').textContent(),'beta');assert.doesNotMatch(await page.locator('#evidence').textContent(),/HISTORICAL_ONLY/);console.log('PASS delayed saved-restore cannot overwrite newer selection');
    await page.locator('[data-view="reads"]').click();await page.getByRole('button',{name:'Inspect original bases + qualities'}).click();await page.locator('#comparison').fill('new-comparison');await page.waitForTimeout(1400);assert.equal(await page.evaluate(()=>window.ChromoSortInvestigation.state.result),null);console.log('PASS typed parameter edits invalidate pending evidence before blur');
    await page.reload();await page.locator('[data-seed="alpha"]').waitFor();assert.doesNotMatch(await page.locator('#message').textContent(),/authenticated launch URL/);console.log('PASS reload preserves local authentication in tab session only');

    await page.setViewportSize({width:620,height:900});assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth),true);
    assert.deepEqual(errors,[]);console.log('PASS responsive viewport and no uncaught browser errors');
  }finally{await browser.close();server.close();}
})().catch(e=>{console.error(e);server.close();process.exitCode=1;});
