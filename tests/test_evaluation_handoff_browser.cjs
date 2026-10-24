/* Optional real-evaluation browser acceptance. Use a running investigation and
   CHROMOSORT_EVALUATION_DIRECTORY plus CHROMOSORT_INVESTIGATION_URL. Never commit tokens. */
const {chromium}=require(process.env.CHROMOSORT_PLAYWRIGHT_MODULE||'playwright');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const {pathToFileURL}=require('node:url');
(async()=>{
  const directory=process.env.CHROMOSORT_EVALUATION_DIRECTORY;
  const launch=process.env.CHROMOSORT_INVESTIGATION_URL;
  assert.ok(directory&&launch,'Set the evaluation directory and authenticated investigation URL');
  const scan=JSON.parse(fs.readFileSync(path.join(directory,'scan.json'),'utf8'));
  const target=process.env.CHROMOSORT_REVIEW_CONTIG||'ptg000117l';
  const event=scan.proposals.find(row=>row.target===target);
  assert.ok(event,'Requested contig must be present in the evaluation queue');
  const browser=await chromium.launch({headless:true,...(process.env.CHROMOSORT_CHROMIUM_EXECUTABLE?{executablePath:process.env.CHROMOSORT_CHROMIUM_EXECUTABLE}:{})});
  try{
    const context=await browser.newContext({viewport:{width:1440,height:1000}});
    const page=await context.newPage();
    await page.goto(pathToFileURL(path.join(directory,'index.html')).href);
    await page.locator('#launch').fill(launch);
    const popupPromise=context.waitForEvent('page');
    await page.getByRole('row').filter({has:page.getByRole('cell',{name:target,exact:true})}).getByRole('link',{name:'Investigate',exact:true}).click();
    const investigation=await popupPromise;
    investigation.setDefaultTimeout(120000);
    const errors=[];investigation.on('pageerror',error=>errors.push(error.message));
    await investigation.waitForFunction(()=>window.ChromoSortInvestigation?.state.result?.operation==='query_overlaps');
    const state=await investigation.evaluate(()=>({node:window.ChromoSortInvestigation.state.node,event:window.ChromoSortInvestigation.state.event,curation:window.ChromoSortInvestigation.state.curation}));
    assert.equal(state.node,target);assert.equal(state.event,event.event_id);
    assert.equal(state.curation.assembly_sha256,scan.assembly.sha256);
    assert.equal(new URL(investigation.url()).hash,'');
    console.log('PASS actual evaluation link retains native contig, event and exact assembly identity');
    await investigation.locator('[data-view="reference"]').click();
    await investigation.waitForFunction(()=>window.ChromoSortInvestigation.state.result?.operation==='query_reference_evidence');
    assert.equal(await investigation.evaluate(()=>window.ChromoSortInvestigation.state.result.result.status),'ready');
    console.log('PASS linked reference evidence loads from the initialized FASTA stage');
    await investigation.locator('[data-rail="decisions"]').click();
    await investigation.locator('[data-event]').first().waitFor();
    assert.ok(await investigation.locator('[data-event]').count()>0);
    if(process.env.CHROMOSORT_REVIEW_OUTPUT){
      await investigation.locator('#save-open').click();
      await investigation.locator('#finding-kind').selectOption('finding');
      const title='FASTA-first browser validation: '+target;
      await investigation.locator('#finding-title').fill(title);
      await investigation.locator('#finding-notes').fill('Reference placement is a review target. This browser check does not resolve the C/T cohort origin; retain sequence and defer curation.');
      await investigation.locator('#save-finding').click();
      const saved=investigation.locator('.nav-card').filter({has:investigation.getByRole('button',{name:title,exact:true})});
      await saved.getByRole('button',{name:'Review finding',exact:true}).click();
      await investigation.locator('#review-reviewer').fill('PI227687 browser acceptance');
      await investigation.locator('#review-notes').fill('Origin remains unresolved. Export defer; no cut, correction or graph join is justified by this browser validation.');
      await investigation.locator('#review-output').fill(process.env.CHROMOSORT_REVIEW_OUTPUT);
      assert.equal(await investigation.locator('#review-decision').inputValue(),'defer');
      await investigation.locator('#review-export').click();
      await investigation.locator('#review-result').getByText(/Review exported to/).waitFor();
      const handoff=JSON.parse(fs.readFileSync(path.join(process.env.CHROMOSORT_REVIEW_OUTPUT,'handoff.json'),'utf8'));
      assert.equal(handoff.decision,'defer');assert.equal(handoff.event_id,event.event_id);
      assert.equal(handoff.sequence_changed,false);assert.ok(handoff.pending_event_count>0);
      console.log('PASS actual saved finding exports a deferred review and keeps other events pending');
    }
    if(process.env.CHROMOSORT_SCREENSHOT)await investigation.screenshot({path:process.env.CHROMOSORT_SCREENSHOT,fullPage:true});
    assert.deepEqual(errors,[]);
    console.log('PASS evaluation Decisions queue and browser execution without errors');
  }finally{await browser.close();}
})().catch(error=>{console.error(error);process.exitCode=1;});
