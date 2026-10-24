/* Optional real-data acceptance. Requires a running server and the generated query-examples.json.
   CHROMOSORT_INVESTIGATION_URL holds its authenticated launch URL; never committed. */
const {chromium}=require(process.env.CHROMOSORT_PLAYWRIGHT_MODULE||'playwright');
const fs=require('node:fs');const assert=require('node:assert/strict');
const fixture=JSON.parse(fs.readFileSync(process.env.CHROMOSORT_ACCEPTANCE_EXAMPLES,'utf8'));
(async()=>{const browser=await chromium.launch({headless:true});const page=await browser.newPage({viewport:{width:1440,height:1100}});const errors=[];page.on('pageerror',e=>errors.push(e.message));page.setDefaultTimeout(120000);
try{
 await page.goto(process.env.CHROMOSORT_INVESTIGATION_URL);await page.waitForFunction(()=>window.ChromoSortInvestigation?.state.result?.operation==='query_overlaps');
 assert.match(await page.locator('#graph').textContent(),/ptg000031l/);console.log('PASS authentic ptg000031l graph neighborhood');
 await page.locator('#seed').fill('ptg000117l');await page.locator('#locate button').click();await page.waitForFunction(()=>window.ChromoSortInvestigation.state.node==='ptg000117l'&&window.ChromoSortInvestigation.state.result?.operation==='query_overlaps');
 await page.locator('[data-view="reference"]').click();await page.waitForFunction(()=>window.ChromoSortInvestigation.state.result?.operation==='query_reference_evidence');
 assert.equal(await page.evaluate(()=>window.ChromoSortInvestigation.state.result.result.status),'ready');console.log('PASS authentic linked reference placement');
 await page.locator('[data-view="unitigs"]').click();await page.getByRole('button',{name:'Find contributing intervals'}).click();await page.waitForFunction(()=>window.ChromoSortInvestigation.state.result?.operation==='query_utg_intervals');
 assert.match(await page.locator('#evidence').textContent(),/utg005335l/);console.log('PASS contributing utg005335l correspondence');
 // Use the documented native windows through the visible shared interval controls.
 const selected=fixture.read_support.selections;await page.locator('#add-interval').click();
 for(let i=0;i<selected.length;i++){const row=selected[i];for(const key of ['source_id','segment','start','end','orientation']){const control=page.locator(`[data-interval="${i}"][data-key="${key}"]`);if(key==='source_id'||key==='orientation')await control.selectOption(String(row[key]));else{await control.fill(String(row[key]));await control.dispatchEvent('change');}}}
 await page.getByRole('button',{name:'Local alignment',exact:true}).click();await page.waitForFunction(()=>window.ChromoSortInvestigation.state.result?.operation==='query_unitig_alignment');assert.equal(await page.evaluate(()=>window.ChromoSortInvestigation.state.result.result.rows.length),2);console.log('PASS original contig/unitig one-base context local alignment');
 await page.locator('[data-view="reads"]').click();await page.locator('#comparison').fill(fixture.read_support.comparison_contig);await page.locator('#comparison').dispatchEvent('change');await page.locator('#flank-filter').selectOption('conflicting');await page.getByRole('button',{name:'Inspect original bases + qualities'}).click();await page.waitForFunction(()=>window.ChromoSortInvestigation.state.result?.operation==='query_read_support');
 assert.equal(await page.evaluate(()=>window.ChromoSortInvestigation.state.result.result.matching_reads),15);assert.ok(await page.locator('.base[title*="Phred"]').count()>0);console.log('PASS 15 conflicting recruited reads with original qualities');
 await page.locator('[data-view="copies"]').click();for(let i=0;i<2;i++){await page.locator('#site-'+i).fill(String(fixture.read_copies.sites[i].position));await page.locator('#base-'+i).selectOption(fixture.read_copies.sites[i].base);}
 await page.getByRole('button',{name:'Search candidate copies'}).click();await page.waitForFunction(()=>window.ChromoSortInvestigation.state.result?.operation==='query_read_copies');assert.match(await page.locator('#evidence').textContent(),/utg001076l/);console.log('PASS C/T cohort candidate utg001076l');
 await page.locator('[data-neighbor="utg001076l"]').click();await page.waitForFunction(()=>window.ChromoSortInvestigation.state.result?.operation==='query_unitig_neighbors');assert.match(await page.locator('#evidence').textContent(),/utg001101l/);console.log('PASS candidate neighboring-unitig evidence, original cohort membership retained');
 await page.locator('#candidate-neighborhood svg').waitFor();
 await page.screenshot({path:process.env.CHROMOSORT_SCREENSHOT||'/private/tmp/chromosort-investigation-real-browser.png',fullPage:true});
 assert.deepEqual(errors,[]);console.log('PASS no uncaught browser errors across real-data navigation');
}finally{await browser.close();}})().catch(e=>{console.error(e);process.exitCode=1;});
