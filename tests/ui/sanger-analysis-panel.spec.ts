import '@angular/compiler';
import{it,expect,vi,afterEach}from'vitest';
import{readFileSync}from'node:fs';
import{SangerAnalysisPanelComponent}from'../../src/app/pages/sanger-analysis-panel/sanger-analysis-panel.component';
import{SangerDesignPageComponent}from'../../src/app/pages/sanger-design-page/sanger-design-page.component';
import type {SangerAnalysisResult} from '../../src/app/models/sanger-analysis';
import {plotTrace} from '../../src/app/workers/core/sanger-analysis';
const create=()=>new SangerAnalysisPanelComponent({markForCheck:vi.fn()}as any);
afterEach(()=>vi.unstubAllGlobals());
function workers(){const created:any[]=[];vi.stubGlobal('Worker',class{postMessage=vi.fn();terminate=vi.fn();onmessage:any;onerror:any;constructor(){created.push(this);}});return created;}
it('adds and removes references without a single/mixed setting or losing chromatograms',()=>{const p=create();p.loadDemo();const control=p.control,sample=p.sample;p.addReference();expect(p.mixed).toBe(true);expect(p.references).toHaveLength(2);expect(p.control).toBe(control);expect(p.sample).toBe(sample);p.removeReference(1);expect(p.mixed).toBe(false);expect(p.references).toHaveLength(1);});
it('loads one or multiple FASTA records into the same reference list',async()=>{const p=create();p.loadDemo();const sample=p.sample;const el={files:[{size:100,text:async()=>'>A\nACGT\n>B\nGGCC'}],value:'file'};await p.uploadReference({target:el}as any);expect(p.references.map(r=>r.name)).toEqual(['A','B']);expect(p.sample).toBe(sample);expect(el.value).toBe('');});
it('requires edited and WT chromatograms even when reference DNA is supplied',()=>{const w=workers(),p=create();p.loadDemo();p.control=null;p.run();expect(w).toHaveLength(0);expect(p.error).toMatch(/WT control/);});
it('copies a single WT control reference without requiring a separate FASTA',()=>{const p=create();p.loadDemo();const seq=p.control!.sequence;p.useControlReference();expect(p.references[0].sequence).toBe(seq.replace(/[^ACGTN]/g,'N'));expect(p.references[0].mode).toBe('guides');expect(p.references[0].targets).toBe('');expect(p.notice).toMatch(/WT-control.*gRNA/);});
it('requires distinct homeolog references and the common sequencing primer',()=>{const w=workers(),p=create();p.loadDemo(true);p.primer='';p.run();expect(w).toHaveLength(0);expect(p.error).toMatch(/sequencing primer/);});
it.each([false,true])('posts the same automatic contract for one and multiple references: %s',mixed=>{const w=workers(),p=create();p.loadDemo(mixed);p.maxDeletion=200;p.maxInsertion=6;p.run();const payload=w[0].postMessage.mock.calls[0][0];expect(payload.action).toBe('automatic');expect(payload.references).toHaveLength(mixed?2:1);expect(payload.maxDeletion).toBe(200);expect(payload.maxInsertion).toBe(6);expect(payload.settings).toBeUndefined();expect(payload.readStart).toBeUndefined();expect(payload.jointEngine).toBeUndefined();p.cancel();expect(w[0].terminate).toHaveBeenCalledOnce();});
it('rejects more than two targets',()=>{const w=workers(),p=create();p.loadDemo(true);p.references[0].targets+=', 400, 450';p.run();expect(p.error).toMatch(/one or two/);expect(w).toHaveLength(0);});
it('ignores messages from a cancelled analysis and terminates workers on destruction',()=>{const w=workers(),p=create();p.loadDemo();p.run();const old=w[0];p.cancel();p.run();old.onmessage({data:{type:'result',result:{referenceName:'stale'}}});expect(p.result).toBeNull();p.ngOnDestroy();expect(w[1].terminate).toHaveBeenCalledOnce();expect(p.busy).toBe(false);});
it('uploads a chromatogram and automatically offers its WT reference when none exists',async()=>{const p=create(),b=readFileSync(new URL('../fixtures/sanger/3100.ab1',import.meta.url));await p.loadFiles([{name:'control.ab1',size:b.length,arrayBuffer:async()=>b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength)}]as File[],'control');expect(p.control?.sequence.length).toBe(795);expect(p.references[0].sequence.length).toBe(795);});
it('keeps existing inputs if a malformed FASTA or template is supplied',async()=>{const p=create();p.loadDemo();const refs=p.references;expect(()=>p.applyTemplate({format:'wrong'})).toThrow();expect(p.references).toBe(refs);const el={files:[{size:10,text:async()=>'>A\nXYZ'}],value:'file'};await p.uploadReference({target:el}as any);expect(p.error).not.toBe('');expect(p.references).toBe(refs);});
it('imports supported design templates while ignoring old engine and read-range choices',()=>{const p=create(),sequence='CCGGCGGGTACGACCATAAC'+'ACGT'.repeat(120);p.applyTemplate({format:'casmango-sanger-analysis-v1',primer:'CCGGCGGGTACGACCATAAC',amplicons:[{name:'Product',sequence,cuts:[200]}],settings:{window:90,maxIndel:5,readStart:35,readEnd:500}});expect(p.references[0].targets).toBe('200');expect(p.maxDeletion).toBe(5);expect(p.maxInsertion).toBe(5);expect(p.sample).toBeNull();expect(p.control).toBeNull();});
it('changing the display window leaves fitted fractions unchanged and exports all components', () => {
  const [controlFraction, editedFraction] = [.6, .4];
  const workerList = workers();
  const panel = create();
  panel.loadDemo();
  panel.run();
  const worker = workerList[0];
  expect(worker.postMessage).toHaveBeenCalledWith(expect.objectContaining({primer: panel.primer}));

  const cut = Number(panel.references[0].targets);
  const readCut = cut - panel.references[0].sequence.indexOf(panel.control!.sequence);
  const result: SangerAnalysisResult = {
    method: 'mixture', direction: 'forward', referenceName: panel.references[0].name, synthetic: true,
    sampleName: panel.sample!.name, controlName: panel.control!.name,
    cutPosition: cut, alignmentIdentity: 1, alignment: [], variants: [], warnings: [],
    plots: [panel.control!, panel.sample!].map(trace => plotTrace(trace, readCut, 45, 45)),
    mixture: {
      components: [{size: 0, fraction: controlFraction}, {size: -1, fraction: editedFraction}],
      wt: controlFraction, indel: editedFraction, inFrame: 0, outOfFrame: editedFraction,
      r2: .99, rmse: .01, upstreamError: 0, bases: 120, fitStart: 0, fitEnd: 120,
      converged: true, passesChecks: true,
    },
  };
  worker.onmessage({data: {type: 'result', result}});

  const before = JSON.stringify(panel.result!.mixture);
  const wide = panel.displayedPlots[0].width;
  panel.window = 60;
  expect(panel.displayedPlots[0].width).toBeLessThan(wide);
  expect(JSON.stringify(panel.result!.mixture)).toBe(before);

  const download = vi.spyOn(panel as any, 'download').mockImplementation(() => {});
  panel.exportCsv();
  expect(String(download.mock.calls[0][1]).split('\r\n')).toHaveLength(result.mixture!.components.length + 1);
});
it('preserves primer-design state while switching the Sanger tab',()=>{const p=new SangerDesignPageComponent({markForCheck:vi.fn()}as any);p.loadExample();const rows=p.rows;p.activeSection='analysis';p.activeSection='design';expect(p.rows).toBe(rows);});
it('loads the synthetic homeolog demo atomically and preserves inputs on fetch failure',async()=>{const p=create();p.loadDemo();const old=p.sample;vi.stubGlobal('fetch',vi.fn(async()=>({ok:false})));await p.loadWheatDemo();expect(p.sample).toBe(old);expect(p.error).toMatch(/could not be loaded/);});

it('exports length evidence and unresolved placements for small classes without a display cutoff',()=>{
 const p=create(),support={status:'unresolved' as const,score:.5,requiredScore:4,scope:'reference-length' as const};
 p.result={referenceName:'A',mixture:{components:[{size:0,fraction:.995},{size:-1,fraction:.005}]},annotations:[{name:'A',reference:'ACGT'.repeat(30),cut:60,direction:'forward',share:1,estimable:true,components:[{size:0,fraction:.995},{size:-1,fraction:.002,support,events:[{target:1,start:58,end:59,inserted:0}]},{size:-1,fraction:.003,support,events:[{target:1,start:60,end:61,inserted:0}]}]}]}as any;
 const download=vi.spyOn(p as any,'download').mockImplementation(()=>{});expect(p.visibleComponents).toHaveLength(2);p.exportCsv();const csv=String(download.mock.calls[0][1]);expect(csv.split('\r\n')).toHaveLength(4);expect(csv).toContain('Length evidence unresolved');expect(csv).toContain('Best fit: Deletion base 61');expect(csv).toContain('0-based half-open; not confirmed edit sites');expect(csv).toContain('0.2');expect(csv).toContain('0.3');
});

it('adds the optional opposite pair to the same automatic payload and requires all its files',()=>{const w=workers(),p=create();p.loadDemo(true);p.addOpposite();p.run();expect(w).toHaveLength(0);expect(p.error).toContain('opposite');p.oppositePrimer='ACGTACGTACGTACGT';p.oppositeSample=p.sample;p.oppositeControl=p.control;p.run();const data=w[0].postMessage.mock.calls[0][0];expect(data.additionalReads).toHaveLength(1);expect(data.additionalReads[0].primer).toBe(p.oppositePrimer);expect(data.jointEngine).toBeUndefined();p.cancel();p.clearOpposite();expect(p.oppositeSample).toBeNull();expect(p.oppositeControl).toBeNull();});
it('posts two corresponding targets without a mode selector',()=>{const w=workers(),p=create();p.loadDemo(true);for(const ref of p.references)ref.targets+=', 420';p.run();expect(p.error).toBe('');expect(w[0].postMessage.mock.calls[0][0].references.every((r:any)=>r.cuts.length===2)).toBe(true);p.cancel();});

it('ignores the saved analysis mode and requests a selected group from the fitted worker',()=>{
 const w=workers(),panel=create();
 panel.loadDemo();
 panel.initialConfiguration={...panel.captureConfiguration(),marginalReport:'certified-ranges'} as any;
 expect(panel.captureConfiguration()).not.toHaveProperty('marginalReport');
 panel.run();
 expect(w[0].postMessage.mock.calls[0][0]).not.toHaveProperty('marginalReport');
 const group={id:'marginal:0:0:-1',reference:'A',target:1,status:'incomplete',fraction:.4};
 w[0].onmessage({data:{type:'result',result:{marginalReport:'fitted-points',marginalGroups:[group]}}});
 expect(w[0].terminate).not.toHaveBeenCalled();
 panel.requestMarginalDetail(group.id);
 const request=w[0].postMessage.mock.calls.at(-1)![0];
 expect(request).toMatchObject({action:'marginal-detail',groupId:group.id});
 w[0].onmessage({data:{type:'marginal-detail',requestId:request.requestId-1,detail:{group:{...group,status:'bounded'}}}});
 expect(panel.result?.marginalGroups?.[0].status).toBe('incomplete');
 const substitution={reference:'A',target:1,scope:'all-length-groups',fractionRange:[0,.02]};
 w[0].onmessage({data:{type:'marginal-detail',requestId:request.requestId,detail:{group:{...group,status:'bounded'},substitution}}});
 expect(panel.result?.marginalGroups?.[0].status).toBe('bounded');
 expect(panel.result?.substitutionSummaries).toEqual([substitution]);
 panel.requestCertifiedExport();
 expect(w[0].postMessage.mock.calls.at(-1)![0].action).toBe('marginal-report');
 panel.ngOnDestroy();
 expect(w[0].terminate).toHaveBeenCalledOnce();
});

const marginalGroups=[
 {id:'marginal:0:0:-1',reference:'A',target:1,status:'incomplete',fraction:.4},
 {id:'marginal:0:0:0',reference:'A',target:1,status:'incomplete',fraction:.5},
 {id:'marginal:0:0:1',reference:'A',target:1,status:'incomplete',fraction:.1},
];
function fittedSession(){
 const list=workers(),panel=create();
 panel.loadDemo();
 panel.run();
 const worker=list[0],result={marginalReport:'fitted-points',marginalGroups,plots:[]};
 const reply=(data:object)=>worker.onmessage({data});
 reply({type:'result',result});
 return {list,panel,worker,result,reply,sent:()=>worker.postMessage.mock.calls.at(-1)![0]};
}

it('cancels the obsolete group and runs only the latest queued detail on the retained fit',()=>{
 const {panel,worker,reply,sent}=fittedSession();
 const [first,second,third]=marginalGroups;
 panel.requestMarginalDetail(first.id);
 const original=sent();
 panel.requestMarginalDetail(second.id);
 expect(sent()).toEqual({action:'cancel-marginal',requestId:original.requestId});
 panel.requestMarginalDetail(third.id);
 expect(worker.postMessage.mock.calls.filter(([x]:any[])=>x.action==='cancel-marginal')).toHaveLength(1);
 reply({type:'marginal-progress',requestId:original.requestId,stage:'Old progress'});
 expect(panel.marginalDetailStage).toBe('Cancelling certification');
 // Results that raced with cancellation are acknowledged without applying them.
 reply({type:'marginal-detail',requestId:original.requestId,detail:{group:{...first,status:'bounded'}}});
 expect(panel.result?.marginalGroups?.[0].status).toBe('incomplete');
 const latest=sent();
 expect(latest).toMatchObject({action:'marginal-detail',groupId:third.id});
 reply({type:'marginal-cancelled',requestId:original.requestId});
 expect(panel.marginalBusy).toBe(third.id);
 reply({type:'error',requestId:latest.requestId,message:'Endpoint failed'});
 expect(panel.marginalError).toBe('Endpoint failed');
 expect(panel.marginalBusy).toBeNull();
 panel.requestMarginalDetail(third.id);
 expect(sent()).toMatchObject({action:'marginal-detail',groupId:third.id});
 expect(sent().requestId).toBeGreaterThan(latest.requestId);
 expect(worker.terminate).not.toHaveBeenCalled();
 panel.ngOnDestroy();
});

it('drops a closed queued group and abandons detail requests when switching target',()=>{
 const {panel,worker,reply,sent}=fittedSession();
 panel.requestMarginalDetail(marginalGroups[0].id);
 const original=sent();
 panel.requestMarginalDetail(marginalGroups[1].id);
 panel.cancelMarginalDetail(marginalGroups[1].id);
 reply({type:'marginal-cancelled',requestId:original.requestId});
 expect(panel.marginalBusy).toBeNull();
 expect(worker.postMessage).toHaveBeenCalledTimes(3);
 panel.requestMarginalDetail(marginalGroups[0].id);
 const detail=sent();
 panel.selectResultTarget(1);
 expect(sent()).toEqual({action:'cancel-marginal',requestId:detail.requestId});
 reply({type:'marginal-cancelled',requestId:detail.requestId});
 expect(panel.marginalBusy).toBeNull();
 panel.ngOnDestroy();
});

it('downloads the full certified JSON once after cancel and retry, retaining the displayed fit',()=>{
 const {panel,worker,result,reply,sent}=fittedSession();
 const download=vi.spyOn(panel as any,'download').mockImplementation(()=>{});
 panel.requestCertifiedExport();
 const cancelled=sent();
 panel.cancelMarginalDetail();
 expect(sent()).toEqual({action:'cancel-marginal',requestId:cancelled.requestId});
 reply({type:'marginal-report',requestId:cancelled.requestId,result:{marginalGroups}});
 expect(download).not.toHaveBeenCalled();
 panel.requestCertifiedExport();
 const fitted=sent();
 reply({type:'marginal-report',requestId:fitted.requestId,result});
 expect(panel.marginalError).toMatch(/could not be certified/);
 expect(download).not.toHaveBeenCalled();
 panel.requestCertifiedExport();
 const retried=sent();
 const certified={marginalGroups:marginalGroups.map(g=>({...g,status:'bounded',boundMethod:'certified-outer-envelope',fractionRange:[0,1]}))};
 for(let i=0;i<2;i++)reply({type:'marginal-report',requestId:retried.requestId,result:certified});
 expect(download).toHaveBeenCalledOnce();
 const [name,json]=download.mock.calls[0];
 expect(name).toBe('CasSago_result.json');
 expect(JSON.parse(String(json)).result.marginalGroups).toEqual(certified.marginalGroups);
 expect(panel.result).toBe(result);
 expect(worker.terminate).not.toHaveBeenCalled();
 panel.ngOnDestroy();
});

it('recovers from a retained worker message fault with a fresh analysis',()=>{
 const {panel,list,worker,result,reply,sent}=fittedSession();
 panel.requestCertifiedExport();
 const original=sent();
 worker.onmessageerror({});
 expect(panel.result).toBe(result);
 expect(panel.canCertifyMarginals).toBe(false);
 expect(panel.marginalError).toMatch(/session ended/);
 expect(worker.terminate).toHaveBeenCalledOnce();
 panel.run();
 reply({type:'error',requestId:original.requestId,message:'Late error'});
 expect(panel.marginalError).toBe('');
 expect(list).toHaveLength(2);
 panel.ngOnDestroy();
});
