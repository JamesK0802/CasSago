import loadCommonOptimizer from '../probes/load-common-optimizer';
import '@angular/compiler';
import {it,expect} from 'vitest';
import {sangerDesignExample} from '../../src/app/utils/sanger-design.utils';
import {exactBindingSites} from '../../src/app/workers/core/sanger-primer-designer';
import {SANGER_DEFAULTS,SangerDesignResult,SangerCandidate} from '../../src/app/models/sanger-design';
import {synthReferences,generateSangerSynth,compareSangerSynth} from '../../src/app/utils/sanger-synthetic-benchmark';
import {analyzeAutomaticSanger,fitAutomaticSanger} from '../../src/app/workers/core/sanger-automatic';
import {SangerAnalysisPanelComponent} from '../../src/app/pages/sanger-analysis-panel/sanger-analysis-panel.component';
import {parseBenchmarkTruth} from '../../src/app/utils/sanger-benchmark';
import {certifyMarginalGroup} from '../../src/app/workers/core/sanger-marginal-details';
import {exactDisplayView} from '../../src/app/utils/sanger-exact-display';
import {materializeGroup} from '../../src/app/utils/sanger-truth-groups';
import {SangerAnnotationComponent} from '../../src/app/components/sanger-annotation/sanger-annotation.component';
function setup(reverse=false){const references=sangerDesignExample(),p='CCGGCGGGTACGACCATAAC',q='CAGCGACTCCTTGAGTGACG',sites=(seq:string)=>references.map(r=>{const h=exactBindingSites(seq,r)[0];return {...h,reference:r.name,cutOffsets:r.cuts.map(c=>h.direction==='forward'?c-h.end:h.start-c),extension:h.direction==='forward'?r.sequence.slice(h.end):''};});const primary=sites(reverse?q:p),other=sites(reverse?p:q),candidate={id:'test',sequence:reverse?q:p,direction:reverse?'reverse':'forward',sites:primary,partner:{sequence:reverse?p:q,sites:other,products:references.map((_,i)=>Math.max(primary[i].end,other[i].end)-Math.min(primary[i].start,other[i].start))}} as SangerCandidate,result={references,candidates:[candidate],settings:{...SANGER_DEFAULTS,readEnd:1000,primerMin:20,primerMax:20}} as SangerDesignResult;return{result,candidate,refs:synthReferences(result,candidate)};}
it('recovers the concrete indel representatives and the observed substitution proportions',async()=>{
 const optimizer=await loadCommonOptimizer();
 const {result,candidate,refs}=setup();
 const [insertion,deletion,substitution]=refs;
 insertion.alleles=[{id:1,percent:13,events:[{kind:'insertion',target:0,offset:-4,length:3,sequence:'GTA'}]}];
 deletion.alleles=[{id:1,percent:21,events:[{kind:'deletion',target:0,offset:3,length:2,sequence:''}]}];
 const cut=substitution.cuts[0],before=substitution.sequence[cut],after=before==='A'?'C':'A';
 substitution.alleles=[{id:1,percent:17,events:[{kind:'substitution',target:0,offset:0,length:1,selectionStart:cut,before,sequence:after}]}];
 const data=generateSangerSynth(result,candidate,refs);
 const analysis=fitAutomaticSanger({...data.input,groupRecovery:true},undefined,optimizer);
 expect(analysis.mixture?.passesChecks).toBe(true);
 const groups=analysis.marginalGroups!;
 for(const truth of data.truth.filter(t=>t.reference!==substitution.name)){
  const group=groups.find(g=>g.reference===truth.reference&&g.target===1&&g.size===Number(truth.pattern))!;
  const reference=data.input.references.find(r=>r.name===truth.reference)!;
  expect(Math.abs(100*group.fraction-truth.percent),truth.description).toBeLessThan(2);
  expect(group.representative?.witnessFraction).toBeGreaterThan(0);
  expect(materializeGroup(reference.sequence,group.representative!.events)).toBe(truth.inputSequence);
 }
 const annotation=analysis.annotations!.find(a=>a.name===substitution.name)!;
 const family=groups.find(g=>g.reference===substitution.name&&g.target===1&&g.size===0)!;
 const site=family.bases.find(p=>p.position===annotation.cut)!;
 expect(Math.abs(100*family.fraction*site.estimate['ACGT'.indexOf(after)]-17)).toBeLessThan(2);
 expect(Math.abs(100*family.fraction*site.estimate['ACGT'.indexOf(before)]-83)).toBeLessThan(2);
 const detail=certifyMarginalGroup(analysis,family.id,()=>{},false).next();
 if(!detail.done)throw Error('Expected a synchronous selected-group certificate.');
 expect(detail.value.group.status).toBe('bounded');
 expect(detail.value.group.substitutionRange![0]).toBeGreaterThan(.02);
 const shown=exactDisplayView({...annotation,marginalGroups:[detail.value.group]},0,60)
  .rows.find(row=>row.marginalRole==='substitution')!;
 expect(shown.tokens.some(t=>t.type==='substitute')).toBe(true);
 expect(shown.tokens.some(t=>t.type==='insert'||t.type==='delete')).toBe(false);
 expect(shown.positionLabel).toContain('Substitution');
 const panel=new SangerAnalysisPanelComponent({markForCheck(){}}as any);
 panel.result=analysis;
 panel.benchmarkEnabled=true;
 panel.benchmarkTruth=parseBenchmarkTruth({recipe:data.recipe,truth:data.truth});
 expect(panel.truthFor(substitution.name,0)?.wt).toBeCloseTo(.83);
 expect(panel.truthFor(substitution.name,0)?.substitution).toBeCloseTo(.17);
 expect(groups.flatMap(g=>g.representative?.events??[]).every(e=>!e.insertedSequence.includes('N'))).toBe(true);
},180000);

it('demonstrates that different substitution group recipes can generate identical measured traces',()=>{const {result,candidate,refs}=setup(),r=refs[0],cut=r.cuts[0],before=r.sequence.slice(cut,cut+2),after=before.replace(/[ACGT]/g,b=>b==='A'?'C':'A');r.alleles=[0,1].map(i=>({id:i+1,percent:10,events:[{kind:'substitution' as const,target:0,offset:i,length:1,selectionStart:cut+i,before:before[i],sequence:after[i]}]}));const separate=generateSangerSynth(result,candidate,refs);r.alleles=[{id:1,percent:10,events:[{kind:'substitution',target:0,offset:0,length:2,selectionStart:cut,before,sequence:after}]}];const combined=generateSangerSynth(result,candidate,refs);expect(new Uint8Array(separate.edit)).toEqual(new Uint8Array(combined.edit));expect(separate.truth.filter(t=>t.reference===r.name).map(t=>t.percent)).toEqual([80,10,10]);expect(combined.truth.filter(t=>t.reference===r.name).map(t=>t.percent)).toEqual([90,10]);});
it('collapses groups below the selected within-reference threshold without altering their mass',()=>{const p=new SangerAnnotationComponent();p.annotations=[{name:'R',reference:'ACGT'.repeat(80),cut:160,direction:'forward',share:1,estimable:true,components:[{size:0,fraction:.99,events:[]},{size:1,fraction:.006,events:[{target:1,start:160,end:160,inserted:1,insertedSequence:'A'}]},{size:-1,fraction:.004,events:[{target:1,start:160,end:161,inserted:0,insertedSequence:''}]}]}];p.ngOnChanges();expect(p.smallGroups).toHaveLength(2);expect(p.smallMass).toBeCloseTo(.01);expect(p.active?.rows.reduce((s,r)=>s+r.fraction,0)).toBeCloseTo(1);p.threshold=.5;expect(p.smallGroups).toHaveLength(1);p.threshold=0;expect(p.smallGroups).toHaveLength(0);});

it('escapes single-candidate substitution traps using blind joint candidate selection',async()=>{const optimizer=await loadCommonOptimizer();const {result,candidate,refs}=setup(),r=refs[0],cut=r.cuts[0];const sub=(offset:number,before:string,sequence:string)=>({kind:'substitution' as const,target:0,offset,length:before.length,selectionStart:cut+offset,before,sequence});r.alleles=[{id:1,percent:5,events:[{kind:'deletion',target:0,offset:3,length:1,sequence:''}]},{id:2,percent:8,events:[sub(-9,'TT','AC')]},{id:3,percent:11,events:[sub(6,'GTTA','CGGG')]},{id:4,percent:14,events:[sub(-8,'TTTAGT','AAACTG')]},{id:5,percent:17,events:[{kind:'insertion',target:0,offset:5,length:2,sequence:'GC'}]}];const data=generateSangerSynth(result,candidate,refs),analysis=analyzeAutomaticSanger({...data.input,groupRecovery:true},undefined,optimizer),rows=compareSangerSynth(data,analysis).filter(t=>t.reference===r.name&&t.scope==='group'&&(t.truth??0)>0);expect(rows).toHaveLength(6);for(const row of rows)expect(Math.abs(row.delta??100),row.group).toBeLessThan(1);},60000);
it('documents an actual insertion/substitution ambiguity in this reference without altering inference',()=>{const {result,candidate,refs}=setup(),r=refs[1],cut=r.cuts[0],before=r.sequence[cut+2];expect(before).toBe('T');r.alleles=[{id:1,percent:5,events:[{kind:'insertion',target:0,offset:-1,length:5,sequence:'TTCTT'}]},{id:2,percent:17,events:[{kind:'substitution',target:0,offset:2,length:1,selectionStart:cut+2,before,sequence:'C'}]}];const original=generateSangerSynth(result,candidate,refs);r.alleles[0].events[0].sequence='TTCCT';r.alleles[1].percent=12;const alternative=generateSangerSynth(result,candidate,refs);expect(new Uint8Array(original.edit)).toEqual(new Uint8Array(alternative.edit));expect(original.truth.find(t=>t.reference===r.name&&t.allele==='WT')?.percent).toBe(78);expect(alternative.truth.find(t=>t.reference===r.name&&t.allele==='WT')?.percent).toBe(83);});
