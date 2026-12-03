import '@angular/compiler';
import {expect,it} from 'vitest';
import {SANGER_DEFAULTS,type SangerCandidate,type SangerDesignResult} from '../../src/app/models/sanger-design';
import {sangerDesignExample} from '../../src/app/utils/sanger-design.utils';
import {compareSangerSynth,generateSangerSynth,synthReferences} from '../../src/app/utils/sanger-synthetic-benchmark';
import {analyzeAlleleGroups} from '../../src/app/workers/core/sanger-allele-groups';
import {analyzeAutomaticSanger,automaticSangerSettings} from '../../src/app/workers/core/sanger-automatic';
import {exactBindingSites} from '../../src/app/workers/core/sanger-primer-designer';
import loadCommonOptimizer from '../probes/load-common-optimizer';

function twoTargetTraces(reverse:boolean){
 const references=[sangerDesignExample(2)[0]];
 const forwardPrimer='CCGGCGGGTACGACCATAAC',reversePrimer='CAGCGACTCCTTGAGTGACG';
 const sequence=reverse?reversePrimer:forwardPrimer,partner=reverse?forwardPrimer:reversePrimer;
 const sites=(primer:string)=>references.map(ref=>{
  const hit=exactBindingSites(primer,ref)[0];
  return {...hit,reference:ref.name,cutOffsets:ref.cuts.map(cut=>hit.direction==='forward'?cut-hit.end:hit.start-cut),
   extension:hit.direction==='forward'?ref.sequence.slice(hit.end):''};
 });
 const primary=sites(sequence),other=sites(partner);
 const candidate={
  id:'two-target',sequence,direction:reverse?'reverse':'forward',sites:primary,
  partner:{sequence:partner,sites:other,products:references.map((_,i)=>
   Math.max(primary[i].end,other[i].end)-Math.min(primary[i].start,other[i].start))},
 } as SangerCandidate;
 const design={references,candidates:[candidate],settings:{...SANGER_DEFAULTS,readEnd:1000,primerMin:20,primerMax:20}} as SangerDesignResult;
 const refs=synthReferences(design,candidate),ref=refs[0];
 const start=ref.cuts[1],before=ref.sequence[start];
 ref.alleles=[
  {id:1,percent:15,events:[{kind:'deletion',target:0,offset:0,length:3,sequence:''}]},
  {id:2,percent:20,events:[{kind:'substitution',target:1,offset:0,length:1,selectionStart:start,before,sequence:before==='A'?'C':'A'}]},
 ];
 return generateSangerSynth(design,candidate,refs);
}

it.each([false,true])('recovers two target-local edits in the whole-molecule adapter, reverse=%s',reverse=>{
 const data=twoTargetTraces(reverse),input=data.input;
 const analysis=analyzeAlleleGroups({
  amplicons:input.references,primer:input.primer!,sample:input.sample,control:input.control,
  ampliconConfirmed:true,synthetic:input.synthetic,
  settings:{...automaticSangerSettings(input),readEnd:1000,editStartRadius:10,maxIndel:input.maxDeletion},
 });
 expect(analysis.diagnostics?.algorithmVersion).toBe('sanger-sequence-groups-v4');
 expect(analysis.warnings.some(message=>message.includes('Length-mixture'))).toBe(false);
 const components=analysis.annotations![0].components;
 expect(components.every(component=>component.pathSizes?.length===2)).toBe(true);
 for(const row of compareSangerSynth(data,analysis).filter(row=>row.scope==='group'&&(row.truth??0)>0))
  expect(Math.abs(row.delta??100),row.group).toBeLessThan(1);
 const events=components.flatMap(component=>component.events||[]);
 expect(events.some(event=>event.target===1)).toBe(true);
 expect(events.some(event=>event.target===2&&event.inserted===event.end-event.start)).toBe(true);
},60_000);

it.each([false,true])('certifies both targets through automatic marginal analysis, reverse=%s',async reverse=>{
 const optimizer=await loadCommonOptimizer();
 const {input}=twoTargetTraces(reverse);
 const report=analyzeAutomaticSanger({...input,groupRecovery:true},undefined,optimizer);
 expect(report.marginalReport).toBeUndefined();
 expect(report.annotations?.[0].direction).toBe(reverse?'reverse':'forward');
 expect(report.annotations?.[0].cuts).toHaveLength(2);
 const certificate=report.diagnostics?.representativeSelection;
 expect(certificate?.certificate).toBe('original-primal-and-global-dual');
 expect(Math.abs(certificate!.minimum-certificate!.lower)).toBeLessThanOrEqual(1e-7);
 expect(certificate?.solver?.conic?.maximumViolation).toBeLessThanOrEqual(1e-7);
 const deletion=report.marginalGroups?.find(group=>group.target===1&&group.size===-3);
 expect(deletion?.status).toBe('bounded');
 expect(Math.abs(100*deletion!.fraction-15)).toBeLessThan(1);
 // A certified envelope must contain the fitted point from the same model.
 expect(deletion!.fractionRange[0]).toBeLessThanOrEqual(deletion!.fraction);
 expect(deletion!.fractionRange[1]).toBeGreaterThanOrEqual(deletion!.fraction);
 expect(report.substitutionSummaries?.map(summary=>summary.target).sort()).toEqual([1,2]);
},600_000);
