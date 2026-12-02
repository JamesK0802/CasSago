import {expect,it} from 'vitest';
import {readFileSync} from 'node:fs';
import {parseAbif} from '../../src/app/utils/abif';
import {fitAutomaticSanger,type AutomaticSangerInput} from '../../src/app/workers/core/sanger-automatic';
import {marginalModelDiagnostics,marginalSessions,type MarginalMeasurement} from '../../src/app/workers/core/sanger-marginal-engine';
import {marginalViolation} from '../../src/app/workers/core/sanger-marginal-lp';
import {writeSynthTrace} from '../../src/app/utils/sanger-synthetic-benchmark';
import loadCommonOptimizer from '../probes/load-common-optimizer';

const directory=new URL('../fixtures/sanger/homeolog-single/',import.meta.url);
const fixture=JSON.parse(readFileSync(new URL('similar-99.json',directory),'utf8'));
const base={groupRecovery:true,references:fixture.amplicons,primer:fixture.primer,maxDeletion:10,maxInsertion:10};
const trace=(name:string)=>{
  const b=readFileSync(new URL(name,directory));
  return parseAbif(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength),name);
};
async function verify(input:AutomaticSangerInput,expected:{name:string;share:number;net:{size:number;fraction:number}[]}[]){
  const optimizer=await loadCommonOptimizer();
  let measurements:MarginalMeasurement[]=[];
  marginalModelDiagnostics.observe=observation=>{measurements=observation.measurements;};
  let result;
  try { result=fitAutomaticSanger(input,undefined,optimizer); }
  finally { delete marginalModelDiagnostics.observe; }
  const target=marginalSessions.get(result)!.targets[0];
  const prefix=result.diagnostics!.measuredValidation!;
  const fitted=result.pooled!.amplicons;
  const tolerance=1e-7;
  expect(marginalViolation(target.program,target.point)).toBeLessThanOrEqual(tolerance);
  expect(measurements.length).toBeGreaterThan(0);
  const lower=Math.min(...measurements.map(m=>m.measuredTotal?.[0]??0));
  expect(lower).toBeGreaterThan(tolerance);
  for(const m of measurements){
    expect(target.program.rows.some(row=>row.lower>=m.measuredTotal![0]&&row.upper===m.measuredTotal![1]
      &&row.terms.length===m.total.length&&row.terms.every(([i,w],k)=>m.total[k][0]===i&&m.total[k][1]===w))).toBe(true);
  }
  const rows=expected.map(e=>{
    const got=fitted.find(r=>r.name===e.name)!;
    const expected=new Map(e.net.map(v=>[v.size,v.fraction]));
    const estimates=new Map(got.components.map(v=>[v.size,v.fraction]));
    const conditionalTv=[...new Set([...expected.keys(),...estimates.keys()])].reduce((sum,k)=>
      sum+Math.abs((expected.get(k)??0)-(estimates.get(k)??0)),0)/2;
    return{reference:e.name,share:got.share,shareError:Math.abs(got.share-e.share),conditionalTv};
  });
  console.log('C2_FLUX_RESULT',JSON.stringify({rows,lower,cycles:measurements.length,passesChecks:result.mixture?.passesChecks,
    predictiveRmse:prefix.crossValidatedRmse,predictiveLimit:prefix.predictionLimit,
    representative:result.diagnostics!.representativeSelection}));
  expect(result.mixture!.passesChecks).toBe(true);
  for(const row of rows){
    expect(row.shareError).toBeLessThan(.05);
    expect(row.conditionalTv).toBeLessThan(.05);
  }
}
it('certifies positive fluorescence on every similar-99 cycle and preserves the existing gates',async()=>{
  await verify({...base,control:trace(fixture.files.control),sample:trace(fixture.files.sample)},fixture.truth.references);
},600000);
it.each([.4,.6])('preserves both gates on independent same-geometry calibration, sample A %s',async sampleA=>{
  const controlShares=[.6,.4],sampleShares=[sampleA,1-sampleA];
  const fractions=[.23,.34],sizes=[-2,3];
  const reference=base.references as {name:string;sequence:string;cut:number}[];
  const controlParts=reference.map((r,h)=>({sequence:r.sequence.slice(base.primer.length),weight:controlShares[h]}));
  const sampleParts=reference.flatMap((r,h)=>{
    const size=sizes[h],p=r.cut;
    const edited=r.sequence.slice(0,p)+(size>0?'CGA':'')+r.sequence.slice(p+Math.max(0,-size));
    return [
      {sequence:r.sequence.slice(base.primer.length),weight:sampleShares[h]*(1-fractions[h])},
      {sequence:edited.slice(base.primer.length),weight:sampleShares[h]*fractions[h]},
    ];
  });
  const control=parseAbif(writeSynthTrace(controlParts,800,'control'),'control');
  const sample=parseAbif(writeSynthTrace(sampleParts,800,'edit'),'edit');
  const expected=reference.map((r,h)=>({name:r.name,share:sampleShares[h],
    net:[{size:0,fraction:1-fractions[h]},{size:sizes[h],fraction:fractions[h]}]}));
  await verify({...base,control,sample},expected);
},600000);
