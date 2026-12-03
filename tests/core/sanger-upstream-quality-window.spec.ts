import { expect, it } from 'vitest';
import { TRACE_BASES, type SangerTrace } from '../../src/app/models/sanger-analysis';
import { parseSangerTrace } from '../../src/app/utils/sanger-trace';
import { writeSynthTrace } from '../../src/app/utils/sanger-synthetic-benchmark';
import { automaticSangerSettings } from '../../src/app/workers/core/sanger-automatic';
import { prepareMeasuredObservation } from '../../src/app/workers/core/sanger-measured-mixture';
import { prepare } from '../../src/app/workers/core/sanger-path-common';

const primer='ACGTCGTAGCTAGGATCCGA';

function fixture() {
  let seed=12586;
  const sequence=()=>Array.from({length:315},()=>{
    seed=(Math.imul(seed,1664525)+1013904223)>>>0;
    return 'ACGT'[seed>>>30];
  }).join('');
  const references=[100,221].map((cut,h)=>({
    name:'Source '+(h+1), sequence:primer+sequence(), cut:primer.length+cut,
  }));
  const parts=references.map(ref=>({sequence:ref.sequence.slice(primer.length),weight:0.5}));
  const trace=parseSangerTrace(writeSynthTrace(parts,315,'control'),'control.ab1');
  const control={...trace,quality:Uint8Array.from(trace.peaks,(_,p)=>p<13?20:40)};
  const settings={...automaticSangerSettings({references,maxDeletion:20,maxInsertion:20}),readEnd:1000};
  const {refs}=prepare(references,primer,settings);
  return {control,refs,settings};
}

it('uses three already qualified WT cycles as held-out coverage when the usual prefix is short',()=>{
  const {control,refs,settings}=fixture();
  const fit=prepareMeasuredObservation(refs,control,control,settings,()=>{});
  expect(fit.quality.start).toBe(8);
  expect(fit.trainingPositions).toHaveLength(24);
  expect(fit.validationPositions).toHaveLength(13);
  expect([...fit.trainingPositions,...fit.validationPositions].sort((a,b)=>a-b))
    .toEqual(Array.from({length:37},(_,i)=>18+i));
  expect(fit.calibration.validationR2).toBeGreaterThanOrEqual(0.8);
});

it('rejects the short prefix when the extra held-out fluorescence disagrees',()=>{
  const {control,refs,settings}=fixture();
  const corrupted=Object.fromEntries(TRACE_BASES.map(base=>[base,control.channels[base].slice()])) as SangerTrace['channels'];
  const start=Math.floor((control.peaks[14]+control.peaks[15])/2);
  const stop=Math.ceil((control.peaks[17]+control.peaks[18])/2);
  for(let index=start;index<stop;index++){
    for(const [channel,base] of TRACE_BASES.entries())
      corrupted[base][index]=control.channels[TRACE_BASES[(channel+1)%4]][index];
  }
  expect(()=>prepareMeasuredObservation(refs,control,{...control,channels:corrupted},settings,()=>{}))
    .toThrow('Insufficient reliable upstream calibration');
});

it('rejects a WT quality interval without forty protected upstream cycles',()=>{
  const {control,refs,settings}=fixture();
  const later={...control,quality:Uint8Array.from(control.peaks,(_,p)=>p<23?20:40)};
  expect(()=>prepareMeasuredObservation(refs,later,later,settings,()=>{}))
    .toThrow('Insufficient reliable upstream calibration');
});
