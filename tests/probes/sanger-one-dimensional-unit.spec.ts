import {loadArchivedProbeModule} from './load-archived-probe-module';
import{it,expect}from'vitest';import loadHighs from'../../public/vendor/highs-1.15.4/highs.mjs';import{materialize}from'../../src/app/workers/core/sanger-path-common';
(process.env.CASSAGO_ONE_DIM==='1'?it:it.skip)('jointly discovers a base and a continuous legal mass transfer',async()=>{
 const {assignTransferBases}=await loadArchivedProbeModule('resume-20261105-audit/one-dimensional-transfer.ts');

 const sequence='ACGT'.repeat(80),cut=100,old=[{start:cut,end:cut+1,inserted:'G'}],truth=[{start:cut,end:cut+1,inserted:'T'}],groups=[{events:[],size:0,sequence,weights:new Map([[0,.75]])},{events:old,size:0,sequence:materialize(sequence,old)!,weights:new Map([[0,.25]])}],positions=Array.from({length:20},(_,i)=>cut-4+i),observed=positions.map(p=>[...'ACGT'].map(b=>.8*Number(sequence[p]===b)+.2*Number(materialize(sequence,truth)![p]===b))),highs=await loadHighs();let last:any;
 const answer=assignTransferBases(sequence,cut,groups,positions,observed,{solve:(program,options)=>last=highs.solve(program,options)},{lower:observed,upper:observed,scale:947},5,{donor:1,receiver:0});expect(answer).not.toBeNull();expect(materialize(sequence,answer![1])).toBe(materialize(sequence,truth));expect(last.Columns.transfer.Primal).toBeCloseTo(.2,7);
});
