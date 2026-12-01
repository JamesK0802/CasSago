import {loadArchivedProbeModule} from './load-archived-probe-module';
import{it,expect}from'vitest';import loadHighs from'../../public/vendor/highs-1.15.4/highs.mjs';import{materialize}from'../../src/app/workers/core/sanger-path-common';
(process.env.CASSAGO_CLASS_TRANSFER==='1'?it:it.skip)('jointly redistributes one donor into multiple distinct measured alleles',async()=>{
 const {assignClassTransferBases}=await loadArchivedProbeModule('resume-20261105-audit/class-transfer.ts');

 const sequence='ACGT'.repeat(80),cut=100,genotypes=[[],[{start:97,end:98,inserted:'T'}],[{start:112,end:113,inserted:'C'}]],truth=[.65,.2,.15],old=[.85,.1,.05],positions=Array.from({length:24},(_,i)=>95+i),words=genotypes.map(es=>materialize(sequence,es)!),observed=positions.map(p=>[...'ACGT'].map(b=>words.reduce((s,w,i)=>s+truth[i]*Number(w[p]===b),0))),groups=genotypes.map((es,i)=>({events:es,size:0,sequence:words[i],editable:i>0,weights:new Map([[0,old[i]]])})),solver=await loadHighs();let last:any;
 const result=assignClassTransferBases(sequence,cut,groups,positions,observed,{solve:(program,options)=>last=solver.solve(program,options),createModel:()=>{const m=solver.createModel(),get=m.getSolution.bind(m);m.getSolution=()=>{const result=get();last={Columns:Object.fromEntries(Array.from(result.colValue,(v:number,i:number)=>[m.getColName(i),{Primal:v}]))};return result;};return m;}},{lower:observed,upper:observed,scale:947},5,{donor:0,receivers:[1,2]});expect(result).not.toBeNull();const weights=[old[0]*(1-last.Columns.totalTransfer.Primal),old[1]+old[0]*last.Columns.transfer1.Primal,old[2]+old[0]*last.Columns.transfer2.Primal],found=result!.map(es=>materialize(sequence,es)!);
 expect(last.Columns.transfer1.Primal).toBeGreaterThan(0);expect(last.Columns.transfer2.Primal).toBeGreaterThan(0);
 for(let i=0;i<positions.length;i++)for(let b=0;b<4;b++)expect(found.reduce((s,w,j)=>s+weights[j]*Number(w[positions[i]]==='ACGT'[b]),0)).toBeCloseTo(observed[i][b],8);
});
