import {expect,it} from 'vitest';
import {readFileSync} from 'node:fs';
import {parseAbif} from '../../src/app/utils/abif';
import {fitAutomaticSanger} from '../../src/app/workers/core/sanger-automatic';
import {marginalSessions} from '../../src/app/workers/core/sanger-marginal-engine';
import {MarginalLinearSolver,marginalViolation} from '../../src/app/workers/core/sanger-marginal-lp';
import loadCommonOptimizer from '../probes/load-common-optimizer';

it('scores similar-99 through the product shared fit',async()=>{
 const base=new URL('../fixtures/sanger/homeolog-single/',import.meta.url);
 const c=JSON.parse(readFileSync(new URL('similar-99.json',base),'utf8'));
 const trace=(name:string)=>{
  const b=readFileSync(new URL(name,base));
  return parseAbif(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength),name);
 };
 const optimizer=await loadCommonOptimizer();
 const result=fitAutomaticSanger({groupRecovery:true,references:c.amplicons,primer:c.primer,control:trace(c.files.control),
  sample:trace(c.files.sample),maxDeletion:c.settings.maxIndel,maxInsertion:c.settings.maxIndel},s=>console.log("STAGE",s),optimizer);

 const target=marginalSessions.get(result)!.targets[0];
 const {program,point,measurements}=target;
 const totals=measurements!.map(({position,total})=>({position,total,fitted:total.reduce((v,[i,w])=>v+w*point[i],0)}));
 const queries=[...new Set([totals.find(m=>m.position===234)!,totals.find(m=>m.position===285)!,totals.reduce((left,right)=>left.fitted<right.fitted?left:right)])];
 const direct=new MarginalLinearSolver({...program,localBlocks:undefined,dualHint:undefined},optimizer);
 try {
  for(const {position,total,fitted} of queries){
   const answer=direct.solveToCompletion(total);
   const lower=direct.objectiveLowerBound();
   const violation=marginalViolation(program,answer.x);
   console.log('DONOR_MIN',JSON.stringify({position,fitted,minimum:answer.value,lower,violation}));
   expect(violation).toBeLessThanOrEqual(1e-7);
   expect(lower).toBeDefined();
   expect(answer.value-lower!).toBeLessThanOrEqual(1e-7);
  }
 }finally{direct.dispose();}
},600000);
