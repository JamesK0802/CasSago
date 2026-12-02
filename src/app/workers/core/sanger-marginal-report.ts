import type {CertificationCheckpoint} from './sanger-marginal-details';
import type {SangerMarginalGroup} from '../../models/sanger-analysis';
import type {MarginalSession} from './sanger-marginal-engine';
import type {MarginalLinearSolver} from './sanger-marginal-lp';
import {withinLengthDisplay} from './sanger-marginal-display';

/** Collect the next certified endpoint from each independent display group.
 * When their geometry matches, the existing flat solver can batch them.
 * Expanded insertion transports keep their own geometry and serial solver. */
export function* collectWithinLengthDisplays(
 session:MarginalSession,groups:SangerMarginalGroup[],threshold:number,shared?:MarginalLinearSolver,strict=false,witnesses:number[][]=[],checkpoint?:CertificationCheckpoint,
):Generator<Promise<void>,void>{
 const displayById=new Map(groups.map(group=>[group.id,group]));
 function* reports(){
  for(const target of session.targets)for(const group of target.groups){
   const display=displayById.get(group.id);
   if(display&&display.fraction>=threshold/100)yield {display,steps:withinLengthDisplay(session,target,group,display,strict,witnesses)};
  }
 }
 if(!shared){
  for(const {display,steps} of reports()){
   try{
    let step=steps.next();
    while(!step.done){
     const pause=checkpoint?.();if(pause)yield pause;
     step=steps.next(step.value.serial());
    }
    display.displayComponents=step.value;
   }catch(error){if(strict)throw error;}
   finally{steps.return(undefined);}
  }
  return;
 }
 const active=[...reports()].flatMap(({display,steps})=>{
  try{return [{display,steps,step:steps.next()}];}
  catch(error){steps.return(undefined);if(strict)throw error;return [];}
 });
 try{
  while(active.some(job=>!job.step.done)){
   const pause=checkpoint?.();if(pause)yield pause;
   const common=active.filter(job=>!job.step.done&&job.step.value.program===shared.program).slice(0,4);
   const ready=common.length?common:active.filter(job=>!job.step.done).slice(0,1);
   const pending=shared.prefetchLinear(common.flatMap(job=>job.step.done?[]:job.step.value.directions),strict);
   if(pending)yield pending;
   for(const job of ready){
    if(job.step.done)continue;
    const query=job.step.value;
    try{
     const value=query.program===shared.program?query.directions.map(({terms,maximize})=>shared.solve(terms,maximize).value):query.serial();
     job.step=job.steps.next(value);
    }catch(error){job.step=job.steps.return(undefined);if(strict)throw error;}
   }
  }
  for(const {display,step} of active)if(step.done)display.displayComponents=step.value;
 }finally{for(const {steps} of active)steps.return(undefined);}
}
