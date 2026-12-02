import {localBoundCertificates} from './sanger-local-bound-certificate';
import type {SangerAnalysisResult,SangerMarginalGroup,SangerSubstitutionSummary} from '../../models/sanger-analysis';
import {reportMarginalBases,type MarginalReportFamily} from './sanger-marginal-base-report';
import {marginalSessions,type MarginalSession,type MarginalReportTarget} from './sanger-marginal-engine';
import {MarginalLinearSolver,type LinearTerm} from './sanger-marginal-lp';
import {collectWithinLengthDisplays} from './sanger-marginal-report';
import {boundMarginalSubstitutions} from './sanger-marginal-substitution';

export type CertificationCheckpoint=()=>Promise<void>|undefined;
type Progress=(stage:string)=>void;
type Optimization=NonNullable<NonNullable<SangerAnalysisResult['diagnostics']>['optimization']>;
export interface MarginalGroupDetail {
 group:SangerMarginalGroup;
 substitution:SangerSubstitutionSummary;
}

type CoordinateBounds=ReturnType<typeof localBoundCertificates>;

function* reportTarget(
 session:MarginalSession,draft:MarginalReportTarget,target:number,solver:MarginalLinearSolver,
 progress:Progress,batch:boolean,optimization:Optimization,stage:Progress=progress,
 options?:{through:number;bounds:CoordinateBounds;parallel:boolean;witnesses:number[][]},
 checkpoint?:CertificationCheckpoint,
):Generator<Promise<void>,SangerMarginalGroup[]>{
 stage('Bounding length proportions · target '+(target+1));
 const families=draft.groups.slice(0,options?.through).map(g=>{
  const share=session.shares[g.reference];
  return {g,share,belowReporting:g.fraction/share<session.threshold/100};
 });
 const records:MarginalReportFamily[]=[];
 let batchedThrough=-1;
 for(const [index,{g,share,belowReporting}] of families.entries()){
  const pause=checkpoint?.();if(pause)yield pause;
  progress('Bounding length proportions · target '+(target+1)+' · '+session.refs[g.reference].name+' · '+g.size+' bp');
  if(batch&&!belowReporting&&index>batchedThrough){
   const forms:LinearTerm[][]=[];
   batchedThrough=index;
   while(batchedThrough<families.length&&forms.length<4){
    const family=families[batchedThrough++];
    if(!family.belowReporting)forms.push(family.g.mass);
   }
   batchedThrough--;
   const pending=options?.parallel
    ?solver.prefetchLinear(forms.flatMap(terms=>[{terms,maximize:false},{terms,maximize:true}]))
    :solver.prefetchBounds(forms);
   if(pending)yield pending;
   else batchedThrough=index;
  }
  let fractionRange:[number,number]=[0,share];
  if(!belowReporting&&g.mass.length){
   if(options?.parallel&&index===families.length-1){
    const low=solver.solve(g.mass),high=solver.solve(g.mass,true);
    options.witnesses.push(low.x,high.x);
    fractionRange=[Math.max(0,low.value-1e-7),Math.max(0,high.value+1e-7)];
   }else fractionRange=solver.bounds(g.mass);
  }
  if(fractionRange[1]>=1e-8)records.push({g:{...g,fractionRange},share,belowReporting,weak:fractionRange[1]<=3*session.noise||belowReporting,bases:[]});
 }
 stage('Bounding base proportions · target '+(target+1));
 const groups:SangerMarginalGroup[]=[];
 const bounds=options?.bounds??localBoundCertificates(draft.program,draft.point,draft.groups,session.optimizer);
 try{yield* reportMarginalBases(session,draft,records,groups,target,session.budget,solver,progress,entry=>optimization.push(entry),bounds,checkpoint);}
 finally{if(!options)bounds.dispose();}
 return groups;
}

const parentReports=new WeakMap<MarginalReportTarget,SangerMarginalGroup[]>();

const groupDetails=new WeakMap<MarginalSession,Map<string,MarginalGroupDetail>>();
const substitutionWitnesses=new WeakMap<MarginalReportTarget,number[][]>();
const substitutionDetails=new WeakMap<MarginalSession,Map<string,SangerSubstitutionSummary>>();
const completedReports=new WeakMap<MarginalSession,SangerAnalysisResult>();

export function* certifyMarginalGroup(
 result:SangerAnalysisResult,groupId:string,progress:Progress,batch:boolean,checkpoint?:CertificationCheckpoint,
):Generator<Promise<void>,MarginalGroupDetail>{
 const session=marginalSessions.get(result);
 const target=session?.targets.findIndex(t=>t.groups.some(g=>g.id===groupId))??-1;
 if(!session||target<0||!result.marginalGroups?.some(g=>g.id===groupId))throw Error('Select a length group from the current analysis.');
 let details=groupDetails.get(session);
 if(!details){details=new Map();groupDetails.set(session,details);}
 const cached=details.get(groupId);
 if(cached)return cached;
 const full=completedReports.get(session);
 const certified=full?.marginalGroups?.find(g=>g.id===groupId&&g.boundMethod!=='deferred-report-envelope');
 const summary=certified&&full?.substitutionSummaries?.find(s=>s.reference===certified.reference&&s.target===certified.target);
 if(certified&&summary)return {group:certified,substitution:summary};
 const draft=session.targets[target],index=draft.groups.findIndex(g=>g.id===groupId),internal=draft.groups[index];
 const cachedParents=parentReports.get(draft);
 const coordinateBounds=cachedParents?.some(g=>g.id===groupId)?undefined:localBoundCertificates(draft.program,draft.point,draft.groups,session.optimizer);
 const warm=coordinateBounds?.warmAcrossCoordinates??false;
 const parallel=!warm&&batch&&!!session.optimizer.conic?.linearBatch&&draft.program.upper.length>=100_000;
 const solver=new MarginalLinearSolver(draft.program,session.optimizer,parallel?'conic':'auto');
 const witnesses:number[][]=draft.primaryPoint?[draft.primaryPoint]:[];
 if(parallel)solver.setTimeSlice(600);
 let group:SangerMarginalGroup;
 try{
  let parents=cachedParents;
  if(!parents?.some(g=>g.id===groupId)){
   // The coordinate LP shares its basis between objectives at a read cycle.
   // When the geometry LP is also active, its basis crosses cycle boundaries,
   // so replay the entire target's ordered objective stream in that case.
   const updated=yield* reportTarget(session,draft,target,solver,progress,batch,[],progress,{
    through:warm?draft.groups.length:index+1,bounds:coordinateBounds!,
    parallel,witnesses,
   },checkpoint);
   parents=updated;
   parentReports.set(draft,parents);
  }
  const parent=parents.find(g=>g.id===groupId);
  if(!parent)throw Error('The selected family has no reportable mass.');
  group={...parent};
  progress('Separating supported within-length display profiles');
  yield* collectWithinLengthDisplays(session,[group],session.threshold,parallel||batch&&solver.hasLargeFlatConicRoute?solver:undefined,true,witnesses,checkpoint);
 }finally{coordinateBounds?.dispose();solver.dispose();}
 let summaries=substitutionDetails.get(session);
 if(!summaries){summaries=new Map();substitutionDetails.set(session,summaries);}
 const key=target+':'+internal.reference;
 let substitution=summaries.get(key);
 if(!substitution){
  progress('Bounding substitution signal across length groups');
  let witnesses=substitutionWitnesses.get(draft);
  if(!witnesses){witnesses=[];substitutionWitnesses.set(draft,witnesses);}
  [substitution]=yield* boundMarginalSubstitutions(draft,session.refs,session.shares,session.optimizer,progress,batch,internal.reference,witnesses,checkpoint);
  summaries.set(key,substitution);
 }
 const detail={group,substitution};
 details.set(groupId,detail);
 return detail;
}

/** Explicit certification of a retained fit for export and diagnostics. */
export function* certifyMarginalReport(
 fitted:SangerAnalysisResult,progress:Progress=()=>{},batch=false,checkpoint?:CertificationCheckpoint,
):Generator<Promise<void>,SangerAnalysisResult>{
 if(!fitted.marginalReport)return fitted;
 const session=marginalSessions.get(fitted);
 if(!session)throw Error('The original fitted analysis session is unavailable.');
 const cached=completedReports.get(session);
 if(cached)return cached;
 const {targets,refs,shares,optimizer}=session;
 const groups:SangerMarginalGroup[]=[],optimization:Optimization=[],substitutionSummaries:SangerSubstitutionSummary[]=[];
 const solver=new MarginalLinearSolver(targets[0].program,optimizer);
 const stageTimings=[...fitted.stageTimings||[]];
 let stage='',started=performance.now();
 const tick:Progress=next=>{
  const now=performance.now();
  if(stage)stageTimings.push({stage,seconds:(now-started)/1000});
  started=now;
  stage=next;
  if(next)progress(next);
 };
 try{
  for(const [target,draft] of targets.entries()){
   groups.push(...(yield* reportTarget(session,draft,target,solver,progress,batch,optimization,tick,undefined,checkpoint)));
  }
  tick('Bounding substitution signal across length groups');
  for(const draft of targets)substitutionSummaries.push(...(yield* boundMarginalSubstitutions(draft,refs,shares,optimizer,s=>progress('Bounding substitution signal across length groups · '+s),batch,undefined,undefined,checkpoint)));
  tick('Separating supported within-length display profiles');
  yield* collectWithinLengthDisplays(session,groups,session.threshold,batch&&solver.hasLargeFlatConicRoute?solver:undefined,false,undefined,checkpoint);
 }finally{solver.dispose();}
 tick('Preparing length and base-range results');
 const annotations=fitted.annotations?.map(a=>({...a,marginalGroups:groups.filter(g=>g.reference===a.name)}));
 const first=groups.filter(g=>g.target===1);
 const components=Array.from(new Set(first.map(g=>g.size))).sort((a,b)=>a-b).map(size=>({
  size,fraction:first.filter(g=>g.size===size).reduce((n,g)=>n+g.fraction*shares[refs.findIndex(r=>r.name===g.reference)],0),
 }));
 const netZero=components.find(c=>c.size===0)?.fraction||0;
 const wt=first.filter(g=>g.size===0).reduce((n,g)=>n+(g.unmodifiedRange?.[0]||0)*shares[refs.findIndex(r=>r.name===g.reference)],0);
 const mixture=fitted.mixture&&{...fitted.mixture,components,wt,indel:1-netZero,
  inFrame:components.filter(c=>c.size!==0&&c.size%3===0).reduce((n,c)=>n+c.fraction,0),
  outOfFrame:components.filter(c=>c.size%3!==0).reduce((n,c)=>n+c.fraction,0)};
 const validation=fitted.diagnostics?.measuredValidation;
 const diagnostics=fitted.diagnostics&&{...fitted.diagnostics,optimization,measuredValidation:validation&&{...validation,editingSensitivity:[1-netZero,1-netZero] as [number,number]}};
 const pooled=fitted.pooled&&{...fitted.pooled,amplicons:fitted.pooled.amplicons.map(a=>({...a,
  components:first.filter(g=>g.reference===a.name).map(g=>({size:g.size,fraction:g.fraction}))}))};
 const result:SangerAnalysisResult={...fitted,marginalReport:undefined,annotations,marginalGroups:groups,mixture,pooled,diagnostics,substitutionSummaries,stageTimings,
  warnings:['Base ranges are coordinate-wise feasible envelopes, not independently selectable haplotypes. Zero net length is not a WT call. Sequence alternatives are calculated only on request.',...fitted.warnings.slice(1)]};
 tick('');
 completedReports.set(session,result);
 marginalSessions.set(result,session);
 return result;
}
