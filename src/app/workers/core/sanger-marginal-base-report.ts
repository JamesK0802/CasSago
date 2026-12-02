import type {CertificationCheckpoint} from './sanger-marginal-details';
import type {SangerAnalysisResult,SangerMarginalGroup} from '../../models/sanger-analysis';
import type {localBoundCertificates} from './sanger-local-bound-certificate';
import {marginalInputEvent,type MarginalInternalGroup,type MarginalSession,type MarginalReportTarget} from './sanger-marginal-engine';
import type {Prepared} from './sanger-path-common';
import {fittedMarginalRepresentative} from './sanger-marginal-representative';
import {marginalEndpointWitnesses} from './sanger-marginal-witness';
import {MarginalLinearSolver,marginalViolation,type LinearTerm} from './sanger-marginal-lp';

type Optimization = NonNullable<NonNullable<SangerAnalysisResult['diagnostics']>['optimization']>;
export interface MarginalReportFamily {
 g:MarginalInternalGroup;
 share:number;
 belowReporting:boolean;
 weak:boolean;
 bases:SangerMarginalGroup['bases'];
}
const DNA='ACGT';
const evaluate=(terms:LinearTerm[],point:number[])=>terms.reduce((sum,[index,value])=>sum+value*point[index],0);
const identical=(a:LinearTerm[],b:LinearTerm[])=>{
 const first=new Map(a),second=new Map(b);
 return first.size===second.size&&[...first].every(([index,value])=>second.get(index)===value);
};

export function fittedMarginalGroup(ref:Prepared,draft:MarginalReportTarget,g:MarginalInternalGroup,share:number,target:number):SangerMarginalGroup{
 const bases=draft.qs.map(p=>{
  const estimate=g.bases.get(p)!.map(form=>g.fraction?Math.max(0,evaluate(form,draft.point))/g.fraction:0);
  return {position:ref.reverse?ref.input.sequence.length-ref.offset-p-1:ref.offset+p,
   estimate:ref.reverse?estimate.reverse():estimate,lower:[],upper:[]};
 });
 return {id:g.id,reference:ref.name,target:ref.reverse?ref.cuts.length-target:target+1,size:g.size,
  fraction:g.fraction/share,fractionRange:[0,1],bases,scope:'read-cycle-by-length',boundMethod:'deferred-report-envelope',
  status:'incomplete',representative:fittedMarginalRepresentative(g,draft.point,ref,share,(start,end,inserted)=>marginalInputEvent(ref,start,end,inserted,target))};
}

/** Certify only the requested records while retaining the whole physical model. */
export function* reportMarginalBases(
 context:Pick<MarginalSession,'refs'|'optimizer'>,
 draft:MarginalReportTarget,
 records:MarginalReportFamily[],groups:SangerMarginalGroup[],target:number,budget:number,
 solver:MarginalLinearSolver,progress:(stage:string)=>void,
 recordOptimization:(entry:Optimization[number])=>void,
 localBounds:ReturnType<typeof localBoundCertificates>,checkpoint?:CertificationCheckpoint,
){
 const {refs,optimizer}=context,{program,point,qs,signatures}=draft;
 let substitutionSolver:MarginalLinearSolver|undefined;
 let fallbackQueries=0,fallbackSeconds=0;
   const certifiedBound=(q:number,terms:LinearTerm[],maximum=false)=>{const bound=localBounds.outerBound(q,terms,maximum);if(bound!==undefined)return bound;const started=performance.now();fallbackQueries++;try{return solver.solve(terms,maximum).value;}finally{fallbackSeconds+=(performance.now()-started)/1000;}};
  try{
   const endpointWitness=marginalEndpointWitnesses(program,point),boundCache=new Map<string,[number,number]>();
   // Process all groups at one coordinate before releasing its workspace.
   // This preserves warm solves without retaining a native LP per coordinate.
   for(const p of qs){const pause=checkpoint?.();if(pause)yield pause;progress('Bounding base proportions · target '+(target+1)+' · read '+(p+1));for(const record of records){const{g,weak,bases}=record,ref=refs[g.reference],forms=g.bases.get(p)!,extremes=weak?[false,false,false,false]:endpointWitness(g,p),estimate=forms.map(f=>g.fraction?Math.max(0,evaluate(f,point))/g.fraction:0),lower:number[]=Array(4).fill(0),upper:number[]=Array(4).fill(1),dependent=estimate.indexOf(Math.max(...estimate));
     if(!weak){for(let b=0;b<4;b++){if(b===dependent)continue;const form=forms[b];if(!form.length){lower[b]=0;upper[b]=0;}else if(identical(form,g.mass)){lower[b]=1;upper[b]=1;}else{const key=g.id+':'+b+':'+signatures.get(p);let bound=boundCache.get(key);if(!bound){const lo=extremes.some((yes,a)=>yes&&a!==b)?0:Math.max(0,Math.min(1,((certifiedBound(p,form))-1e-7)/Math.max(1e-30,g.fractionRange[1]))),hi=extremes[b]?1:g.fractionRange[0]>1e-8?Math.min(1,((certifiedBound(p,form,true))+1e-7)/g.fractionRange[0]):1;bound=[lo,hi];boundCache.set(key,bound);}lower[b]=bound[0];upper[b]=bound[1];}}lower[dependent]=Math.max(0,1-upper.reduce((n,v,b)=>n+(b===dependent?0:v),0));upper[dependent]=Math.min(1,1-lower.reduce((n,v,b)=>n+(b===dependent?0:v),0));}
     bases.push({position:ref.reverse?ref.input.sequence.length-ref.offset-p-1:ref.offset+p,estimate,lower,upper});
   }}
   for(const{g,share,belowReporting,weak,bases}of records){const ref=refs[g.reference];
    const result:SangerMarginalGroup={id:g.id,reference:ref.name,target:ref.reverse?ref.cuts.length-target:target+1,size:g.size,fraction:g.fraction/share,fractionRange:[Math.min(1,g.fractionRange[0]/share),Math.min(1,g.fractionRange[1]/share)],bases,scope:'read-cycle-by-length',boundMethod:belowReporting?'deferred-report-envelope':weak?'conservative-noise-envelope':'certified-outer-envelope',status:'bounded'};
    result.representative=fittedMarginalRepresentative(g,point,ref,share,(start,end,inserted)=>marginalInputEvent(ref,start,end,inserted,target));
    if(g.size===0){
     // Fréchet bounds on unchanged molecules: position marginals do not phase
     // multiple substitutions onto the same molecules.
     const shifts=[...new Set(g.edges.map(e=>e.incoming))];
     if(shifts.length===1)result.baselineReadOffset=ref.reverse?shifts[0]:-shifts[0];
     if(shifts.length===1&&!weak){
      let total=0,largest=0;
      for(const [i,q] of qs.entries()){
       const base=DNA.indexOf(ref.sequence[q-shifts[0]]);
       if(base<0)continue;
       total+=g.fractionRange[1]*(1-bases[i].lower[base]);
       largest=Math.max(largest,g.fractionRange[0]*(1-bases[i].upper[base]));
      }
      total=Math.min(total,budget,g.fractionRange[1]);
      if(largest<=1e-7){
       // Taking independent extrema for family mass and conditional WT can
       // lose definite substitution support. At one coordinate every
       // off-diagonal flow is a distinct substitution in this length family.
       const strongest=draft.positions.reduce<{q:number;terms:LinearTerm[];mass:number}|undefined>((best,q)=>{
        const terms=g.departures?.get(q);
        const mass=terms?evaluate(terms,point):0;
        return terms&&mass>(best?.mass??draft.tolerance*share)?{q,terms,mass}:best;
       },undefined);
       if(strongest){
        const pause=checkpoint?.();
        if(pause)yield pause;
        progress('Certifying observed substitution support · target '+(target+1)+' · read '+(strongest.q+1));
        const started=performance.now();
        fallbackQueries++;
        try{
         if(!substitutionSolver){
          substitutionSolver=new MarginalLinearSolver({...program,localBlocks:undefined},optimizer);
          substitutionSolver.setTimeSlice(30);
         }
         const fit=substitutionSolver.solve(strongest.terms);
         const lower=substitutionSolver.objectiveLowerBound();
         if(lower!==undefined&&Math.abs(fit.value-lower)<=1e-7&&marginalViolation(program,fit.x)<=1e-7){
          largest=Math.max(largest,Math.min(total,lower-1e-7));
         }
        }catch{/* An uncertified endpoint retains the existing outer envelope. */}
        finally{fallbackSeconds+=(performance.now()-started)/1000;}
       }
      }
      result.unmodifiedRange=[Math.max(0,(g.fractionRange[0]-total)/share),Math.max(0,Math.min(1,(g.fractionRange[1]-largest)/share))];
      result.substitutionRange=[largest/share,total/share];
     }else{
      result.unmodifiedRange=[0,Math.min(1,g.fractionRange[1]/share)];
      result.substitutionRange=[0,Math.min(1,g.fractionRange[1]/share)];
     }
    }
    if(ref.reverse)result.bases=result.bases.map(p=>({...p,estimate:[...p.estimate].reverse(),lower:[...p.lower].reverse(),upper:[...p.upper].reverse()}));
    groups.push(result);
   }
  }finally{substitutionSolver?.dispose();recordOptimization({target:target+1,variables:program.upper.length,rows:program.rows.length,coefficients:program.rows.reduce((n,r)=>n+r.terms.length,0),bounds:{geometrySolves:localBounds.geometryCache?.solves||0,geometryCacheHits:localBounds.geometryCache?.hits||0,localQueries:localBounds.stats.queries,localSeconds:localBounds.stats.seconds,fallbackQueries,fallbackSeconds},solver:structuredClone(solver.diagnostics)});}
}
