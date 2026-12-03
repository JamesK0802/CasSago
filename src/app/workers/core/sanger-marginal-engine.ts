import {fitGroupedIntensities} from './sanger-grouped-mixture';
import {VerifiedInfeasibleConicModel} from './sanger-conic-solver';
import {measuredPhotonBounds} from './sanger-measured-photon-bounds';
import {emissionUncertainty} from './sanger-emission-uncertainty';
import {calibrateRegionalResponse} from './sanger-regional-calibration';
import {rebasePhotonForms} from './sanger-photon-state-rebase';
import {verifiedZeroDeparturePoint} from './sanger-initial-marginal-fit';
import {selectMarginalRepresentative} from './sanger-representative-selection';
import {spectralBoxCertificates} from './sanger-spectral-box-certificate';
import {seedQuadraticTangents} from './sanger-quadratic-envelope';
import {regionalLengthInitialization,type RegionalLengthWindow} from './sanger-regional-length-fit';
import {originPrefixes} from './sanger-origin-prefix';
import {fittedMarginalGroup} from './sanger-marginal-base-report';
import {simultaneousResidualLimit} from './sanger-marginal-noise';
import type {SangerAnalysisResult,SangerMarginalGroup,SangerJointEvent} from '../../models/sanger-analysis';
import type {SignalPathInput,Prepared} from './sanger-path-common';
import {prepare} from './sanger-path-common';
import {prepareMeasuredObservation} from './sanger-measured-mixture';
import {mixPhase,pairedReferencePeaks,phaseNeighbor} from './sanger-signal';
import {plotTrace} from './sanger-analysis';
import type {SangerLinearOptimizer} from './sanger-discrete-phase';
import {MarginalLinearSolver,LP_INFINITY,type MarginalProgram,type LinearTerm} from './sanger-marginal-lp';
const DNA='ACGT',SUB_RADIUS=45;
export interface MarginalEdge {prefixColumns?:number[];reference:number;target:number;incoming:number;outgoing:number;size:number;start:number;mass:number;free:Map<number,number[]>}
export interface MarginalInternalGroup {sharedInsertions?:boolean;flow?:Map<number,{unchanged:{base:number;column:number;cap:LinearTerm[]}[];changed:number[]}>;dye?:Map<number,LinearTerm[][]>;departures?:Map<number,LinearTerm[]>;id:string;reference:number;target:number;size:number;mass:LinearTerm[];bases:Map<number,LinearTerm[][]>;edges:MarginalEdge[];fraction:number;fractionRange:[number,number]}
export interface MarginalMeasurement {position:number;measuredTotal?:[number,number];forms:LinearTerm[][];total:LinearTerm[];observed:number[]}
export interface MarginalTargetState {primaryPoint?:number[];measurements?:MarginalMeasurement[];program:MarginalProgram;groups:MarginalInternalGroup[];edges:MarginalEdge[];point:number[];positions:number[];tolerance:number}
export interface MarginalReportTarget extends MarginalTargetState {qs:number[];signatures:Map<number,number>}
export interface MarginalSession {refs:Prepared[];shares:number[];targets:MarginalReportTarget[];noise:number;budget:number;threshold:number;optimizer:SangerLinearOptimizer;pages:Map<string,unknown>}
export const marginalSessions=new WeakMap<SangerAnalysisResult,MarginalSession>();
/** Optional scientific diagnostics; no truth or inference policy is supplied. */
export const marginalModelDiagnostics:{observe?:(model:{program:MarginalProgram;refs:Prepared[];shares:number[];targets:MarginalTargetState[];states:{size:number;column:number}[][][];noise:number;phaseSeed:{column:number;value:number}[];representativePhaseSeed?:{column:number;value:number}[];measurements:MarginalMeasurement[];spectralPositions:number[];departures:LinearTerm[]})=>void;primaryFit?:(proof:{point:number[];value:number;lower:number|undefined;shadow:number[];planes:{terms:LinearTerm[];upper:number}[]})=>void}={};
const evaluate=(terms:LinearTerm[],x:number[])=>terms.reduce((n,[i,w])=>n+w*x[i],0);
const sumTerms=(lists:LinearTerm[][])=>{const m=new Map<number,number>();for(const list of lists)for(const[i,w]of list)m.set(i,(m.get(i)||0)+w);return[...m].filter(([,w])=>Math.abs(w)>1e-14)as LinearTerm[];};
const identical=(a:LinearTerm[],b:LinearTerm[])=>{const x=new Map(a),y=new Map(b);return x.size===y.size&&[...x].every(([i,v])=>y.get(i)===v);};
export function marginalInputEvent(ref:Prepared,start:number,end:number,inserted:string,target:number):SangerJointEvent{const a=ref.offset+start,b=ref.offset+end;return{target:ref.reverse?ref.cuts.length-target:target+1,start:ref.reverse?ref.input.sequence.length-b:a,end:ref.reverse?ref.input.sequence.length-a:b,inserted:inserted.length,insertedSequence:ref.reverse?[...inserted].reverse().map(c=>({A:'T',C:'G',G:'C',T:'A'}[c]||'N')).join(''):inserted};}
/** The SAME continuous state-flow model for every sample, reference and target.
 * Flanks identify length marginals; local geometry and base flows retain
 * uncertainty. No input allele count, truth, reporting threshold or synth selector
 * enters fitting. A single fitted display proposal is saved per family; further alternatives are lazy. */
class UnresolvedDonorFluorescence extends Error {}
class UnresolvedPooledRadiometry extends Error {}
export function fitMarginalSanger(input:SignalPathInput,progress:(s:string)=>void,optimizer:SangerLinearOptimizer):SangerAnalysisResult{
 try{
  return fitMeasuredDomain(input,progress,optimizer,false);
 }catch(error){
  if(error instanceof UnresolvedDonorFluorescence){
   progress('Qualifying an independent measured photon bound');
   return fitMeasuredDomain(input,progress,optimizer,true);
  }
  if(error instanceof UnresolvedPooledRadiometry){
   progress('Rechecking a separated measured photon model');
   return fitMeasuredDomain(input,progress,optimizer,false,true);
  }
  throw error;
 }
}
function fitMeasuredDomain(input:SignalPathInput,progress:(s:string)=>void,optimizer:SangerLinearOptimizer,useMeasuredBounds:boolean,separatedPhotons=false):SangerAnalysisResult{

 const optimization:NonNullable<NonNullable<SangerAnalysisResult['diagnostics']>['optimization']>=[],timings:{stage:string;seconds:number}[]=[],started=performance.now();let last=started,stage='Registering measured fluorescence';
 const tick=(next:string)=>{const now=performance.now();if(now>last)timings.push({stage,seconds:(now-last)/1000});last=now;stage=next;progress(next);};
 const {refs,report,maxDeletion,maxInsertion}=prepare(input.amplicons,input.primer,input.settings),observation=prepareMeasuredObservation(refs,input.control,input.sample,input.settings,s=>tick(s),useMeasuredBounds),{raw,calibration,quality}=observation,shares=observation.shares.slice(),noise=Math.sqrt(observation.noise),analysisEnd=Math.min(observation.end,observation.c.length-maxDeletion*refs[0].cuts.length-1,quality.end-maxDeletion*refs[0].cuts.length-1),groups:SangerMarginalGroup[]=[],lengths:{size:number;fraction:number}[][][]=[],count=refs[0].cuts.length;let squaredError=0,signalVariance=0,signalRows=0,heldOutError=0,heldOutVariance=0,heldOutRows=0;
 let discordantPositions=0,maxPositionRmse=0;
 let regionalResponse=(h:number,p:number)=>1;
 let applyTransfer=observation.transferByReference.apply;
 const emissions=observation.intensity.responses,emissionMeans=observation.intensity.novelByReference,cycleEnvelope=observation.intensity.cycleEnvelope,dyeAt=(h:number,p:number,dye:number[])=>applyTransfer(h,p,dye).map(v=>v*regionalResponse(h,p)*cycleEnvelope(h,p)),emit=(h:number,shift:number,p:number)=>dyeAt(h,p,emissions[h][p-shift]?.map(v=>v/cycleEnvelope(h,p-shift))||emissionMeans[h][DNA.indexOf(refs[h].sequence[p-shift])]||[0,0,0,0]);
 tick('Fitting invariant-flank length proportions');
 const flankPositions:number[][]=[],flowWindows:RegionalLengthWindow[]=[];
 for(let t=0;t<count;t++){
  const left=Math.max(...refs.map(r=>r.cuts[t]))+Math.max(SUB_RADIUS+t*maxInsertion,(t+1)*maxInsertion+3)+5,right=Math.min(analysisEnd,...refs.map(r=>t+1<count?r.cuts[t+1]-Math.max(SUB_RADIUS+(t+1)*maxDeletion,(t+2)*maxDeletion+3)-5:analysisEnd)),ps=Array.from({length:Math.max(0,right-left)},(_,i)=>left+i);
  // Hypothesis count alone cannot establish identifiability under known
  // control spectra, nonnegativity and the complete joint constraints.
  // Require independent flank validation; preserve every requested class and
  // let original-model certificates, predictive QC and bounds decide support.
  if(ps.length<20)throw Error(
   `Insufficient invariant flank for independent signal validation. Target ${t+1} has ${ps.length} cycles. At least 20 are required.`,
  );
  flankPositions.push(ps);flowWindows.push({classes:refs.flatMap((_,h)=>Array.from({length:(t+1)*(maxDeletion+maxInsertion)+1},(_,i)=>({reference:h,size:i-(t+1)*maxDeletion}))).map(c=>({...c,column:ps.flatMap(p=>mixPhase(emit(c.reference,c.size,p),emit(c.reference,c.size,phaseNeighbor(p,calibration.lag)),calibration.lag))})),observed:ps.flatMap(p=>raw[p])});
 }
 const preliminary=regionalLengthInitialization(flowWindows,flankPositions,shares,observation.fitDelta,observation.transferByReference);
 let initialization=calibrateRegionalResponse(flowWindows,flankPositions,shares,preliminary.delta,{positions:observation.trainingPositions,columns:refs.map((_,h)=>observation.trainingPositions.flatMap(p=>mixPhase(emit(h,0,p),emit(h,0,phaseNeighbor(p,calibration.lag)),calibration.lag))),observed:observation.trainingPositions.flatMap(p=>raw[p])});
 const robustDelta=initialization.delta;
 let phasePrior=initialization.lengths;
 if(observation.shares!==observation.controlCalibration.shares){
  const untransferred=(h:number,shift:number,p:number)=>{
   const donor=p-shift;
   const dye=emissions[h][donor]?.map(v=>v/cycleEnvelope(h,donor))
    ||emissionMeans[h][DNA.indexOf(refs[h].sequence[donor])]||[0,0,0,0];
   return dye.map(v=>v*cycleEnvelope(h,p));
  };
  const column=(h:number,shift:number,positions:number[])=>positions.flatMap(p=>
   mixPhase(untransferred(h,shift,p),untransferred(h,shift,phaseNeighbor(p,calibration.lag)),calibration.lag));
  const candidate=flowWindows.map((w,t)=>({...w,classes:w.classes.map(c=>({...c,column:column(c.reference,c.size,flankPositions[t])}))}));
  const validate=(fit:typeof initialization)=>flankPositions.reduce((total,positions,t)=>positions.reduce((sum,p,i)=>{
   if(Math.floor(p/5)%3!==2)return sum;
   return sum+raw[p].reduce((v,y,b)=>v+(y-fit.trainingPredictions[t][4*i+b])**2,0);
  },total),0);
  try{
   const initial=regionalLengthInitialization(candidate,flankPositions,shares,observation.fitDelta);
   const fit=calibrateRegionalResponse(candidate,flankPositions,shares,initial.delta,{positions:observation.trainingPositions,
    columns:refs.map((_,h)=>column(h,0,observation.trainingPositions)),observed:observation.trainingPositions.flatMap(p=>raw[p])});
   if(validate(fit)<validate(initialization))phasePrior=fit.lengths;
  }catch{/* Keep the existing integrated-area prior if the proposal fails. */}
 }
 if(useMeasuredBounds){
  const transfer=observation.transferByReference;
  const equivalentMarkerGroups=Array.from(DNA,base=>{
   const markerSets=new Map<string,number[]>();
   for(const [h,ref] of refs.entries()){
    const signature=observation.trainingPositions.filter(p=>ref.sequence[p]===base).join(',');
    const members=markerSets.get(signature)||[];
    members.push(h);
    markerSets.set(signature,members);
   }
   return refs.map((_,h)=>[...markerSets.values()].find(members=>members.includes(h))!);
  });
  const pooledTransfer=(h:number,p:number,dye:number[])=>{
   const original=transfer.apply(h,p,dye);
   return original.map((v,b)=>{
    const references=equivalentMarkerGroups[b][h];
    if(references.length<=1)return v;
    const mass=references.reduce((sum,j)=>sum+shares[j],0);
    return mass?dye[b]*references.reduce((sum,j)=>sum+shares[j]*transfer.apply(j,p,[1,1,1,1])[b],0)/mass:v;
   });
  };
  const prefixError=(transform:typeof pooledTransfer)=>Math.sqrt(observation.validationPositions.reduce((s,p)=>{
   const photons:number[]=shares.reduce((v,w,h)=>transform(h,p,emissions[h][p]).map((x,b)=>v[b]+w*x),[0,0,0,0]);
   const sum=photons.reduce((a,b)=>a+b,0);
   return s+photons.reduce((x,y,b)=>x+(y/sum-raw[p][b])**2,0);
  },0)/(4*observation.validationPositions.length));
  // The candidate and original transfer predict the same independent prefix.
  // The selected model is refit on original training folds only.
  const grouped=equivalentMarkerGroups.some(groups=>groups.some(members=>members.length>1));
  if(grouped&&prefixError(pooledTransfer)<prefixError(applyTransfer)){
   applyTransfer=pooledTransfer;
   const alternative=flowWindows.map((w,t)=>({...w,classes:w.classes.map(c=>({...c,
    column:flankPositions[t].flatMap(p=>mixPhase(emit(c.reference,c.size,p),
     emit(c.reference,c.size,phaseNeighbor(p,calibration.lag)),calibration.lag)),
   }))}));
   initialization=calibrateRegionalResponse(alternative,flankPositions,shares,robustDelta,{
    positions:observation.trainingPositions,
    columns:refs.map((_,h)=>observation.trainingPositions.flatMap(p=>mixPhase(emit(h,0,p),emit(h,0,phaseNeighbor(p,calibration.lag)),calibration.lag))),
    observed:observation.trainingPositions.flatMap(p=>raw[p]),
   });
   phasePrior=initialization.lengths;
  }
 }
 // Reference brightness is a nuisance distinct from control molecule share.
 // Its flank estimate uses a paired-prefix predictive prior, whose variance
 // includes the actual ADC floor. The same correction applies to every input.
 regionalResponse=initialization.at;
 lengths.push(...initialization.lengths);
 for(let t=0;t<count;t++)for(let i=0;i<flankPositions[t].length;i++)if(Math.floor(flankPositions[t][i]/5)%3===2)for(let b=0;b<4;b++){const y=raw[flankPositions[t][i]][b],prediction=initialization.trainingPredictions[t][4*i+b];heldOutError+=(y-prediction)**2;heldOutVariance+=(y-.25)**2;heldOutRows++;}
 const cvRmse=Math.sqrt(heldOutError/Math.max(1,heldOutRows));
 const passesChecks=calibration.validationR2>=.8&&cvRmse<=Math.max(.005,3*noise);
 if(useMeasuredBounds&&!passesChecks)
  throw Error('The calibrated donor model failed independent flank validation.');
 const program:MarginalProgram={upper:[],cost:[],rows:[]},variable=(upper:number,cost=0)=>{const id=program.upper.length;program.upper.push(upper);program.cost.push(cost);return id;},row=(terms:LinearTerm[],lower:number,upper:number)=>program.rows.push({terms:sumTerms([terms]),lower,upper}),states=flowWindows.map(w=>refs.map((_,h)=>w.classes.flatMap(c=>c.reference===h?[{size:c.size,fraction:shares[h],column:variable(shares[h])}]:[]))),drafts:MarginalReportTarget[]=[],photons=new Map<number,LinearTerm[][]>(),intensityFloor=new Map<number,number>(),allDepartures:LinearTerm[]=[],allEdges:MarginalEdge[]=[],blockColumns=new Map<number,Set<number>>();
 const uncertainEmission=emissionUncertainty(program,shares,refs.map(r=>r.sequence),emissions,observation.intensity.allocationBounds,blockColumns,observation.controlCalibration.shares,useMeasuredBounds);
 for(let t=0;t<count;t++)for(let h=0;h<refs.length;h++)row(states[t][h].map(c=>[c.column,1]),shares[h],shares[h]);
 for(let target=0;target<count;target++){
  tick('Constructing joint marginal constraints · target '+(target+1));
  const incoming=refs.map((_,h)=>target?states[target-1][h]:[{size:0,fraction:shares[h],column:undefined as number|undefined}]),outgoing=states[target],lo=Math.max(quality.start,Math.min(...refs.map((r,h)=>r.cuts[target]-Math.max(SUB_RADIUS,maxDeletion+3)+Math.min(...incoming[h].filter(c=>c.fraction>0).map(c=>c.size))))-1),hi=Math.min(analysisEnd,Math.max(...refs.map((r,h)=>r.cuts[target]+Math.max(SUB_RADIUS,maxInsertion+3)+Math.max(...incoming[h].filter(c=>c.fraction>0).map(c=>c.size))))+2),qs=Array.from({length:hi-lo},(_,i)=>lo+i),positions=qs.slice(1,-1),tolerance=simultaneousResidualLimit(noise,4*positions.length*count),edges:MarginalEdge[]=[],measurements:MarginalMeasurement[]=[],minimumIntensity=new Map<number,number>(),internal=new Map<string,MarginalInternalGroup>();
  const nominalPhotons=new Map<string,Map<number,LinearTerm[][]>>();
  const id=(h:number,size:number)=>'marginal:'+h+':'+target+':'+size;
  for(let h=0;h<refs.length;h++)for(const a of incoming[h])if(a.fraction>0)for(const b of outgoing[h])if(b.fraction>0){
   const size=b.size-a.size;if(size< -maxDeletion||size>maxInsertion)continue;const cut=refs[h].cuts[target],startMin=size<0?cut+size-3:size>0?cut-3:cut,startMax=size?cut+3:cut,seen=new Set<string>();
   for(let start=startMin;start<=startMax;start++){
    if(start<0||start+Math.max(0,-size)>refs[h].sequence.length)continue;
    if(size<0){const sequence=refs[h].sequence.slice(0,start)+refs[h].sequence.slice(start-size);if(seen.has(sequence))continue;seen.add(sequence);}
    const mass=variable(Math.min(a.fraction,b.fraction)),edge:MarginalEdge={reference:h,target,incoming:a.size,outgoing:b.size,size,start,mass,free:new Map()};edges.push(edge);const key=id(h,size);let g=internal.get(key);if(!g){g={id:key,reference:h,target,size,mass:[],bases:new Map(),departures:new Map(),dye:new Map(),flow:new Map(),edges:[],fraction:0,fractionRange:[0,0]};internal.set(key,g);}g.mass.push([mass,1]);g.edges.push(edge);

   }
  }
  const geometry=new Map([...internal.values()].map(g=>[g,originPrefixes(g,program,variable,row)])),insertionFlows=new Map<MarginalInternalGroup,Map<number,number[]>>();
  // Exact shared insertion colour transport, expressed through sparse origin
  // prefixes instead of repeating every covering origin in every cycle row.
  for(const g of internal.values()){
   const covering=new Map<number,MarginalEdge[]>(),flows=new Map<number,number[]>();insertionFlows.set(g,flows);
   for(const e of g.edges)for(let p=e.start+e.incoming;p<e.start+e.incoming+Math.max(0,e.size);p++){const es=covering.get(p)||[];es.push(e);covering.set(p,es);}
   for(const[p,es]of covering){const flow=Array.from({length:4},()=>variable(shares[g.reference])),capacity=sumTerms(geometry.get(g)!.flatMap(b=>[b.at(p-b.incoming),b.at(p-b.incoming-Math.max(0,g.size)).map(([i,w])=>[i,-w]as LinearTerm)]));row([...flow.map(i=>[i,1]as LinearTerm),...capacity.map(([i,w])=>[i,-w]as LinearTerm)],0,0);flows.set(p,flow);for(const e of es)e.free.set(p,flow);if(es.length>1)g.sharedInsertions=true;}
  }
  for(let h=0;h<refs.length;h++){
   for(const a of incoming[h])if(a.fraction>0){const terms=[...internal.values()].filter(g=>g.reference===h).flatMap(g=>geometry.get(g)!.filter(b=>b.incoming===a.size).map(b=>[b.total,1]as LinearTerm));if(a.column===undefined)row(terms,a.fraction,a.fraction);else row([...terms,[a.column,-1]],0,0);}
   for(const b of outgoing[h])if(b.fraction>0)row([... [...internal.values()].filter(g=>g.reference===h).flatMap(g=>geometry.get(g)!.filter(a=>a.outgoing===b.size).map(a=>[a.total,1]as LinearTerm)),[b.column,-1]],0,0);
  }
  const junctions=refs.map((_,h)=>{const own=edges.filter(e=>e.reference===h);return{first:Math.min(...own.map(e=>e.start+e.incoming)),last:Math.max(...own.map(e=>e.start+e.incoming+Math.max(0,e.size)))};});
  const departures:LinearTerm[]=[],positionForms=new Map<number,unknown[]>();
  for(const g of internal.values())for(const p of qs){
   // Group identical nucleotide/dye contexts; this is a lossless column merge
   // for every input, not a synthetic-data or genotype-count selector.
   const map=new Map<string,{key:string;base:number;dye:number[];cap:LinearTerm[];donor?:number}>();
   const add=(base:number,dye:number[],cap:LinearTerm[],donor?:number)=>{cap=sumTerms([cap]);if(!cap.length)return;const key=base+':'+dye.join(',')+(donor!==undefined&&observation.intensity.allocationBounds[g.reference]?.[donor]?.some(v=>Math.abs(v)>1e-12)?':'+donor:''),old=map.get(key);if(old)old.cap=sumTerms([old.cap,cap]);else map.set(key,{key,base,dye,cap,donor});};
   for(const bucket of geometry.get(g)!){const before=sumTerms([[[bucket.total,1]],bucket.at(p-bucket.incoming).map(([i,w])=>[i,-w]as LinearTerm)]),after=bucket.at(p-bucket.incoming-Math.max(0,g.size));for(const[at,cap]of [[p-bucket.incoming,before],[p-bucket.outgoing,after]]as const)if(cap.length){const b=DNA.indexOf(refs[g.reference].sequence[at]);if(b<0)throw Error('Resolve ambiguous reference bases in the modeled target window.');add(b,emit(g.reference,p-at,p),cap,at);}}
   const free=insertionFlows.get(g)!.get(p);if(free)for(let b=0;b<4;b++)add(b,dyeAt(g.reference,p,emissionMeans[g.reference][b]),[[free[b],1]]);
   const contexts=[...map.values()].sort((a,b)=>a.key.localeCompare(b.key));minimumIntensity.set(p,Math.min(minimumIntensity.get(p)??Infinity,...contexts.map(c=>c.dye.reduce((n,v)=>n+v,0)*(c.donor===undefined?1:1+(observation.intensity.allocationBounds[g.reference]?.[c.donor]?.[0]||0))),...emissionMeans[g.reference].map(row=>dyeAt(g.reference,p,row).reduce((n,v)=>n+v,0))));contexts.forEach(c=>c.cap=sumTerms([c.cap]));const expected=Array.from({length:4},(_,b)=>sumTerms(contexts.filter(c=>c.base===b).map(c=>c.cap))),subAllowed=g.edges.some(e=>Math.abs(p-e.incoming-refs[g.reference].cuts[target])<=SUB_RADIUS);
   if(calibration.lag===0){const signatures=positionForms.get(p)||[];signatures.push([subAllowed,contexts.map(c=>[c.base,c.dye,c.cap])]);positionForms.set(p,signatures);}
   const junction=junctions[g.reference],rebase=p<junction.first||p>=junction.last;
   const nominal=!subAllowed||rebase?Array.from({length:4},(_,b)=>sumTerms(contexts.map(c=>c.cap.map(([i,w])=>[i,w*c.dye[b]]as LinearTerm)))):undefined;
   if(rebase&&nominal){const saved=nominalPhotons.get(g.id)||new Map<number,LinearTerm[][]>();saved.set(p,nominal);nominalPhotons.set(g.id,saved);}
   const correction=(cap:LinearTerm[],c:typeof contexts[number])=>c.donor===undefined?[]:uncertainEmission(cap,g.reference,c.donor,p);
   if(!subAllowed){g.bases.set(p,expected);g.dye!.set(p,Array.from({length:4},(_,b)=>sumTerms([nominal![b],...contexts.map(c=>correction(c.cap,c).map(([i,w])=>[i,w*c.dye[b]]as LinearTerm))])));continue;}
   const pure=contexts.length===1&&identical(contexts[0].cap,g.mass),unchanged=contexts.map(()=>variable(shares[g.reference])),changed=Array.from({length:4},(_,b)=>variable(pure&&b===contexts[0].base?0:shares[g.reference],1));if(!pure)contexts.forEach((c,j)=>row([[unchanged[j],1],...c.cap.map(([i,w])=>[i,-w]as LinearTerm)],-LP_INFINITY,0));
   row([...unchanged.map(i=>[i,1]as LinearTerm),...changed.map(i=>[i,1]as LinearTerm),...g.mass.map(([i,w])=>[i,-w]as LinearTerm)],0,0);
   // A substitution cannot keep the same nucleotide. These four Hall bounds
   // are equivalent to existence of a nonnegative off-diagonal 4x4 transport,
   // eliminating twelve transition variables without losing any base flow.
   // The mass balance eliminates the long common-mass expression from
   // Hall's inequalities. A single immutable source context needs only the
   // mass balance and a zero bound on its forbidden diagonal substitution.
   if(!pure)for(let b=0;b<4;b++)row([...expected[b],...contexts.flatMap((c,j)=>c.base===b?[[unchanged[j],-1]as LinearTerm]:[]),...changed.flatMap((i,a)=>a!==b?[[i,-1]as LinearTerm]:[])],-LP_INFINITY,0);
   g.flow!.set(p,{unchanged:contexts.map((c,j)=>({base:c.base,column:unchanged[j],cap:c.cap})),changed});
   const norm=changed.map(i=>[i,1]as LinearTerm);departures.push(...norm);g.departures!.set(p,norm);g.bases.set(p,Array.from({length:4},(_,b)=>[[changed[b],1]as LinearTerm,...contexts.flatMap((c,j)=>c.base===b?[[unchanged[j],1]as LinearTerm]:[])]));g.dye!.set(p,Array.from({length:4},(_,b)=>sumTerms([contexts.map((c,j)=>[unchanged[j],c.dye[b]]as LinearTerm),...contexts.map((c,j)=>correction([[unchanged[j],1]],c).map(([i,w])=>[i,w*c.dye[b]]as LinearTerm)),changed.map((i,a)=>[i,dyeAt(g.reference,p,emissionMeans[g.reference][a])[b]]as LinearTerm)])));
  }
  for(const q of qs){const byReference=refs.map((_,h)=>{const own=[...internal.values()].filter(g=>g.reference===h),original=[0,1,2,3].map(b=>sumTerms(own.map(g=>g.dye!.get(q)?.[b]||[]))),before=q<junctions[h].first,after=q>=junctions[h].last;if(!before&&!after)return original;
   const baseline:LinearTerm[][]=[[],[],[],[]];for(const g of own)for(let b=0;b<4;b++)baseline[b].push(...nominalPhotons.get(g.id)!.get(q)![b]);
   // Before the first cut these outgoing columns sum to the fixed reference
   // share; every column uses the SAME unshifted emission, not its future phase.
   const referenceStates=before&&target?incoming[h]:outgoing[h],replacement=[0,1,2,3].map(b=>referenceStates.map(state=>[state.column!,emit(h,before?(target?state.size:0):state.size,q)[b]]as LinearTerm));return rebasePhotonForms(original,baseline,replacement);
  }),forms=[0,1,2,3].map(b=>sumTerms(byReference.map(forms=>forms[b])));if(photons.has(q))throw Error('The requested editing neighborhoods overlap; independent target windows are not supported by these measurements.');photons.set(q,forms);intensityFloor.set(q,minimumIntensity.get(q)!);}
  for(const group of internal.values())group.dye=undefined;
  allDepartures.push(...departures);allEdges.push(...edges);
  for(const g of internal.values()){for(const[q,flow]of g.flow||[]){const columns=blockColumns.get(q)||new Set<number>();flow.unchanged.forEach(c=>columns.add(c.column));flow.changed.forEach(i=>columns.add(i));blockColumns.set(q,columns);}for(const e of g.edges)for(const[q,free]of e.free){const columns=blockColumns.get(q)||new Set<number>();free.forEach(i=>columns.add(i));blockColumns.set(q,columns);}}
  const signatureIds=new Map<string,number>(),signatures=new Map<number,number>();
  const measured=new Set(positions);
  for(const p of qs){
   const key=calibration.lag===0?JSON.stringify([measured.has(p)?raw[p]:null,positionForms.get(p)]):String(p);
   let id=signatureIds.get(key);
   if(id===undefined){id=signatureIds.size;signatureIds.set(key,id);}
   signatures.set(p,id);
  }
  drafts.push({program,groups:[...internal.values()],edges,point:[],positions,tolerance,measurements,qs,signatures});
 }
 // A target's bounding interval can contain unedited gaps between references.
 // Those cycles are invariant-flank evidence, not cut-proximal SNP measurements.
 // Retain their exact origin-flow photons and the same flank RSS confidence rule.
 const firstMeasured=Math.min(...drafts.map(d=>d.positions[0])),allMeasurements:MarginalMeasurement[]=[],localMeasurements:MarginalMeasurement[]=[],localReadCycles=new Set(drafts.flatMap((d,t)=>d.positions.filter(p=>refs.some((r,h)=>{const incoming=t?states[t-1][h].map(s=>s.size):[0];return p>=r.cuts[t]-Math.max(SUB_RADIUS,maxDeletion+3)+Math.min(...incoming)&&p<=r.cuts[t]+Math.max(SUB_RADIUS,maxInsertion+3)+Math.max(...incoming);})))),spectralMeasurements=new Map<number,MarginalMeasurement[]>();
 const absoluteBounds=useMeasuredBounds||separatedPhotons?measuredPhotonBounds({
  controlStrength:observation.controlSignal.strength,sampleAreas:observation.sampleSignal.areas,
  sampleTrim:observation.sr.trim,gains:calibration.gains,trainingPositions:observation.trainingPositions,
  validationPositions:observation.validationPositions,expectedTotal:p=>shares.reduce((sum,share,h)=>{
   const photons=mixPhase(emit(h,0,p),emit(h,0,phaseNeighbor(p,calibration.lag)),calibration.lag);
   return sum+share*photons.reduce((n,value)=>n+value,0);
  },0),
 },analysisEnd-firstMeasured):undefined;
 const invariant=(q:number)=>{let t=-1;for(let j=0;j<drafts.length;j++)if(q>drafts[j].positions.at(-1)!)t=j;if(t<0)throw Error('No calibrated cumulative phase is available for the requested measurement.');const forms:LinearTerm[][]=[[],[],[],[]];let floor=Infinity;for(let h=0;h<refs.length;h++)for(const state of states[t][h]){const dye=emit(h,state.size,q);floor=Math.min(floor,dye.reduce((a,b)=>a+b,0)*(1+(observation.intensity.allocationBounds[h]?.[q-state.size]?.[0]||0)));const correction=uncertainEmission([[state.column,1]],h,q-state.size,q);for(let b=0;b<4;b++)forms[b].push([state.column,dye[b]],...correction.map(([i,w])=>[i,w*dye[b]]as LinearTerm));}photons.set(q,forms);intensityFloor.set(q,floor);return forms;};
 for(let p=firstMeasured;p<analysisEnd;p++){
  const neighbor=phaseNeighbor(p,calibration.lag);
  const spectral=!localReadCycles.has(p)&&(!calibration.lag||!localReadCycles.has(neighbor));
  const phase=[[p,1-Math.abs(calibration.lag)],[neighbor,Math.abs(calibration.lag)]];
  const forms=[0,1,2,3].map(dye=>sumTerms(phase.filter(([,w])=>w>0).map(([q,w])=>
   (photons.get(q)||invariant(q))[dye].map(([i,v])=>[i,v*w] as LinearTerm))));
  const total=sumTerms(forms);
  const floor=Math.min(intensityFloor.get(p)!,intensityFloor.get(neighbor)??intensityFloor.get(p)!);
  let measurement:MarginalMeasurement={position:p,forms,total,observed:raw[p]};
  if(useMeasuredBounds){
   const measuredTotal=absoluteBounds?.at(p);
   const lower=Math.max(floor,measuredTotal?.[0]??0),upper=measuredTotal?.[1]??LP_INFINITY;
   if(!Number.isFinite(floor)||floor<0||!measuredTotal||!(lower>1e-7)||lower>upper)
    throw Error('The calibrated model cannot bound donor fluorescence at cycle '+(p+1)+'.');
   row(total,lower,upper);
   measurement={...measurement,measuredTotal};
  }else{
   if(!(floor>0)){
    const message='Missing positive measured donor fluorescence.';
    if(floor===0&&refs.length>1&&observation.intensity.yieldDiagnostic.status==='insufficient-unique-WT')
     throw new UnresolvedDonorFluorescence(message);
    throw Error(message);
   }
   row(total,floor,LP_INFINITY);
  }
  allMeasurements.push(measurement);
  if(spectral){
   let target=0;
   for(let j=0;j<drafts.length;j++)if(p>drafts[j].positions.at(-1)!)target=j;
   const list=spectralMeasurements.get(target)||[];
   list.push(measurement);
   spectralMeasurements.set(target,list);
  }else localMeasurements.push(measurement);
 }
 if(useMeasuredBounds)uncertainEmission.tighten();
 photons.clear();intensityFloor.clear();
 const tolerance=simultaneousResidualLimit(noise,4*localMeasurements.length);
 const radiometry=new Map<number,{fixed:number[];fixedTotal:number;scale:number}>();
 const earliest=separatedPhotons?refs.map(r=>r.cuts[0]-Math.max(SUB_RADIUS,maxDeletion+3)):[];
 for(const m of localMeasurements){
  const p=m.position,q=phaseNeighbor(p,calibration.lag),seen=Math.max(p,q);
  const active=earliest.flatMap((start,h)=>seen>=start?[h]:[]);
  const bounds=active.length===1&&shares[active[0]]>0?absoluteBounds?.at(p):undefined;
  if(bounds){
   const fixed=[0,0,0,0];
   for(let h=0;h<refs.length;h++){
    if(seen>=earliest[h])continue;
    const dye=mixPhase(emit(h,0,p),emit(h,0,q),calibration.lag);
    for(let b=0;b<4;b++)fixed[b]+=shares[h]*dye[b];
   }
   const fixedTotal=fixed.reduce((sum,value)=>sum+value,0),lower=bounds[0]-fixedTotal,upper=bounds[1]-fixedTotal;
   // The fixed reference has not reached an eligible edit at either lag
   // coordinate. If D is the modeled active donor total, one scale v satisfies
   // v=D/(observed total-fixed total). Bound v using the entire paired interval.
   if(lower>1e-7&&Number.isFinite(upper)&&upper>=lower){
    const maxDonor=m.total.reduce((sum,[i,w])=>sum+Math.max(0,w)*program.upper[i],-fixedTotal);
    const scale=variable(Math.max(0,maxDonor)/lower);
    row([[scale,upper],...m.total.map(([i,w])=>[i,-w] as LinearTerm)],-fixedTotal,LP_INFINITY);
    row([[scale,lower],...m.total.map(([i,w])=>[i,-w] as LinearTerm)],-LP_INFINITY,-fixedTotal);
    radiometry.set(p,{fixed,fixedTotal,scale});
   }
  }
  const physicalFit=radiometry.get(p);
  for(let b=0;b<4;b++)for(const sign of [-1,1]){
   const fraction=m.observed[b]+sign*tolerance;
   const terms=[...m.forms[b],...m.total.map(([i,w])=>[i,-w*fraction] as LinearTerm)];
   // All four channels use the same scale; an independent dye scale would
   // remove real spectral constraints from the edited component.
   const offset=physicalFit?physicalFit.fixed[b]-fraction*physicalFit.fixedTotal:0;
   if(physicalFit)terms.push([physicalFit.scale,offset]);
   row(terms,sign<0?offset:-LP_INFINITY,sign<0?LP_INFINITY:offset);
  }
 }
 if(separatedPhotons&&!radiometry.size)throw Error('No independently bounded photon separation is available for the conflicting pooled model.');
 // A regression confidence region uses all raw flank residuals. Unlike an
 // unjustified per-peak maximum, it permits the isolated errors present in
 // measured reads without deleting them or changing the held-out QC rule.
 const seed=program.upper.map(()=>0);for(let t=0;t<count;t++)for(let h=0;h<refs.length;h++)for(const state of states[t][h])seed[state.column]=lengths[t][h].find(c=>c.size===state.size)!.fraction;
 uncertainEmission.seed(seed);
 program.quadratics=[...spectralMeasurements].map(([t,list])=>{const terms=list.flatMap(m=>{const denominator=Math.max(1e-30,evaluate(m.total,seed));return m.forms.map((form,b)=>sumTerms([form,m.total.map(([i,w])=>[i,-w*m.observed[b]]as LinearTerm)]).map(([i,w])=>[i,w/denominator]as LinearTerm));}),rss=terms.reduce((n,r)=>n+evaluate(r,seed)**2,0),parameters=Math.max(1,states[t].reduce((n,g)=>n+g.length-1,0)),variance=Math.max(observation.noise,rss/Math.max(1,terms.length-parameters)),tail=Math.log(Math.max(1,spectralMeasurements.size)/.0027),allowance=variance*(parameters+2*Math.sqrt(parameters*tail)+2*tail);return{name:'invariant-spectrum-'+(t+1),terms,upper:rss+allowance};});
 for(const q of program.quadratics){const t=Number(q.name.split('-').at(-1))-1;for(const cut of seedQuadraticTangents(q,seed,states[t].map((g,h)=>({columns:g.map(s=>s.column),mass:shares[h]}))))row(cut.terms,-LP_INFINITY,cut.upper);}
 // These are certified consequences of the same spectral ellipsoids and
 // reference-mass equations; exposing them tightens numerical conditioning
 // without narrowing the original feasible set.
 for(const q of program.quadratics){const t=Number(q.name.split('-').at(-1))-1,known=new Set(states[t].flatMap(g=>g.map(s=>s.column)));if(q.terms.some(row=>row.some(([i])=>!known.has(i))))continue;const certificate=spectralBoxCertificates(q,program.upper,states[t].map((g,h)=>({columns:g.map(s=>s.column),mass:shares[h]})));for(const b of certificate.bounds){program.upper[b.column]=Math.max(0,b.upper);if(b.lower>0)row([[b.column,1]],b.lower,LP_INFINITY);}}
 for(const e of allEdges){const out=states[e.target][e.reference].find(s=>s.size===e.outgoing)!,inside=e.target?states[e.target-1][e.reference].find(s=>s.size===e.incoming):undefined,cap=Math.min(program.upper[out.column],inside?program.upper[inside.column]:shares[e.reference]);program.upper[e.mass]=Math.min(program.upper[e.mass],cap);for(const i of e.prefixColumns||[])program.upper[i]=Math.min(program.upper[i],cap);}
 for(const d of drafts){d.tolerance=tolerance;d.measurements=allMeasurements.filter(m=>d.positions.includes(m.position));}
 program.zeroCostSubstitutions=drafts.flatMap(d=>d.groups.flatMap(g=>[...g.flow!.values()].flatMap(f=>f.unchanged.map(c=>({column:c.column,terms:c.cap})))));
 const spectralColumns=new Set(program.quadratics.flatMap(q=>q.terms.flatMap(row=>row.map(([i])=>i))));
 program.localBlocks=[...blockColumns].sort((a,b)=>a[0]-b[0]).map(([,columns])=>[...columns].filter(i=>!spectralColumns.has(i)));
 program.originPricing={columns:allEdges.map(e=>e.mass),seed:allEdges.filter(e=>(e.target===0||lengths[e.target-1][e.reference].some(c=>c.size===e.incoming&&c.fraction>0))&&lengths[e.target][e.reference].some(c=>c.size===e.outgoing&&c.fraction>0)).map(e=>e.mass)};
 const phaseSeed=states.flatMap((hs,t)=>hs.flatMap((g,h)=>g.map(s=>({column:s.column,value:phasePrior[t][h].find(c=>c.size===s.size)!.fraction}))));
 let representativePhaseSeed=phaseSeed;
 const heldFlankBlocks=flankPositions.map(positions=>new Set(positions.filter(p=>Math.floor(p/5)%3===2).map(p=>Math.floor(p/5))).size);
 // A pooled WT dye kernel includes per-cycle redistribution inferred from
 // all co-migrating references. Shrink such a kernel only if the downstream
 // held-out photon spectra independently predict better with the new prior.
 if(!useMeasuredBounds&&refs.length>1&&phasePrior===initialization.lengths&&
    observation.referencePrefixError>observation.quantizationNoise&&heldFlankBlocks.every(blocks=>blocks>=2)){
  const padding=observation.quantizationNoise;
  const score=(fit:typeof initialization)=>flankPositions.map((ps,t)=>ps.reduce((sum,p,i)=>{
   if(Math.floor(p/5)%3!==2)return sum;
   return sum+raw[p].reduce((e,y,b)=>e+(y-fit.trainingPredictions[t][4*i+b])**2,0);
  },0));
  const baselineScore=score(initialization);
  let best=initialization,bestError=baselineScore.reduce((a,b)=>a+b,0);
  for(const [kernelWeight,contextWeight] of [[0.5,0],[0,0],[1,0.5],[1,1],[0.5,0.5]]){
   const response=(h:number,size:number,p:number)=>{
    const donor=p-size,base=DNA.indexOf(refs[h].sequence[donor]);
    const levels=emissions[h][donor];
    if(base<0||!levels?.some(v=>v>0))return observation.transferByReference.apply(h,p,emissionMeans[h][base]||[0,0,0,0]).map(v=>v*cycleEnvelope(h,p));
    const total=levels.reduce((a,b)=>a+b,0),context=observation.intensity.contextYield(h,donor);
    const amplitude=((1-contextWeight)*total+contextWeight*context)*cycleEnvelope(h,p)/cycleEnvelope(h,donor);
    return observation.transferByReference.apply(h,p,levels.map((v,b)=>amplitude*(kernelWeight*v/total+(1-kernelWeight)*observation.means[base][b])));
   };
   const column=(h:number,size:number,p:number)=>mixPhase(response(h,size,p),response(h,size,phaseNeighbor(p,calibration.lag)),calibration.lag);
   const candidate=flowWindows.map((w,t)=>({...w,classes:w.classes.map(c=>({...c,
    column:flankPositions[t].flatMap(p=>column(c.reference,c.size,p)),
   }))}));
   try{
    const fit=calibrateRegionalResponse(candidate,flankPositions,shares,robustDelta,{
     positions:observation.trainingPositions,
     columns:refs.map((_,h)=>observation.trainingPositions.flatMap(p=>column(h,0,p))),
     observed:observation.trainingPositions.flatMap(p=>raw[p]),
    });
    const errors=score(fit),total=errors.reduce((a,b)=>a+b,0);
    if(errors.every((error,t)=>error+padding<baselineScore[t])&&total<bestError){best=fit;bestError=total;}
   }catch{/* A failed optical proposal leaves the calibrated prior in place. */}
  }
  if(best!==initialization)representativePhaseSeed=states.flatMap((gs,t)=>gs.flatMap((g,h)=>g.map(s=>({
   column:s.column,value:best.lengths[t][h].find(v=>v.size===s.size)!.fraction,
  }))));
 }
 marginalModelDiagnostics.observe?.({program,refs,shares,targets:drafts,states,noise,phaseSeed,representativePhaseSeed,measurements:allMeasurements,spectralPositions:[...spectralMeasurements.values()].flatMap(list=>list.map(m=>m.position)),departures:allDepartures});
 tick('Fitting the shared global sequence-flow model');
 const solver=new MarginalLinearSolver(program,optimizer);let point:number[]=[],budget=0,representativeSelection:NonNullable<SangerAnalysisResult['diagnostics']>['representativeSelection'];
 try{
  const large=program.upper.length+program.rows.length>200_000;
  const zeroDeparture=()=>{
   progress('Fitting the shared global sequence-flow model · checking zero-departure witness');
   return verifiedZeroDeparturePoint(program,phaseSeed,optimizer);
  };
  let fitted:{x:number[];value:number}|undefined=large?undefined:zeroDeparture();
  let shadow:number[]=[],planes:{terms:LinearTerm[];upper:number}[]=[],minimumLower:number|undefined=fitted?0:undefined;
  progress('Fitting the shared global sequence-flow model · verifying full-model optimum');
  if(!fitted){
   const direct=new MarginalLinearSolver({...program,localBlocks:undefined},optimizer);
   try{
    direct.setTimeSlice(600);
    fitted=direct.solveToCompletion();shadow=direct.rowDuals();planes=direct.supportPlanes();minimumLower=direct.objectiveLowerBound();
   }catch(error){
    // Large zero-face proposals pay a second factorization before reaching
    // the original solve. Use the certificate from that original solve first
    // and keep the feasible zero-face proposal as a recovery path.
    if(large)fitted=zeroDeparture();
    if(!fitted){
     // Do not add a cycle-specific radiometric degree of freedom when the
     // independent WT prefix already agrees at the detector quantization floor.
     if(!useMeasuredBounds&&!separatedPhotons&&refs.length>1&&
        observation.referencePrefixError>observation.quantizationNoise&&error instanceof VerifiedInfeasibleConicModel){
      throw new UnresolvedPooledRadiometry(error.message,{cause:error});
     }
     throw error;
    }
    shadow=[];planes=[];minimumLower=0;
   }finally{direct.dispose();}
  }
  marginalModelDiagnostics.primaryFit?.({point:fitted.x,value:fitted.value,lower:minimumLower,shadow,planes});
  point=fitted.x;for(const draft of drafts)draft.primaryPoint=point;budget=fitted.value+3*noise*Math.sqrt(4*drafts.reduce((n,d)=>n+d.positions.length,0));const budgetRow=program.rows.length;solver.addRow(allDepartures,0,budget);program.immutableRows=true;program.dualHint={shadow,budgetRow,planes};
  // Waveform fractions resolve local base evidence when the independent flank
  // fit supports an unshifted read. With length mixtures, aggregate dye
  // amplitudes cannot identify which shifted family contributed them.
  const zeroColumns=new Set(states.flatMap(hs=>hs.flatMap(h=>h.filter(state=>state.size===0).map(state=>state.column))));
  const lengthDeparture=phaseSeed.reduce((sum,state)=>sum+(zeroColumns.has(state.column)?0:state.value),0);
  const peakFit=calibration.lag===0&&lengthDeparture<=1e-7
   ?pairedReferencePeaks(input.control,input.sample,refs.map(r=>r.sequence),
     observation.cr.trim,observation.sr.trim,Math.min(...refs.flatMap(r=>r.cuts)),optimizer)
   :undefined;
  const measurementsForRepresentative=peakFit?.method==='quantized-peak-shape'
   ?drafts.flatMap(draft=>draft.measurements?.flatMap(measured=>{
     const p=measured.position;
     const observed=peakFit.sample.waveformFractions[p-observation.sr.trim];
     const control=peakFit.control.vectors[p-observation.cr.trim];
     if(!observed||!control||!observed.some((value,b)=>Math.abs(value-control[b])>tolerance))return [];
     const flows=draft.groups.map(group=>group.bases.get(p));
     if(flows.some(flow=>!flow))return [];
     const forms=Array.from({length:4},(_,b)=>sumTerms(flows.map(flow=>flow![b])));
     return [{forms,total:sumTerms(forms),observed}];
    })??[])
   :[];
  // The invariant flank phase estimate averages observations over disjoint
  // held-out blocks. Its uncertainty can be smaller than that of one cycle.
  // Retain the original penalty at the detector floor and for single sources.
  let phaseNoise:Map<number,number>|undefined;
  if(refs.length>1&&!useMeasuredBounds&&observation.referencePrefixError>observation.quantizationNoise){
   phaseNoise=new Map();
   const originalPhase=new Map(phaseSeed.map(row=>[row.column,row.value]));
   const selectedPhase=new Map(representativePhaseSeed.map(row=>[row.column,row.value]));
   for(const [t,window] of flowWindows.entries()){
    const positions=flankPositions[t],observed=window.observed;
    const held=(i:number)=>Math.floor(positions[i]/5)%3===2;
    const blockCount=heldFlankBlocks[t];
    // Require replicate coverage for the active mixture contrasts before
    // tightening a phase penalty from the held-out optical error.
    const contrasts=states[t].reduce((n,group,h)=>n+Math.max(0,group.filter(state=>
     selectedPhase.get(state.column)!>1e-7*shares[h]).length-1),0);
    const qualified=blockCount>=Math.max(2,contrasts);
    if(!qualified)continue;
    const sharedColumns=window.classes.map(c=>c.column.map((x,k)=>x*regionalResponse(c.reference,positions[k>>2])));
    const split=(test:boolean)=>{
     const ids=observed.flatMap((_,i)=>held(i>>2)===test?[i]:[]);
     return fitGroupedIntensities(sharedColumns.map(c=>ids.map(i=>c[i])),ids.map(i=>observed[i]),
      window.classes.map(c=>c.reference),shares,robustDelta);
    };
    const train=split(false),test=split(true);
    if(!train.converged||!test.converged)continue;
    const measurement=Math.max(Math.sqrt(observation.quantizationNoise),cvRmse/Math.sqrt(blockCount));
    for(const [j,c] of window.classes.entries()){
     if(shares[c.reference]<=0)continue;
     const state=states[t][c.reference].find(x=>x.size===c.size)!;
     const spread=Math.abs(train.weights[j]-test.weights[j])/shares[c.reference];
     // Precision from the nominal optical fold cannot be transferred
     // unchanged to a prior which differs between optical models.
     const opticalSpread=Math.abs(selectedPhase.get(state.column)!-originalPhase.get(state.column)!)/shares[c.reference];
     const proposal=Math.max(measurement,spread,opticalSpread);
     if(proposal<noise)phaseNoise.set(state.column,proposal);
    }
   }
  }
  tick('Selecting parsimonious sequence-flow representative');const selected=selectMarginalRepresentative(program,point,drafts.flatMap(d=>d.groups.filter(g=>g.size!==0).flatMap(g=>g.mass)),optimizer,{substitutionOpportunities:drafts.reduce((n,d)=>n+d.positions.length,0)/drafts.length,noise,phaseNoise,phaseSeed:representativePhaseSeed,states,shares,edges:allEdges,measurements:measurementsForRepresentative});point=selected.point;representativeSelection=selected.summary;
  if(useMeasuredBounds&&allMeasurements.some(m=>!(evaluate(m.total,fitted.x)>1e-7&&evaluate(m.total,point)>1e-7)))
   throw Error('The fitted model has a cycle without positive donor fluorescence.');
  for(const measurement of allMeasurements){
   const denominator=evaluate(measurement.total,point);
   const fit=radiometry.get(measurement.position);
   const scale=fit?point[fit.scale]:1;
   const predictedTotal=fit?denominator+(scale-1)*fit.fixedTotal:denominator;
   if(fit&&(!(scale>0)||!(predictedTotal>1e-7)))throw Error('The separated model has no positive photon total.');
   let positionError=0;
   for(let base=0;base<4;base++){
    const observed=measurement.observed[base];
    const photon=evaluate(measurement.forms[base],point);
    const prediction=(fit?photon+(scale-1)*fit.fixed[base]:photon)/predictedTotal;
    const error=(observed-prediction)**2;
    squaredError+=error;
    positionError+=error;
    signalVariance+=(observed-.25)**2;
    signalRows++;
   }
   const positionRmse=Math.sqrt(positionError/4);
   maxPositionRmse=Math.max(maxPositionRmse,positionRmse);
   if(positionRmse>.20)discordantPositions++;
  }
  for(const [target,draft] of drafts.entries()){
   draft.point=point;
   tick('Preparing fitted proportions · target '+(target+1));
   for(const group of draft.groups){
    group.fraction=Math.max(0,evaluate(group.mass,point));
    const share=shares[group.reference];
    group.fractionRange=[0,share];
    if(share>=1e-8)groups.push(fittedMarginalGroup(refs[group.reference],draft,group,share,target));
   }
  }
 }finally{solver.dispose();}
 tick('Preparing fitted results');
 const annotations=refs.map((r,h)=>({name:r.name,reference:r.input.sequence,cut:r.input.cut,cuts:r.input.cuts,direction:r.reverse?'reverse' as const:'forward' as const,share:shares[h],components:[],marginalGroups:groups.filter(g=>g.reference===r.name),estimable:true})),first=groups.filter(g=>g.target===1),components=Array.from(new Set(first.map(g=>g.size))).sort((a,b)=>a-b).map(size=>({size,fraction:first.filter(g=>g.size===size).reduce((n,g)=>n+g.fraction*shares[refs.findIndex(r=>r.name===g.reference)],0)})),netZero=components.find(c=>c.size===0)?.fraction||0,wtLower=first.filter(g=>g.size===0).reduce((n,g)=>n+(g.unmodifiedRange?.[0]||0)*shares[refs.findIndex(r=>r.name===g.reference)],0),inFrame=components.filter(c=>c.size!==0&&c.size%3===0).reduce((n,c)=>n+c.fraction,0),outOfFrame=components.filter(c=>c.size%3!==0).reduce((n,c)=>n+c.fraction,0);
 const rmse=Math.sqrt(squaredError/Math.max(1,signalRows));const aliases=observation.controlCalibration.aliasedReferences;
 annotations.forEach((annotation,h)=>annotation.estimable=passesChecks&&!aliases[h]);
 const warnings=['Fitted proportions and representative sequences. Select a group to calculate its uncertainty ranges.'];
 if(radiometry.size)warnings.push('Measured photon intervals separate the edited and unchanged reference signals where only one reference can be edited.');
 refs.forEach((ref,h)=>{
  if(aliases[h])warnings.push(ref.name+': The calibrated WT response matches another reference. Individual control abundance is unresolved.');
 });
 if(discordantPositions)warnings.push(discordantPositions+' fitted positions have high unexplained fluorescence.');
 const result:SangerAnalysisResult={marginalReport:'fitted-points',method:'pooled',referenceName:refs.length===1?refs[0].name:'Mixed amplicons',sampleName:input.sample.name,controlName:input.control.name,direction:'forward',cutPosition:Math.min(...refs.flatMap(r=>r.cuts)),alignmentIdentity:0,alignment:[],variants:[],synthetic:!!input.synthetic,plots:[plotTrace(input.control,refs[0].cuts[0]-observation.cr.trim,input.settings.window),plotTrace(input.sample,refs[0].cuts[0]-observation.sr.trim,input.settings.window)],annotations,marginalGroups:groups,exactAlternatives:[],warnings,diagnostics:{representativeSelection,discordantPositions,maxPositionRmse,optimization,referenceSignal:{frame:'control-normalized',robustDelta,controlShares:observation.controlCalibration.shares.slice(),fittedShares:shares.map((share,h)=>share*regionalResponse(h,initialization.center)/shares.reduce((sum,share,k)=>sum+share*regionalResponse(k,initialization.center),0)),responseScale:shares.map((_,h)=>regionalResponse(h,initialization.center)),drift:{center:initialization.center,span:initialization.span,parameters:initialization.parameters,trainingOnly:true}},representativeRefit:[],algorithmVersion:'sanger-marginals-v114-calibrated-yield',signalModel:'measured-control',requestedMaxIndel:input.settings.maxIndel,pipeline:{version:'v114-wt-calibration-uncertainty',observation:'measured-control',thresholdStage:'postprocess'},initialization:{status:'complete',candidates:groups.length},sampleCalibration:calibration,measuredValidation:{scope:'model-supported-spectrum',controlStart:quality.start,controlEnd:quality.end,fitStart:firstMeasured,fitEnd:analysisEnd,qualityAvailable:quality.qualityAvailable,noiseRmse:noise,noiseObservable:'integrated-photon-area',contrastNoiseRmse:Math.sqrt(observation.contrastNoise),predictionLimit:Math.max(.005,3*noise),crossValidatedRmse:cvRmse,crossValidatedR2:heldOutVariance?1-heldOutError/heldOutVariance:1,nullR2:0,meanPredictionGain:0,predictionGainSE:0,unresolvedFraction:0,editingSensitivity:[1-netZero,1-netZero]}},mixture:{components,wt:wtLower,indel:1-netZero,inFrame,outOfFrame,r2:signalVariance?1-squaredError/signalVariance:1,rmse,upstreamError:noise,bases:allMeasurements.length,fitStart:firstMeasured,fitEnd:analysisEnd,converged:true,passesChecks},pooled:{preflight:report,controlR2:calibration.validationR2,sampleTrim:observation.sr.trim,controlTrim:observation.cr.trim,amplicons:refs.map((r,h)=>({name:r.name,share:shares[h],wt:null,indel:null,inFrame:null,outOfFrame:null,components:groups.filter(g=>g.reference===r.name&&g.target===1).map(g=>({size:g.size,fraction:g.fraction}))}))}};
 timings.push({stage,seconds:(performance.now()-last)/1000});result.stageTimings=timings;marginalSessions.set(result,{refs,shares,targets:drafts,optimizer,noise,budget,threshold:input.settings.indelThreshold??2,pages:new Map()});return result;
}
