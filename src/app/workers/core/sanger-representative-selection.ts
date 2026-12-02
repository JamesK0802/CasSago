import type {SangerLinearOptimizer} from './sanger-discrete-phase';
import {incrementPrior} from './sanger-increment-prior';
import {MarginalLinearSolver,validMarginalSolution,type MarginalProgram,type LinearTerm} from './sanger-marginal-lp';
interface RepresentativeContext {measurements:{forms:LinearTerm[][];total:LinearTerm[];observed:number[]}[];substitutionOpportunities:number;noise:number;phaseSeed:{column:number;value:number}[];states:{size:number;column:number}[][][];shares:number[];edges:Parameters<typeof incrementPrior>[0]}
/** One representative convention for all inputs. Preserve independently
 * measured phase estimates while penalizing variant mass at the measured
 * noise scale. A soft increment prior resolves otherwise unconstrained
 * histories. All correlated/positional alternatives remain in the unchanged
 * parent confidence model used for bounds, GT retrieval and lazy queries. */
export function representativeBurden(program:MarginalProgram,edited:LinearTerm[],substitutionOpportunities=1){if(!(Number.isFinite(substitutionOpportunities)&&substitutionOpportunities>0))throw Error('A positive substitution opportunity count is required.');const cost=program.cost.map(c=>c/substitutionOpportunities);for(const[i,w]of edited)cost[i]+=w;if(cost.some(v=>!Number.isFinite(v)||v<0))throw Error('Representative burden must be finite and nonnegative.');return cost.flatMap((w,i)=>w?[[i,w]as LinearTerm]:[]);}
export function selectMarginalRepresentative(program:MarginalProgram,point:number[],edited:LinearTerm[],optimizer:SangerLinearOptimizer,context:RepresentativeContext){
 const started=performance.now();if(!(Number.isFinite(context.noise)&&context.noise>0))throw Error('Representative selection requires positive measured noise.');if(!validMarginalSolution(program,point))throw Error('Representative selection requires a valid original fit.');
 const terms=representativeBurden(program,edited,context.substitutionOpportunities),cost=program.cost.map(()=>0);for(const[i,w]of terms)cost[i]=w;const p:MarginalProgram={...program,upper:program.upper.slice(),cost,rows:program.rows.slice(),localBlocks:undefined},constant=p.upper.length,scale=1/Math.sqrt(2*context.noise);p.upper.push(1);p.cost.push(0);p.rows.push({terms:[[constant,1]],lower:1,upper:1});const phaseShares=new Map(context.states.flatMap(hs=>hs.flatMap((states,h)=>states.map(s=>[s.column,context.shares[h]]as const))));
 // Linear variant mass scales with reference share. Normalize squared phase
 // deviations by the same share so dilution cannot amplify shrinkage.
 p.quadraticCost=context.phaseSeed.map(s=>{const share=phaseShares.get(s.column);if(share===undefined||!Number.isFinite(share)||share<0)throw Error('Missing valid reference share for a phase state.');const weight=share>0?scale/Math.sqrt(share):0;return[[s.column,weight],[constant,-s.value*weight]];});
 const prior=incrementPrior(context.edges,context.states,context.phaseSeed,context.shares,p.upper.length,context.noise);p.upper.push(...prior.upper);p.cost.push(...prior.upper.map(()=>0));p.rows.push(...prior.rows);p.quadraticCost.push(...prior.forms.map(form=>form.map(([i,w])=>[i,w*scale]as LinearTerm)));
 // The fixed denominator keeps the calibrated waveform loss convex.
 const measurementScale=Math.sqrt(8*context.substitutionOpportunities);
 const waveformForms=context.measurements.flatMap(m=>{
  const denominator=m.total.reduce((n,[i,w])=>n+w*point[i],0);
  if(!(denominator>0))throw Error('Representative waveform fit needs positive covered mass.');
  return m.forms.map((form,b)=>{const terms=new Map<number,number>();
   for(const[i,w]of form)terms.set(i,(terms.get(i)||0)+w);
   for(const[i,w]of m.total)terms.set(i,(terms.get(i)||0)-w*m.observed[b]);
   return[...terms].filter(([,w])=>w!==0).map(([i,w])=>[i,w/(denominator*measurementScale*context.noise)]as LinearTerm);
  });
 });
 // Keep the least-squares Hessian sparse: signed residuals are represented
 // by two nonnegative auxiliaries, with bounds derived from ORIGINAL boxes.
 // Their difference equals the measured residual across the original box.
 const waveformAux=waveformForms.map(form=>{
  const lower=form.reduce((n,[i,w])=>n+Math.min(0,w*program.upper[i]),0),upper=form.reduce((n,[i,w])=>n+Math.max(0,w*program.upper[i]),0),positive=p.upper.length,negative=positive+1;
  p.upper.push(Math.max(0,upper),Math.max(0,-lower));p.cost.push(0,0);
  p.rows.push({terms:[[positive,1],[negative,-1],...form.map(([i,w])=>[i,-w]as LinearTerm)],lower:0,upper:0});
  p.quadraticCost!.push([[positive,1],[negative,-1]]);
  return{form,positive,negative};
 });
 const dot=(form:LinearTerm[],x:number[])=>form.reduce((s,[i,w])=>s+w*x[i],0),burden=(x:number[])=>dot(terms,x),objective=(x:number[])=>burden(x)+p.quadraticCost!.reduce((s,f)=>s+dot(f,x)**2,0),anchor=point.slice();anchor.push(1);for(const row of prior.rows)anchor.push(-row.terms.slice(1).reduce((s,[i,w])=>s+w*anchor[i],0));for(const a of waveformAux){const v=dot(a.form,point);anchor[a.positive]=Math.max(0,v);anchor[a.negative]=Math.max(0,-v);}const before=objective(anchor),beforeBurden=burden(point);
 const finish=(x:number[],minimum:number,lower:number,certificate:string,solver?:MarginalLinearSolver['diagnostics'])=>({point:x.slice(0,program.upper.length),summary:{method:'noise-regularized-sequence-flow' as const,before,minimum,lower,beforeBurden,afterBurden:burden(x),noise:context.noise,substitutionOpportunities:context.substitutionOpportunities,phaseSquaredDistance:context.phaseSeed.reduce((s,v)=>s+(x[v.column]-v.value)**2,0),incrementSquaredDeviation:prior.forms.reduce((s,f)=>s+dot(f,x)**2,0),seconds:(performance.now()-started)/1000,certificate,solver}});
 if(before<=1e-7)return finish(anchor,before,0,'nonnegative-box-bound');
 const solver=new MarginalLinearSolver(p,optimizer);solver.setTimeSlice(600);try{const answer=solver.solveToCompletion(),minimum=objective(answer.x),lower=solver.objectiveLowerBound(),x=answer.x.slice(0,program.upper.length);if(!validMarginalSolution(program,x)||!validMarginalSolution(p,answer.x)||lower===undefined||Math.abs(minimum-lower)>1e-7)throw Error('Representative selection did not certify its original model and global objective.');return finish(answer.x,minimum,lower,'original-primal-and-global-dual',solver.diagnostics);}finally{solver.dispose();}
}
