import {applyMarginalGroupDetail} from '../utils/sanger-marginal-detail';
import {certifyMarginalGroup,certifyMarginalReport} from './core/sanger-marginal-details';
import {retrieveMarginalTruth} from './core/sanger-marginal-truth-retrieval';
/// <reference lib="webworker" />
import{certifyNativeBenchmark}from'../utils/sanger-native-signal-certificate';
import{assessSangerBenchmark}from'../utils/sanger-benchmark-assessment';
import {fitAutomaticSanger,usesMarginalFit} from './core/sanger-automatic';
import type {ConicBatch,ConicBatchModel} from './core/sanger-conic-batch';
import {marginalSessions} from './core/sanger-marginal-engine';
import {marginalAlternativePage} from './core/sanger-marginal-alternatives';
import type {SangerAnalysisResult} from '../models/sanger-analysis';
let lastResult:SangerAnalysisResult|undefined;
let optimizer:Promise<any>|undefined;
let releaseConicMemory:(()=>void)|undefined;
type BoundWorker={worker:Worker;loaded:boolean};
let keepBoundWorkers=false;
let certification:{requestId:number;controller:AbortController}|undefined;
let preparedBounds:{starts:ConicBatchModel['starts'];settings:string;lanes:BoundWorker[]}|undefined;

function closePreparedBounds(){
 if(preparedBounds)for(const lane of preparedBounds.lanes)lane.worker.terminate();
 preparedBounds=undefined;
}

const parallelBounds=(workerLimit:number):ConicBatch=>async(model,costs,settings)=>{
 const retain=keepBoundWorkers&&!model.pValues.length;
 if(preparedBounds&&(preparedBounds.starts!==model.starts||preparedBounds.settings!==settings||!retain))closePreparedBounds();
 if(retain)preparedBounds??={starts:model.starts,settings,lanes:[]};
 const workers=preparedBounds?.lanes??[];
 const laneCount=Math.min(workerLimit,costs.length);
 try{
  while(workers.length<laneCount){
   const worker=new Worker(new URL('sanger-conic-bound.worker.mjs',self.location.href),{type:'module'});
   workers.push({worker,loaded:false});
  }
  const signal=certification?.controller.signal;
  const results=await Promise.all(workers.slice(0,laneCount).map((lane,index)=>{
   const {worker}=lane,laneCosts=costs.filter((_,i)=>i%laneCount===index);
   let abort:()=>void;
   return new Promise<unknown[]>((resolve,reject)=>{
    abort=()=>{worker.terminate();reject(signal?.reason);};
    signal?.addEventListener('abort',abort,{once:true});
    worker.onmessage=({data})=>{
     if(Array.isArray(data)){lane.loaded=true;resolve(data);}
     else reject(Error('Conic batch failed.'));
    };
    worker.onerror=reject;
    worker.onmessageerror=reject;
    worker.postMessage({model:lane.loaded?undefined:model,costs:laneCosts,settings,retain});
   }).finally(()=>signal?.removeEventListener('abort',abort));
  }));
  return costs.map((_,index)=>results[index%laneCount][Math.floor(index/laneCount)]);
 }catch(error){
  closePreparedBounds();
  throw error;
 }finally{if(!retain)for(const lane of workers)lane.worker.terminate();}
};
const boundWorkerLimit=()=>{
 const memory=(navigator as WorkerNavigator&{deviceMemory?:number}).deviceMemory??0;
 if(navigator.hardwareConcurrency>=8&&memory>=16)return 4;
 if(navigator.hardwareConcurrency>=4&&memory>=8)return 2;
 return 0;
};
const localOptimizer=()=>optimizer??=import(/* @vite-ignore */new URL('vendor/highs-1.15.4/highs.mjs',self.location.href).href).then(async module=>{
 const engine=await module.default(),conic=await import(/* @vite-ignore */new URL('vendor/clarabel-faer-0.11.1/clarabel.mjs',self.location.href).href);
 await conic.default();engine.conic=conic;
 releaseConicMemory=conic.releaseSolverMemory;
 try{
  const fast=await import(/* @vite-ignore */new URL('vendor/clarabel-qdldl-0.11.1/clarabel.mjs',self.location.href).href);
  await fast.default();
  const largeArenaBytes=512*1024*1024;
  const workerLimit=boundWorkerLimit();
  engine.conic={
   solve:fast.solve,
   fallback:{solve:conic.solve,releaseMemory:()=>conic.releaseSolverMemory(largeArenaBytes)},
   releaseMemory:fast.releaseSolverMemory,
   linearBatch:workerLimit?parallelBounds(workerLimit):undefined,
  };
  releaseConicMemory=()=>{fast.releaseSolverMemory();conic.releaseSolverMemory();};
 }catch{/* The established verified kernel remains available. */}
 return engine;
});
function certificationCheckpoint(){
 let next=performance.now()+40;
 return ()=>{
  if(performance.now()<next)return;
  return new Promise<void>(resolve=>setTimeout(()=>{
   next=performance.now()+40;
   resolve();
  },0));
 };
}
async function complete<T>(steps:Generator<Promise<void>,T>,signal:AbortSignal):Promise<T>{
 try{
  for(;;){
   signal.throwIfAborted();
   const step=steps.next();
   if(step.done)return step.value;
   await step.value;
  }
 }finally{steps.return(undefined as never);}
}
let active=false;
addEventListener('message',async({data})=>{
 if(data.action==='cancel-marginal'){
  if(certification?.requestId===data.requestId)certification?.controller.abort();
  return;
 }
 const errorType=data.action==='marginal-truth'?'marginal-truth-error':'error';
 if(active){postMessage({type:errorType,requestId:data.requestId,message:'Wait for the active Sanger request to finish.'});return;}
 active=true;
 keepBoundWorkers=data.action==='marginal-detail';
 try{
  if(data.action==='marginal-detail'||data.action==='marginal-report'){
   if(!lastResult)throw Error('Analyze the original traces before requesting certified ranges.');
   const controller=new AbortController();
   certification={requestId:data.requestId,controller};
   const checkpoint=certificationCheckpoint();
   const progress=(stage:string)=>postMessage({type:'marginal-progress',requestId:data.requestId,stage});
   if(data.action==='marginal-detail'){
    const detail=await complete(certifyMarginalGroup(lastResult,data.groupId,progress,true,checkpoint),controller.signal);
    Object.assign(lastResult,applyMarginalGroupDetail(lastResult,detail));
    postMessage({type:data.action,detail,requestId:data.requestId});
   }else{
    const result=await complete(certifyMarginalReport(lastResult,progress,true,checkpoint),controller.signal);
    postMessage({type:data.action,result,requestId:data.requestId});
   }
   return;
  }
  if(data.action==='marginal-truth'){if(!lastResult)throw Error('Analyze the original traces before checking GT retrieval.');const retrieval=retrieveMarginalTruth(lastResult,data.annotations,s=>postMessage({type:'marginal-truth-progress',requestId:data.requestId,stage:s}));postMessage({type:'marginal-truth',retrieval,requestId:data.requestId});return;}
  if(data.action==='marginal-alternatives'){
   if(!lastResult)throw Error('Analyze the original traces before requesting alternatives.');
   const page=marginalAlternativePage(lastResult,data.groupId,data.cursor,s=>postMessage({type:'marginal-progress',requestId:data.requestId,stage:s}));
   postMessage({type:'marginal-alternatives',page,requestId:data.requestId});return;
  }
  if(data.action==='benchmark'){
   postMessage({type:'progress',stage:'Checking ground truth after inference'});
   const native=!data.result.marginalGroups&&data.result.diagnostics?.nativeRawTracesVerified?certifyNativeBenchmark(data.truth,data.controlBytes,data.sampleBytes,data.result,await localOptimizer()):null,assessment=assessSangerBenchmark(data.truth,data.references,data.result,data.threshold,native);
   postMessage({type:'benchmark',assessment});return;
  }
  if(data.action!=='automatic')throw Error('Unsupported Sanger request. Use automatic analysis.');
  const needsOptimizer=usesMarginalFit(data);
  if(needsOptimizer)postMessage({type:'progress',stage:'Loading common sequence optimizer'});
  const solver=needsOptimizer?await localOptimizer():undefined;
  // Only the active result can serve lazy queries. Release the preceding
  // physical model before constructing its replacement, even if UI rows remain.
  if(lastResult)marginalSessions.delete(lastResult);
  lastResult=undefined;
  const result=fitAutomaticSanger(data,(stage:string)=>postMessage({type:'progress',stage}),solver);
  lastResult=result;postMessage({type:'result',result});
 }catch(error){
  if(certification?.controller.signal.aborted)postMessage({type:'marginal-cancelled',requestId:data.requestId});
  else postMessage({type:errorType,requestId:data.requestId,message:error instanceof Error?error.message:String(error)});
 }finally{
  try{closePreparedBounds();releaseConicMemory?.();}
  finally{certification=undefined;keepBoundWorkers=false;active=false;}
 }
});
