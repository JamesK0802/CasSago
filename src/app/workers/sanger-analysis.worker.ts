import {retrieveMarginalTruth} from './core/sanger-marginal-truth-retrieval';
/// <reference lib="webworker" />
import{certifyNativeBenchmark}from'../utils/sanger-native-signal-certificate';
import{assessSangerBenchmark}from'../utils/sanger-benchmark-assessment';
import {analyzeAutomaticSangerInWorker} from './core/sanger-automatic';
import type {ConicBatch} from './core/sanger-conic-batch';
import {marginalSessions} from './core/sanger-marginal-engine';
import {marginalAlternativePage} from './core/sanger-marginal-alternatives';
import type {SangerAnalysisResult} from '../models/sanger-analysis';
let lastResult:SangerAnalysisResult|undefined;
let optimizer:Promise<any>|undefined;
let releaseConicMemory:(()=>void)|undefined;
const parallelBounds=(workerLimit:number):ConicBatch=>async(model,costs,settings)=>{
 const workers:Worker[]=[];
 try{
  const laneCount=Math.min(workerLimit,costs.length);
  const lanes=Array.from({length:laneCount},(_,lane)=>costs.filter((_,index)=>index%laneCount===lane));
  const results=await Promise.all(lanes.map(costs=>new Promise<unknown[]>((resolve,reject)=>{
   const worker=new Worker(new URL('sanger-conic-bound.worker.mjs',self.location.href),{type:'module'});
   workers.push(worker);
   worker.onmessage=({data})=>Array.isArray(data)?resolve(data):reject(Error('Conic batch failed.'));
   worker.onerror=reject;
   worker.onmessageerror=reject;
   worker.postMessage({model,costs,settings});
  })));
  return costs.map((_,index)=>results[index%laneCount][Math.floor(index/laneCount)]);
 }finally{for(const worker of workers)worker.terminate();}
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
let active=false;
addEventListener('message',async({data})=>{
 if(active){postMessage({type:'error',requestId:data.requestId,message:'Wait for the active Sanger request to finish.'});return;}
 active=true;
 try{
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
  if(data.groupRecovery&&data.primer)postMessage({type:'progress',stage:'Loading common sequence optimizer'});
  const solver=data.groupRecovery&&data.primer?await localOptimizer():undefined;
  // Only the active result can serve lazy queries. Release the preceding
  // physical model before constructing its replacement, even if UI rows remain.
  if(lastResult)marginalSessions.delete(lastResult);
  lastResult=undefined;
  const result=await analyzeAutomaticSangerInWorker(data,(stage:string)=>postMessage({type:'progress',stage}),solver);
  lastResult=result;postMessage({type:'result',result});
 }catch(error){postMessage({type:data.action==='marginal-truth'?'marginal-truth-error':'error',requestId:data.requestId,message:error instanceof Error?error.message:String(error)});}
 finally{try{releaseConicMemory?.();}finally{active=false;}}
});
