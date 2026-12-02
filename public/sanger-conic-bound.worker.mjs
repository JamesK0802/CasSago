/** Each dedicated worker uses the shipped QDLDL WASM. The parent checks
 * every returned primal and dual against the original scientific model. */
let kernel;
function loadKernel(){
 return kernel??=import(new URL('vendor/clarabel-qdldl-0.11.1/clarabel.mjs',self.location.href).href)
  .then(async module=>{await module.default();return module;});
}
function proposal(answer){
 // Keep partial/timeout fallback routing in the parent.
 if(answer.status!=='optimal')return null;
 return {status:answer.status,iterations:answer.iterations,solve_time:answer.solve_time,
  x:Float64Array.from(answer.x),z:Float64Array.from(answer.z)};
}
export function solveConicBatch(module,m,costs,settings){
 if(costs.length>1&&!m.pValues.length&&module.LinearBatchSolver){
  let prepared;
  try{
   prepared=new module.LinearBatchSolver(costs[0],m.starts,m.indices,m.values,m.b,m.n,m.rowCount,m.cones,settings);
   return costs.map((cost,index)=>{
    if(index)prepared.update_cost(cost);
    return proposal(prepared.run());
   });
  }catch{/* Unsupported reuse keeps the fresh solve path. */}
  finally{prepared?.free();}
 }
 return costs.map(cost=>proposal(module.solve(m.pStarts,m.pIndices,m.pValues,cost,m.starts,m.indices,m.values,m.b,m.n,m.rowCount,m.cones,settings)));
}
// Request-scoped worker lanes reuse one immutable linear geometry across
// the parent length and display waves. The parent still certifies every solve.
export function retainedLinearBounds(module,m,settings){
 let prepared,disabled=false;
 return {
  solve(costs){
   if(disabled||!module.LinearBatchSolver||m.pValues.length)return solveConicBatch(module,m,costs,settings);
   try{
    let first=0;
    if(!prepared){
     prepared=new module.LinearBatchSolver(costs[0],m.starts,m.indices,m.values,m.b,m.n,m.rowCount,m.cones,settings);
     first=1;
    }
    return costs.map((cost,index)=>{
     if(index>=first)prepared.update_cost(cost);
     return proposal(prepared.run());
    });
   }catch{
    prepared?.free();
    prepared=undefined;
    disabled=true;
    return solveConicBatch(module,m,costs,settings);
   }
  },
  dispose(){prepared?.free();prepared=undefined;},
 };
}
let retained;
if(typeof self!=='undefined')self.addEventListener('message',async({data})=>{
 try{
  const {model,costs,settings,retain}=data,module=await loadKernel();
  if(model&&retain){retained?.dispose();retained=retainedLinearBounds(module,model,settings);}
  const results=retain?retained.solve(costs):solveConicBatch(module,model,costs,settings);
  const buffers=results.flatMap(answer=>answer?[answer.x.buffer,answer.z.buffer]:[]);
  self.postMessage(results,buffers);
 }catch{self.postMessage(null);}
});
