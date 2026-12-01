/** Each dedicated worker uses the shipped QDLDL WASM. The parent checks
 * every returned primal and dual against the original scientific model. */
let kernel;
function loadKernel(){
 return kernel??=import(new URL('vendor/clarabel-qdldl-0.11.1/clarabel.mjs',self.location.href).href)
  .then(async module=>{await module.default();return module;});
}
export function solveConicBatch(module,m,costs,settings){
 return costs.map(cost=>{
  const answer=module.solve(m.pStarts,m.pIndices,m.pValues,cost,m.starts,m.indices,m.values,m.b,m.n,m.rowCount,m.cones,settings);
  // The parent preserves its original timeout and retry routing.
  if(answer.status!=='optimal')return null;
  return {status:answer.status,iterations:answer.iterations,solve_time:answer.solve_time,
   x:Float64Array.from(answer.x),z:Float64Array.from(answer.z)};
 });
}
if(typeof self!=='undefined')self.addEventListener('message',async({data})=>{
 try{
  const {model,costs,settings}=data;
  const results=solveConicBatch(await loadKernel(),model,costs,settings);
  const buffers=results.flatMap(answer=>answer?[answer.x.buffer,answer.z.buffer]:[]);
  self.postMessage(results,buffers);
 }catch{self.postMessage(null);}
});
