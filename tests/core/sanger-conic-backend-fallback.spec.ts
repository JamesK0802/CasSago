import{it,expect}from'vitest';
import{readFileSync}from'node:fs';
import initialize,*as conic from'../../public/vendor/clarabel-faer-0.11.1/clarabel.mjs';
import{OptimizationPending}from'../../src/app/workers/core/sanger-marginal-lp';
import{VerifiedConicSolver}from'../../src/app/workers/core/sanger-conic-solver';
const program=()=>({upper:[2],cost:[-1],rows:[],quadratics:[{name:'original unit ball',terms:[[[0,1]]]as[number,number][][],upper:1}]});
async function ready(){await initialize({module_or_path:readFileSync('public/vendor/clarabel-faer-0.11.1/clarabel_wasm_bg.wasm')});}
it('uses the faster backend only when its original certificate passes',async()=>{await ready();let slow=0;const s=new VerifiedConicSolver(program(),{solve:conic.solve,fallback:{solve:()=>{slow++;throw Error('unnecessary fallback');}}});try{expect(s.solve([[0,-1]]).value).toBeCloseTo(-1,6);expect(slow).toBe(0);expect(s.stats.backendFallbacks).toBe(0);}finally{s.dispose();}});
it.each(['bad-dual','bad-primal','missing-witness'])('independently verifies the established backend after %s',async kind=>{await ready();let fast=0,slow=0;const s=new VerifiedConicSolver(program(),{solve:(...a)=>{fast++;const r=conic.solve(...a);return kind==='bad-dual'?{...r,status:'unknown',z:Array(a[9]).fill(0)}:kind==='bad-primal'?{...r,x:[2]}:{status:'unknown'};},fallback:{solve:(...a)=>{slow++;return conic.solve(...a);}}});try{expect(s.solve([[0,-1]]).value).toBeCloseTo(-1,6);expect(fast).toBe(1);expect(slow).toBe(1);expect(s.stats.backendFallbacks).toBe(1);expect(s.stats.maximumGap).toBeLessThanOrEqual(1e-7);expect(s.stats.maximumViolation).toBeLessThanOrEqual(1e-7);}finally{s.dispose();}});
it('never accepts a result when both backends fail the original certificate',async()=>{await ready();const bad=(...a:any[])=>({...conic.solve(...a),status:'unknown',z:Array(a[9]).fill(0)}),s=new VerifiedConicSolver(program(),{solve:bad,fallback:{solve:bad}});try{expect(()=>s.solve([[0,-1]])).toThrow('did not certify the original model');expect(s.objectiveLowerBound()).toBeUndefined();}finally{s.dispose();}});
it('keeps representative quadratic objectives on the established backend',async()=>{await ready();let fast=0;const s=new VerifiedConicSolver({upper:[1],cost:[0],rows:[{terms:[[0,1]],lower:.25,upper:.25}],quadraticCost:[[[0,1]]]},{solve:()=>{fast++;throw Error('wrong quadratic kernel');},fallback:conic});try{expect(s.solve().value).toBeCloseTo(.0625,7);expect(fast).toBe(0);}finally{s.dispose();}});

it('keeps default inference objectives on the established backend',async()=>{await ready();let fast=0;const s=new VerifiedConicSolver(program(),{solve:()=>{fast++;throw Error('wrong inference kernel');},fallback:conic});try{expect(s.solve().value).toBeCloseTo(-1,6);expect(fast).toBe(0);}finally{s.dispose();}});

it('resumes timed-out primary queries on the established backend without accepting an unfinished result',async()=>{await ready();let fast=0,slow=0,released=0;const s=new VerifiedConicSolver(program(),{solve:()=>{fast++;throw new OptimizationPending();},releaseMemory:()=>{released++;},fallback:{solve:(...a)=>{slow++;return conic.solve(...a);}}});try{expect(s.solve([[0,-1]]).value).toBeCloseTo(-1,6);expect(s.solve([[0,-1]]).value).toBeCloseTo(-1,6);expect(fast).toBe(1);expect(slow).toBe(2);expect(released).toBe(1);}finally{s.dispose();}});

it('allows the dormant backend to release memory before the primary solve',async()=>{
 await ready();
 const order:string[]=[];
 const solver=new VerifiedConicSolver(program(),{
  solve:(...args)=>{order.push('primary');return conic.solve(...args);},
  fallback:{solve:()=>{throw Error('unexpected fallback');},releaseMemory:()=>{order.push('release');}},
 });
 try{
  expect(solver.solve([[0,-1]]).value).toBeCloseTo(-1,6);
  expect(order).toEqual(['release','primary']);
  expect(solver.stats.maximumGap).toBeLessThanOrEqual(1e-7);
  expect(solver.stats.maximumViolation).toBeLessThanOrEqual(1e-7);
 }finally{solver.dispose();}
});
