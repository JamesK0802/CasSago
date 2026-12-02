import {describe,expect,it,vi} from 'vitest';
import {retainedLinearBounds} from '../../public/sanger-conic-bound.worker.mjs';

const geometry={
 pStarts:Uint32Array.of(0,0),pIndices:new Uint32Array(),pValues:new Float64Array(),
 starts:Uint32Array.of(0,2),indices:Uint32Array.of(0,1),values:Float64Array.of(-1,1),
 b:Float64Array.of(0,1),n:1,rowCount:2,cones:'{}',
};
const result=(cost:Float64Array)=>({
 status:'optimal',x:Float64Array.of(cost[0]>0?0:1),z:Float64Array.of(0,Math.max(0,-cost[0])),
});
const minimum=Float64Array.of(1),maximum=Float64Array.of(-1);

describe('request-scoped conic preparation',()=>{
 it('prepares once and updates the linear cost between waves',()=>{
  const update=vi.fn(),free=vi.fn(),prepare=vi.fn();
  class Prepared {
   constructor(private cost:Float64Array){prepare();}
   update_cost(cost:Float64Array){this.cost=cost;update(cost);}
   run(){return result(this.cost);}
   free(){free();}
  }
  const fresh=vi.fn(),solver=retainedLinearBounds({LinearBatchSolver:Prepared,solve:fresh},geometry,'{}');
  expect(solver.solve([minimum])[0].x[0]).toBe(0);
  expect(solver.solve([maximum,minimum]).map(row=>row.x[0])).toEqual([1,0]);
  solver.dispose();
  expect(prepare).toHaveBeenCalledOnce();
  expect(update.mock.calls).toEqual([[maximum],[minimum]]);
  expect(fresh).not.toHaveBeenCalled();
  expect(free).toHaveBeenCalledOnce();
 });

 it('falls back to fresh solves after preparation fails',()=>{
  class Broken {constructor(){throw Error('Cannot prepare');}}
  const fresh=vi.fn((_p,_i,_v,cost:Float64Array)=>result(cost));
  const solver=retainedLinearBounds({LinearBatchSolver:Broken,solve:fresh},geometry,'{}');
  expect(solver.solve([minimum])[0].x[0]).toBe(0);
  expect(solver.solve([maximum])[0].x[0]).toBe(1);
  solver.dispose();
  expect(fresh).toHaveBeenCalledTimes(2);
 });
});
