import {expect,it} from 'vitest';
import type {SangerTrace} from '../../src/app/models/sanger-analysis';
import {cycleFluorescence} from '../../src/app/workers/core/sanger-cycle-fluorescence';

it('integrates only the positive triangle when a segment crosses the fitted background',()=>{
 const trace:SangerTrace={name:'cycle',sampleName:'cycle',sequence:'A',
  peaks:Uint32Array.of(0),quality:null,
  channels:{A:Float32Array.of(0,4),C:Float32Array.of(4,0),G:Float32Array.of(2,2),T:Float32Array.of(4,4)}};
 const result=cycleFluorescence(trace,[2,2,2,2]);
 expect(result.areas).toEqual([[.5,.5,0,2]]);
 expect(result.strength).toEqual([3]);
});
