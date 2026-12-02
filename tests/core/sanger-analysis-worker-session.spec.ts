import {afterEach,expect,it,vi} from 'vitest';

const fit=vi.hoisted(()=>vi.fn());
const group=vi.hoisted(()=>vi.fn());
const report=vi.hoisted(()=>vi.fn());
vi.mock('../../src/app/workers/core/sanger-automatic',async importOriginal=>({
 ...await importOriginal<typeof import('../../src/app/workers/core/sanger-automatic')>(),
 fitAutomaticSanger:fit,
}));
vi.mock('../../src/app/workers/core/sanger-marginal-details',()=>({certifyMarginalGroup:group,certifyMarginalReport:report}));

afterEach(()=>{
 vi.unstubAllGlobals();
 vi.clearAllMocks();
 vi.resetModules();
});

it('releases a cancelled certification and uses the original fit after a recoverable report error',async()=>{
 const post=vi.fn();
 let handle:(event:{data:object})=>Promise<void>;
 vi.stubGlobal('addEventListener',(_event:string,callback:typeof handle)=>{handle=callback;});
 vi.stubGlobal('postMessage',post);
 await import('../../src/app/workers/sanger-analysis.worker');
 const send=(data:object)=>handle({data});
 const fitted={marginalReport:'fitted-points',marginalGroups:[]};
 fit.mockReturnValue(fitted);
 // Paired reads use their own adapter. Without a worker URL in this test,
 // an accidental WASM preload would fail before this fit could run.
 const paired={action:'automatic',groupRecovery:true,primer:'ACGTACGTACGT',additionalReads:[{}]};
 await send(paired);
 expect(fit).toHaveBeenCalledExactlyOnceWith(paired,expect.any(Function),undefined);
 expect(post).toHaveBeenLastCalledWith({type:'result',result:fitted});

 const release=vi.fn();
 let resume!:()=>void;
 group.mockImplementationOnce(function*(){
  try{yield new Promise<void>(resolve=>{resume=resolve;});throw Error('Cancelled generator must not resume');}
  finally{release();}
 });
 const active=send({action:'marginal-detail',requestId:7,groupId:'A'});
 await send({action:'cancel-marginal',requestId:6});
 await send({action:'marginal-report',requestId:8});
 expect(post).toHaveBeenLastCalledWith(expect.objectContaining({type:'error',requestId:8}));
 await send({action:'cancel-marginal',requestId:7});
 resume();
 await active;
 expect(release).toHaveBeenCalledOnce();
 expect(post).toHaveBeenLastCalledWith({type:'marginal-cancelled',requestId:7});

 const certified={marginalGroups:[{id:'A'}]};
 report.mockImplementationOnce(function*(){throw Error('Endpoint unavailable');})
  .mockImplementationOnce(function*(){return certified;});
 await send({action:'marginal-report',requestId:9});
 expect(post).toHaveBeenLastCalledWith({type:'error',requestId:9,message:'Endpoint unavailable'});
 await send({action:'marginal-report',requestId:10});
 expect(post).toHaveBeenLastCalledWith({type:'marginal-report',requestId:10,result:certified});
 expect(report.mock.calls.every(([result])=>result===fitted)).toBe(true);
 expect(fit).toHaveBeenCalledOnce();
});
