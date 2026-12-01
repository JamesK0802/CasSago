import {loadArchivedProbeModule} from './load-archived-probe-module';
import{it,expect}from'vitest';import loadHighs from'../../public/vendor/highs-1.15.4/highs.mjs';import type{SangerTrace}from'../../src/app/models/sanger-analysis';
(process.env.CASSAGO_WEIGHTED_PIXELS==='1'?it:it.skip)('compacted fitting equals the sum over every original ADC measurement',async()=>{
 const {rawIntervalScorer}=await loadArchivedProbeModule('resume-20261105-audit/raw-interval-weighted-pixels.ts');

 const sequence='ACGT'.repeat(90),edited=sequence.slice(0,160)+'C'+sequence.slice(161),positions=Array.from({length:260},(_,i)=>i+20),trace=(seqs:string[],weights:number[]):SangerTrace=>{const peaks=Uint32Array.from({length:300},(_,i)=>14+i*10),channels=Object.fromEntries([...'ACGT'].map(b=>[b,new Float32Array(3030).fill(9)]))as SangerTrace['channels'];for(const p of positions)for(const b of 'ACGT'){const mass=seqs.reduce((s,seq,i)=>s+weights[i]*Number(seq[p]===b),0);for(let d=-4;d<=4;d++)channels[b as'A'][peaks[p]+d]+=Math.round(947*mass*Math.exp(-d*d/3.47));}return{name:'measured',sampleName:'measured',sequence:'A'.repeat(300),peaks,quality:null,channels};},control=trace([sequence],[1]),sample=trace([sequence,edited],[.85,.15]),score=rawIntervalScorer(control,sample,[sequence],positions,0,0,[9,9,9,9],[9,9,9,9],{sigma:3.47,amplitude:947,coefficients:[947]},await loadHighs())!,fit=score([sequence],[1])!;
 expect(fit.loss).toBeGreaterThan(100);expect(fit.controlWeights).toBeDefined();let physicalSum=0,maxError=0;
 for(const [t,dict,w]of [[control,[sequence],fit.controlWeights!],[sample,[sequence],fit.weights]]as const)for(const p of positions)for(const b of 'ACGT')for(let d=-4;d<=4;d++){const mass=dict.reduce((s,seq,i)=>s+w[i]*Number(seq[p]===b),0),prediction=fit.amplitude*Math.exp(-d*d/fit.sigma)*mass,error=Math.max(0,Math.abs(prediction-(t.channels[b as'A'][t.peaks[p]+d]-9))-.5);physicalSum+=error;maxError=Math.max(maxError,error);}
 expect(fit.loss).toBeCloseTo(physicalSum,6);expect(fit.violation).toBeCloseTo(maxError,7);
 const correct=score([sequence,edited],[.85,.15])!;expect(correct.loss).toBeLessThan(1e-6);expect(correct.violation).toBeLessThan(1e-6);
});
