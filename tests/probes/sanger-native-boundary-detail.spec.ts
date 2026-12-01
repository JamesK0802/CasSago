import {loadArchivedProbeModule} from './load-archived-probe-module';
import '@angular/compiler';import{it}from'vitest';import{readFileSync,writeFileSync}from'node:fs';import loadHighs from'../../public/vendor/highs-1.15.4/highs.mjs';
(process.env.CASSAGO_NATIVE_DEBUG==='1'?it:it.skip)('diagnoses native verification after inference',async()=>{
 const {certifyNativeSangerPair}=await loadArchivedProbeModule('resume-20261105-audit/native-boundary-detail.ts');
 const folder=process.env.CASSAGO_NATIVE_DEBUG_INPUT!,r=JSON.parse(readFileSync(folder+'/result.json','utf8')),buf=(name:string)=>{const b=readFileSync(folder+'/'+name);return b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength);},fit=certifyNativeSangerPair(buf('control.ab1'),buf('edit.ab1'),r,await loadHighs());writeFileSync(process.env.CASSAGO_NATIVE_DEBUG_OUTPUT!+'.result.json',JSON.stringify(fit));},120000);
