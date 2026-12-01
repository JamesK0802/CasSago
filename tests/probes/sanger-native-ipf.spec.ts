import {loadArchivedProbeModule} from './load-archived-probe-module';
import{it}from'vitest';import{readFileSync,writeFileSync}from'node:fs';
(process.env.CASSAGO_NATIVE_IPF==='1'?it:it.skip)('searches a native file witness without reading ground-truth genotypes',async()=>{
 const {certifyNative}=await loadArchivedProbeModule('native-certificate-20261105/native-highs.ts');
 const folder=process.env.CASSAGO_NATIVE_INPUT!,read=(name:string)=>{const b=readFileSync(folder+'/'+name);return b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength);},result=JSON.parse(readFileSync(folder+'/result.json','utf8')),start=Date.now(),certificate=await certifyNative(read('control.ab1'),read('edit.ab1'),result);writeFileSync(process.env.CASSAGO_NATIVE_OUTPUT!,JSON.stringify({ms:Date.now()-start,certificate},null,2));},600000);
