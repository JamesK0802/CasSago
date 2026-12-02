import {SangerAnalysisResult} from '../models/sanger-analysis';
/** Accept only the application's own structured report; leave inference data immutable. */
function validateResult(value:any):asserts value is SangerAnalysisResult{
 if(!value||!['mixture','consensus','pooled'].includes(value.method)||typeof value.sampleName!=='string'||typeof value.referenceName!=='string'||!Array.isArray(value.annotations)||!value.annotations.length||value.annotations.length>8||!Array.isArray(value.warnings)||!value.warnings.every((v:unknown)=>typeof v==='string')||!Array.isArray(value.plots))throw Error('Choose a CasSago result report exported by this tool.');
 for(const a of value.annotations){if(typeof a.name!=='string'||typeof a.reference!=='string'||!/^[ACGTN]+$/i.test(a.reference)||a.reference.length>100000||!Number.isFinite(a.share)||a.share<0||a.share>1||typeof a.estimable!=='boolean'||!Array.isArray(a.components)||a.components.length>100000)throw Error('Invalid reference data in result report.');const cuts=a.cuts||[a.cut];if(!Array.isArray(cuts)||!cuts.length||cuts.length>2||cuts.some((c:any)=>!Number.isInteger(c)||c<0||c>a.reference.length))throw Error('Invalid target positions in result report.');for(const c of a.components){if(!Number.isFinite(c.size)||!Number.isFinite(c.fraction)||c.fraction<0||c.fraction>1||(c.events&&!Array.isArray(c.events)))throw Error('Invalid mutation group in result report.');for(const e of c.events||[])if(!Number.isInteger(e.start)||!Number.isInteger(e.end)||e.start<0||e.end<e.start||e.end>a.reference.length||!Number.isInteger(e.inserted)||e.inserted<0||e.inserted>100000||e.insertedSequence&&(!/^[ACGTN]+$/i.test(e.insertedSequence)||e.insertedSequence.length!==e.inserted))throw Error('Invalid mutation coordinates in result report.');}}
 if(value.pooled&&(!Array.isArray(value.pooled.amplicons)||value.pooled.amplicons.length!==value.annotations.length||value.pooled.amplicons.some((a:any,i:number)=>a.name!==value.annotations[i].name||!Array.isArray(a.components))))throw Error('Invalid pooled reference summary.');
 if(value.exactAlternatives&&(!Array.isArray(value.exactAlternatives)||value.exactAlternatives.some((set:any)=>typeof set.reference!=='string'||!Array.isArray(set.targets)||!Array.isArray(set.options)||!set.options.length||set.options.some((option:any)=>!Array.isArray(option.components)||!Array.isArray(option.exactFractions)))))throw Error('Invalid identical-signal candidates.');
}
/** Omit range placeholders from exported fitted and below-threshold groups. */
export function omitDeferredMarginalRange(this:{boundMethod?:string;status?:string},key:string,value:unknown){
 if(key==='fractionRange'&&this.boundMethod==='deferred-report-envelope')return undefined;
 return value;
}
export function parseSangerReport(text:string){
 const report=JSON.parse(text);if(report?.format!=='casmango-sanger-result-v2')throw Error('Use a CasSago result JSON exported by this tool.');validateResult(report.result);if(report.originalResult)validateResult(report.originalResult);
 for(const result of [report.result,report.originalResult]){
  for(const groups of [result?.marginalGroups,...(result?.annotations||[]).map((a:import('../models/sanger-analysis').SangerAnnotation)=>a.marginalGroups)]){
   for(const group of groups||[])if(group.boundMethod==='deferred-report-envelope'&&!group.fractionRange)group.fractionRange=[0,1];
  }
 }
 const curation=report.curation?.active===true?{active:true,excludedGroups:Array.isArray(report.curation.excludedGroups)?report.curation.excludedGroups.filter((v:unknown)=>typeof v==='string'):[],excludedScopes:Array.isArray(report.curation.excludedScopes)?report.curation.excludedScopes.filter((v:unknown)=>typeof v==='string'):[]}:null;
 if(curation&&!report.originalResult)throw Error('A curated report must include its original result.');
 return {result:report.result as SangerAnalysisResult,originalResult:(report.originalResult||null) as SangerAnalysisResult|null,curation,input:report.input,view:report.view,benchmark:report.benchmark,syntheticTruth:report.syntheticTruth};
}
