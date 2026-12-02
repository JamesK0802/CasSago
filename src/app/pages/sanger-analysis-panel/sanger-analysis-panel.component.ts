import {applyMarginalGroupDetail} from '../../utils/sanger-marginal-detail';
import {zeroLengthDisplay} from '../../utils/sanger-zero-length-display';
import {sangerGtDisplay} from '../../utils/sanger-gt-display';
import {effectiveSangerExclusions,sangerScopeKey,sangerScopeExcluded,SangerCurationScope} from '../../utils/sanger-curation-scopes';
import {SangerHomeologComponent} from '../../components/sanger-homeolog/sanger-homeolog.component';
import {ComparisonRow} from '../../components/sanger-homeolog/sanger-homeolog-presentation';
import {sangerTruthResult} from '../../utils/sanger-truth-result';
import {SangerWindowCheckComponent} from '../../components/sanger-window-check/sanger-window-check.component';
import {referenceWorkbook,readReferenceWorkbook} from '../../utils/sanger-reference-workbook';
import {sangerCurationView,sangerGroupKey} from '../../utils/sanger-curation';
import {parseSangerReport,omitDeferredMarginalRange} from '../../utils/sanger-report';
import {homoeologSimilarity,projectHomoeologPosition} from '../../workers/core/homoeolog';
import {compareReferences} from '../../workers/core/reference-comparison';
import type{assessSangerBenchmark}from'../../utils/sanger-benchmark-assessment';
import {exactDisplayView,exactFractionLabel} from '../../utils/sanger-exact-display';
import {selectExactRepresentative} from '../../utils/sanger-exact-selection';
import {projectTargetAnnotation} from '../../utils/sanger-target-profile';
import {sangerProgress,smoothSangerProgress} from '../../utils/sanger-progress';
import {tracePreviewSites,PreviewSite} from '../../utils/sanger-trace-preview';
import {BenchmarkTruth,parseBenchmarkTruth,validateBenchmarkTruth,benchmarkMetrics,benchmarkComparison,benchmarkCsv,benchmarkPattern} from '../../utils/sanger-benchmark';
import {SynthComparison} from '../../utils/sanger-synthetic-benchmark';
import {SangerResultChartsComponent} from '../../components/sanger-result-charts/sanger-result-charts.component';
import {SangerChromatogramComponent} from '../../components/sanger-chromatogram/sanger-chromatogram.component';
import {sangerAnnotationViews} from '../../utils/sanger-annotation';
import {ChangeDetectorRef,Component,Input,Output,EventEmitter,OnDestroy,ViewChild,ViewChildren,QueryList,ElementRef,HostListener} from '@angular/core';
import {CommonModule} from '@angular/common';
import {FormsModule} from '@angular/forms';
import {SangerAnnotationComponent} from '../../components/sanger-annotation/sanger-annotation.component';
import {SangerAnalysisResult,SangerTrace,TRACE_BASES} from '../../models/sanger-analysis';
import {AutomaticSangerInput} from '../../workers/core/sanger-automatic';
import {parseSangerTrace} from '../../utils/sanger-trace';
import {parseSangerFasta,resolveSangerReference} from '../../utils/sanger-design.utils';
import {parseAutomaticSangerTemplate} from '../../utils/sanger-automatic-template';
import {sangerAnalysisDemo,sangerPooledDemo} from '../../utils/sanger-analysis-demo';
import {plotTrace} from '../../workers/core/sanger-analysis';
type TraceRole='sample'|'control'|'oppositeSample'|'oppositeControl';
interface ReferenceRow {name:string;sequence:string;targets:string;mode:'cuts'|'guides';uiTargets?:{name:string;value:string}[]}
@Component({selector:'app-sanger-analysis-panel',standalone:true,imports:[CommonModule,FormsModule,SangerWindowCheckComponent,SangerHomeologComponent,SangerAnnotationComponent,SangerChromatogramComponent,SangerResultChartsComponent],templateUrl:'./sanger-analysis-panel.component.html',styleUrls:['../analysis-page/analysis-page.component.css','../../components/result-dashboard/result-dashboard.component.css','./sanger-analysis-panel.component.css']})
export class SangerAnalysisPanelComponent implements OnDestroy {
 @ViewChild('signalWorkspace') signalWorkspace?:ElementRef<HTMLElement>;
 @Input() sessionId=1;
 @Input() resultsOnly=false;
 @Input() set initialConfiguration(value:ReturnType<SangerAnalysisPanelComponent['captureConfiguration']>|undefined){if(value){const restored=structuredClone(value);for(const key of Object.keys(this.captureConfiguration()) as (keyof typeof restored)[]){if(Object.hasOwn(restored,key))Object.assign(this,{[key]:restored[key]});}this.centerPreview();}}
 captureConfiguration(){return structuredClone({references:this.references,primer:this.primer,maxDeletion:this.maxDeletion,maxInsertion:this.maxInsertion,window:this.window,indelThreshold:this.indelThreshold,customWindowEnabled:this.customWindowEnabled,customWindowLeft:this.customWindowLeft,customWindowRight:this.customWindowRight,sample:this.sample,control:this.control,oppositeEnabled:this.oppositeEnabled,oppositePrimer:this.oppositePrimer,oppositeSample:this.oppositeSample,oppositeControl:this.oppositeControl,rawFiles:this.rawFiles,syntheticTruth:this.syntheticTruth,benchmarkEnabled:this.benchmarkEnabled,benchmarkTruth:this.benchmarkTruth,truthName:this.truthName,demoLabel:this.demoLabel});}

 @Output() resultReady=new EventEmitter<void>();
 @Output() newAnalysisRequested=new EventEmitter<void>();
 @Input() designRows:ReferenceRow[]=[];
 references:ReferenceRow[]=[{name:'Gene 1',sequence:'',targets:'',mode:'guides'}];
 gtComparisonVisible=true;
 get showGroundTruth(){return !!(this.benchmarkEnabled&&this.benchmarkTruth&&this.gtComparisonVisible);}
 toggleGroundTruth(){this.gtComparisonVisible=!this.gtComparisonVisible;if(!this.gtComparisonVisible)this.showHomeolog=true;}
 syntheticTruth:unknown=null;benchmarkEnabled=false;benchmarkTruth:BenchmarkTruth|null=null;truthName='';
 private readonly noComparison:SynthComparison[]=[];
 private rawFiles:Partial<Record<TraceRole,ArrayBuffer>>={};
 benchmarkAssessment:ReturnType<typeof assessSangerBenchmark>|null=null;
 private assessmentResult:SangerAnalysisResult|null=null;private acceptedReferences:string[]=[];private readonly noReferences:string[]=[];
 get equivalentReferences(){return this.assessmentResult===this.result&&this.benchmarkEnabled?this.acceptedReferences:this.noReferences;}

 private benchmarkCache?:{result:SangerAnalysisResult;truth:BenchmarkTruth;threshold:number;rows:SynthComparison[]};
 advancedOpen=false;
 primer='';maxDeletion=10;maxInsertion=10;window=90;indelThreshold=2;
 get maxIndelSize(){return Math.max(this.maxDeletion,this.maxInsertion);}
 set maxIndelSize(value:number){this.maxDeletion=Number(value);this.maxInsertion=Number(value);}
 sample:SangerTrace|null=null;control:SangerTrace|null=null;
 oppositeEnabled=false;oppositePrimer='';oppositeSample:SangerTrace|null=null;oppositeControl:SangerTrace|null=null;
 progressPercent=0;progressLabel='';elapsedSeconds=0;private startedAt=0;private progressTicker:ReturnType<typeof setInterval>|null=null;
 get progressFiles(){return [this.sample?.name||this.result?.sampleName||'Sanger analysis'];}
 get elapsedLabel(){return Math.floor(this.elapsedSeconds/60)+':'+String(this.elapsedSeconds%60).padStart(2,'0');}
 private progressTarget=0;
 private updateProgress(stage:string){const p=sangerProgress(stage);this.progressTarget=Math.max(this.progressTarget,p.percent);this.progressLabel=p.label;}
 result:SangerAnalysisResult|null=null;selectedAmplicon=0;selectedTargetIndex=0;busy=false;loading=false;stage='';error='';notice='';demoLabel='';
 previewStart=0;previewCycles=80;stageHistory:string[]=[];
 private previewSites:{control:PreviewSite[];sample:PreviewSite[]}={control:[],sample:[]};
 private previewMapping?:{key:string;control:SangerTrace|null;sample:SangerTrace|null};
 private previewKnown?:{key:string;control:SangerTrace;sample:SangerTrace};
 private previewTimer:ReturnType<typeof setTimeout>|null=null;
 private previewCache?:{control:SangerTrace|null;sample:SangerTrace|null;start:number;cycles:number;sites:{control:PreviewSite[];sample:PreviewSite[]};plots:{role:string;plot:ReturnType<typeof plotTrace>|null}[]};
 private previewKey(){return JSON.stringify([this.primer,this.references.map(r=>[r.name,r.sequence,r.targets,r.mode])]);}
 centerPreview(force=false){
  const key=this.previewKey();if(!force&&this.previewMapping?.key===key&&this.previewMapping.control===this.control&&this.previewMapping.sample===this.sample)return;
  this.previewMapping={key,control:this.control,sample:this.sample};let refs:Parameters<typeof tracePreviewSites>[0]=[];
  try{refs=this.references.map(row=>{const r=resolveSangerReference(row.name,row.sequence,row.targets,row.mode);return {...r,targetNames:this.inputTargets(row).map(t=>t.name)};});}catch{}
  const known=this.previewKnown?.key===key&&this.previewKnown.control===this.control&&this.previewKnown.sample===this.sample;
  this.previewSites={control:this.control?tracePreviewSites(refs,this.primer,this.control,known?0:undefined):[],sample:this.sample?tracePreviewSites(refs,this.primer,this.sample,known?0:undefined):[]};
  const cuts=[...this.previewSites.control,...this.previewSites.sample].map(s=>s.cut);if(!cuts.length)return;
  const lo=Math.min(...cuts),hi=Math.max(...cuts),span=hi-lo+40;this.previewCycles=span<=80?80:span<=160?160:320;
  this.previewStart=Math.max(0,Math.floor(span>320?lo-30:(lo+hi-this.previewCycles)/2));this.previewCache=undefined;
 }
 get previewPlots(){const start=Math.max(0,Math.floor(Number(this.previewStart)||0)),cycles=Math.min(400,Math.max(60,Number(this.previewCycles)||160));if(this.previewCache?.control===this.control&&this.previewCache.sample===this.sample&&this.previewCache.start===start&&this.previewCache.cycles===cycles&&this.previewCache.sites===this.previewSites)return this.previewCache.plots;
  const plots=([{role:'WT control',trace:this.control,sites:this.previewSites.control},{role:'Edited sample',trace:this.sample,sites:this.previewSites.sample}]).map(({role,trace,sites})=>{if(!trace)return{role,plot:null};const at=Math.min(start,Math.max(0,trace.sequence.length-4)),plot=plotTrace(trace,at,cycles,0);plot.cuts=sites.map(s=>({name:s.name,x:16+(s.cut-at-.5)*13})).filter(s=>s.x>=0&&s.x<=plot.width);return{role,plot};});this.previewCache={control:this.control,sample:this.sample,start,cycles,sites:this.previewSites,plots};return this.previewCache.plots;
 }
 get progressPhase(){return /align|register|matching|separability/i.test(this.stage)?0:/fitting|nonnegative|jointly/i.test(this.stage)?2:/calibrat|control fit/i.test(this.stage)?1:/check|validat|evidence/i.test(this.stage)?3:0;}
 readonly phases=['Register reads','Calibrate signal','Fit groups','Check evidence'];
 readonly bases=TRACE_BASES;readonly colours:Record<string,string>={A:'#00996d',C:'#187bbb',G:'#344454',T:'#de6259'};
 marginalPages:Record<string,import('../../models/sanger-analysis').SangerMarginalPage>={};marginalBusy:string|null=null;marginalError='';private marginalWorker:Worker|null=null;private marginalRequest=0;
 private continueAlternatives=true;
 private marginalAction:'marginal-detail'|'marginal-report'|'marginal-alternatives'|null=null;
 private marginalCancelling=false;
 private queuedDetail:string|null=null;
 marginalDetailStage='';
 get canCertifyMarginals(){return !!this.marginalWorker&&!!this.result?.marginalReport;}
 pauseMarginal(){this.continueAlternatives=false;}
 requestMarginal(event:{groupId:string;cursor:number}){
  if(this.marginalBusy||this.marginalTruthBusy)return;
  if(!this.marginalWorker){this.marginalError='Analyze the original traces again to calculate sequence alternatives.';return;}
  this.continueAlternatives=true;
  this.sendMarginal('marginal-alternatives',event.groupId,{cursor:event.cursor});
 }
 requestMarginalDetail(groupId:string){
  if(!this.canCertifyMarginals||this.result?.marginalGroups?.find(g=>g.id===groupId)?.status!=='incomplete')return;
  if(this.marginalBusy||this.marginalTruthBusy){
   if(this.marginalAction==='marginal-detail'&&this.marginalBusy===groupId&&!this.marginalCancelling)return;
   this.queuedDetail=groupId;
   if(this.marginalAction==='marginal-detail')this.cancelActiveCertification();
   return;
  }
  this.sendMarginal('marginal-detail',groupId);
 }
 requestCertifiedBenchmark(){
  if(this.canCertifyMarginals&&this.benchmarkTruth&&!this.marginalBusy&&!this.marginalTruthBusy)this.sendMarginal('marginal-report','benchmark');
 }
 requestCertifiedExport(){
  if(this.canCertifyMarginals&&!this.marginalBusy&&!this.marginalTruthBusy)this.sendMarginal('marginal-report','report');
 }
 get canCancelCertification(){
  return !this.marginalCancelling&&(this.marginalAction==='marginal-detail'||this.marginalAction==='marginal-report');
 }
 cancelMarginalDetail(groupId?:string){
  if(!groupId||this.queuedDetail===groupId)this.queuedDetail=null;
  if(!groupId||this.marginalAction==='marginal-detail'&&this.marginalBusy===groupId)this.cancelActiveCertification();
 }
 private cancelActiveCertification(){
  if(!this.canCancelCertification)return;
  this.marginalCancelling=true;
  this.marginalDetailStage='Cancelling certification';
  this.postMarginal({action:'cancel-marginal',requestId:this.marginalRequest});
 }
 private sendMarginal(action:NonNullable<SangerAnalysisPanelComponent['marginalAction']>,groupId:string,extra:object={}){
  this.marginalAction=action;
  this.marginalBusy=groupId;
  this.marginalError='';
  this.marginalDetailStage=action==='marginal-report'?'Certifying full report':'Calculating certified detail';
  this.postMarginal({action,groupId,...extra,requestId:++this.marginalRequest});
 }
 private postMarginal(message:object){
  try{this.marginalWorker?.postMessage(message);}
  catch{this.endMarginalSession();}
 }
 private endMarginalSession(){
  this.clearMarginalSession();
  this.marginalError='The analysis session ended. Analyze the original traces to calculate more detail.';
  this.changeDetector.markForCheck();
 }
 private runQueuedDetail(){
  if(this.marginalBusy||this.marginalTruthBusy||!this.queuedDetail)return;
  const groupId=this.queuedDetail;
  this.queuedDetail=null;
  this.requestMarginalDetail(groupId);
 }
 marginalTruthRetrieval:import('../../models/sanger-analysis').SangerTruthRetrieval|null=null;marginalTruthBusy=false;marginalTruthError='';private retrievalRequest=0;private retrievalSource:SangerAnalysisResult|null=null;private retrievalTruth:BenchmarkTruth|null=null;
 private requestTruthRetrieval(){
  if(this.marginalBusy||!this.result?.marginalGroups||!this.benchmarkTruth)return;if(this.retrievalSource===this.result&&this.retrievalTruth===this.benchmarkTruth)return;this.retrievalSource=this.result;this.retrievalTruth=this.benchmarkTruth;this.marginalTruthRetrieval=null;this.marginalTruthError='';
  if(!this.marginalWorker){this.marginalTruthError='Analyze the original traces to verify GT group retrieval.';return;}this.marginalTruthBusy=true;this.postMarginal({action:'marginal-truth',annotations:sangerTruthResult(this.result,this.benchmarkTruth).annotations,requestId:++this.retrievalRequest});
 }
 private retainMarginalWorker(worker:Worker){
  this.marginalWorker=worker;this.worker=null;
  worker.onmessage=({data})=>{
   if(this.marginalWorker!==worker)return;
   if(data.type.startsWith('marginal-truth')){
    if(data.requestId!==this.retrievalRequest)return;
    if(data.type==='marginal-truth'){this.marginalTruthRetrieval=data.retrieval;this.marginalTruthBusy=false;}
    else if(data.type==='marginal-truth-error'){this.marginalTruthError=data.message;this.marginalTruthBusy=false;}
   }else{
    if(data.requestId!==this.marginalRequest||!this.marginalAction)return;
    if(data.type==='marginal-progress'){
     if(!this.marginalCancelling)this.marginalDetailStage=data.stage;
     this.changeDetector.markForCheck();
     return;
    }
    const action=this.marginalAction,requested=this.marginalBusy,cancelling=this.marginalCancelling;
    if(data.type!==action&&data.type!=='error'&&data.type!=='marginal-cancelled')return;
    this.marginalAction=null;
    this.marginalBusy=null;
    this.marginalCancelling=false;
    this.marginalDetailStage='';
    try{
     if(!cancelling&&data.type==='marginal-detail'&&this.result){
      if(data.detail.group.id!==requested)throw Error('The certified detail does not match the requested group.');
      const previous=this.result;
      this.result=applyMarginalGroupDetail(previous,data.detail);
      if(this.assessmentResult===previous)this.assessmentResult=this.result;
      if(this.retrievalSource===previous)this.retrievalSource=this.result;
      if(this.originalResult===previous)this.originalResult=this.result;
     }else if(!cancelling&&data.type==='marginal-report'){
      if(data.result.marginalReport||!data.result.marginalGroups)throw Error('The full report could not be certified.');
      if(requested==='benchmark')this.checkBenchmark(data.result);
      else this.exportJson(data.result);
     }else if(data.type==='marginal-alternatives'){
      const page=data.page;
      if(page.groupId!==requested)throw Error('The alternatives do not match the requested group.');
      this.marginalPages={...this.marginalPages,[page.groupId]:page};
      if(this.continueAlternatives&&!this.queuedDetail&&!page.complete&&!page.exhausted&&page.message?.startsWith('Search is incomplete'))this.requestMarginal({groupId:page.groupId,cursor:page.cursor});
     }else if(!cancelling&&data.type==='error')this.marginalError=data.message;
    }catch(error){this.marginalError=error instanceof Error?error.message:String(error);}
   }
   this.runQueuedDetail();
   if(!this.marginalBusy&&this.assessmentResult===this.result&&this.benchmarkEnabled)this.requestTruthRetrieval();
   this.changeDetector.markForCheck();
  };
  worker.onerror=worker.onmessageerror=()=>{
   if(this.marginalWorker===worker)this.endMarginalSession();
  };
 }
 private clearMarginalSession(){
  this.queuedDetail=null;this.marginalDetailStage='';this.marginalTruthRetrieval=null;
  this.marginalTruthBusy=false;this.marginalTruthError='';this.retrievalSource=null;this.retrievalTruth=null;
  this.retrievalRequest++;this.marginalWorker?.terminate();this.marginalWorker=null;this.marginalPages={};
  this.marginalBusy=null;this.marginalAction=null;this.marginalCancelling=false;this.marginalError='';this.marginalRequest++;
 }
 private worker:Worker|null=null;private reads:Record<TraceRole,number>={sample:0,control:0,oppositeSample:0,oppositeControl:0};private generation=0;
 private submitted:{references:AutomaticSangerInput['references'];primer:string;maxDeletion:number;maxInsertion:number;indelThreshold?:number;groupRecovery:boolean;sample:string;control:string;opposite?:{primer:string;sample:string;control:string}}|null=null;
 private plotResult:SangerAnalysisResult|null=null;private plotIndex=-1;private plotWindow=-1;private plots:SangerAnalysisResult['plots']=[];
 constructor(private changeDetector:ChangeDetectorRef){}
 get mixed(){return this.references.length>1;}
 get hasMultipleTargets(){return this.references.some(r=>r.targets.trim().split(/[\s,;]+/).filter(Boolean).length>1);}
 get needsPrimer(){return this.mixed||this.hasMultipleTargets||this.oppositeEnabled;}
 get synthetic(){return !!(this.sample?.synthetic||this.control?.synthetic||this.oppositeEnabled&&(this.oppositeSample?.synthetic||this.oppositeControl?.synthetic));}
 changed(){this.clearMarginalSession();this.curated=false;this.originalResult=null;this.curatedSnapshot=null;this.excludedGroups=[];this.excludedScopes=[];if(this.showWindowCheck)this.checkWindows();if(this.control||this.sample){if(this.previewTimer)clearTimeout(this.previewTimer);this.previewTimer=setTimeout(()=>{this.centerPreview();this.changeDetector.markForCheck();},180);}this.benchmarkCache=undefined;this.benchmarkAssessment=null;this.assessmentResult=null;this.acceptedReferences=[];this.result=null;this.submitted=null;this.plotResult=null;this.error='';this.notice='';}
 addReference(){if(this.references.length>=4||this.busy)return;this.references.push({name:'Reference '+(this.references.length+1),sequence:'',targets:'',mode:'guides'});this.changed();}
 removeReference(i:number){if(this.references.length<=1||this.busy)return;this.references.splice(i,1);this.changed();}
 async files(event:Event,role:TraceRole){const el=event.target as HTMLInputElement;await this.loadFiles(Array.from(el.files||[]),role);el.value='';}
 async drop(event:DragEvent,role:TraceRole){event.preventDefault();await this.loadFiles(Array.from(event.dataTransfer?.files||[]),role);}
 async loadFiles(files:File[],role:TraceRole){
  if(this.busy||this.loading)return;if(files.length!==1){if(files.length)this.error='Upload one chromatogram per slot.';return;}
  const file=files[0],id=++this.reads[role];this.loading=true;this.error='';
  try{if(!/\.(ab1|abi|scf)$/i.test(file.name)||file.size>12000000)throw Error('Use one AB1, ABI or SCF chromatogram smaller than 12 MB.');const raw=await file.arrayBuffer(),t=parseSangerTrace(raw,file.name);if(id!==this.reads[role])return;this.rawFiles[role]=raw;this[role]=t;this.changed();if(role==='control'&&!this.mixed&&!this.oppositeEnabled&&!this.references[0].sequence.trim())this.useControlReference();}
  catch(e){this.error=e instanceof Error?e.message:String(e);}finally{this.loading=false;this.changeDetector.markForCheck();}
 }
 remove(role:TraceRole){if(this.busy)return;this.reads[role]++;delete this.rawFiles[role];this[role]=null;this.changed();}
 useControlReference(){if(!this.control||this.mixed||this.busy)return;this.references=[{name:this.control.name.replace(/\.(ab1|abi|scf)$/i,''),sequence:this.control.sequence.replace(/[^ACGTN]/g,'N'),targets:'',mode:'guides'}];this.changed();this.notice='Reference copied from WT-control base calls. Enter the gRNA sequence in this sequence. A full reference can also be supplied.';}
 async uploadReference(event:Event){const el=event.target as HTMLInputElement,file=el.files?.[0];if(!file||this.busy||this.loading)return;this.loading=true;try{if(file.size>2200000)throw Error('Use a reference FASTA smaller than 2.2 MB.');const rows=parseSangerFasta(await file.text());if(!rows.length||rows.length>4)throw Error('Import 1–4 reference sequences.');this.references=rows.map(r=>({...r,targets:'',mode:'guides'}));this.changed();}catch(e){this.error=e instanceof Error?e.message:String(e);}finally{el.value='';this.loading=false;this.changeDetector.markForCheck();}}
 applyTemplate(value:unknown){if(this.busy||this.loading)throw Error('Finish the analysis before loading a template.');const v=parseAutomaticSangerTemplate(value);this.clearTruth();this.advancedOpen=false;this.references=v.references;const metadata=(value as any)?.amplicons;this.references.forEach((row,i)=>{if(metadata?.[i]?.targetNames)row.uiTargets=row.targets.split(/[,;\s]+/).filter(Boolean).map((value,t)=>({name:metadata[i].targetNames[t]||'Target '+(t+1),value}));});this.primer=v.primer;this.oppositePrimer=v.oppositePrimer;this.oppositeEnabled=false;this.oppositeSample=null;this.oppositeControl=null;this.maxDeletion=v.maxDeletion;this.maxInsertion=v.maxInsertion;this.window=v.window;this.rawFiles={};this.sample=null;this.control=null;this.generation++;this.changed();this.notice='Template loaded.';}
 applySynthetic(template:unknown,control:ArrayBuffer,edit:ArrayBuffer,truth:unknown){const parsedTruth=parseBenchmarkTruth(truth),parsedControl={...parseSangerTrace(control,'SYNTHETIC_control.ab1'),synthetic:true},parsedEdit={...parseSangerTrace(edit,'SYNTHETIC_edit.ab1'),synthetic:true};this.applyTemplate(template);this.rawFiles={control,sample:edit};this.control=parsedControl;this.sample=parsedEdit;this.changed();this.syntheticTruth=structuredClone(truth);this.benchmarkTruth=parsedTruth;this.benchmarkEnabled=true;this.truthName='Generated truth';this.advancedOpen=false;this.previewKnown={key:this.previewKey(),control:parsedControl,sample:parsedEdit};this.centerPreview(true);this.demoLabel='Generated synthetic traces · truth table attached';this.notice='Synthetic inputs and ground truth loaded.';}
 async uploadTemplate(event:Event){const el=event.target as HTMLInputElement,f=el.files?.[0];if(!f||this.busy||this.loading)return;try{if(f.size>500000)throw Error('Use a template smaller than 500 KB.');this.applyTemplate(JSON.parse(await f.text()));}catch(e){this.error=e instanceof Error?e.message:String(e);}finally{el.value='';this.changeDetector.markForCheck();}}
 useDesign(){if(!this.designRows.length)return;if(this.designRows.length>4||this.designRows.some(r=>r.targets.trim().split(/[\s,;]+/).filter(Boolean).length>2)){this.error='Use 1–4 submitted products with one or two corresponding targets each.';return;}this.references=this.designRows.map(r=>({...r}));this.changed();}
 loadDemo(mixed=false){if(this.busy||this.loading)return;this.clearTruth();this.clearOpposite();const d=mixed?sangerPooledDemo():sangerAnalysisDemo();if(mixed){const m=d as ReturnType<typeof sangerPooledDemo>;this.references=m.amplicons.map(a=>({name:a.name,sequence:a.sequence,targets:String(a.cut),mode:'cuts'}));this.primer=m.primer;}else{const s=d as ReturnType<typeof sangerAnalysisDemo>;this.references=[{name:'Synthetic reference',sequence:s.reference,targets:String(s.cut),mode:'cuts'}];this.primer='';}this.rawFiles={control:d.control,sample:d.sample};this.control={...parseSangerTrace(d.control,'Synthetic_control.ab1'),synthetic:true};this.sample={...parseSangerTrace(d.sample,'Synthetic_edited.ab1'),synthetic:true};this.maxDeletion=10;this.maxInsertion=10;this.previewStart=Math.max(0,Number(this.references[0].targets)-30);this.changed();this.demoLabel='Synthetic known mixture. Not experimental data.';this.centerPreview(true);}
 async loadWheatDemo(){if(this.busy||this.loading)return;this.clearTruth();const id=++this.generation;this.loading=true;try{const get=async(f:string)=>{const r=await fetch('examples/sanger-wheat/'+f);if(!r.ok)throw Error('Synthetic wheat demo could not be loaded.');return r;},config=await(await get('config.json')).json();const buffers=await Promise.all(['control.ab1','sample.ab1'].map(async f=>(await get(f)).arrayBuffer()));const [control,sample]=buffers.map((buffer,i)=>parseSangerTrace(buffer,'SYNTHETIC_Wheat_'+(i?'sample.ab1':'control.ab1')));if(id!==this.generation)return;this.rawFiles={control:buffers[0],sample:buffers[1]};this.references=config.amplicons.map((a:any)=>({name:a.name,sequence:a.sequence,targets:String(a.cut),mode:'cuts'}));this.primer=config.primer;this.clearOpposite();this.maxDeletion=config.settings.maxIndel;this.maxInsertion=config.settings.maxIndel;this.control={...control,synthetic:true};this.sample={...sample,synthetic:true};this.changed();this.demoLabel='Synthetic wheat: A 60%, B 45%, D 70% edited. Not experimental data.';this.centerPreview(true);}catch(e){this.error=e instanceof Error?e.message:String(e);}finally{this.loading=false;this.changeDetector.markForCheck();}}
 addOpposite(){if(this.busy||this.loading)return;this.oppositeEnabled=true;this.changed();}
 clearOpposite(){this.oppositeEnabled=false;this.oppositeSample=null;this.oppositeControl=null;this.reads.oppositeSample++;this.reads.oppositeControl++;this.changed();}
 run(){if(this.busy||this.loading)return;this.error='';try{
  if(!this.sample||!this.control)throw Error('Upload an edited sample and an unedited WT control.');
  if(this.needsPrimer&&!this.primer.trim())throw Error('Enter the shared sequencing primer for multiple references or targets.');
  if(!Number.isFinite(this.indelThreshold)||this.indelThreshold<0||this.indelThreshold>100)throw Error('Use an indel threshold from 0 to 100%.');
  if(!Number.isInteger(this.maxDeletion)||this.maxDeletion<1||this.maxDeletion>500||!Number.isInteger(this.maxInsertion)||this.maxInsertion<1||this.maxInsertion>30)throw Error('Use deletion limit 1–500 and insertion limit 1–30 bp.');
  const references=this.references.map(row=>{if(this.inputTargets(row).some(t=>!t.value.trim()))throw Error(row.name+': enter each target sequence or cut position.');if(row.targets.trim().split(/[\s,;]+/).filter(Boolean).length>2)throw Error('Enter one or two targets per reference.');const r=resolveSangerReference(row.name,row.sequence,row.targets,row.mode);return {name:r.name,sequence:r.sequence,cut:r.cuts[0],cuts:r.cuts};});
  if(new Set(references.map(r=>r.name)).size!==references.length)throw Error('Reference names must be unique.');
  if(this.benchmarkEnabled){if(!this.benchmarkTruth)throw Error('Upload a ground truth JSON or CSV file for benchmark mode.');validateBenchmarkTruth(this.benchmarkTruth,references);}
  if(typeof Worker==='undefined')throw Error('A browser with background-worker support is required.');
  if(this.oppositeEnabled&&(!this.oppositeSample||!this.oppositeControl||!this.oppositePrimer.trim()))throw Error('The opposite read pair needs its sequencing primer, edited trace and WT control.');
  const additionalReads=this.oppositeEnabled?[{primer:this.oppositePrimer,sample:this.oppositeSample!,control:this.oppositeControl!}]:undefined;
  const payload:AutomaticSangerInput={groupRecovery:true,references,primer:this.primer,sample:this.sample,control:this.control,maxDeletion:this.maxDeletion,maxInsertion:this.maxInsertion,indelThreshold:this.indelThreshold,additionalReads,synthetic:this.synthetic};
  this.clearMarginalSession();this.submitted={groupRecovery:true,references:references.map(r=>({...r})),primer:this.primer,maxDeletion:this.maxDeletion,maxInsertion:this.maxInsertion,indelThreshold:this.indelThreshold,sample:this.sample.name,control:this.control.name,...(this.oppositeEnabled?{opposite:{primer:this.oppositePrimer,sample:this.oppositeSample!.name,control:this.oppositeControl!.name}}:{})};this.result=null;this.busy=true;this.stageHistory=[];this.stage='Registering chromatograms';this.startedAt=Date.now();this.elapsedSeconds=0;this.progressPercent=0;this.progressTarget=0;this.updateProgress(this.stage);this.progressTicker=setInterval(()=>{this.elapsedSeconds=Math.floor((Date.now()-this.startedAt)/1000);this.progressPercent=smoothSangerProgress(this.progressPercent,this.progressTarget);this.changeDetector.markForCheck();},250);if(this.signalWorkspace)this.signalWorkspace.nativeElement.scrollIntoView({behavior:typeof matchMedia==='function'&&matchMedia('(prefers-reduced-motion: reduce)').matches?'auto':'smooth',block:'start'});const worker=new Worker(new URL('../../workers/sanger-analysis.worker',import.meta.url),{type:'module'});this.worker=worker;
  worker.onmessage=({data})=>{if(this.worker!==worker)return;if(data.type==='progress'){this.stage=data.stage;this.updateProgress(this.stage);if(this.stageHistory.at(-1)!==data.stage)this.stageHistory=[...this.stageHistory,data.stage].slice(-40);}else if(data.type==='result'){this.result=data.result;this.selectedAmplicon=0;this.selectedTargetIndex=0;this.plotResult=null;this.progressPercent=100;if(this.result?.marginalGroups)this.retainMarginalWorker(worker);this.stop();this.resultReady.emit();this.checkBenchmark();}else if(data.type==='error'||data.type==='blocked'){this.error=data.message||data.report?.reason||'Analysis failed.';this.stop();}this.changeDetector.markForCheck();};worker.onerror=worker.onmessageerror=()=>{if(this.worker===worker){this.error='Analysis worker failed. Review the input files.';this.stop();this.changeDetector.markForCheck();}};worker.postMessage({action:'automatic',...payload});
 }catch(e){this.error=e instanceof Error?e.message:String(e);this.stop();}}
 private checkBenchmark(certified?:SangerAnalysisResult){
  // This worker is created only AFTER inference has returned. Truth and original
  // file bytes are never included in the automatic-analysis request.
  if(this.busy||!this.benchmarkEnabled||!this.benchmarkTruth||!this.result||!this.submitted||!this.rawFiles.control||!this.rawFiles.sample)return;
  const result=this.result,truth=this.benchmarkTruth,worker=new Worker(new URL('../../workers/sanger-analysis.worker',import.meta.url),{type:'module'});this.worker=worker;this.busy=true;this.stage='Checking ground truth after inference';this.updateProgress(this.stage);
  worker.onmessage=({data})=>{if(this.worker!==worker)return;if(data.type==='benchmark'){
   if(this.result===result&&this.benchmarkTruth===truth){this.benchmarkAssessment=data.assessment;this.assessmentResult=result;this.acceptedReferences=[...new Set<string>([...data.assessment.certificates.map((c:any)=>c.reference),...(data.assessment.nativeCertificate?.references||[])])];}
   this.stop();this.requestTruthRetrieval();
  }else if(data.type==='error'){this.notice='Analysis completed; benchmark equivalence could not be certified.';this.stop();}this.changeDetector.markForCheck();};
  worker.onerror=worker.onmessageerror=()=>{if(this.worker===worker){this.notice='Analysis completed; benchmark comparison failed.';this.stop();this.changeDetector.markForCheck();}};
  worker.postMessage({action:'benchmark',result:certified||result,truth,references:this.submitted.references.map(r=>({...r,cuts:r.cuts||[r.cut]})),threshold:this.indelThreshold,controlBytes:this.rawFiles.control,sampleBytes:this.rawFiles.sample});
 }
 private stop(){if(this.progressTicker){clearInterval(this.progressTicker);this.progressTicker=null;}this.worker?.terminate();this.worker=null;this.busy=false;}
 cancel(){this.stop();this.stage='';}
 ngOnDestroy(){this.clearMarginalSession();this.cancelScopeSweep();if(this.previewTimer)clearTimeout(this.previewTimer);this.generation++;for(const role of Object.keys(this.reads)as TraceRole[])this.reads[role]++;this.stop();}
 inputTargets(row:ReferenceRow){if(!row.uiTargets)row.uiTargets=row.targets.split(/[\s,;]+/).filter(Boolean).map((value,i)=>({name:'Target '+(i+1),value}));if(!row.uiTargets.length)row.uiTargets=[{name:'Target 1',value:''}];return row.uiTargets;}
 syncInputTargets(row:ReferenceRow){row.targets=this.inputTargets(row).map(t=>t.value.trim()).join(', ');this.changed();}
 setInputMode(row:ReferenceRow,mode:'cuts'|'guides'){row.mode=mode;row.targets='';row.uiTargets=[{name:'Target 1',value:''}];this.changed();}
 addInputTarget(row:ReferenceRow){const targets=this.inputTargets(row);if(targets.length<2)targets.push({name:'Target '+(targets.length+1),value:''});this.syncInputTargets(row);}
 removeInputTarget(row:ReferenceRow,index:number){if(this.inputTargets(row).length>1)row.uiTargets!.splice(index,1);this.syncInputTargets(row);}
 newAnalysis(){if(this.busy||this.loading)return;this.advancedOpen=false;this.cancel();this.changed();this.selectedAmplicon=0;this.selectedTargetIndex=0;this.gtComparisonVisible=true;this.stageHistory=[];this.elapsedSeconds=0;this.progressPercent=0;}
 chooseExactRepresentative(event:{reference:string;option:number}){if(this.busy||!this.result||!this.curated)return;this.excludedGroups=this.excludedGroups.filter(key=>{try{return JSON.parse(key)[0]!==event.reference;}catch{return false;}});this.result=selectExactRepresentative(this.result,event.reference,event.option);this.plotResult=null;this.benchmarkCache=undefined;this.benchmarkAssessment=null;this.assessmentResult=null;this.checkBenchmark();this.changeDetector.markForCheck();}
 private leaveDetailScope(){
  this.queuedDetail=null;
  if(this.marginalAction==='marginal-detail')this.cancelActiveCertification();
 }
 selectResultReference(index:number){if(index!==this.selectedAmplicon||this.selectedTargetIndex!==0)this.leaveDetailScope();this.selectedAmplicon=index;this.selectedTargetIndex=0;this.plotResult=null;}
 selectResultTarget(index:number){if(index!==this.selectedTargetIndex)this.leaveDetailScope();this.selectedTargetIndex=index;this.plotResult=null;}
 get selectedReferenceSummary(){return this.resultSummary.filter(row=>row.index===this.selectedAmplicon);}
 get currentTargetLabel(){return this.selectedReferenceSummary.find(row=>row.targetIndex===this.selectedTargetIndex)?.target||'Target 1';}
 private referenceSource:SangerAnalysisResult|null|undefined;private referenceRows:{name:string;share:number}[]=[];
 get resultReferences(){if(this.referenceSource!==this.result){this.referenceSource=this.result;this.referenceRows=this.result?.pooled?.amplicons.map(a=>({name:a.name,share:a.share}))||[{name:this.result?.referenceName||'',share:1}];}return this.referenceRows;}
 get zeroNetUnresolved(){return !!this.result?.marginalGroups&&!this.zeroDisplay(this.selectedAmplicon,this.selectedTargetIndex)?.quantified;}
 private emptyProfile={share:1,wt:null,inFrame:null,outOfFrame:null};
 get currentProfile(){return this.selectedReferenceSummary.find(row=>row.targetIndex===this.selectedTargetIndex)||this.emptyProfile;}
 linkageFor(index:number,target:number){const name=this.result?.annotations?.[index]?.name;if(this.result?.exactAlternatives?.some(s=>s.reference===name&&s.targets.includes(target+1)))return [];return this.result?.diagnostics?.substitutionLinkage?.filter(a=>a.reference===name&&a.target===target+1)||[];}
 identifiedFraction(_index:number,_target:number,value:number|null){return value;}
 private zeroDisplaySource:SangerAnalysisResult|null=null;private zeroDisplays=new Map<string,ReturnType<typeof zeroLengthDisplay>>();private wtProfiles=new WeakMap<object,{wt:number;value:object}>();
 private zeroDisplay(index:number,target:number){if(this.zeroDisplaySource!==this.result){this.zeroDisplaySource=this.result;this.zeroDisplays.clear();}const key=index+':'+target;if(this.zeroDisplays.has(key))return this.zeroDisplays.get(key)!;const a=this.result?.annotations?.[index],g=a?.marginalGroups?.find(g=>g.target===target+1&&g.size===0),v=a&&g?zeroLengthDisplay(a,g):null;this.zeroDisplays.set(key,v);return v;}
 private zeroPoint(index:number,target:number,kind:'wt'|'substitution'){
  const split=this.zeroDisplay(index,target);if(!split?.quantified)return null;let value=kind==='wt'?split.wtPoint:split.subPoint;
  if(this.curated&&this.result){const v=sangerCurationView(this.result,index,target,this.effectiveExcludedGroups),row=v?.rows.find(r=>r.marginalRole===(kind==='wt'?'wt':'substitution'));if(split.split)value=row?.fraction??0;else value=v?.mass?value/v.mass:0;}return value;
 }
 wtRangeLabel(index=this.selectedAmplicon,target=this.selectedTargetIndex){const s=this.zeroDisplay(index,target);if(!s?.quantified||s.wtRange[1]-s.wtRange[0]<.0001)return null;const view=this.curated&&this.result?sangerCurationView(this.result,index,target,this.effectiveExcludedGroups):null;if(view&&s.split&&!view.rows.some(r=>r.marginalRole==='wt'))return null;const mass=view?.mass||1;return s.wtRange.map(v=>(Math.min(1,v/mass)*100).toFixed(2)).join('–')+'%';}
 fractionLabel(index:number,target:number,kind:'wt'|'substitution',value:number|null){const wt=kind==='wt'?this.zeroPoint(index,target,'wt'):null;if(wt!==null)return this.percentLabel(wt);const g=this.result?.annotations?.[index]?.marginalGroups?.find(g=>g.target===target+1&&g.size===0),globalSub=this.result?.substitutionSummaries?.find(s=>s.reference===this.result?.annotations?.[index]?.name&&s.target===target+1),range=kind==='wt'?g?.unmodifiedRange:globalSub?.fractionRange;if(range&&this.curated&&this.result&&!(kind==='substitution'&&globalSub)){const view=sangerCurationView(this.result,index,target,this.effectiveExcludedGroups),included=view?.rows.some(r=>r.id===g?.id);return !included?'0.00%':view?.mass?range.map(v=>(Math.min(1,v/view.mass)*100).toFixed(2)).join('–')+'%':'—';}return range?range.map(v=>(v*100).toFixed(2)).join('–')+'%':this.percentLabel(value);}
 substitutionQuantificationUnresolved(index=this.selectedAmplicon,target=this.selectedTargetIndex){const s=this.result?.substitutionSummaries?.find(s=>s.reference===this.result?.annotations?.[index]?.name&&s.target===target+1);return !!s&&s.fractionRange[1]-s.fractionRange[0]>.020001;}
 percentLabel(value:number|null|undefined){return value===null||value===undefined?'—':(100*value).toFixed(2)+'%';}
 private summarySource:SangerAnalysisResult|null=null;private summaryFlags='';private summaryRows:ReturnType<SangerAnalysisPanelComponent['buildResultSummary']>=[];
 get resultSummary(){const flags=(this.result?.annotations?.map(a=>Number(a.estimable)).join(',')||'')+':'+this.curated+':'+this.effectiveExcludedGroups.join('|');if(this.summarySource!==this.result||this.summaryFlags!==flags){this.summarySource=this.result;this.summaryFlags=flags;this.summaryRows=this.buildResultSummary();if(this.curated&&this.result)this.summaryRows=this.summaryRows.map(row=>{const view=sangerCurationView(this.result!,row.index,row.targetIndex,this.effectiveExcludedGroups);return view?{...row,share:this.displayReferenceShare(row.name,row.share),wt:view.wt,inFrame:view.inFrame,outOfFrame:view.outOfFrame}:row;});}return this.summaryRows;}
 private buildResultSummary(result=this.result){const r=result;if(!r)return[];const refs=r.pooled?.amplicons||[{name:r.referenceName,share:1,wt:r.mixture?.wt??null,inFrame:r.mixture?.inFrame??null,outOfFrame:r.mixture?.outOfFrame??null}];return refs.flatMap((a,index)=>{const annotation=r.annotations?.[index],cuts=annotation?.cuts||[annotation?.cut||r.cutPosition];return cuts.map((_,target)=>{const mg=annotation?.marginalGroups?.filter(g=>g.target===target+1);if(mg)return {name:a.name,share:a.share,index,targetIndex:target,target:'T'+(target+1),wt:null,inFrame:mg.filter(g=>g.size!==0&&g.size%3===0).reduce((n,g)=>n+g.fraction,0),outOfFrame:mg.filter(g=>g.size%3!==0).reduce((n,g)=>n+g.fraction,0)};const configured=this.references.find(ref=>ref.name===a.name),label=configured?this.inputTargets(configured)[target]?.name:undefined;if(cuts.length<2)return {...a,index,targetIndex:target,target:label||'T'+(target+1)};const components=annotation?.components||[];if(components.some(c=>c.fraction>0&&(!c.pathSizes||c.pathSizes.length!==cuts.length)))return {name:a.name,share:a.share,index,targetIndex:target,target:label||'T'+(target+1),wt:null,inFrame:null,outOfFrame:null};if(annotation?.sequenceGrouping){const events=(c:typeof components[number])=>(c.events||[]).filter(e=>e.target===target+1||e.target===0);const sum=(test:(c:typeof components[number])=>boolean)=>annotation.estimable?components.reduce((n,c)=>n+(test(c)?c.fraction:0),0):null;return {name:a.name,share:a.share,index,targetIndex:target,target:label||'T'+(target+1),wt:sum(c=>!c.unresolved&&!events(c).length),inFrame:sum(c=>{const es=events(c),size=c.pathSizes?.[target]||0;return !!es.length&&size%3===0&&es.some(e=>e.inserted!==e.end-e.start);}),outOfFrame:sum(c=>(c.pathSizes?.[target]||0)%3!==0)};}const fraction=(test:(size:number)=>boolean)=>components.reduce((sum,c)=>sum+(test(c.pathSizes?.[target]??c.size)?c.fraction:0),0);return {name:a.name,share:a.share,index,targetIndex:target,target:label||'T'+(target+1),wt:fraction(size=>size===0),inFrame:fraction(size=>size!==0&&size%3===0),outOfFrame:fraction(size=>size%3!==0)};});});}
 get needsRecalculation(){return !!this.result&&!!this.submitted&&(this.maxDeletion!==this.submitted.maxDeletion||this.maxInsertion!==this.submitted.maxInsertion);}
 get targetSpectra(){
  const r=this.result;if(!r?.joint||!r.pooled)return[];
  return r.joint.targets.map(t=>{const share=r.pooled!.amplicons.find(a=>a.name===t.reference)?.share||0,groups=r.joint!.groups.filter(g=>g.reference===t.reference),components=new Map<number,number>();
   for(const g of groups){const size=g.pathSizes?.[t.target-1]||0;components.set(size,(components.get(size)||0)+(share?g.fraction/share:0));}
   return{...t,ambiguous:r.joint!.attributionAmbiguous?.some(a=>a.reference===t.reference&&a.target===t.target)||false,components:[...components].sort((a,b)=>a[0]-b[0]).filter(([,fraction])=>fraction>0).map(([size,fraction])=>({size,fraction}))};
  });
 }
 get sequenceGroupFit(){return !!this.result?.marginalGroups||this.result?.diagnostics?.algorithmVersion?.startsWith('sanger-sequence-groups-v');}
 get substitutionFraction(){return this.substitutionFor(this.selectedAmplicon,this.selectedTargetIndex);}
 substitutionFor(index:number,target?:number){if(this.result?.marginalGroups)return null;if(this.curated&&this.result)return sangerCurationView(this.result,index,target??0,this.effectiveExcludedGroups)?.substitution??null;if(!this.sequenceGroupFit)return null;const a=this.result?.annotations?.[index];if(!a?.estimable)return null;return a.components.filter(c=>{const events=(c.events||[]).filter(e=>target===undefined||e.target===target+1||e.target===0);return events.length&&events.every(e=>e.inserted===e.end-e.start);}).reduce((sum,c)=>sum+c.fraction,0);}

 private spectrumSource:SangerAnalysisResult|null=null;private spectrumCache=new Map<string,ReturnType<SangerAnalysisPanelComponent['buildSpectrumComponents']>>();
 get spectrumComponents(){if(this.spectrumSource!==this.result){this.spectrumSource=this.result;this.spectrumCache.clear();}const key=this.selectedAmplicon+':'+this.selectedTargetIndex+':'+this.curated+':'+this.effectiveExcludedGroups.join('|');if(!this.spectrumCache.has(key))this.spectrumCache.set(key,this.buildSpectrumComponents());return this.spectrumCache.get(key)!;}
 private buildSpectrumComponents(){const mg=this.result?.annotations?.[this.selectedAmplicon]?.marginalGroups;if(mg){const own=mg.filter(g=>g.target===this.selectedTargetIndex+1),kept=own.filter(g=>!this.curated||!this.effectiveExcludedGroups.includes(sangerGroupKey(this.result!.annotations![this.selectedAmplicon].name,this.selectedTargetIndex,g.id))),mass=kept.reduce((n,g)=>n+g.fraction,0);return kept.map(g=>({size:g.size,fraction:this.curated&&mass?g.fraction/mass:g.fraction}));}if(this.curated&&this.result){const rows=sangerCurationView(this.result,this.selectedAmplicon,this.selectedTargetIndex,this.effectiveExcludedGroups)?.rows||[],bins=new Map<number,number>();for(const row of rows)bins.set(row.size,(bins.get(row.size)||0)+row.fraction);return [...bins].map(([size,fraction])=>({size,fraction}));}const a=this.result?.annotations?.[this.selectedAmplicon];if((a?.cuts?.length||0)>1){const bins=new Map<number,number>();if(a!.components.some(c=>!c.pathSizes||c.pathSizes.length!==a!.cuts!.length))return [];for(const c of a!.components){const size=c.pathSizes![this.selectedTargetIndex];bins.set(size,(bins.get(size)||0)+c.fraction);}return [...bins].sort((a,b)=>a[0]-b[0]).map(([size,fraction])=>({size,fraction}));}return this.result?.pooled?this.result.pooled.amplicons[this.selectedAmplicon]?.components||[]:this.result?.mixture?.components||[];}
 get visibleComponents(){return this.spectrumComponents.filter(c=>c.fraction>0);}
 groupSupportLabel(size:number){if(size===0)return this.result?.joint?'No net size change; compensated edits included':'No net indel';const component=this.result?.annotations?.[this.result.pooled?this.selectedAmplicon:0]?.components.find(c=>c.size===size);return component?.support?.status==='supported'?'Conditional length evidence':'Length evidence unresolved';}
 customWindowEnabled=false;customWindowLeft=45;customWindowRight=45;fullRefWindowError='';
 get windowBounds(){return this.customWindowEnabled?{left:Math.max(0,Math.floor(this.customWindowLeft)||0),right:Math.max(0,Math.floor(this.customWindowRight)||0)}:{left:Math.floor(this.window/2),right:Math.ceil(this.window/2)};}
 get viewWindow(){return this.customWindowEnabled?this.windowBounds.left+this.windowBounds.right:Number.isInteger(this.window)&&this.window>=1&&this.window<=100000?this.window:90;}
 windowChanged(){this.plotResult=null;if(this.showWindowCheck)this.checkWindows();}
 coverFullReference(){try{const refs=this.references.map(row=>resolveSangerReference(row.name,row.sequence,row.targets,row.mode));this.customWindowLeft=Math.max(...refs.flatMap(ref=>ref.cuts));this.customWindowRight=Math.max(...refs.flatMap(ref=>ref.cuts.map(cut=>ref.sequence.length-cut)));this.customWindowEnabled=true;this.fullRefWindowError='';this.windowChanged();}catch(e){this.fullRefWindowError=e instanceof Error?e.message:String(e);}}

 get displayedPlots(){
  const r=this.result;if(!r||!this.sample||!this.control)return r?.plots||[];
  if(this.plotResult===r&&this.plotIndex===this.selectedAmplicon&&this.plotWindow===this.viewWindow)return this.plots;
  this.plotResult=r;this.plotIndex=this.selectedAmplicon;this.plotWindow=this.viewWindow;
  const pairs=[{control:this.control,sample:this.sample},...(r.reads?.length&&this.oppositeSample&&this.oppositeControl?[{control:this.oppositeControl,sample:this.oppositeSample}]:[])];
  this.plots=pairs.flatMap((pair,read)=>[pair.control,pair.sample].map((trace,i)=>{
   const meta=r.reads?.[read],pooled=meta?{preflight:meta.preflight,sampleTrim:meta.sampleTrim,controlTrim:meta.controlTrim}:r.pooled,selected=pooled?.preflight.amplicons[this.selectedAmplicon],cut=selected?(selected.targets?.[this.selectedTargetIndex]?.cutOffset??selected.cutOffset)-(i?pooled!.sampleTrim:pooled!.controlTrim):r.plots[i]?.cutIndex;
   if(cut===undefined)return r.plots[i];
   const plot=plotTrace(trace,cut,this.windowBounds.left,this.windowBounds.right);
   if(selected)plot.cuts=pooled!.preflight.amplicons.flatMap(a=>(a.targets||[{cutOffset:a.cutOffset}]).map((t,j)=>({name:a.name+(a.targets&&a.targets.length>1?' T'+(j+1):''),x:plot.cutX+(t.cutOffset-(selected.targets?.[this.selectedTargetIndex]?.cutOffset??selected.cutOffset))*13}))).filter(c=>c.x>=0&&c.x<=plot.width);
   if(r.reads)plot.name=`Read ${read+1} · ${plot.name}`;return plot;
  })).filter((p):p is NonNullable<typeof p>=>!!p);return this.plots;
 }

 clearTruth(){this.gtComparisonVisible=true;this.benchmarkAssessment=null;this.assessmentResult=null;this.acceptedReferences=[];this.syntheticTruth=null;this.benchmarkTruth=null;this.truthName='';this.benchmarkEnabled=false;this.benchmarkCache=undefined;}
 toggleBenchmark(enabled:boolean){if(this.busy)return;this.benchmarkEnabled=enabled;this.benchmarkCache=undefined;this.error='';if(enabled)this.checkBenchmark();}
 async dropTruth(event:DragEvent){event.preventDefault();const file=event.dataTransfer?.files?.[0];if(file)await this.uploadTruth({target:{files:[file],value:''}} as unknown as Event);}
 showWindowCheck=false;windowCheckSize=90;showAutofill=false;
 @ViewChild(SangerWindowCheckComponent) windowPanel?:SangerWindowCheckComponent;
 toggleWindowCheck(){this.showWindowCheck=!this.showWindowCheck;this.windowCheckSize=this.window;}
 checkWindows(){this.windowPanel?.recalculateWindowCheck();}
 async downloadReferenceConfig(includeCurrent:boolean){try{const buffer=await referenceWorkbook(this.references.map(row=>({...row,uiTargets:this.inputTargets(row)})),includeCurrent);const {saveAs}=await import('file-saver');saveAs(new Blob([buffer]),includeCurrent?'CRISPR_Reference_Config.xlsx':'CRISPR_Reference_Template.xlsx');}catch(e){this.error=e instanceof Error?e.message:String(e);this.changeDetector.markForCheck();}}
 async uploadReferenceWorkbook(event:Event){const input=event.target as HTMLInputElement,file=input.files?.[0];if(!file||this.busy||this.loading)return;this.loading=true;try{if(file.size>20000000)throw Error('Use a reference workbook smaller than 20 MB.');const rows=await readReferenceWorkbook(await file.arrayBuffer());this.references=rows;this.changed();this.showAutofill=false;this.notice='Reference configuration loaded from Excel.';}catch(e){this.error=e instanceof Error?e.message:String(e);}finally{input.value='';this.loading=false;this.changeDetector.markForCheck();}}
 async uploadTruth(event:Event){const el=event.target as HTMLInputElement,file=el.files?.[0];if(!file||this.busy||this.loading)return;this.loading=true;try{if(file.size>20000000||!/\.(json|csv)$/i.test(file.name))throw Error('Use a ground truth JSON or CSV file smaller than 20 MB.');const data=parseBenchmarkTruth(await file.text());this.benchmarkTruth=data;this.syntheticTruth={truth:data.truth,recipe:data.recipe};this.truthName=file.name;this.benchmarkEnabled=true;this.benchmarkCache=undefined;this.error='';}catch(e){this.benchmarkTruth=null;this.syntheticTruth=null;this.truthName='';this.benchmarkCache=undefined;this.error=e instanceof Error?e.message:String(e);}finally{el.value='';this.loading=false;if(this.benchmarkTruth)this.checkBenchmark();this.changeDetector.markForCheck();}}
 get inferenceComparison(){if(!this.benchmarkEnabled||!this.benchmarkTruth||!this.result||!this.submitted)return this.noComparison;if(this.benchmarkCache?.result===this.result&&this.benchmarkCache.truth===this.benchmarkTruth&&this.benchmarkCache.threshold===this.indelThreshold)return this.benchmarkCache.rows;const refs=this.submitted.references.map(r=>({...r,cuts:r.cuts||[r.cut]})),rows=benchmarkComparison(this.benchmarkTruth,refs,this.result,this.indelThreshold);this.benchmarkCache={result:this.result,truth:this.benchmarkTruth,threshold:this.indelThreshold,rows};return rows;}
 truthFor(name:string,target?:number){return this.showGroundTruth&&this.benchmarkTruth?benchmarkMetrics(this.benchmarkTruth,name,this.result?.marginalGroups?(target??0):this.sequenceGroupFit&&(this.result?.annotations?.find(a=>a.name===name)?.cuts?.length||1)<2?undefined:target,!!this.result?.joint,!!this.sequenceGroupFit):null;}
 get truthProfile(){return this.truthFor(this.resultReferences[this.selectedAmplicon]?.name||'',this.selectedTargetIndex);}
 truthLabel(expected:number,estimated:number|null|undefined){const delta=estimated==null?'':` · Δ ${estimated>=expected?'+':''}${((estimated-expected)*100).toFixed(2)} pp`;return `GT ${(expected*100).toFixed(2)}%${delta}`;}

 excludedScopes:string[]=[];
 private effectiveCache?:{result:SangerAnalysisResult;groups:string[];scopes:string[];keys:string[]};
 get effectiveExcludedGroups(){if(!this.result||!this.curated)return this.noExcludedGroups;if(this.effectiveCache?.result!==this.result||this.effectiveCache.groups!==this.excludedGroups||this.effectiveCache.scopes!==this.excludedScopes)this.effectiveCache={result:this.result,groups:this.excludedGroups,scopes:this.excludedScopes,keys:effectiveSangerExclusions(this.result,this.excludedGroups,this.excludedScopes)};return this.effectiveCache.keys;}
 readonly scopeKey=sangerScopeKey;
 scopeOwnExcluded(kind:SangerCurationScope,reference='',target=0){return this.excludedScopes.includes(sangerScopeKey(kind,reference,target));}
 scopeExcluded(reference:string,target?:number){return this.curated&&sangerScopeExcluded(this.excludedScopes,reference,target);}
 get selectedScopeExcluded(){return this.scopeExcluded(this.resultReferences[this.selectedAmplicon]?.name||'',this.selectedTargetIndex);}
 @ViewChild('curationRoot') curationRoot?:ElementRef<HTMLElement>;
 private scopeSuppressUntil=0;private scopeFrame=0;
 scopeSweep:{kind:SangerCurationScope;keys:Set<string>;excluded:boolean;pointerId:number;x:number;y:number}|null=null;
 private scopeAnchor:{kind:SangerCurationScope;key:string}|null=null;
 private scopeOrder(kind:SangerCurationScope){return kind==='file'?[sangerScopeKey('file')]:kind==='gene'?this.resultReferences.map(a=>sangerScopeKey('gene',a.name)):this.selectedReferenceSummary.map(row=>sangerScopeKey('target',row.name,row.targetIndex));}
 scopeClick(event:MouseEvent,kind:SangerCurationScope,reference='',target=0){event.preventDefault();event.stopPropagation();if(!this.curated||this.busy||event.detail>0&&!event.shiftKey&&Date.now()<this.scopeSuppressUntil)return;const key=sangerScopeKey(kind,reference,target),order=this.scopeOrder(kind),a=this.scopeAnchor?.kind===kind?order.indexOf(this.scopeAnchor.key):-1,b=order.indexOf(key),keys=event.shiftKey&&a>=0?order.slice(Math.min(a,b),Math.max(a,b)+1):[key],next=new Set(this.excludedScopes),excluded=!next.has(key);for(const item of keys)excluded?next.add(item):next.delete(item);this.excludedScopes=[...next];this.scopeAnchor={kind,key};}
 private setScopeKeys(keys:string[],excluded:boolean){const next=new Set(this.excludedScopes);for(const key of keys)excluded?next.add(key):next.delete(key);this.excludedScopes=[...next];}
 beginScopeSweep(event:PointerEvent,kind:SangerCurationScope,reference='',target=0){if(!this.curated||this.busy||event.button!==0||event.shiftKey)return;event.preventDefault();event.stopPropagation();const key=sangerScopeKey(kind,reference,target);this.scopeAnchor={kind,key};this.scopeSweep={kind,keys:new Set([key]),excluded:!this.excludedScopes.includes(key),pointerId:event.pointerId,x:event.clientX,y:event.clientY};this.advanceScopeSweep();}
 private visitScopeSweep(){if(!this.scopeSweep)return;const el=document.elementFromPoint(this.scopeSweep.x,this.scopeSweep.y)?.closest<HTMLElement>('[data-curation-scope]');if(el&&this.curationRoot?.nativeElement.contains(el)){const key=el.dataset['curationScope'];if(key&&JSON.parse(key)[0]===this.scopeSweep.kind)this.scopeSweep.keys.add(key);}}
 private advanceScopeSweep(){const sweep=this.scopeSweep;if(!sweep)return;this.visitScopeSweep();if(sweep.y>window.innerHeight-35)window.scrollBy(0,9);else if(sweep.y<60)window.scrollBy(0,-9);const strip=document.elementFromPoint(sweep.x,sweep.y)?.closest<HTMLElement>('.gene-tabs,.scope-tabs');if(strip&&strip.scrollWidth>strip.clientWidth){const rect=strip.getBoundingClientRect();if(sweep.x>rect.right-28)strip.scrollLeft+=9;else if(sweep.x<rect.left+28)strip.scrollLeft-=9;}this.scopeFrame=requestAnimationFrame(()=>this.advanceScopeSweep());}
 @HostListener('document:pointermove',['$event']) moveScopeSweep(event:PointerEvent){const s=this.scopeSweep;if(!s||s.pointerId!==event.pointerId)return;const x=s.x,y=s.y,n=Math.min(200,Math.max(1,Math.ceil(Math.hypot(event.clientX-x,event.clientY-y)/12)));for(let i=1;i<=n;i++){s.x=x+(event.clientX-x)*i/n;s.y=y+(event.clientY-y)*i/n;this.visitScopeSweep();}}
 @HostListener('document:pointerup',['$event']) finishScopeSweep(event:PointerEvent){if(!this.scopeSweep||event.pointerId!==this.scopeSweep.pointerId)return;const s=this.scopeSweep;this.cancelScopeSweep();this.setScopeKeys([...s.keys],s.excluded);}
 @HostListener('document:pointercancel') @HostListener('window:blur') cancelScopeSweep(){if(this.scopeSweep)this.scopeSuppressUntil=Date.now()+500;if(this.scopeFrame)cancelAnimationFrame(this.scopeFrame);this.scopeFrame=0;this.scopeSweep=null;}
 displayReferenceShare(name:string,share:number){if(!this.curated)return share;const total=this.resultReferences.reduce((n,a)=>n+(this.scopeExcluded(a.name)?0:a.share),0);return this.scopeExcluded(name)||!total?0:share/total;}
 resultMenu:'view'|'export'|null=null;
 @HostListener('document:click') closeResultMenu(){this.resultMenu=null;}
 @HostListener('document:keydown.escape') closeMenus(){this.resultMenu=null;this.cancelScopeSweep();}
 get resultViewLabel(){return this.showGroundTruth?'GT comparison':this.showHomeolog?'Homeolog':'Results';}
 selectResultView(view:'single'|'homeolog'|'gt'){if(view==='gt'){this.gtComparisonVisible=true;}else{this.gtComparisonVisible=false;this.showHomeolog=view==='homeolog';}this.resultMenu=null;}
 curated=false;excludedGroups:string[]=[];originalResult:SangerAnalysisResult|null=null;private curatedSnapshot:SangerAnalysisResult|null=null;viewerDragging=false;exportingPdf=false;
 enterCuratedView(){if(this.busy||!this.result)return;this.originalResult=this.result;this.result=this.curatedSnapshot||this.result;this.curated=true;this.plotResult=null;}
 exitCuratedView(){if(this.busy||!this.originalResult)return;this.curatedSnapshot=this.result;this.result=this.originalResult;this.curated=false;this.plotResult=null;}
 setGroupsExcluded(event:{reference:string;target:number;ids:string[];excluded:boolean}){if(!this.curated||this.busy)return;const keys=new Set(event.ids.map(id=>sangerGroupKey(event.reference,event.target,id))),next=new Set(this.excludedGroups);for(const key of keys)event.excluded?next.add(key):next.delete(key);this.excludedGroups=[...next];}
 toggleGroup(event:{reference:string;target:number;id:string}){if(!this.curated||this.busy)return;const key=sangerGroupKey(event.reference,event.target,event.id);this.excludedGroups=this.excludedGroups.includes(key)?this.excludedGroups.filter(k=>k!==key):[...this.excludedGroups,key];}
 private curatedComparisonCache?:{source:SynthComparison[];excluded:string[];rows:SynthComparison[]};
 get comparison(){const rows=this.inferenceComparison;if(!this.curated||!this.result)return rows;if(this.curatedComparisonCache?.source===rows&&this.curatedComparisonCache.excluded===this.effectiveExcludedGroups)return this.curatedComparisonCache.rows;const curatedRows=rows.map(row=>{if(row.scope!=='group')return row;const index=this.result!.annotations?.findIndex(a=>a.name===row.reference)??-1,view=sangerCurationView(this.result!,index,row.target??0,this.effectiveExcludedGroups);if(!view)return row;const matching=view.rows.filter(r=>row.sequenceScope==='sequence'?!!row.sequenceKey&&r.sequenceKey===row.sequenceKey:benchmarkPattern(r)===row.pattern),estimated=matching.reduce((n,r)=>n+100*r.fraction,0);return {...row,estimated,delta:row.truth===null?null:estimated-row.truth,recovery:'Curated selection'};});this.curatedComparisonCache={source:rows,excluded:this.effectiveExcludedGroups,rows:curatedRows};return curatedRows;}
 async onResultSelected(event:Event){const input=event.target as HTMLInputElement;const file=input.files?.[0];if(file)await this.loadResultFile(file);input.value='';}
 async onResultDropped(event:DragEvent){event.preventDefault();this.viewerDragging=false;const file=event.dataTransfer?.files?.[0];if(file)await this.loadResultFile(file);}
 async loadResultFile(file:File){if(this.busy||this.loading)return;this.loading=true;this.error='';try{if(!/\.json$/i.test(file.name)||file.size>50000000)throw Error('Use a CasSago result JSON smaller than 50 MB.');const report=parseSangerReport(await file.text());this.clearMarginalSession();this.clearTruth();this.sample=null;this.control=null;this.rawFiles={};this.result=report.result;this.originalResult=report.originalResult;this.curated=!!report.curation;this.excludedGroups=report.curation?.excludedGroups||[];this.excludedScopes=report.curation?.excludedScopes||[];this.curatedSnapshot=null;this.selectedAmplicon=0;this.selectedTargetIndex=0;this.plotResult=null;this.references=report.result.annotations!.map(a=>({name:a.name,sequence:a.reference,targets:(a.cuts||[a.cut]).join(','),mode:'cuts'}));this.submitted={references:report.result.annotations!.map(a=>({name:a.name,sequence:a.reference,cut:a.cut,cuts:a.cuts||[a.cut]})),primer:typeof report.input?.primer==='string'?report.input.primer:'',maxDeletion:Number(report.input?.maxDeletion)||10,maxInsertion:Number(report.input?.maxInsertion)||10,indelThreshold:Number.isFinite(report.input?.indelThreshold)?Number(report.input?.indelThreshold):Number.isFinite(report.view?.indelThreshold)?report.view.indelThreshold:1,groupRecovery:true,sample:report.result.sampleName,control:report.result.controlName||''};this.window=Number.isInteger(report.view?.window)&&report.view.window>0?report.view.window:90;this.indelThreshold=Number.isFinite(report.view?.indelThreshold)?report.view.indelThreshold:1;this.customWindowEnabled=report.view?.customWindowEnabled===true;this.customWindowLeft=Number.isInteger(report.view?.customWindowLeft)&&report.view.customWindowLeft>=0?report.view.customWindowLeft:45;this.customWindowRight=Number.isInteger(report.view?.customWindowRight)&&report.view.customWindowRight>=0?report.view.customWindowRight:45;if(report.benchmark?.enabled&&report.syntheticTruth){this.benchmarkTruth=parseBenchmarkTruth(report.syntheticTruth);this.syntheticTruth=report.syntheticTruth;this.benchmarkEnabled=true;this.truthName=report.benchmark.truthFile||'Saved ground truth';}this.notice='Result report loaded.';}catch(e){this.error=e instanceof Error?e.message:String(e);}finally{this.loading=false;this.changeDetector.markForCheck();}}
 newView(){if(this.busy)return;this.newAnalysis();}
 async exportPdf(){if(!this.result||this.exportingPdf)return;this.exportingPdf=true;try{const {downloadSangerPdf}=await import('../../utils/sanger-pdf');await downloadSangerPdf(this.result,{curated:this.curated,excludedGroups:this.curated?this.effectiveExcludedGroups:[],bounds:this.windowBounds,threshold:this.indelThreshold,summary:this.resultSummary});}catch(e){this.error=e instanceof Error?e.message:String(e);}finally{this.exportingPdf=false;this.changeDetector.markForCheck();}}
 showHomeolog=true;
 private homeologCache?:{result:SangerAnalysisResult;excluded:string[];curated:boolean;rows:ComparisonRow[]};
 get homeologProfiles(){if(!this.result)return [];if(this.homeologCache?.result===this.result&&this.homeologCache.excluded===this.effectiveExcludedGroups&&this.homeologCache.curated===this.curated)return this.homeologCache.rows;const pct=(value:number|null)=>value===null?null:value*100;const rows=this.resultSummary.map(row=>{const view=sangerCurationView(this.result!,row.index,row.targetIndex,this.curated?this.effectiveExcludedGroups:[]);const groups=(this.curated?view?.rows:view?.view.rows)||[];return {name:row.name,share:row.share*100,targetId:row.target,reads:0,wt:pct(row.wt),substitution:pct(this.substitutionFor(row.index,row.targetIndex)),inFrame:pct(row.inFrame),outOfFrame:pct(row.outOfFrame),edited:row.wt===null?null:100*(1-row.wt),target:{top_groups:groups.map(group=>({classification:group.classification,net_indel:group.size,read_pct:100*group.fraction}))}};});this.homeologCache={result:this.result,excluded:this.effectiveExcludedGroups,curated:this.curated,rows};return rows;}
 inspectHomeolog(name:string){const index=this.resultReferences.findIndex(row=>row.name===name);if(index>=0)this.selectResultReference(index);}
 @ViewChildren(SangerAnnotationComponent) resultAnnotationPanels?:QueryList<SangerAnnotationComponent>;
 private resultScrollSource:HTMLElement|null=null;private resultScrollAt=0;
 syncResultPanes(event:Event,other:HTMLElement){if(!this.benchmarkEnabled)return;const source=event.target as HTMLElement,now=performance.now();if(this.resultScrollSource&&this.resultScrollSource!==source&&now-this.resultScrollAt<120)return;this.resultScrollSource=source;this.resultScrollAt=now;if(Math.abs(other.scrollTop-source.scrollTop)>1)other.scrollTop=source.scrollTop;}
 syncAnnotations(position:{left:number;top:number}){this.resultAnnotationPanels?.forEach(panel=>panel.setScroll(position));}
 readonly noExcludedGroups:string[]=[];
 private truthPresentation?:{result:SangerAnalysisResult;truth:BenchmarkTruth;analysis:SangerAnalysisResult;summary:ReturnType<SangerAnalysisPanelComponent['buildResultSummary']>;spectra:Map<number,{size:number;fraction:number}[]>};
 private get truthDashboard(){if(!this.result||!this.benchmarkTruth)return null;if(this.truthPresentation?.result!==this.result||this.truthPresentation.truth!==this.benchmarkTruth){const analysis=sangerTruthResult(this.result,this.benchmarkTruth),summary=this.buildResultSummary().map(row=>{const gt=this.truthFor(row.name,row.targetIndex);return {...row,share:gt?.share||0,wt:gt?.wt??null,inFrame:gt?.inFrame??null,outOfFrame:gt?.outOfFrame??null};});this.truthPresentation={result:this.result,truth:this.benchmarkTruth,analysis,summary,spectra:new Map()};}return this.truthPresentation;}
 private gtDisplayCache?:{result:SangerAnalysisResult;truth:BenchmarkTruth;threshold:number;target:number;presentation:ReturnType<typeof sangerGtDisplay>;summary:ReturnType<SangerAnalysisPanelComponent['buildResultSummary']>};
 private get gtDisplay(){if(!this.result||!this.benchmarkTruth||!this.showGroundTruth||this.curated)return null;if(this.gtDisplayCache?.result!==this.result||this.gtDisplayCache.truth!==this.benchmarkTruth||this.gtDisplayCache.threshold!==this.indelThreshold||this.gtDisplayCache.target!==this.selectedTargetIndex){const presentation=sangerGtDisplay(this.result,this.benchmarkTruth,this.indelThreshold,this.selectedTargetIndex);this.gtDisplayCache={result:this.result,truth:this.benchmarkTruth,threshold:this.indelThreshold,target:this.selectedTargetIndex,presentation,summary:this.buildResultSummary(presentation.analysis)};}return this.gtDisplayCache;}
 get gtDisplaySelectedReference(){return this.gtDisplaySelections.some(selection=>selection.reference===this.resultReferences[this.selectedAmplicon]?.name);}
 get gtDisplaySelections(){return this.gtDisplay?.presentation.selections||[];}
 paneAnalysis(truth:boolean){return truth?this.truthDashboard?.analysis||this.result!:this.gtDisplay?.presentation.analysis||this.result!;}
 paneSummary(truth:boolean){return truth?this.truthDashboard?.summary||[]:this.gtDisplay?.summary||this.resultSummary;}
 paneSelectedSummary(truth:boolean){return this.paneSummary(truth).filter(row=>row.index===this.selectedAmplicon);}
 paneProfile(truth:boolean){const p=this.paneSummary(truth).find(row=>row.index===this.selectedAmplicon&&row.targetIndex===this.selectedTargetIndex)||this.emptyProfile,wt=!truth?this.zeroPoint(this.selectedAmplicon,this.selectedTargetIndex,'wt'):null;if(wt===null)return p;const cached=this.wtProfiles.get(p);if(cached?.wt===wt)return cached.value as typeof p;const value={...p,wt};this.wtProfiles.set(p,{wt,value});return value;}
 paneSubstitution(truth:boolean,index=this.selectedAmplicon,target=this.selectedTargetIndex){if(!truth&&this.result?.marginalGroups)return null;if(truth)return this.truthFor(this.resultReferences[index]?.name||'',target)?.substitution??null;if(this.curated)return this.substitutionFor(index,target);const a=this.paneAnalysis(false).annotations?.[index];return a?.estimable?a.components.filter(c=>{const es=(c.events||[]).filter(e=>e.target===target+1||e.target===0);return es.length&&es.every(e=>e.inserted===e.end-e.start);}).reduce((sum,c)=>sum+c.fraction,0):null;}
 paneSpectrum(truth:boolean){if(!truth)return this.spectrumComponents;const dashboard=this.truthDashboard;if(!dashboard)return [];const key=this.selectedAmplicon*10+this.selectedTargetIndex,cached=dashboard.spectra.get(key);if(cached)return cached;const annotation=dashboard.analysis.annotations?.[this.selectedAmplicon],bins=new Map<number,number>();for(const c of annotation?.components||[]){const size=c.pathSizes?.[this.selectedTargetIndex]??c.size;bins.set(size,(bins.get(size)||0)+c.fraction);}const components=[...bins].map(([size,fraction])=>({size,fraction}));dashboard.spectra.set(key,components);return components;}

 exportBenchmark(){if(this.comparison.length)this.download('CasSago_comparison.csv',benchmarkCsv(this.comparison),'text/csv');}
 exportJson(result=this.result){if(result)this.download('CasSago_result.json',JSON.stringify({format:'casmango-sanger-result-v2',curation:{active:this.curated,excludedGroups:this.curated?this.excludedGroups:[],excludedScopes:this.curated?this.excludedScopes:[]},...(this.curated?{originalResult:this.originalResult}:{}),createdAt:new Date().toISOString(),execution:{elapsedSeconds:this.elapsedSeconds,stages:this.stageHistory},input:this.submitted,syntheticTruth:this.syntheticTruth,benchmark:{enabled:this.benchmarkEnabled,truthFile:this.truthName,comparison:this.comparison,assessment:result===this.result&&this.assessmentResult===this.result?this.benchmarkAssessment:null},view:{gtDisplaySelections:this.gtDisplaySelections,window:this.window,indelThreshold:this.indelThreshold,customWindowEnabled:this.customWindowEnabled,customWindowLeft:this.customWindowLeft,customWindowRight:this.customWindowRight},bestPositions:(result.annotations||[]).map(a=>exactDisplayView(a,0,this.windowBounds,result.exactAlternatives?.find(s=>s.reference===a.name))).flatMap(a=>a.rows.map(row=>({reference:a.name,pattern:row.patternLabel,sequenceKey:row.sequenceKey,sequenceState:row.sequenceState,size:row.size,fraction:row.fraction,fractionRange:row.fractionRange,position:row.positionLabel,events:row.representative?.events||[]}))),result:{...result,plots:this.displayedPlots}},omitDeferredMarginalRange,2),'application/json');}
 exportCsv(){
  const r=this.result;if(!r)return;
  if(this.curated){const rows:any[][]=[['Reference','Target','Group','Within-target fraction (%)','Indel (bp)','Sequence state','Events','Sequence key']];for(const [index,annotation] of (r.annotations||[]).entries())for(let target=0;target<(annotation.cuts?.length||1);target++){const view=sangerCurationView(r,index,target,this.effectiveExcludedGroups,this.windowBounds);view?.rows.forEach((row,i)=>rows.push([annotation.name,'T'+(target+1),i+1,100*row.fraction,row.size,row.sequenceState,JSON.stringify(row.representative?.events||[]),row.sequenceKey||'']));}this.download('CasSago_curated.csv',rows.map(row=>row.map(v=>'\"'+String(v).replace(/\"/g,'\"\"')+'\"').join(',')).join('\r\n'),'text/csv');return;}
  if(r.annotations?.some(a=>(a.cuts?.length||1)>1)){const records:any[][]=[['Reference','Target','Reference share (%)','Group','Within-target fraction (%)','Indel (bp)','Sequence state','Events (0-based half-open)','Sequence key']];for(const annotation of r.annotations)for(let target=0;target<(annotation.cuts?.length||1);target++){const view=exactDisplayView(annotation,target,this.windowBounds,r.exactAlternatives?.find(s=>s.reference===annotation.name));let group=0;for(const row of view.rows)records.push([annotation.name,'T'+(target+1),100*annotation.share,++group,row.fractionRange?exactFractionLabel(row):100*row.fraction,row.size,row.sequenceState,JSON.stringify(row.representative?.events||[]),row.sequenceKey||'']);}this.download('CasSago_target_profiles.csv',records.map(row=>row.map(v=>'"'+String(v).replace(/"/g,'""')+'"').join(',')).join('\r\n'),'text/csv');return;}
  const records:any[][]=[['Reference','Reference share (%)','Net indel (bp)','Within-reference fraction (%)','Length evidence','Held-out block prediction','Best-fit breakpoint','Fitted placements (0-based half-open; not confirmed edit sites)','Group','Target size pattern','Sequence state','Inserted sequence(s)','Sequence key']];
  const views=(r.annotations||[]).map(a=>exactDisplayView(a,0,this.windowBounds,r.exactAlternatives?.find(s=>s.reference===a.name))),refs=r.pooled?.amplicons||[{name:r.referenceName,share:1,components:r.mixture?.components||[]}];
  for(const ref of refs){const view=views.find(v=>v.name===ref.name);let group=0;
   for(const row of view?.rows||[]){const events=row.representative?.events||[];records.push([ref.name,100*ref.share,row.size,row.fractionRange?exactFractionLabel(row):100*row.fraction,row.size===0?'No net indel':row.support?.status==='supported'?'Conditional length evidence':'Length evidence unresolved',row.support?.prediction?JSON.stringify(row.support.prediction):'Not assessed: residual/control evidence insufficient',row.positionLabel,JSON.stringify(events.length?[{fraction:row.fraction,events}]:[]),++group,row.patternLabel||'',row.sequenceState,events.filter(e=>e.inserted).map(e=>e.insertedSequence).join('; '),row.sequenceKey||'']);}
   for(const c of ref.components){if(c.fraction>0&&view?.rows.some(row=>row.size===c.size))continue;records.push([ref.name,100*ref.share,c.size,100*c.fraction,c.fraction<=0?'No retained signal':'Length evidence unresolved','Not assessed: residual/control evidence insufficient','Position not estimated','[]',++group,'','unresolved','','']);}
  }
  this.download('CasSago_result.csv',records.map(row=>row.map(v=>'"'+String(v).replace(/"/g,'""')+'"').join(',')).join('\r\n'),'text/csv');
 }
 private download(name:string,text:string,type:string){const url=URL.createObjectURL(new Blob([text],{type})),a=document.createElement('a');a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);}
}
