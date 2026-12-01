import '@angular/compiler';
import {it,expect,vi} from 'vitest';
import {SangerAnalysisPanelComponent} from '../../src/app/pages/sanger-analysis-panel/sanger-analysis-panel.component';
import {App} from '../../src/app/app';
import {ReferenceLibraryComponent} from '../../src/app/components/reference-library/reference-library.component';
const cd={markForCheck:vi.fn()},panel=()=>new SangerAnalysisPanelComponent(cd as any);
it('adapts the CRISPR target rows to the existing Sanger input contract without dropping targets',()=>{const p=panel(),row=p.references[0];p.inputTargets(row)[0]={name:'First',value:'120'};row.mode='cuts';p.addInputTarget(row);p.inputTargets(row)[1]={name:'Second',value:'240'};p.syncInputTargets(row);expect(row.targets).toBe('120, 240');p.addInputTarget(row);expect(p.inputTargets(row)).toHaveLength(2);p.removeInputTarget(row,0);expect(row.targets).toBe('240');expect(p.inputTargets(row)[0].name).toBe('Second');});
it('does not fabricate read counts, substitution fractions or unresolved per-target percentages',()=>{const p=panel();p.result={referenceName:'Ref',cutPosition:100,mixture:{wt:.6,inFrame:.1,outOfFrame:.3,r2:.99},annotations:[{name:'Ref',reference:'A'.repeat(400),cut:100,cuts:[100,200],share:1,components:[{size:0,fraction:.6},{size:-1,fraction:.4}]}]}as any;expect(p.currentProfile.wt).toBeNull();expect(p.resultSummary.every(r=>r.wt===null)).toBe(true);expect(p.percentLabel(null)).toBe('—');});
it('opens an analysis tab with independent editable inputs and no carried result', () => {
 const p=panel();p.loadDemo(true);
 const oldReferences=p.references,oldControl=p.control,oldSample=p.sample;
 vi.stubGlobal('window',{location:{hash:'#/sanger-analysis'}});
 try {
  const app=new App();
  app.panels={some:()=>false,toArray:()=>[p]} as any;
  p.newAnalysisRequested.subscribe(()=>app.add());
  p.newAnalysisRequested.emit();
  expect(app.sessions).toEqual([1,2]);
  expect(app.selected).toBe(2);
  const fresh=panel();
  fresh.initialConfiguration=app.sessionDrafts.get(2);
  expect(fresh.control?.name).toBe(oldControl?.name);
  expect(fresh.sample?.name).toBe(oldSample?.name);
  expect(fresh.control).not.toBe(oldControl);
  expect(fresh.sample).not.toBe(oldSample);
  expect(fresh.result).toBeNull();
  expect(fresh.references).toEqual(oldReferences);
  expect(fresh.references).not.toBe(oldReferences);
  fresh.references[0].sequence='ACGT';
  expect(p.references[0].sequence).not.toBe('ACGT');
  expect(p.control).toBe(oldControl);
  expect(p.sample).toBe(oldSample);
 } finally {vi.unstubAllGlobals();}
});
it('starts simple library search without a blocking catalogue load and infers a gene name search',async()=>{const wheat={name:'triticum_aestivum',display_name:'Wheat',assembly:'LiveAssembly',division:'EnsemblPlants'},gene={id:'Gene1',display_name:'FAD2'},api={species:vi.fn().mockResolvedValue([wheat]),genome:vi.fn().mockResolvedValue(wheat),search:vi.fn().mockResolvedValue([gene])},p=new ReferenceLibraryComponent(api as any,cd as any);p.simpleSearch=true;p.toggle();expect(api.species).not.toHaveBeenCalled();p.query='FAD2';await p.simpleSearchGenes();expect(api.search).toHaveBeenCalledWith('triticum_aestivum','FAD2','symbol',expect.any(AbortSignal));expect(p.selected.has('Gene1')).toBe(true);});
it('selects the vertebrate collection from a scientific name and recognizes stable gene IDs',async()=>{const api={genome:vi.fn().mockResolvedValue({name:'homo_sapiens',display_name:'Human',assembly:'GRCh38',division:'EnsemblVertebrates'}),species:vi.fn(),search:vi.fn().mockResolvedValue([{id:'ENSG00000157764'}])},p=new ReferenceLibraryComponent(api as any,cd as any);p.simpleSearch=true;p.speciesInput='Homo sapiens';p.query='ENSG00000157764';await p.simpleSearchGenes();expect(api.species).not.toHaveBeenCalled();expect(api.genome).toHaveBeenCalledWith('homo_sapiens',expect.any(AbortSignal));expect(api.search).toHaveBeenCalledWith('homo_sapiens','ENSG00000157764','id',expect.any(AbortSignal));});
it('switches library sources without keeping results from the previous database',async()=>{const ncbi={genome:vi.fn().mockResolvedValue({name:'3702',display_name:'Arabidopsis thaliana',assembly:'RefSeq'}),search:vi.fn().mockResolvedValue([{id:'820387',display_name:'FAD2'}])},api={genome:vi.fn()},p=new ReferenceLibraryComponent(api as any,cd as any,ncbi as any);p.simpleSearch=true;p.genes=[{id:'old'}]as any;p.selected.add('old');p.provider='ncbi';p.providerChanged();expect(p.genes).toEqual([]);expect(p.selected.size).toBe(0);p.speciesInput='Arabidopsis';p.query='820387';await p.simpleSearchGenes();expect(ncbi.search).toHaveBeenCalledWith('3702','820387','id',expect.any(AbortSignal));expect(api.genome).not.toHaveBeenCalled();expect(p.genes[0].id).toBe('820387');});
