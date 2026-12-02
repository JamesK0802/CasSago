import type {SangerAnalysisResult,SangerMarginalGroup} from '../models/sanger-analysis';
import type {MarginalGroupDetail} from '../workers/core/sanger-marginal-details';

export function applyMarginalGroupDetail(result:SangerAnalysisResult,detail:MarginalGroupDetail):SangerAnalysisResult{
 const {group,substitution}=detail;
 const replace=(groups:SangerMarginalGroup[]|undefined)=>groups?.map(g=>g.id===group.id?group:g);
 return {...result,marginalGroups:replace(result.marginalGroups),
  annotations:result.annotations?.map(a=>a.name===group.reference?{...a,marginalGroups:replace(a.marginalGroups)}:a),
  substitutionSummaries:[...(result.substitutionSummaries||[]).filter(s=>s.reference!==substitution.reference||s.target!==substitution.target),substitution]};
}
