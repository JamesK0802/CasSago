export interface SangerSubstitutionSummary {reference:string;target:number;scope:'all-length-groups';method:'joint-observable-departure-envelope';fractionRange:[number,number];zeroFeasible:boolean}
import type {ExactFraction} from '../workers/core/exact-mixture-fiber';
export const TRACE_BASES = ['A','C','G','T'] as const;
export type TraceBase = typeof TRACE_BASES[number];
export interface SangerTrace {
  synthetic?:boolean; name:string; sampleName:string; sequence:string;
  peaks:Uint32Array; quality:Uint8Array|null;
  channels:Record<TraceBase,Float32Array>;
}
export interface SangerAnalysisSettings {
  analysisPolicy?:'automatic';
  /** Display/report cutoff only; never remove inference candidates or signal. */
  indelThreshold?:number;
  editStartRadius?:number;largeDeletions?:boolean;maxDeletion?:number;maxInsertion?:number;jointEngine?:'staged'|'signal-local'|'signal-path'|'signal-hybrid';
  scope:'single'|'pooled'; readStart:number; readEnd:number;
  method:'mixture'|'consensus'; maxIndel:number; window:number; controlPhred:number;
  direction:'auto'|'forward'|'reverse';joinNearby?:number;signalModel?:'classic'|'calibrated';checkWiderRange?:boolean;
}
export const SANGER_ANALYSIS_DEFAULTS:SangerAnalysisSettings={scope:'single',editStartRadius:5,readStart:35,readEnd:700,method:'mixture',maxIndel:10,window:200,controlPhred:15,direction:'auto',joinNearby:3,signalModel:'calibrated',checkWiderRange:true};
export interface TraceAlignmentColumn {ref:number|null; query:number|null; a:string;b:string}
export interface TraceAlignment {score:number;identity:number;columns:TraceAlignmentColumn[];direction:'forward'|'reverse';cut:number;referenceStart:number;referenceEnd:number}
export interface SangerVariant {position:number;reference:string;sample:string;netSize:number;type:'Substitution'|'In-frame indel'|'Out-of-frame indel'|'Complex replacement'|'Ambiguous call';endPosition?:number;grouped?:boolean;parts?:SangerVariant[];matchedBridgeBases?:number}
export interface TracePlot {cutIndex?:number;name:string;start:number;end:number;paths:Record<TraceBase,string>;width:number;cutX:number;cuts?:{name:string;x:number}[];letters:{x:number;base:string;offset:number}[]}
export interface SangerExactOption {id:string;components:SangerAnnotation['components'];exactFractions:ExactFraction[]}
export interface SangerExactAlternatives {reference:string;certificate:'exact-rational-emission';selected:number;options:SangerExactOption[];targets:number[];ambiguousSequences:Record<string,string[]>;ambiguousPlacements?:Record<string,string[]>;exhaustive:false}
/** Coordinate-wise model-feasible envelopes, not independently selectable
 * haplotypes or statistical confidence intervals. Fractions are reference-local. */
export interface SangerMarginalBase {position:number;estimate:number[];lower:number[];upper:number[]}
export interface SangerMarginalDisplayComponent {id:string;fraction:number;fractionRange:[number,number];bases:SangerMarginalBase[];events:SangerJointEvent[];mixture:boolean;selection:{origins?:{edge:number;marker?:{position:number;base:number}}[];marker?:{position:number;bases:number[]}}}
export interface SangerMarginalGroup {displayComponents?:SangerMarginalDisplayComponent[];baselineReadOffset?:number;representative?:{events:SangerJointEvent[];witnessFraction:number;source:'fitted-marginal-proposal'|'joint-sequence-refit'|'joint-family-proposal'};id:string;reference:string;target:number;size:number;fraction:number;fractionRange:[number,number];bases:SangerMarginalBase[];unmodifiedRange?:[number,number];substitutionRange?:[number,number];scope:'read-cycle-by-length';boundMethod?:'linear-feasible-envelope'|'certified-outer-envelope'|'conservative-noise-envelope'|'deferred-report-envelope';status:'bounded'|'incomplete'}
export interface SangerMarginalCandidate {fractionRangeKind?:'conservative-outer-envelope';id:string;events:SangerJointEvent[];sequenceKey:string;fractionRange:[number,number];witnessFraction:number;certificate:'measured-marginal-feasibility';companionChanges:{groupId:string;fraction:number;basesChanged?:number}[]}
export interface SangerMarginalPage {groupId:string;cursor:number;nextCursor:number|null;previousCursor:number|null;pageSize:10;resolution:number;candidates:SangerMarginalCandidate[];complete:boolean;exhausted:boolean;seconds:number;message?:string}
export interface SangerTruthRetrieval {method:'joint-family-profile-retrieval';seconds:number;checks:{reference:string;target:number;familyId:string;status:'retrieved'|'not-retrieved'|'incomplete';profiles:{sequenceKey:string;expectedFraction:number;estimatedFraction?:number}[];seconds:number;reason?:string}[];}
interface SangerConicDiagnostics {
  backendFallbacks?:number;
  queries:number;
  seconds:number;
  iterations:number;
  maximumViolation:number;
  maximumGap:number;
}
export interface SangerAnalysisResult {
  marginalReport?:'fitted-points';
  substitutionSummaries?:SangerSubstitutionSummary[];
  marginalGroups?:SangerMarginalGroup[];
  stageTimings?:{stage:string;seconds:number}[];
  exactAlternatives?:SangerExactAlternatives[];
  method:'mixture'|'consensus'|'pooled';referenceName:string;sampleName:string;controlName?:string;direction:'forward'|'reverse';
  cutPosition:number;alignmentIdentity:number;alignment:TraceAlignmentColumn[];variants:SangerVariant[];
  plots:TracePlot[];warnings:string[];synthetic:boolean;
  reads?:{primer:string;sampleName:string;controlName:string;preflight:PooledPreflight;sampleTrim:number;controlTrim:number;r2:number;rmse:number;bases:number;fitStart:number;fitEnd:number}[];
  joint?:{attributionAmbiguous?:{reference:string;target:number;possibleReallocatedFraction:number}[];groups:{id:string;reference:string|null;fraction:number;netSize:number|null;pathSizes?:number[];events:SangerJointEvent[];alternatives:{reference:string;events:SangerJointEvent[]}[]}[];targets:{reference:string;target:number;cut:number;edited:number|null}[];reconstructionR2?:number;heldOutR2:number|null;selectedModels:number;candidateModels:number;iterations:number;maxDeletion?:number;ambiguousFraction:number;alignmentSearches?:number};
  annotations?:SangerAnnotation[];
  diagnostics?:{representativeSelection?:{method:"minimum-variant-mass"|"noise-regularized-sequence-flow";before:number;minimum:number;lower:number;seconds:number;certificate:string;solver?:{conic?:SangerConicDiagnostics}};phaseProjection?:{applied:boolean;valid:boolean;optimal:boolean;method:'zero-distance'|'joint-projection';seconds:number;beforeDistance:number;afterDistance:number;reason?:string};optimization?:{target:number;variables:number;rows:number;coefficients:number;bounds?:{geometrySolves?:number;geometryCacheHits?:number;localQueries:number;localSeconds:number;fallbackQueries:number;fallbackSeconds:number};solver:{attainedBoxHits?:number;selected?:'flat'|'factorized'|'conic';conic?:SangerConicDiagnostics;factorization?:{queries:number;iterations:number;cuts:number;blocks:number};factorizationFallbackReason?:string;pricing:{rounds:number;activated:number;fullRestores:number}}}[];referenceSignal?:{drift?:{center:number;span:number;parameters:number[];trainingOnly:boolean};frame:'control-normalized';robustDelta?:number;controlShares:number[];fittedShares:number[];responseScale:number[]};representativeRefit?:{method?:'continuous-mixture';target:number;applied:boolean;status:number;optimal:boolean;valid:boolean;seconds:number;gap?:number;beforeRmse:number;afterRmse:number;reason?:string}[];initialization?:{status:'complete'|'partial'|'unavailable';candidates:number;reason?:string};pipeline?:{version:string;observation:'quantized-raw'|'measured-control';thresholdStage:'postprocess'};ambiguityNotEvaluated?:{reference:string;reason:string}[];measuredValidation?:{profileSearchComplete?:boolean;signalPassesChecks?:boolean;dictionaryStop?:'noise-consistent'|'optimality';scope:'model-supported-spectrum';controlStart:number;controlEnd:number;fitStart:number;fitEnd:number;qualityAvailable:boolean;noiseRmse:number;noiseObservable?:'integrated-photon-area';contrastNoiseRmse?:number;predictionLimit:number;crossValidatedRmse:number;crossValidatedR2:number;nullR2:number;meanPredictionGain:number;predictionGainSE:number;unresolvedFraction:number;editingSensitivity:[number,number]};nativeRawTracesVerified?:boolean;inferenceRoute?:{fallbackFrom:string;reason:string};substitutionLinkage?:{reference:string;target:number;blocks:number;fraction:number;wtRange:[number,number];modelSequence:string}[];readAgreementPp?:number;controlTransfer?:{used:boolean;gains:number[];shares:number[];rawMse:number;colourMse:number;colourR2:number;initialRawMse:number;initialColourMse:number;trainingBases:number;validationBases:number};controlResponse?:{used:boolean;capacity:number;table:number[][];endTable?:number[][];knots?:number[][][];start:number;end:number;shares:number[];rawValidationMse:number;validationMse:number;baseValidationMse:number;trainingBases:number;validationBases:number;refitBases:number};transitionResponse?:{used:boolean;table:number[][];trainingCounts:number[];validationCounts:number[];rawValidationMse:number;validationMse:number};junctionFit?:{positions:number[];iterations:number;models:{reference:number;size:number;start:number;inserted:string;fraction:number;probabilities?:number[][];origins?:{start:number;weight:number;probabilities?:number[][]}[]}[];duplicateLengths:number};referenceStability?:{jointTVpp:number;maximumConditionalTVpp:number;maximumShareDifferencePp:number};modeledRange?:{maxDeletion:number;maxInsertion:number};latentInsertion?:{unknownCycles:number;knownTrainingRows:number;knownFitRows:number;knownFlankR2:number;probabilities:{position:number;distribution:number[]}[]};algorithmVersion?:string;signalModel:string;controlCalibration?:SangerCalibration;sampleCalibration?:SangerCalibration;splitStabilityPp?:number;discordantPositions?:number;maxPositionRmse?:number;rangeSuggestion?:{maxIndel:number;validationR2Gain:number;outsideFraction:number};requestedMaxIndel:number;supportScreen?:{predictionRemoved?:{reference:number;size:number;foldGains:number[]}[];removed:{reference:number;size:number}[];threshold:number;evidence?:{group:number[];threshold:number;mass:number;standardError:number;score:number;reference:number;size:number}[];unpruned?:{reference:number;size:number;jointFraction:number}[]};contextEmission?:{source?:'control-strength'|'normalized-control';theta:number[];used:boolean;trainingPositions:number;validationPositions:number;rawValidationMse:number;validationMse:number};background?:{method:string;control:{levels:number[];trainingSamples:number[]};sample:{levels:number[];trainingSamples:number[]}}};
  pooled?:{preflight:PooledPreflight;controlR2:number;sampleTrim:number;controlTrim:number;amplicons:{name:string;share:number;wt:number|null;indel:number|null;inFrame:number|null;outOfFrame:number|null;components:{size:number;fraction:number}[]}[]};
  mixture?:{unresolved?:number;components:{size:number;fraction:number}[];wt:number;inFrame:number;outOfFrame:number;indel:number;r2:number;rmse:number;upstreamError:number;bases:number;fitStart:number;fitEnd:number;converged:boolean;passesChecks:boolean};
}

export interface PooledAmplicon {forwardPrimer?:string;reversePrimer?:string;name:string;sequence:string;cut:number;cuts?:number[]}
export interface PooledPreflight {passed:boolean;reason:string;positions:number[];modelCount:number;rank:number;condition:number|null;minimumDifferences:number;minimumCutOffset:number;
  amplicons:{name:string;direction:'forward'|'reverse';primerStart:number;primerEnd:number;cutOffset:number;windowStart:number;windowEnd:number;targets?:{cutOffset:number;windowStart:number;windowEnd:number}[];maximumWindow?:number;maximumIndependentWindow?:number;mergedWindows?:boolean}[];joint?:{mode:string;candidateCount:number;ambiguousClasses:number;coverageExcluded:number;maxDeletion:number};}

export interface SangerCalibration {gains:number[];lag:number;used:boolean;trainingBases:number;validationBases:number;rawValidationR2:number;validationR2:number}
export interface SangerJointEvent {target:number;start:number;end:number;inserted:number;insertedSequence?:string;insertedBaseProbabilities?:number[][]}
export interface SangerGroupSupport {prediction?:{foldGains:number[];passed:boolean;lengthFoldGains?:number[];lengthPassed?:boolean};status:'supported'|'unresolved';score:number|null;requiredScore:number|null;scope:'reference-length'|'pooled-length'}
export interface SangerAnnotation {marginalGroups?:SangerMarginalGroup[];sequenceGrouping?:boolean;name:string;reference:string;cut:number;cuts?:number[];direction:'forward'|'reverse';share:number;components:{size:number;pathSizes?:number[];fraction:number;events?:SangerJointEvent[];unresolved?:boolean;support?:SangerGroupSupport}[];estimable:boolean}
