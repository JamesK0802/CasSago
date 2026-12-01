import type {SangerTrace, TraceAlignmentColumn} from '../../models/sanger-analysis';
import {reverseComplement} from '../../utils/biology.utils';
import {alignTraceSequence} from './sanger-analysis';

export type SangerBaseCalls = Pick<SangerTrace, 'sequence' | 'quality'>;
export interface TraceSimilarityWindow {start: number; end: number}
export interface TraceSimilarityMetrics {
  identity: number | null;
  matches: number;
  compared: number;
  coveredReferenceBases: number;
  referenceBases: number;
}

// Window Check's per-call threshold is independent of the rolling WT inference setting.
export const WINDOW_CHECK_PHRED = 20;

export function extractPhredSangerRead(trace: SangerBaseCalls, phred = WINDOW_CHECK_PHRED) {
  const {sequence, quality} = trace;
  if (!quality || quality.length !== sequence.length || !quality.some(score => score > 0)) {
    return {status: 'missing-scores', start: 0, end: 0, sequence: '', retained: 0, masked: 0} as const;
  }
  const filtered = Array.from(sequence.toUpperCase(), (base, cycle) =>
    quality[cycle] >= phred && /[ACGT]/.test(base) ? base : 'N');
  const start = filtered.findIndex(base => base !== 'N');
  if (start < 0) return {status: 'no-high-quality-calls', start: 0, end: 0, sequence: '', retained: 0, masked: 0} as const;
  let end = filtered.length;
  while (filtered[end - 1] === 'N') end--;
  const extracted = filtered.slice(start, end);
  const masked = extracted.filter(base => base === 'N').length;
  return {status: 'applied', start, end, sequence: extracted.join(''), retained: extracted.length - masked, masked} as const;
}

/** WT coverage qualification stays in the inference pipeline. This is base-call similarity. */
export function traceWindowSimilarities(
  reference: string,
  trace: SangerBaseCalls,
  windows: TraceSimilarityWindow[],
  threshold?: number,
  reverse = false,
) {
  const extraction = extractPhredSangerRead(trace, threshold);
  const query = reverse ? reverseComplement(extraction.sequence) : extraction.sequence;
  const columns = query ? alignTraceSequence(reference, query, true).columns : [];
  return {extraction, metrics: windows.map(window => scoreTraceWindow(columns, window))};
}

export function scoreTraceWindow(columns: TraceAlignmentColumn[], {start, end}: TraceSimilarityWindow): TraceSimilarityMetrics {
  let referencePosition = -1;
  let matches = 0;
  let compared = 0;
  let coveredReferenceBases = 0;
  for (const column of columns) {
    // An insertion at a boundary belongs to the following reference position.
    const position = column.ref ?? referencePosition + 1;
    if (column.ref !== null) referencePosition = column.ref;
    if (position < start || position >= end || (column.a !== '-' && !/[ACGT]/.test(column.a))
      || (column.b !== '-' && !/[ACGT]/.test(column.b))) continue;
    compared++;
    if (column.ref !== null && column.query !== null) coveredReferenceBases++;
    if (column.a === column.b) matches++;
  }
  return {
    identity: compared && coveredReferenceBases ? 100 * matches / compared : null,
    matches, compared, coveredReferenceBases, referenceBases: end - start,
  };
}

export interface TraceWindowRequest {
  primer: string;
  traces: {label: string; read: SangerBaseCalls}[];
  references: {sequence: string; windows: {index: number; start: number; end: number}[]}[];
}
export interface TraceWindowResult {
  index: number;
  label: string;
  status: ReturnType<typeof extractPhredSangerRead>['status'] | 'alignment-unavailable';
  metrics?: TraceSimilarityMetrics;
}

export function checkTraceWindows({primer, traces, references}: TraceWindowRequest): TraceWindowResult[] {
  const forward = primer.replace(/\s/g, '').toUpperCase();
  const reverse = reverseComplement(forward);
  return references.flatMap(({sequence, windows}) => {
    const reverseOnly = Boolean(forward && !sequence.includes(forward) && sequence.includes(reverse));
    return traces.flatMap<TraceWindowResult>(({label, read}) => {
      try {
        const {extraction, metrics} = traceWindowSimilarities(sequence, read, windows, undefined, reverseOnly);
        return windows.map(({index}, i) => ({index, label, status: extraction.status, metrics: metrics[i]}));
      } catch {
        return windows.map(({index}) => ({index, label, status: 'alignment-unavailable' as const}));
      }
    });
  });
}
