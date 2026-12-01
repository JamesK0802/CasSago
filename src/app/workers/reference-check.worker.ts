/// <reference lib="webworker" />
import { compareReferences, comparisonKey } from './core/reference-comparison';
import { checkTraceWindows } from './core/sanger-trace-similarity';
addEventListener('message', ({ data }) => {
  try {
    const results = data.pairs.map(([a, b]: [string, string]) => [comparisonKey(a, b), compareReferences(a, b)]);
    const traceResults = data.traceRequest ? checkTraceWindows(data.traceRequest) : [];
    postMessage({ id: data.id, results, traceResults });
  } catch (error) { postMessage({ id: data.id, error: String(error) }); }
});
