import {describe, expect, it} from 'vitest';
import {reverseComplement} from '../../src/app/utils/biology.utils';
import {alignTraceSequence} from '../../src/app/workers/core/sanger-analysis';
import {
  checkTraceWindows, extractPhredSangerRead, scoreTraceWindow, traceWindowSimilarities,
} from '../../src/app/workers/core/sanger-trace-similarity';

const bases = 'GTTCAAGATGCTCATGCCATGGTACCAGTA';
const window = {start: 0, end: bases.length};

describe('Phred-filtered Sanger similarity', () => {
  it('trims low-quality ends and masks a bad call before alignment without shifting downstream coordinates', () => {
    const sequence = 'TTT' + bases.slice(0, 9) + 'A' + bases.slice(10) + 'AAAA';
    const quality = new Uint8Array(sequence.length).fill(20);
    quality.fill(2, 0, 3);
    quality[12] = 19;
    quality.fill(2, sequence.length - 4);
    const original = quality.slice();
    const read = {sequence, quality};
    const before = scoreTraceWindow(alignTraceSequence(bases, sequence).columns, window);
    const after = traceWindowSimilarities(bases, read, [window, {start: 15, end: 25}]);
    expect(after.extraction).toMatchObject({start: 3, end: 3 + bases.length, masked: 1, retained: bases.length - 1});
    expect(after.extraction.sequence[9]).toBe('N');
    expect(before.identity).toBeLessThan(100);
    expect(after.metrics[0]).toEqual({
      identity: 100, matches: bases.length - 1, compared: bases.length - 1,
      coveredReferenceBases: bases.length - 1, referenceBases: bases.length,
    });
    expect(after.metrics[1]).toMatchObject({identity: 100, coveredReferenceBases: 10});
    expect(quality).toEqual(original);
  });

  it('preserves genuine high-quality indels and scores partial window coverage separately', () => {
    const sequence = bases.slice(4, 15) + 'A' + bases.slice(15, -4);
    const {metrics} = traceWindowSimilarities(bases, {sequence, quality: new Uint8Array(sequence.length).fill(30)}, [
      window, {start: 0, end: 4},
    ]);
    expect(metrics[0]).toMatchObject({matches: bases.length - 8, compared: bases.length - 7, coveredReferenceBases: bases.length - 8});
    expect(metrics[1]).toMatchObject({identity: null, coveredReferenceBases: 0, referenceBases: 4});
  });

  it('reports missing and insufficient qualities separately', () => {
    for (const quality of [null, new Uint8Array(4), new Uint8Array(bases.length)]) {
      expect(extractPhredSangerRead({sequence: bases, quality}).status).toBe('missing-scores');
    }
    const quality = new Uint8Array(bases.length).fill(19);
    expect(traceWindowSimilarities(bases, {sequence: bases, quality}, [window])).toMatchObject({
      extraction: {status: 'no-high-quality-calls'}, metrics: [{identity: null, compared: 0}],
    });
    expect(extractPhredSangerRead({sequence: bases, quality}, 19).retained).toBe(bases.length);
  });

  it('checks multiple reads against each homoeolog window in its reference coordinates', () => {
    const primer = bases.slice(0, 13);
    const edited = bases.slice(0, 18) + (bases[18] === 'A' ? 'C' : 'A') + bases.slice(19);
    const results = checkTraceWindows({
      primer,
      references: [
        {sequence: bases, windows: [{index: 0, start: 13, end: 25}]},
        {sequence: reverseComplement(bases), windows: [{index: 1, start: bases.length - 25, end: bases.length - 13}]},
      ],
      traces: [bases, edited].map((sequence, i) => ({label: String(i), read: {
        sequence, quality: new Uint8Array(sequence.length).fill(35),
      }})),
    });
    expect(results.map(row => [row.index, row.label, row.metrics?.matches, row.metrics?.compared])).toEqual([
      [0, '0', 12, 12], [0, '1', 11, 12], [1, '0', 12, 12], [1, '1', 11, 12],
    ]);
  });
});
