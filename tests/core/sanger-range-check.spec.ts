import '@angular/compiler';
import {expect, it} from 'vitest';
import {SANGER_ANALYSIS_DEFAULTS} from '../../src/app/models/sanger-analysis';
import {parseAbif} from '../../src/app/utils/abif';
import {sangerPooledDemo} from '../../src/app/utils/sanger-analysis-demo';
import {writeSynthTrace} from '../../src/app/utils/sanger-synthetic-benchmark';
import {analyzePooledSanger} from '../../src/app/workers/core/sanger-pooled';

it('suggests a validated wider range instead of interpreting a large deletion within ±5', () => {
  const {amplicons, primer} = sangerPooledDemo();
  const control = amplicons.map(({sequence}) => ({sequence: sequence.slice(primer.length), weight: .5}));
  const sample = amplicons.flatMap(({cut}, index) => {
    const {sequence} = control[index];
    const position = cut - primer.length;
    const deletion = index === 0 ? 13 : 1;
    const weight = index === 0 ? .3 : .2;
    return [
      {sequence, weight: .5 - weight},
      {sequence: sequence.slice(0, position) + sequence.slice(position + deletion), weight},
    ];
  });
  const cycles = Math.min(...control.map(({sequence}) => sequence.length)) - 13;
  const input = {
    amplicons, primer, ampliconConfirmed: true,
    control: parseAbif(writeSynthTrace(control, cycles, 'control')),
    sample: parseAbif(writeSynthTrace(sample, cycles, 'sample')),
    settings: {...SANGER_ANALYSIS_DEFAULTS, scope: 'pooled' as const, maxIndel: 5},
  };
  const narrow = analyzePooledSanger(input);
  expect(narrow.diagnostics?.rangeSuggestion?.maxIndel).toBe(15);
  expect(narrow.mixture?.passesChecks).toBe(false);
  const wider = analyzePooledSanger({...input, settings: {...input.settings, maxIndel: 15}});
  expect(wider.pooled?.amplicons[0].components.find(component => component.size === -13)?.fraction).toBeCloseTo(.6, 1);
  expect(input.settings.maxIndel).toBe(5);
});
