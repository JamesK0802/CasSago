import {simultaneousResidualLimit} from './sanger-marginal-noise';

interface PhotonCalibration {
  controlStrength: number[];
  sampleAreas: number[][];
  sampleTrim: number;
  gains: number[];
  trainingPositions: number[];
  validationPositions: number[];
  expectedTotal: (position: number) => number;
}

/** Paired detector totals in the same gain-corrected units as the forward
 * response. Estimate the fractional amplitude residual on held-out WT cycles.
 * The radius is a calibrated observation model, independent of the normalized
 * dye residual and the representation of uncertain donor products. */
export function measuredPhotonBounds(calibration: PhotonCalibration, measurementCount: number) {
  const {controlStrength, sampleAreas, sampleTrim, gains, trainingPositions, validationPositions,
    expectedTotal} = calibration;
  const strengths = controlStrength.filter(value => value > 0).sort((a, b) => a-b);
  const scale = strengths[Math.floor(strengths.length/2)];
  if (!(Number.isFinite(scale) && scale > 0) || trainingPositions.length < 2) return;
  const observedTotal = (position: number) => {
    const areas = sampleAreas[position-sampleTrim];
    return areas ? areas.reduce((sum, value, dye) => sum+value/gains[dye], 0)/scale : NaN;
  };
  const residuals = validationPositions.flatMap(position => {
    const observed = observedTotal(position);
    const expected = expectedTotal(position);
    return observed > 0 && expected > 0 && Number.isFinite(expected) ?
      [(expected-observed)/observed] : [];
  });
  if (residuals.length !== validationPositions.length || !residuals.length) return;
  const noise = Math.sqrt(residuals.reduce((sum, residual) => sum+residual*residual, 0)/residuals.length);
  if (!Number.isFinite(noise)) return;
  const limit = simultaneousResidualLimit(noise, measurementCount);
  const center = trainingPositions.reduce((sum, value) => sum+value, 0)/trainingPositions.length;
  const span = Math.max(1, trainingPositions.at(-1)!-trainingPositions[0]);
  return {
    noise,
    validationCycles: residuals.length,
    at(position: number): [number, number] | undefined {
      const observed = observedTotal(position);
      if (!(Number.isFinite(observed) && observed > 0)) return;
      const radius = limit*Math.hypot(1, (position-center)/span);
      return [Math.max(0, observed*(1-radius)), observed*(1+radius)];
    },
  };
}
