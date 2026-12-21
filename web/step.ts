import { centres, studyGrids } from "./cases.ts";
import { stepResult } from "./results.ts";

export { studyGrids } from "./cases.ts";
// Cell-centred steady FV balance. At zero conductance the power-law
// coefficient reduces to max(-F,0). Both inflows have magnitude 2h.
// Sweep from the two inlets, without imposing data on outflow faces.
export function sweepStep(n: number, field: Float64Array) {
  if (
    (!studyGrids.includes(n) && ![8, 16, 64].includes(n)) ||
    field.length !== n * n
  )
    throw RangeError("step grid");
  for (let j = 0; j < n; j++) {
    for (let i = 0; i < n; i++) {
      const p = j * n + i;
      const west = i === 0 ? 100 : field[p - 1];
      const south = j === 0 ? 0 : field[p - n];
      field[p] = (west + south) / 2;
    }
  }
  return field;
}

export function solveStep(n: number) {
  centres(n);
  const field = Array.from(sweepStep(n, new Float64Array(n * n)));
  return stepResult(n, field);
}
