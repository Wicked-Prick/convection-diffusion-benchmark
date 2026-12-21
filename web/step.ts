import { centres, stepGrids } from "./cases.ts";
import { errors } from "./solver.ts";

// Larger fields belong to the local benchmark, never to the history API.
export const studyGrids = Object.freeze([...stepGrids, 200, 500, 1000]);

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
  const axis = centres(n);
  const field = Array.from(sweepStep(n, new Float64Array(n * n)));
  const exact = axis.flatMap((y) =>
    axis.map((x) => (y > x ? 100 : y < x ? 0 : 50)),
  );
  // X–X runs from (0,1) to (1,0), perpendicular to the discontinuity.
  const section = axis.map((x, i) => {
    const j = n - 1 - i;
    const p = j * n + i;
    return { x, y: axis[j], numerical: field[p], exact: exact[p] };
  });
  return {
    n,
    t: null,
    dt: null,
    field,
    exact,
    section,
    ...errors(field, exact),
  };
}
