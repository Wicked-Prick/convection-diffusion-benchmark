import { centres } from "./cases.ts";
import { errors } from "./solver.ts";

// Cell-centred steady FV balance. At zero conductance the power-law
// coefficient reduces to max(-F,0). Both inflows have magnitude 2h.
// Sweep from the two inlets, without imposing data on outflow faces.
export function solveStep(n: number) {
  const axis = centres(n);
  const field = new Array<number>(n * n);
  for (let j = 0; j < n; j++) {
    for (let i = 0; i < n; i++) {
      const p = j * n + i;
      const west = i === 0 ? 100 : field[p - 1];
      const south = j === 0 ? 0 : field[p - n];
      field[p] = (west + south) / 2;
    }
  }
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
