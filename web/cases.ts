export const STEP = "pure_convection_step";
export const TRANSPORT = "convection_diffusion";
export type CaseId = typeof STEP | typeof TRANSPORT;
export const stepGrids = [10, 20, 50, 100];

export function centres(n: number) {
  if (!stepGrids.includes(n)) throw RangeError("Проверьте сетку для ступеньки");
  return Array.from({ length: n }, (_, i) => (i + 0.5) / n);
}

// Larger fields belong to the local benchmark, never to the history API.
export const studyGrids = Object.freeze([...stepGrids, 200, 500, 1000]);
