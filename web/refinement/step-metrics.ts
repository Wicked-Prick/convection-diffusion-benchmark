import { studyGrids } from "../cases.ts";

export const repeats = 15;
export const warmups = 8;

// Compare integer indices. No tolerances around the discontinuity, and no
// diagonal ambiguity caused by subtracting x from 1 in binary arithmetic.
export const stepExact = (i: number, j: number) =>
  j === i ? 50 : j > i ? 100 : 0;

export function profile(n: number, field: Float64Array) {
  if (!studyGrids.includes(n) || field.length !== n * n)
    throw RangeError("step grid");
  return Array.from({ length: n }, (_, i) => field[(n - 1 - i) * n + i]);
}

function crossing(values: number[], level: number) {
  const i = values.findIndex((v) => v <= level);
  if (i < 1 || values[i - 1] === values[i]) throw Error("invalid front");
  return (
    (i - 0.5 + (values[i - 1] - level) / (values[i - 1] - values[i])) /
    values.length
  );
}

export function stepMetrics(n: number, field: Float64Array) {
  const values = profile(n, field);
  let residual = 0,
    symmetry = 0,
    field_max = 0,
    xx_max = 0;
  let sum = 0,
    correction = 0,
    section = 0;
  for (let j = 0; j < n; j++)
    for (let i = 0; i < n; i++) {
      const p = j * n + i,
        v = field[p];
      if (!(v >= 0 && v <= 100)) throw Error("invalid temperature");
      const w = i ? field[p - 1] : 100,
        s = j ? field[p - n] : 0;
      residual = Math.max(residual, Math.abs(2 * v - w - s));
      symmetry = Math.max(symmetry, Math.abs(v + field[i * n + j] - 100));
      const e = Math.abs(v - stepExact(i, j));
      field_max = Math.max(e, field_max);
      // Compensate for the different scales of the squared deviations.
      const term = e * e - correction,
        next = sum + term;
      correction = next - sum - term;
      sum = next;
      if (j === n - 1 - i) {
        xx_max = Math.max(e, xx_max);
        section += e * e;
      }
    }
  const x90 = crossing(values, 90),
    x50 = crossing(values, 50),
    x10 = crossing(values, 10);
  if (
    residual > 1e-10 ||
    symmetry > 1e-10 ||
    Math.abs(x50 - 0.5) > 1e-12 ||
    values.some((v, i) => i > 0 && v > values[i - 1])
  )
    throw Error("step balance");
  return {
    n,
    field_rmse: Math.sqrt(sum / (n * n)),
    field_max,
    xx_rmse: Math.sqrt(section / n),
    xx_max,
    x90,
    x50,
    x10,
    width_x: x10 - x90,
    width_xx: Math.SQRT2 * (x10 - x90),
    residual,
    symmetry,
    values,
  };
}

// Batch small grids so that clock quantisation does not dominate the result.
// Allocation, evaluation of the exact field, checks, extraction and I/O all
// occur outside the timed interval. Each sweep overwrites every cell.
export function timeStep(
  n: number,
  sweepStep: (n: number, field: Float64Array) => void,
) {
  if (!studyGrids.includes(n)) throw RangeError("step grid");
  const field = new Float64Array(n * n);
  for (let i = 0; i < warmups; i++) sweepStep(n, field);
  const batch = Math.ceil(2_000_000 / (n * n));
  const elapsed = () => {
    const start = performance.now();
    for (let i = 0; i < batch; i++) sweepStep(n, field);
    return (performance.now() - start) / batch;
  };
  // Warm up the timed loop as well as the numerical kernel.
  elapsed();
  const samples_ms = Array.from({ length: repeats }, elapsed);
  if (samples_ms.some((v) => !(v > 0))) throw Error("clock resolution");
  const sorted = samples_ms.slice().sort((a, b) => a - b);
  const stats = stepMetrics(n, field);
  return { field, row: { ...stats, median_ms: sorted[7], batch, samples_ms } };
}

export type StepRow = ReturnType<typeof timeStep>["row"];
export type StepData = { runtime: string; rows: StepRow[] };
const columns = [
  "n",
  "field_rmse",
  "field_max",
  "xx_rmse",
  "xx_max",
  "x90",
  "x50",
  "x10",
  "width_x",
  "width_xx",
  "median_ms",
  "batch",
  "residual",
  "symmetry",
] as const;
export function summaryCsv(rows: StepRow[]) {
  return (
    [
      columns.join(","),
      ...rows.map((r) => columns.map((k) => r[k]).join(",")),
    ].join("\r\n") + "\r\n"
  );
}
