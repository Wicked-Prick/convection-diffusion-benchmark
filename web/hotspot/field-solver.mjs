// Fixed cell-centred finite volumes. This module has no model, I/O or reference dependency.
import plan from "./scenario.json" with { type: "json" };

export const grids = Object.freeze([16, 32, 64]);
export const scheme = "fv-hybrid-pr-v1";
export const steps = 360;

// Coefficients of a one-dimensional conservative flux divergence. On faces
// with |Pe|>2 use the hybrid flux (upwind); elsewhere use centred differences.
// The prescribed temperature is zero at each wall, half a cell away.
function axis(n, stride, velocity, kappa) {
  const a = new Float64Array(n * n),
    c = new Float64Array(n * n);
  for (let j = 0; j < n; j++)
    for (let i = 0; i < n; i++) {
      const p = j * n + i,
        pos = stride === 1 ? i : j,
        f = (velocity * n) / 2;
      const left = kappa(i, pos / n) * n * n,
        right = kappa(i, (pos + 1) / n) * n * n;
      a[p] = pos === 0 ? 2 * (left + f) : Math.max(left, Math.abs(f)) + f;
      c[p] = pos === n - 1 ? 2 * (right - f) : Math.max(right, Math.abs(f)) - f;
    }
  const apply = (z, p) => {
    const pos = stride === 1 ? p % n : Math.floor(p / n);
    const prev = pos === 0 ? 0 : z[p - stride],
      next = pos === n - 1 ? 0 : z[p + stride];
    return a[p] * (prev - z[p]) + c[p] * (next - z[p]);
  };
  return { a, c, stride, apply };
}

// One Peaceman–Rachford half step. Evaluate the original equation again
// after back substitution. The maximum defect is not the truncation error.
function sweep(n, input, output, implicit, explicit, r) {
  const { a, c, stride } = implicit,
    rhs = new Float64Array(n),
    upper = new Float64Array(n);
  let residual = 0;
  for (let line = 0; line < n; line++) {
    const start = stride === 1 ? line * n : line;
    for (let j = 0, p = start; j < n; j++, p += stride) {
      const prev = j ? r * a[p] : 0;
      const diag = 1 + r * (a[p] + c[p]) - (j ? prev * upper[j - 1] : 0);
      const b = input[p] + r * explicit.apply(input, p);
      upper[j] = (r * c[p]) / diag;
      rhs[j] = (b + (j ? prev * rhs[j - 1] : 0)) / diag;
    }
    for (let j = n - 1, p = start + j * stride; j >= 0; j--, p -= stride)
      output[p] = rhs[j] + (j < n - 1 ? upper[j] * output[p + stride] : 0);
    for (let j = 0, p = start; j < n; j++, p += stride)
      residual = Math.max(
        residual,
        Math.abs(
          output[p] -
            input[p] -
            r * (implicit.apply(output, p) + explicit.apply(input, p)),
        ),
      );
  }
  return residual;
}
export function solveField(n, timeSteps = steps) {
  if (!grids.includes(n) || ![steps, 2 * steps].includes(timeSteps))
    throw RangeError("Unplanned field");
  const k = (x) => plan.kappa[0] + plan.kappa[1] * x;
  const x = axis(n, 1, plan.velocity[0], (_, face) => k(face));
  const y = axis(n, n, plan.velocity[1], (i) => k((i + 0.5) / n));
  const z = new Float64Array(n * n),
    half = new Float64Array(n * n);
  for (let j = 0; j < n; j++)
    for (let i = 0; i < n; i++) {
      const q =
        (((i + 0.5) / n - plan.center[0]) ** 2 +
          ((j + 0.5) / n - plan.center[1]) ** 2) /
        plan.radius ** 2;
      if (q < 1) z[j * n + i] = Math.exp(1 - 1 / (1 - q));
    }
  const dt = plan.t / timeSteps;
  let residual = 0;
  for (let step = 0; step < timeSteps; step++) {
    residual = Math.max(
      residual,
      sweep(n, z, half, x, y, dt / 2),
      sweep(n, half, z, y, x, dt / 2),
    );
  }
  if (!(residual < 1e-12) || !z.every((value) => value >= 0 && value <= 1))
    throw Error("Field check failed");
  return {
    n,
    steps: timeSteps,
    dt,
    scheme,
    residual,
    numerical: Array.from(z),
  };
}

export function metrics(values, reference) {
  if (!values.length || values.length !== reference.length)
    throw RangeError("Wrong comparison length");
  const errors = values.map((v, p) => Math.abs(v - reference[p]));
  const max = Math.max(...errors);
  if (!Number.isFinite(max)) throw RangeError("Invalid comparison");
  const rmse = max
    ? max *
      (Math.hypot(...errors.map((e) => e / max)) / Math.sqrt(values.length))
    : 0;
  return { rmse, max };
}
