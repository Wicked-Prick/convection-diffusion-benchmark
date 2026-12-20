// Conservative centred fluxes on square, vertex-centred control volumes.
// The boundary values are zero at every stage. The (N+1)^2 array is in
// increasing y order; the stride includes both Dirichlet nodes.
import plan from "./scenario.json" with { type: "json" };

export function solve(n, steps) {
  if (
    !Number.isInteger(n) ||
    n < 100 ||
    n % 100 ||
    n > 800 ||
    !Number.isInteger(steps) ||
    steps < 1 ||
    steps > 2000
  )
    throw RangeError("Invalid study grid");
  return nodal(n, steps, true);
}

// These node counts align with every cell centre in the full-field study.
// Do not use the original 16-point extraction for these grids.
export function referenceGrid(n, steps) {
  if (![128, 256, 512, 1024].includes(n) || ![180, 360, 720].includes(steps))
    throw RangeError("Invalid reference grid");
  return nodal(n, steps, false);
}
function nodal(n, steps, sample) {
  const stride = n + 1,
    length = stride ** 2,
    dt = plan.t / steps,
    r = dt / 2;
  const [u, v] = plan.velocity,
    [base, slope] = plan.kappa;
  const k = (x) => base + slope * x;
  const vector = () => new Float64Array(stride),
    matrix = () => new Float64Array(length);
  const west = vector(),
    east = vector(),
    south = vector(),
    north = vector();
  const idx = vector(),
    idy = matrix();
  const field = matrix(),
    half = matrix();
  // X=rLx and Y=rLy. For example κφ_x is evaluated on a vertical
  // face at i+1/2 and its neighbouring advective flux uses (φ_i+φ_{i+1})/2.
  // Factor I-X once per row type and I-Y once per x coordinate.
  for (let i = 1; i < n; i++) {
    west[i] = r * (n * n * k((i - 0.5) / n) + (n * u) / 2);
    east[i] = r * (n * n * k((i + 0.5) / n) - (n * u) / 2);
    south[i] = r * (n * n * k(i / n) + (n * v) / 2);
    north[i] = r * (n * n * k(i / n) - (n * v) / 2);
    idx[i] = 1 / (1 + west[i] + east[i] - west[i] * east[i - 1] * idx[i - 1]);
  }
  for (let j = 1; j < n; j++) {
    for (let i = 1; i < n; i++) {
      const p = j * stride + i;
      idy[p] =
        1 / (1 + south[i] + north[i] - south[i] * north[i] * idy[p - stride]);
      const q =
        ((i / n - plan.center[0]) ** 2 + (j / n - plan.center[1]) ** 2) /
        plan.radius ** 2;
      if (q < 1) field[p] = Math.exp(1 - 1 / (1 - q));
    }
  }
  const initial = moments(field, n);
  let residual = 0,
    min = 0,
    max = 0;
  for (let step = 0; step < steps; step++) {
    // (I-X) half = (I+Y) field. Thomas sweep, then back substitution.
    for (let j = 1; j < n; j++) {
      const a = j * stride;
      for (let i = 1; i < n; i++) {
        const p = a + i,
          z = field[p];
        const rhs =
          z +
          south[i] * (field[p - stride] - z) +
          north[i] * (field[p + stride] - z);
        half[p] = (rhs + west[i] * half[p - 1]) * idx[i];
      }
      for (let i = n - 1; i > 0; i--) {
        const p = a + i;
        half[p] += idx[i] * east[i] * half[p + 1];
      }
    }
    // Re-evaluate first balance before overwriting the old field.
    // Only the two time slices field and half are needed.
    for (let j = 1; j < n; j++) {
      const a = j * stride;
      for (let i = 1; i < n; i++) {
        const p = a + i,
          z = field[p],
          h = half[p];
        const hx = west[i] * (half[p - 1] - h) + east[i] * (half[p + 1] - h);
        const zy =
          south[i] * (field[p - stride] - z) +
          north[i] * (field[p + stride] - z);
        residual = Math.max(residual, Math.abs(h - z - hx - zy));
      }
    }
    // (I-Y) next = (I+X) half. Advance all columns together.
    for (let j = 1; j < n; j++) {
      const a = j * stride;
      for (let i = 1; i < n; i++) {
        const p = a + i,
          h = half[p];
        const rhs =
          h + west[i] * (half[p - 1] - h) + east[i] * (half[p + 1] - h);
        field[p] = (rhs + south[i] * field[p - stride]) * idy[p];
      }
    }
    for (let j = n - 1; j > 0; j--) {
      const a = j * stride;
      for (let i = 1; i < n; i++) {
        const p = a + i;
        field[p] += idy[p] * north[i] * field[p + stride];
      }
    }
    for (let j = 1; j < n; j++) {
      const a = j * stride;
      for (let i = 1; i < n; i++) {
        const p = a + i,
          h = half[p],
          z = field[p];
        const hx = west[i] * (half[p - 1] - h) + east[i] * (half[p + 1] - h);
        const zy =
          south[i] * (field[p - stride] - z) +
          north[i] * (field[p + stride] - z);
        residual = Math.max(residual, Math.abs(z - h - hx - zy));
        min = Math.min(min, z, h);
        max = Math.max(max, z, h);
      }
    }
  }
  if (!sample) return { n, steps, dt, field, residual, min, max };
  const centres = plan.points.map(
    ([x, y]) => Math.round(y * n) * stride + Math.round(x * n),
  );
  const values = centres.map((p) => field[p]);
  // Sensitivity to deliberately discarding the exact node.
  const interpolated = centres.map(
    (p) =>
      (field[p - stride - 1] +
        field[p - stride + 1] +
        field[p + stride - 1] +
        field[p + stride + 1]) /
      4,
  );
  const end = moments(field, n);
  return {
    n,
    steps,
    dt,
    residual,
    min,
    max,
    initial,
    ...end,
    values,
    interpolated,
    field,
  };
}

function moments(field, n) {
  let total = 0,
    x = 0,
    y = 0,
    peak = 0,
    minimum = 0,
    imax = 0,
    jmax = 0;
  for (let j = 0; j <= n; j++)
    for (let i = 0; i <= n; i++) {
      const z = field[j * (n + 1) + i];
      if (z > peak) {
        peak = z;
        imax = i;
        jmax = j;
      }
      minimum = Math.min(minimum, z);
      total += z;
      x += z * i;
      y += z * j;
    }
  return {
    mass: total / (n * n),
    cx: x / total / n,
    cy: y / total / n,
    peak,
    minimum,
    peakX: imax / n,
    peakY: jmax / n,
  };
}
