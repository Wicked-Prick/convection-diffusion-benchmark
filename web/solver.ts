// Cell-centred FVM, x varies fastest. Factor once, solve at each time step.
export function errors(a: number[], b: number[]) {
  const d = a.map((v, i) => Math.abs(v - b[i]));
  return {
    rmse: Math.sqrt(d.reduce((s, x) => s + x * x, 0) / d.length),
    max: Math.max(...d),
  };
}
// The benchmark calls precisely this path without the optional observer.
// Every call includes assembly, factorisation and all backward Euler steps.
export function solveNumerical(
  n: number,
  dt: number,
  t: number,
  observe?: (time: number, u: Float64Array, initial: Float64Array) => void,
) {
  const steps = Math.round(t / dt);
  if (
    ![8, 16, 32, 64].includes(n) ||
    ![0.0025, 0.005, 0.01].includes(dt) ||
    !Number.isFinite(t) ||
    steps < 1 ||
    t > 1 ||
    Math.abs(steps * dt - t) > 1e-12
  )
    throw RangeError("Проверьте сетку и кратность времени шагу");
  const { m, w, mass, a, source, slope, initial } = assemble(n, dt);
  // Banded LU without pivoting (strict diagonal dominance).
  for (let p = 0; p < m; p++) {
    const k = p * w + n,
      end = Math.min(n, m - p - 1);
    for (let d = 1; d <= end; d++) {
      const l = k + d * (w - 1);
      if (!a[l]) continue;
      const factor = (a[l] /= a[k]);
      for (let j = 1; j <= end; j++) a[l + j] -= factor * a[k + j];
    }
  }
  const u = initial.slice();
  for (let step = 1; step <= steps; step++) {
    const time = step * dt;
    for (let p = 0; p < m; p++) {
      let v = mass * u[p] + source[p] + time * slope[p];
      for (let d = 1; d <= Math.min(p, n); d++)
        v -= a[p * w + n - d] * u[p - d];
      u[p] = v;
    }
    for (let p = m - 1; p >= 0; p--) {
      let v = u[p];
      for (let d = 1; d <= Math.min(m - 1 - p, n); d++)
        v -= a[p * w + n + d] * u[p + d];
      u[p] = v / a[p * w + n];
    }
    observe?.(time, u, initial);
  }
  return u;
}

export function solve(n: number, dt: number, t: number) {
  const history: { time: number; rmse: number; max: number }[] = [];
  const u = solveNumerical(n, dt, t, (time, u, initial) => {
    history.push({
      time,
      ...errors(
        [...u],
        Array.from(initial, (x) => x - time),
      ),
    });
  });
  return {
    n,
    t,
    dt,
    field: [...u],
    exact: Array.from(u, (_, p) => {
      const x = ((p % n) + 0.5) / n,
        y = (Math.floor(p / n) + 0.5) / n;
      return x * x - y * y - t;
    }),
    history,
    ...history.at(-1)!,
  };
}

// Public for verification of the unfactored band matrix, including the 4² control.
export function assemble(n: number, dt: number) {
  if (![4, 8, 16, 32, 64].includes(n) || !Number.isFinite(dt) || dt <= 0)
    throw RangeError("grid");
  const h = 1 / n,
    m = n * n,
    mass = (h * h) / dt,
    w = 2 * n + 1;
  const a = new Float64Array(m * w),
    source = new Float64Array(m),
    slope = new Float64Array(m);
  const initial = new Float64Array(m);
  for (let p = 0; p < m; p++) {
    const i = p % n,
      j = Math.floor(p / n),
      x = (i + 0.5) * h,
      y = (j + 0.5) * h,
      k = p * w + n;
    initial[p] = x * x - y * y;
    a[k] = mass;
    source[p] = -h * h;
    function face(offset: number, F: number, boundary: boolean, value: number) {
      a[k] += F;
      if (boundary && offset > 0) {
        source[p] += h * (1 - F / 2) * value;
        return;
      }
      const D = boundary ? 2 : 1;
      // Power_law::acof from convect_diff.cpp for positive conductance
      const c =
        D * Math.max(0, 1 - 0.1 * Math.abs(F / D)) ** 5 + Math.max(-F, 0);
      a[k] += c;
      if (boundary) {
        source[p] += c * value;
        slope[p] -= c;
      } else a[k + offset] = -c;
    }
    face(-1, -y * h, i === 0, -y * y);
    face(1, y * h, i === n - 1, 2);
    face(-n, -x * h, j === 0, x * x);
    face(n, x * h, j === n - 1, -2);
  }
  return { m, w, mass, a, source, slope, initial };
}
