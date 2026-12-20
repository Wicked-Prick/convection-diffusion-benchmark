// Offline generation. No provider or database is involved in this module.
import { mkdirSync, writeFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
import { resolve } from "node:path";
import { solve } from "./solver.mjs";
import plan from "./scenario.json" with { type: "json" };

export const defaultDir = fileURLToPath(new URL("./output", import.meta.url));
function requireStudy(ok, what) {
  if (!ok) throw Error("Hotspot study failed: " + what);
}
function stats(d) {
  return {
    rmse: Math.hypot(...d) / Math.sqrt(d.length),
    max: Math.max(...d.map(Math.abs)),
  };
}
function difference(a, b) {
  return a.map((v, i) => Math.abs(v - b[i]));
}
function checkRun(r) {
  const { initial, mass, cx, cy, min, max, peak, residual, values, field, n } =
    r;
  const [u, v] = plan.velocity,
    [, dk] = plan.kappa;
  requireStudy(
    initial.peak === 1 &&
      min >= -1e-12 &&
      max <= 1 + 1e-12 &&
      peak < 1 &&
      peak > 0,
    "range",
  );
  requireStudy(
    mass > 0 && mass <= initial.mass && mass / initial.mass > 0.99,
    "heat integral",
  );
  // In the absence of wall losses the divergence form adds κ' to centroid drift.
  requireStudy(
    Math.abs(cx - initial.cx - (u + dk) * plan.t) < 0.001 &&
      Math.abs(cy - initial.cy - v * plan.t) < 0.001,
    "centroid",
  );
  requireStudy(residual < 1e-12, "stage residual");
  for (let i = 0; i <= n; i++) {
    requireStudy(
      [
        field[i],
        field[n * (n + 1) + i],
        field[i * (n + 1)],
        field[i * (n + 1) + n],
      ].every((x) => x === 0),
      "boundary",
    );
  }
  plan.points.forEach(([x, y], i) => {
    requireStudy(
      [x, y].every((z) => Math.abs(z * n - Math.round(z * n)) < 1e-10),
      "off-grid point",
    );
    requireStudy(Number.isFinite(values[i]), "non-finite sample");
  });
}
function sequence(rows, axis) {
  const summary = [];
  for (let j = 1; j < rows.length; j++) {
    const a = rows[j - 1],
      b = rows[j];
    const { rmse, max } = stats(difference(b.values, a.values));
    const order = j === 1 ? null : Math.log2(summary[j - 2].rmse / rmse);
    if (order != null)
      requireStudy(Math.abs(order - 2) < 0.1, "observed order");
    summary.push({
      axis,
      n: a.n,
      steps: a.steps,
      to_n: b.n,
      to_steps: b.steps,
      rmse,
      max,
      order,
    });
  }
  return summary;
}

export function study(dir = defaultDir) {
  const rows = [];
  function run(n, steps) {
    const r = solve(n, steps);
    checkRun(r);
    const { field, ...data } = r;
    rows.push(data);
    return r;
  }
  const coarse = run(100, 360),
    mid = run(200, 360);
  const times = [45, 90, 180, 360].map((s) => run(400, s));
  const halfT = run(800, 180);
  const r = run(800, 360);
  const { field, n, interpolated, values, ...metrics } = r;
  const comparisons = [
    ...sequence([coarse, mid, times[3], r], "h"),
    ...sequence(times, "dt"),
    ...sequence([halfT, r], "dt"),
  ];
  const dh = difference(values, times[3].values),
    dt = difference(values, halfT.values);
  const alternate = difference(values, interpolated);
  const uncertainty = dh.map((h, i) => (h + dt[i]) / 3);
  const profile = Array.from(
    field.subarray((n / 2) * (n + 1), (n / 2 + 1) * (n + 1)),
  );
  const image = Array.from({ length: 101 }, (_, j) =>
    Array.from({ length: 101 }, (_, i) => field[(j * (n + 1) + i) * (n / 100)]),
  );
  const result = {
    ...plan,
    n,
    ...metrics,
    values,
    uncertainty,
    alternate,
    profile,
    field: image,
    comparisons,
  };
  mkdirSync(dir, { recursive: true });
  const json = (name, obj) =>
    writeFileSync(resolve(dir, name + ".json"), JSON.stringify(obj) + "\n");
  const csv = (name, cols, lines) =>
    writeFileSync(
      resolve(dir, name + ".csv"),
      [cols, ...lines].map((a) => a.join(",")).join("\n") + "\n",
    );
  json("convergence", rows);
  json("reference", result);
  const cols = Object.keys(comparisons[0]);
  csv(
    "convergence",
    cols,
    comparisons.map((row) => cols.map((k) => row[k])),
  );
  csv(
    "points",
    [
      "id",
      "x",
      "y",
      "numerical",
      "delta_h",
      "delta_dt",
      "estimated_error",
      "bilinear_delta",
    ],
    plan.points.map(([x, y], i) => [
      i + 1,
      x,
      y,
      values[i],
      dh[i],
      dt[i],
      uncertainty[i],
      alternate[i],
    ]),
  );
  console.log({
    n,
    steps: r.steps,
    residual: r.residual,
    peak: r.peak,
    mass: r.mass,
    referenceSensitivity: stats(uncertainty),
    bilinearSensitivity: stats(alternate),
  });
  return result;
}
if (
  process.argv[1] &&
  resolve(process.argv[1]) === fileURLToPath(import.meta.url)
)
  study(process.argv[2]);
