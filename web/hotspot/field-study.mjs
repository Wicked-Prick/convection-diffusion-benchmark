import { mkdirSync, writeFileSync } from "node:fs";
import { grids, solveField, steps, metrics } from "./field-solver.mjs";
import { referenceGrid } from "./solver.mjs";

// The requested cells coincide with exact nodes on all reference grids.
function restrict({ field, n }, m) {
  const scale = n / (2 * m);
  if (!Number.isInteger(scale)) throw Error("Non-nested nodes");
  return Array.from({ length: m * m }, (_, p) => {
    const i = p % m,
      j = Math.floor(p / m);
    return field[scale * ((2 * j + 1) * (n + 1) + 2 * i + 1)];
  });
}
const ref = {};
for (const n of [128, 256, 512]) {
  for (const t of [steps, steps * 2]) {
    const solution = referenceGrid(n, t);
    if (!(
      solution.residual < 1e-12 &&
      solution.min >= -1e-14 &&
      solution.max <= 1
    ))
      throw Error("Reference check failed");
    ref[n + "-" + t] = grids.map((m) => restrict(solution, m));
  }
}
const richardson = (fine, coarse) =>
  fine.map((z, i) => z + (z - coarse[i]) / 3);
const fields = grids.map((n, i) => {
  const values = (m, t) => ref[m + "-" + t][i];
  const time = (m) => richardson(values(m, 720), values(m, 360));
  const reference = richardson(time(512), time(256));
  const previous = richardson(time(256), time(128));
  const run = solveField(n),
    refined = solveField(n, 720);
  const checked = {
    ...run,
    reference,
    metrics: metrics(run.numerical, reference),
    time_delta: metrics(run.numerical, refined.numerical),
    reference_delta: metrics(reference, previous),
    raw_space_delta: metrics(values(512, 720), values(256, 720)),
    raw_time_delta: metrics(values(512, 720), values(512, 360)),
  };
  const { numerical, reference: ignored, ...summary } = checked;
  console.log(summary);
  return checked;
});
mkdirSync(new URL("./output/", import.meta.url), { recursive: true });
writeFileSync(
  new URL("./output/fields.json", import.meta.url),
  JSON.stringify(fields),
);
