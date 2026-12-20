// Optional local check. Reference files stay outside the build and repository.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { join } from "node:path";
import * as solver from "./solver.ts";

const directory = process.argv[2];
if (!directory) throw Error("Укажите путь к numerical/results");
const read = (file) =>
  JSON.parse(readFileSync(join(directory, file + ".json"), "utf8"));
function delta(a, b) {
  assert.equal(a.length, b.length);
  const max = Math.max(...a.map((v, i) => Math.abs(v - b[i])));
  assert.ok(max < 1e-12, String(max));
  return max;
}
for (const name of [
  "field_n8",
  "field_n16",
  "field_n32",
  "field_n64",
  "pde_n8_t005_reference",
  "pde_n8_t010_reference",
  "pde_n8_t025_reference",
]) {
  const ref = read(name);
  const s = solver.solve(ref.n, ref.dt, ref.final_time);
  const diff = delta(s.field, ref.numerical.flat());
  delta(s.exact, ref.exact.flat());
  delta(
    s.history.map((r) => r.rmse),
    ref.history.map((r) => r.rmse),
  );
  delta(
    s.history.map((r) => r.max),
    ref.history.map((r) => r.max_abs_error),
  );
  console.log(name, s.field.length, s.rmse, s.max, diff);
}
const { n, dt, t_next, previous, A_csr, b } = read("first_step_n4_task");
const { a, w, m, mass, initial, source, slope } = solver.assemble(n, dt);
const band = new Float64Array(m * w);
for (let p = 0; p < m; p++) {
  for (let k = A_csr.indptr[p]; k < A_csr.indptr[p + 1]; k++) {
    band[p * w + n + A_csr.indices[k] - p] = A_csr.data[k];
  }
}
delta([...initial], previous);
const rhs = previous.map((v, p) => mass * v + source[p] + t_next * slope[p]);
console.log("N=4 max delta A, b", delta([...a], band), delta(rhs, b));
