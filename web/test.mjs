import test from "node:test";
import assert from "node:assert/strict";
import { solve } from "./solver.ts";
import { validate } from "./validate.mjs";
for (const [i, rmse] of [
  0.00194513350487081, 0.000496917041777, 0.000125041170417, 0.0000313206978433,
].entries()) {
  const n = 8 * 2 ** i;
  test("SciPy N=" + n, () =>
    assert.ok(Math.abs(solve(n, 0.005, 0.25).rmse - rmse) < 1e-12),
  );
}
test("reject fractional steps", () =>
  assert.throws(() => solve(8, 0.005, 0.011)));
test("reject incomplete responses", () => {
  for (const raw of [
    "",
    "{}",
    '{"choices":[{"finish_reason":"length"}]}',
    '{"choices":[{"finish_reason":"stop","message":{"content":"{\\"values\\":[]}"}}]}',
  ])
    assert.throws(() => validate(raw, solve(8, 0.005, 0.05)));
});
import { assemble } from "./solver.ts";

test("one-step residual, diagonal dominance and conservative internal fluxes", () => {
  for (const n of [8, 16, 32, 64]) {
    const dt = 0.005;
    const { field } = solve(n, dt, dt);
    const { a, w, m, source, slope, mass, initial } = assemble(n, dt);
    for (let p = 0; p < m; p++) {
      const k = p * w + n;
      let sum = 0,
        off = 0;
      for (let d = -n; d <= n; d++) {
        if (!a[k + d]) continue;
        sum += a[k + d] * field[p + d];
        if (d) {
          assert.ok(a[k + d] < 0);
          off -= a[k + d];
        }
      }
      assert.ok(a[k] > off);
      assert.ok(
        Math.abs(sum - (mass * initial[p] + source[p] + dt * slope[p])) < 1e-12,
      );
      for (const d of [1, n]) {
        if (!a[k + d]) continue;
        const flux = ((d === 1 ? Math.floor(p / n) : p % n) + 0.5) / (n * n);
        assert.ok(Math.abs(a[k + d] - a[k + d * w - d] - flux) < 1e-12);
      }
    }
  }
});
