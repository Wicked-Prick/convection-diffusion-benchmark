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
