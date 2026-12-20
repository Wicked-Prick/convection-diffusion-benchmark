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
import { serializeRequest } from "./prompt.mjs";
import { createHash } from "node:crypto";
import { liveProvider } from "./series.mjs";

test("exact serialized transport is restricted to the reviewed PDE, coordinates and output format", async () => {
  const hashes = [
    "5558ea1821eb2e83d4cf5d684c77de136eb6188d98f870350e8baf9a08215016",
    "0bc3fe5d12850b9b7e03676f7b4539f02f90c922fcd7ea1dbea037838a30e7de",
    "f48dc5d4941880d397e6e736b09a1a6dd3d37399e8dd4cb5baee9470f72ea4ff",
  ];
  for (let slot = 1; slot <= 9; slot++) {
    const ref = solve(8, 0.005, [0.05, 0.1, 0.25][Math.floor((slot - 1) / 3)]);
    const spy = liveProvider(
      "never-in-body",
      async (url, { body, redirect }) => {
        assert.equal(url, "https://api.deepseek.com/chat/completions");
        assert.equal(redirect, "error");
        assert.doesNotMatch(
          body,
          /never-in-body|CORPUS_MARKER|exact|reference|rmse|history|field|A_csr|x\*x-y\*y-t|x²−y²−t/i,
        );
        for (const a of [ref.field, ref.exact, ref.history])
          assert.ok(!body.includes(JSON.stringify(a)));
        assert.equal(
          createHash("sha256").update(body).digest("hex"),
          hashes[Math.floor((slot - 1) / 3)],
        );
      },
    );
    await spy.send(serializeRequest(slot, { ...ref, source: "CORPUS_MARKER" }));
  }
  for (const slot of [0, 10, 1.1, "2", null, {}])
    assert.throws(() => serializeRequest(slot));
});
test("reject malformed fields, overflow and duplicated values; score both references", () => {
  const ref = solve(8, 0.005, 0.25);
  const raw = (content) =>
    JSON.stringify({
      choices: [{ finish_reason: "stop", message: { content } }],
    });
  const a = JSON.stringify(ref.exact);
  for (const content of [
    '{"values":' + a + ',"values":' + a + "}",
    ...[
      [...ref.exact, 1],
      ref.exact.slice(1),
      ...["0", true, null, 1e308].map((x) => Array(64).fill(x)),
    ].map((values) => JSON.stringify({ values })),
  ])
    assert.throws(() => validate(raw(content), ref));
  const result = validate(raw(JSON.stringify({ values: ref.exact })), ref);
  assert.deepEqual(result.exact, { rmse: 0, max: 0 });
  assert.deepEqual(result.fvm, { rmse: ref.rmse, max: ref.max });
});
