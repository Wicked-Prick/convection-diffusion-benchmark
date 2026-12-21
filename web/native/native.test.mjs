import test from "node:test";
import assert from "node:assert/strict";
import { createRequire } from "node:module";
import { STEP, TRANSPORT } from "../cases.ts";
import { compute, calculate, calculateStep } from "./run.mjs";
import { solve, assemble } from "../solver.ts";
import { sweepStep } from "../step.ts";
import { checkedField, header } from "../field.ts";

const addon = createRequire(import.meta.url)("./powerlaw.node");
const delta = (a, b) => Math.max(...a.map((v, p) => Math.abs(v - b[p])));

// Reapply the old unmodified band matrix to every native time layer.
function residual(n, dt, frames) {
  const { a, source, slope, mass, w, m, initial } = assemble(n, dt);
  let worst = 0,
    old = initial;
  for (let offset = 0; offset < frames.length; offset += m) {
    const v = frames.subarray(offset, offset + m);
    const time = (offset / m + 1) * dt;
    for (let p = 0; p < m; p++) {
      let r = -mass * old[p] - source[p] - time * slope[p];
      for (const k of [-n, -1, 0, 1, n]) {
        const coeff = a[p * w + n + k];
        if (coeff) r += coeff * v[p + k];
      }
      worst = Math.max(worst, Math.abs(r));
    }
    old = v;
  }
  return worst;
}

for (const n of [8, 16, 64])
  for (const kind of [STEP, TRANSPORT]) {
    test(kind + " " + n, async () => {
      const dt = 0.005,
        t = 0.05,
        step = kind === STEP;
      const r = await compute({ kind, n, dt, t });
      const old = step
        ? sweepStep(n, new Float64Array(n * n))
        : solve(n, dt, t).field;
      const expected = Array.from({ length: n * n }, (_, p) => {
        const i = p % n,
          j = Math.floor(p / n);
        return step
          ? i === j
            ? 50
            : j > i
              ? 100
              : 0
          : ((i + 0.5) / n) ** 2 - ((j + 0.5) / n) ** 2 - t;
      });
      assert.deepEqual(r.exact, expected);
      let sum = 0,
        balance = 0;
      r.field.forEach((x, p) => {
        sum += (x - expected[p]) ** 2;
        if (step) {
          const west = p % n ? r.field[p - 1] : 100,
            south = p >= n ? r.field[p - n] : 0;
          balance = Math.max(balance, (Math.abs(2 * x - west - south) * 2) / n);
        }
      });
      assert.equal(r.rmse, Math.sqrt(sum / (n * n)));
      assert.equal(r.max, delta(r.field, expected));
      if (!step) {
        balance = residual(n, dt, addon.transport(n, dt, t).frames);
        assert.equal(r.history.length, 10);
      }
      const change = delta(r.field, old);
      assert.ok(change < 1e-10);
      assert.ok(balance <= 1.1e-13);
      assert.equal(r.fieldMeta.source, "powerlaw-native");
      assert.ok(r.fieldMeta.duration_ms > 0);
      console.log(
        kind,
        n,
        JSON.stringify({
          rmse: r.rmse,
          max: r.max,
          balance,
          change,
          iterations: r.solver.maxIterations,
        }),
      );
    });
  }
test("reject invalid native inputs and malformed field-v1 layouts", async () => {
  for (const args of [
    [8.5, 0.005, 0.05],
    [8, 0, 0.1],
    [8, 0.005, 0.051],
    [8, 0.005, NaN],
    [8, 0.005, 2],
    ["8", 0.005, 0.05],
    [],
    [8, Infinity, 1],
  ])
    assert.throws(() => addon.transport(...args), RangeError);
  for (const args of [
    [-1],
    [1001],
    [8, new Float64Array(1)],
    [8, new Int32Array(64)],
  ])
    assert.throws(() => addon.step(...args), RangeError);
  await assert.rejects(calculate(8, 0.005, 0.003), RangeError);
  assert.throws(() => calculateStep(8), RangeError);
  const grid = { case_id: STEP, n: 8, t: null, dt: null };
  const meta = header(grid, { source: "deepseek", mode: "mock" }, 1);
  const a = Array(64).fill(0);
  for (const m of [
    { nx: 9 },
    { order: "transposed" },
    { version: 2 },
    { duration_ms: -1 },
  ])
    assert.throws(() => checkedField(grid, { ...meta, ...m }, a));
  for (const field of [
    new Array(64),
    a.slice(1),
    a.with(2, NaN),
    a.with(4, "0"),
  ])
    assert.throws(() => checkedField(grid, meta, field));
});
test("parallel solves use independent buffers and leave the event loop free", async () => {
  let ticks = 0;
  const timer = setInterval(() => ticks++, 10);
  try {
    const [a, b, c, d] = await Promise.all([
      calculate(64, 0.005, 0.05),
      calculate(8, 0.01, 0.03),
      calculateStep(100),
      calculate(8, 0.0025, 0.025),
    ]);
    assert.ok(ticks >= 3);
    for (const r of [a, b, d])
      assert.ok(delta(r.field, solve(r.n, r.dt, r.t).field) < 1e-10);
    assert.equal(c.field[0], 50);
  } finally {
    clearInterval(timer);
  }
});
