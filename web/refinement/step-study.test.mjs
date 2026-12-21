import { test } from "node:test";
import assert from "node:assert/strict";
import { studyGrids, solveStep, sweepStep } from "../step.ts";
import { stepGrids } from "../cases.ts";
import {
  profile,
  stepMetrics,
  measureStep,
  repeats,
  summaryCsv,
} from "./step-study.ts";
import { compareSection, rehearsal } from "./step-mock.mjs";

test("the full sweep retains old solutions, inlet balance, exact jump and X-X on all grids", () => {
  let previous;
  assert.deepEqual(studyGrids, [10, 20, 50, 100, 200, 500, 1000]);
  for (const n of studyGrids) {
    const a = sweepStep(n, new Float64Array(n * n).fill(NaN));
    const row = stepMetrics(n, a);
    if (stepGrids.includes(n)) {
      const old = solveStep(n);
      assert.deepEqual(old.field, Array.from(a));
      assert.deepEqual(
        old.section.map((v) => v.numerical),
        row.values,
      );
    } else assert.throws(() => solveStep(n)); // never persist a giant JSON via the original API
    for (let i = 0; i < n; i++) assert.ok(Math.abs(a[n * i + i] - 50) < 1e-11);
    assert.ok(row.residual < 1e-11 && row.symmetry < 1e-11);
    assert.ok(Math.abs(row.x50 - 0.5) < 1e-14);
    assert.ok(
      Math.abs(row.width_xx - Math.SQRT2 * (row.x10 - row.x90)) < 1e-14,
    );
    const score = compareSection(n, profile(n, a), row.values);
    assert.equal(score.vs_mko.max, 0);
    assert.ok(Math.abs(score.vs_exact.rmse - row.xx_rmse) < 1e-11);
    assert.equal(score.vs_exact.max, row.xx_max);
    if (previous)
      assert.ok(
        previous.field_rmse > row.field_rmse &&
          previous.width_x > row.width_x &&
          previous.field_max < row.field_max,
      );
    previous = row;
  }
  assert.throws(() => measureStep(10000));
  assert.throws(() => sweepStep(10, new Float64Array(10)));
  assert.throws(() =>
    compareSection(10, Array(100).fill(0), Array(10).fill(0)),
  );
});

test("measurement reports an actual median over separate batches", () => {
  const { row } = measureStep(20);
  assert.ok(row.batch > 1 && row.samples_ms.length === repeats && repeats >= 5);
  assert.equal(
    row.median_ms,
    row.samples_ms.toSorted((a, b) => a - b)[Math.floor(repeats / 2)],
  );
  assert.ok(summaryCsv([row]).includes(String(row.median_ms)));
});

test("one mock call per arm with terminal solver, separate clocks, no fake scores", async () => {
  const run = rehearsal();
  for (const n of studyGrids)
    for (const k of ["direct", "assisted"]) {
      const r = await run(n, k);
      assert.equal(r.status, "mock_ok");
      assert.equal(r.mode, "mock");
      assert.equal(r.observed, n);
      assert.equal(r.tool_called, k === "assisted");
      assert.ok(r.end_to_end_ms > 0);
      if (r.tool_called)
        assert.ok(r.sweep_ms >= 0 && r.sweep_ms <= r.end_to_end_ms);
      else assert.equal(r.sweep_ms, null);
      for (const key of ["values", "metrics", "raw", "reasoning_content"])
        assert.ok(!(key in r));
      await assert.rejects(run(n, k), /closed/);
    }
});
test("short arrays record observed count but remain closed and unscored", async () => {
  let calls = 0;
  const run = rehearsal(async (body) => {
    ++calls;
    assert.ok(!body.includes("PRIVATE"));
    return JSON.stringify({
      id: "test",
      model: "deepseek-flash",
      choices: [
        {
          finish_reason: "stop",
          message: {
            role: "assistant",
            content: JSON.stringify({ values: [117, 118, 119] }),
            reasoning_content: "PRIVATE",
          },
        },
      ],
    });
  });
  const trials = await Promise.allSettled([
    run(100, "direct"),
    run(100, "direct"),
  ]);
  assert.equal(calls, 1);
  assert.equal(trials[1].status, "rejected");
  const { value } = trials[0];
  assert.equal(value.observed, 3);
  assert.equal(value.status, "values_count");
  assert.doesNotMatch(JSON.stringify(value), /PRIVATE|\[117/);
  await assert.rejects(run(100, "direct"), /closed/);
});
