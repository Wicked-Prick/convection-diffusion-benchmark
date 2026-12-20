import test from "node:test";
import assert from "node:assert/strict";
import { solve } from "./solver.mjs";
import { reference, validateStudy } from "./reference.mjs";
import { hotspotRequest } from "./protocol.mjs";
import { readFileSync } from "node:fs";

test("fixed physical case, peak decay, centroid, conservation and zero walls", () => {
  const r = solve(100, 360);
  assert.equal(r.initial.peak, 1);
  assert.ok(r.min >= 0 && r.max <= 1 && r.peak < 0.44 && r.peak > 0.42);
  assert.ok(r.residual < 1e-12);
  assert.ok(r.mass < r.initial.mass && r.mass > r.initial.mass * 0.999);
  assert.ok(Math.abs(r.cx - 0.3952) < 1e-5 && Math.abs(r.cy - 0.496) < 1e-5);
  for (let j = 0; j <= 100; j++)
    for (const p of [j, 10100 + j, 101 * j, 101 * j + 100])
      assert.equal(r.field[p], 0);
  assert.throws(() => solve(125, 0));
});

test("offline study: independent h and dt refinement, observed order and nodal sampling", () => {
  const r = reference();
  assert.equal(r.comparisons.length, 7);
  assert.equal(r.points.length, 16);
  assert.equal(r.profile.length, 801);
  assert.ok(
    r.comparisons
      .filter((x) => x.order !== null)
      .every((x) => Math.abs(x.order - 2) < 0.01),
  );
  assert.ok(Math.max(...r.uncertainty) < 2e-5);
  assert.ok(Math.max(...r.alternate) < 6e-5);
  assert.ok(r.residual < 1e-12 && r.peak < 0.432 && r.peak > 0.431);
  assert.throws(() => validateStudy({ ...r, values: [...r.values].reverse() }));
  assert.throws(() =>
    validateStudy({ ...r, field: r.field.map((row) => row.map(() => 0)) }),
  );
  const rows = JSON.parse(
    readFileSync(new URL("./output/convergence.json", import.meta.url)),
  );
  assert.equal(rows.length, 8);
  for (const row of rows) {
    assert.ok(row.min >= -1e-12 && row.max <= 1 && row.residual < 1e-12);
    assert.ok(row.mass < row.initial.mass);
    assert.ok(row.values.every(Number.isFinite));
  }
  for (const kind of ["direct", "assisted"]) {
    const body = JSON.stringify(hotspotRequest(kind));
    for (const value of r.values) assert.ok(!body.includes(String(value)));
    assert.ok(!body.includes(JSON.stringify(r.profile)));
  }
});
