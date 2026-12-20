import test from "node:test";
import assert from "node:assert/strict";
import {
  encodeField,
  decodeField,
  fields,
  hash,
  metadata,
  validateFields,
} from "./field-reference.mjs";
import { fieldRequest } from "./field-protocol.mjs";
import { metrics, solveField } from "./field-solver.mjs";
import { reserveField } from "./field-runs.mjs";

test("three checked full fields, separate time refinement, no answers in either initial request", () => {
  let previous = 0;
  for (const d of fields()) {
    const { n, numerical, reference } = d;
    assert.equal(numerical.length, n * n);
    assert.ok(reference.every((v) => v > 0 && v < 0.44));
    assert.ok(numerical.every((v) => v >= 0 && v < 0.45));
    assert.deepEqual(solveField(n).numerical, numerical);
    assert.ok(d.residual < 1e-12 && d.dt * d.steps === 0.18);
    assert.ok(d.time_delta.rmse < d.metrics.rmse / 1000);
    const m = metrics(numerical, reference);
    assert.deepEqual(d.metrics, m);
    if (previous) assert.ok(Math.abs(Math.log2(previous / m.rmse) - 2) < 0.03);
    previous = m.rmse;
    const peak = numerical.indexOf(Math.max(...numerical));
    assert.ok(Math.abs(((peak % n) + 0.5) / n - 0.37625) < 1 / n);
    assert.ok(Math.abs((Math.floor(peak / n) + 0.5) / n - 0.49625) < 1 / n);
    for (const kind of ["direct", "assisted"]) {
      const body = JSON.stringify(fieldRequest(kind, n));
      for (const v of [...reference, ...numerical])
        if (v !== 0) assert.ok(!body.includes(String(v)));
    }
  }
  for (const bad of [15, 0, -1, "32", 1000])
    assert.throws(() => solveField(bad));
  const corrupted = structuredClone(fields());
  corrupted[1].reference.reverse();
  assert.throws(() => validateFields(corrupted));
});

test("Float64LE length, ordering, digest, finite values and metadata are checked", () => {
  for (const { n, numerical } of fields()) {
    const b = encodeField(numerical, n);
    assert.equal(b.length, metadata(n).expected_bytes);
    assert.equal(b.length, 8 * n * n);
    const digest = hash(b);
    assert.deepEqual(decodeField(b, n, digest), numerical);
    assert.equal(b.readDoubleLE(8 * (n + 1)), numerical[n + 1]);
    assert.throws(() => decodeField(b.subarray(8), n, digest));
    assert.throws(() => encodeField(numerical.slice(1), n));
    b[0] ^= 1;
    assert.throws(() => decodeField(b, n, digest));
    b.writeDoubleLE(Infinity, 0);
    assert.throws(() => decodeField(b, n, hash(b)));
  }
});

function memoryDb() {
  const rows = [];
  const db = () => ({
    insert(row) {
      return {
        onConflict: () => ({
          ignore: () => ({
            returning: async () => {
              if (rows.length) return [];
              rows.push(row);
              return [{ n: row.n }];
            },
          }),
        }),
      };
    },
    where: () => ({
      update: async (patch) => {
        Object.assign(rows[0], patch);
        return 1;
      },
    }),
  });
  return { rows, db };
}
test("failed computation stays distinct from transport and cannot reopen the slot", async () => {
  const { db, rows } = memoryDb();
  const mock = { mode: "mock", send: () => assert.fail("mock transport") };
  const job = await reserveField(db, mock, "assisted", 16, {
    solver: () => {
      throw Error("sensitive");
    },
  });
  assert.equal((await job.completion).status, "solver_error");
  assert.equal(rows[0].tool_called, true);
  assert.equal(JSON.parse(rows[0].calls)[0].status, "valid");
  assert.doesNotMatch(JSON.stringify(rows), /sensitive|result_bytes|metrics/);
  assert.equal(await reserveField(db, mock, "assisted", 16), null);
});
test("timeouts, HTTP errors and missing replies consume the one request", async () => {
  for (const [status, send] of [
    [
      "timeout",
      (_, signal) =>
        new Promise((resolve, reject) => {
          const timer = setTimeout(resolve, 500);
          signal.addEventListener("abort", () => {
            clearTimeout(timer);
            reject(signal.reason);
          });
        }),
    ],
    [
      "network",
      () => {
        throw Error("sensitive");
      },
    ],
    ["http", () => new Response("sensitive", { status: 429 })],
  ]) {
    const { rows, db } = memoryDb();
    let count = 0;
    const fake = {
      mode: "live",
      send: (...args) => {
        count++;
        return send(...args);
      },
    };
    const job = await reserveField(db, fake, "direct", 16, { timeoutMs: 25 });
    assert.equal((await job.completion).status, status);
    assert.equal(await reserveField(db, fake, "direct", 16), null);
    assert.equal(count, 1);
    assert.doesNotMatch(JSON.stringify(rows), /sensitive|result_bytes|metrics/);
  }
});
