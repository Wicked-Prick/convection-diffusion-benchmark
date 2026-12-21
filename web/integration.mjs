// Run inside the web service. Only a fresh, random test schema is used.
import test from "node:test";
import assert from "node:assert/strict";
import { randomUUID } from "node:crypto";
import { once } from "node:events";
import { connect, migrate } from "./db.mjs";
import { createApp } from "./api.mjs";
import { serializeRequest } from "./prompt.mjs";
import { liveProvider, attempt } from "./series.mjs";

import { readFile } from "node:fs/promises";
import { STEP, TRANSPORT } from "./cases.ts";

import { order } from "./field.ts";

test("concurrent clients, failures, restart and nine live reservations with fake transport", async () => {
  const schema = "hydro_test_" + randomUUID().replaceAll("-", "");
  const admin = connect(process.env.DATABASE_URL);
  const db = connect(process.env.DATABASE_URL, [schema]);
  let calls = 0;
  const key = "fake-secret-marker";
  const provider = liveProvider(key, async (url, { body, headers, signal }) => {
    assert.equal(headers.Authorization, "Bearer " + key);
    assert.equal(body, serializeRequest(++calls));
    if (calls === 2) return new Response(key, { status: 429 });
    if (calls === 3) throw Error("offline");
    if (calls === 4)
      return Response.json({ choices: [{ finish_reason: "length" }] });
    if (calls === 5)
      return new Promise((_, reject) =>
        signal.addEventListener("abort", () => reject(signal.reason)),
      );
    return Response.json({
      model: "fixture",
      system_fingerprint: "fp",
      usage: { prompt_tokens: 7, completion_tokens: 5, total_tokens: 12 },
      choices: [
        {
          finish_reason: "stop",
          message: { content: JSON.stringify({ values: Array(64).fill(0) }) },
        },
      ],
    });
  });
  const server = createApp(db, provider);
  await admin.raw("create schema ??", [schema]);
  try {
    await migrate(db);
    server.listen(0, "127.0.0.1");
    await once(server, "listening");
    const origin = "http://127.0.0.1:" + server.address().port;
    const post = (slot, extra = {}, from = origin) =>
      fetch(origin + "/api/runs", {
        method: "POST",
        headers: { "Content-Type": "application/json", Origin: from },
        body: JSON.stringify({ slot, confirm: "live-" + slot, ...extra }),
      });
    for (const slot of [0, 10, 1.1, "1"])
      assert.equal((await post(slot)).status, 400);
    assert.equal((await post(1, { confirm: "mock-1" })).status, 409);
    assert.equal((await post(1, { field: [1] })).status, 400);
    assert.equal((await post(1, {}, "http://example.invalid")).status, 403);
    assert.equal(calls, 0);
    const responses = await Promise.all(
      Array.from({ length: 8 }, () => post(1)),
    );
    assert.equal(responses.filter((r) => r.status === 201).length, 1);
    assert.equal(responses.filter((r) => r.status === 409).length, 7);
    for (let i = 2; i <= 9; i++) {
      if (i === 5) await attempt(db, provider, i, 15);
      else assert.equal((await post(i)).status, 201);
    }
    await migrate(db);
    for (let i = 1; i <= 9; i++) assert.equal((await post(i)).status, 409);
    const index = await (await fetch(origin + "/api")).json();
    assert.equal(index.total, 3);
    assert.deepEqual(
      index.runs.map((r) => r.status),
      [
        "valid",
        "http",
        "network",
        "invalid",
        "timeout",
        "valid",
        "valid",
        "valid",
        "valid",
      ],
    );
    const detail = await (
      await fetch(origin + "/api/" + index.runs[0].experiment)
    ).json();
    assert.equal(detail.runs.length, 3);
    const view = await (
      await fetch(origin + "/api/" + detail.id + "?format=field-v1")
    ).json();
    const native = view.result.solution;
    const model = view.runs[0].solution;
    for (const sol of [native, model]) {
      assert.equal(sol.status, "valid");
      assert.equal(sol.values.length, sol.nx * sol.ny);
      assert.equal(sol.order, order);
      assert.ok(sol.duration_ms >= 0);
      assert.equal(sol.t, 0.05);
    }
    assert.equal(native.source, "powerlaw-native");
    assert.equal(model.source, "deepseek");
    assert.equal(model.inputTokens, 7);
    assert.equal(model.outputTokens, 5);
    assert.ok(!("inputTokens" in native));
    assert.deepEqual(model.values, Array(64).fill(0));
    assert.deepEqual(native.values, detail.result.field);
    for (const rejected of view.runs.slice(1)) {
      assert.ok(rejected.solution.reason);
      assert.ok(!("values" in rejected.solution));
    }
    assert.ok(!JSON.stringify(view).includes("raw"));
    const failed = await (
      await fetch(
        origin + "/api/" + index.runs[3].experiment + "?format=field-v1",
      )
    ).json();
    assert.equal(failed.runs[0].solution.reason, "incomplete");
    assert.ok(!("values" in failed.runs[0].solution));
    assert.equal(detail.runs[0].metadata.usage.total_tokens, 12);
    assert.equal(detail.runs[1].http, 429);
    assert.ok(!JSON.stringify(detail).includes(key));
    assert.equal(calls, 9);
    const mock = await attempt(
      db,
      { mode: "mock", send: async () => new Response("") },
      1,
    );
    assert.equal(mock.status, "invalid");
    assert.notEqual(mock.experiment, detail.id);
    assert.equal(calls, 9);
  } finally {
    server.close();
    await db.destroy();
    await admin.raw("drop schema ?? cascade", [schema]);
    await admin.destroy();
  }
});

test("migrate historical runs, isolate step records and reject step requests before reservation", async () => {
  const schema = "hydro_test_" + randomUUID().replaceAll("-", "");
  const admin = connect(process.env.DATABASE_URL);
  const db = connect(process.env.DATABASE_URL, [schema]);
  let calls = 0;
  const server = createApp(db, {
    mode: "mock",
    send: async () => {
      calls++;
      throw Error("Unexpected transport");
    },
  });
  await admin.raw("create schema ??", [schema]);
  try {
    // Start with an actual §3.2 row and consumed slot under the previous schema.
    await db.raw(
      "create table schema_versions(name text primary key, applied timestamptz default now())",
    );
    for (const name of ["001-history.sql", "002-slots.sql"]) {
      await db.raw(
        await readFile(
          new URL("./migrations/" + name, import.meta.url),
          "utf8",
        ),
      );
      await db("schema_versions").insert({ name });
    }
    // Legacy JSONB fixture, deliberately missing provenance and duration.
    const result = { n: 8, dt: 0.005, t: 0.05, field: Array(64).fill(0.25) };
    const [old] = await db("experiments")
      .insert({ n: 8, dt: 0.005, t: 0.05, result })
      .returning("id");
    await db("runs").insert({
      experiment: old.id,
      slot: 1,
      mode: "mock",
      request: {},
      status: "pending",
    });
    await migrate(db);
    server.listen(0, "127.0.0.1");
    await once(server, "listening");
    const api = "http://127.0.0.1:" + server.address().port + "/api";
    const post = (path, data) =>
      fetch(api + path, {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(data),
      });
    const get = async (path) => (await fetch(api + path)).json();
    for (const data of [
      { case_id: STEP, n: 8 },
      { case_id: STEP, n: 10, t: 10, dt: 0.001 },
      { case_id: "unknown", n: 10 },
      { n: 10 },
      { case_id: TRANSPORT, n: 10 },
    ])
      assert.equal((await post("", data)).status, 400);
    assert.equal(
      (await post("/runs", { case_id: STEP, slot: 2, confirm: "mock-2" }))
        .status,
      400,
    );
    assert.equal(
      (await post("/runs?case_id=" + STEP, { slot: 2, confirm: "mock-2" }))
        .status,
      400,
    );
    assert.equal(
      (await post("/runs", { case_id: TRANSPORT, slot: 1, confirm: "mock-1" }))
        .status,
      409,
    );
    const response = await post("", { case_id: STEP, n: 10 });
    assert.equal(response.status, 201);
    const { id } = await response.json();
    const record = await get("/" + id + "?case_id=" + STEP);
    assert.equal(record.case_id, STEP);
    assert.equal(record.result.field.length, 100);
    assert.equal(record.result.fieldMeta.source, "powerlaw-native");
    assert.equal(record.result.field[0], 50);
    const legacy = await get("/" + old.id + "?format=field-v1");
    assert.equal(legacy.result.solution.source, "legacy");
    assert.equal(legacy.result.solution.duration_ms, null);
    assert.deepEqual(legacy.result.solution.values, result.field);
    assert.equal(record.t, null);
    assert.equal(record.dt, null);
    await assert.rejects(
      db("runs").insert({
        experiment: id,
        slot: 2,
        mode: "mock",
        request: {},
        status: "pending",
      }),
      { code: "23503" },
    );
    const steps = await get("?case_id=" + STEP);
    assert.equal(steps.total, 1);
    assert.deepEqual(steps.runs, []);
    assert.equal(steps.mode, "off");
    assert.equal(
      (await fetch(api + "/" + old.id + "?case_id=" + STEP)).status,
      404,
    );
    const original = await get("");
    assert.equal(original.total, 1);
    assert.equal(original.items[0].case_id, TRANSPORT);
    assert.equal(original.runs.length, 1);
    assert.equal(original.runs[0].slot, 1);
    assert.deepEqual((await get("/" + old.id)).result, result);
    assert.equal((await post("", { n: 16, t: 0.25, dt: 0.005 })).status, 201);
    assert.equal(calls, 0);
  } finally {
    server.close();
    await db.destroy();
    await admin.raw("drop schema ?? cascade", [schema]);
    await admin.destroy();
  }
});
