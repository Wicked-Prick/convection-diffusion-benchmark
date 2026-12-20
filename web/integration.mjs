// Run inside the web service. Only a fresh, random test schema is used.
import test from "node:test";
import assert from "node:assert/strict";
import { randomUUID } from "node:crypto";
import { once } from "node:events";
import { connect, migrate } from "./db.mjs";
import { createApp } from "./api.mjs";
import { serializeRequest } from "./prompt.mjs";
import { liveProvider, attempt } from "./series.mjs";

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
      usage: { total_tokens: 12 },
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
