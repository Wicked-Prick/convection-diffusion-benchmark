// Local PostgreSQL test. All HTTP clients talk to loopback. The "live"
// control path uses only an in-process fake, never the configured provider.
import test from "node:test";
import assert from "node:assert/strict";
import { randomUUID } from "node:crypto";
import { once } from "node:events";
import { setTimeout as delay } from "node:timers/promises";
import { createApp } from "./api.mjs";
import { connect, migrate } from "./db.mjs";

const ids = ["step-8", "step-16", "step-64", "transport-16", "transport-64"];
const path = (id) => "/paired/" + id;
const forbidden =
  /discard-this|reasoning_content|__Host-hydro-session|x-hydro-csrf/i;

function client(server, mode) {
  const base = "http://127.0.0.1:" + server.address().port + "/api";
  const origin = process.env.HYDRO_ORIGIN;
  const post = (suffix, body, headers = {}) =>
    fetch(base + suffix, {
      method: "POST",
      headers: {
        origin,
        "content-type": "application/json",
        "sec-fetch-site": "same-origin",
        ...headers,
      },
      body: JSON.stringify(body),
      redirect: "error",
    });
  const issue = (suffix, h) =>
    post("/session", { action: "/api" + suffix, pageOrigin: origin }, h);
  async function ticket(suffix) {
    const res = await issue(suffix);
    assert.equal(res.status, 200);
    return {
      cookie: res.headers.get("set-cookie").split(";")[0],
      "x-hydro-csrf": (await res.json()).token,
    };
  }
  async function get(suffix) {
    const res = await fetch(base + suffix, { redirect: "error" });
    assert.equal(res.status, 200);
    if (suffix.startsWith("/paired/"))
      assert.match(res.headers.get("content-disposition"), /^attachment;/);
    const data = await res.text();
    assert.doesNotMatch(data, forbidden);
    return JSON.parse(data);
  }
  const body = (id) => ({ confirm: [mode, "paired-v1", id].join("-") });
  async function launch(id) {
    const res = await post(path(id), body(id), await ticket(path(id)));
    assert.doesNotMatch(await res.text(), forbidden);
    return res.status;
  }
  return { get, post, ticket, issue, body, launch };
}

test("paired-v1: CSRF, five mock exports, durable reservations and concurrent live exclusion", async () => {
  assert.equal(process.env.DEEPSEEK_MODE, "mock");
  assert.equal(process.env.HYDRO_PAIRED, "1");
  const schema = "paired_test_" + randomUUID().replaceAll("-", "");
  const admin = connect(process.env.DATABASE_URL);
  const db = connect(process.env.DATABASE_URL, [schema]);
  const servers = [];
  async function start(provider) {
    const server = createApp(db, provider);
    servers.push(server);
    server.listen(0, "127.0.0.1");
    await once(server, "listening");
    return client(server, provider.mode);
  }

  await admin.raw("create schema ??", [schema]);
  const gate = Promise.withResolvers();
  try {
    await migrate(db);
    const c = await start({ mode: "mock" });
    const catalog = await c.get("?case_id=pure_convection_step");
    assert.equal(catalog.mode, "off");
    assert.equal(catalog.pairedMode, "mock");
    assert.deepEqual((await c.get("/paired")).runs, []);
    const first = path(ids[0]),
      body = c.body(ids[0]);
    assert.equal((await c.issue(path("transport-8"))).status, 403);
    assert.equal(
      (await c.issue(first, { "sec-fetch-site": "cross-site" })).status,
      403,
    );
    assert.equal((await c.post(first, body)).status, 403);
    assert.equal(
      (await c.post(first, body, await c.ticket(path(ids[1])))).status,
      403,
    );
    const used = await c.ticket(first);
    assert.equal(
      (await c.post(first, { confirm: "live-paired-v1-step-8" }, used)).status,
      409,
    );
    assert.equal((await c.post(first, body, used)).status, 403);
    assert.equal(
      (await c.post(first, { ...body, n: 64 }, await c.ticket(first))).status,
      400,
    );
    for (const old of ["/runs", "/samples", "/hotspot/fields-v3/16/direct"])
      assert.equal((await c.post(old, {}, await c.ticket(old))).status, 403);
    assert.deepEqual(await db("paired_v1_runs"), []);

    assert.deepEqual(
      (await Promise.all([c.launch(ids[0]), c.launch(ids[0])])).sort(),
      [201, 409],
    );
    for (const id of ids.slice(1)) assert.equal(await c.launch(id), 201);
    await migrate(db);
    const again = await start({ mode: "mock" });
    const list = (await again.get("/paired")).runs;
    assert.equal(list.length, ids.length);
    for (const id of ids) {
      const row = await again.get(path(id));
      assert.deepEqual(
        row,
        list.find((r) => r.id === id),
      );
      assert.equal(row.status, "valid");
      assert.equal(row.mode, "mock");
      assert.equal(await again.launch(id), 409);
    }

    // The first fake call blocks to expose the cross-slot race. It times out;
    // the second fake call returns malformed data. Neither slot can be reused.
    let calls = 0;
    const fake = {
      mode: "live",
      async send() {
        if (++calls === 1) {
          await gate.promise;
          throw new DOMException("discard-this", "TimeoutError");
        }
        return Response.json({ choices: [], internal: "discard-this" });
      },
    };
    const live = await start(fake);
    assert.deepEqual((await live.get("/paired")).runs, []);
    assert.equal(await live.launch(ids[0]), 202);
    assert.equal((await live.get(path(ids[0]))).status, "pending");
    const restart = await start(fake);
    assert.equal(await restart.launch(ids[1]), 409);
    assert.equal(await restart.launch(ids[0]), 409);
    assert.equal(calls, 1);
    gate.resolve();
    for (const i of [0, 1]) {
      if (i === 1) assert.equal(await live.launch(ids[1]), 202);
      const p = path(ids[i]);
      let row = await restart.get(p);
      for (let j = 0; j < 100 && row.status === "pending"; j++) {
        await delay(20);
        row = await restart.get(p);
      }
      assert.equal(row.mode, "live");
      assert.equal(row.status, i === 0 ? "timeout" : "invalid");
      assert.equal(await restart.launch(ids[i]), 409);
    }
    assert.equal(calls, 2);
    const rows = await db("paired_v1_runs");
    assert.equal(rows.length, 7);
    assert.doesNotMatch(JSON.stringify(rows), forbidden);
  } finally {
    gate.resolve();
    for (const server of servers) {
      server.closeAllConnections();
      server.close();
    }
    await db.destroy();
    await admin.raw("drop schema ?? cascade", [schema]);
    await admin.destroy();
  }
});
