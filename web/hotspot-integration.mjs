// Run inside an isolated local hotspot-mock deployment, never in production.
// HTTP, database and action tickets are real; the provider is entirely local.
import assert from "node:assert/strict";
import { randomUUID } from "node:crypto";
import { once } from "node:events";
import test from "node:test";
import { connect, migrate } from "./db.mjs";
import { createApp } from "./api.mjs";
import { reference } from "./hotspot/reference.mjs";
import { attemptHotspot, exportValues } from "./hotspot/runs.mjs";
async function isolated(run) {
  assert.equal(process.env.HYDRO_HOTSPOT, "1");
  assert.equal(process.env.DEEPSEEK_MODE, "mock");
  assert.ok(!process.env.DEEPSEEK_API_KEY);
  const schema = "hotspot_test_" + randomUUID().replaceAll("-", "");
  const admin = connect(process.env.DATABASE_URL);
  const db = connect(process.env.DATABASE_URL, [schema]);
  await admin.raw("create schema ??", [schema]);
  try {
    await migrate(db);
    await migrate(db);
    await run(db);
  } finally {
    await db.destroy();
    await admin.raw("drop schema ?? cascade", [schema]);
    await admin.destroy();
  }
}
test("hotspot: same-site action tickets, durable audit, independent atomic slots", () =>
  isolated(async (db) => {
    const page = process.env.HYDRO_ORIGIN;
    const data = reference();
    const bodies = [],
      audit = [];
    const fake = {
      mode: "live",
      send: async (body) => {
        const r = JSON.parse(body);
        bodies.push(r);
        const kind = r.tools || r.messages.length > 2 ? "assisted" : "direct";
        const row = await db("hotspot_values_runs")
          .where({ kind, mode: "live" })
          .first();
        audit.push([
          row.status,
          row.calls.length,
          row.calls.at(-1).status,
          row.tool_called,
        ]);
        const message = r.tools
          ? {
              tool_calls: [
                {
                  id: "call_fixed",
                  type: "function",
                  function: { name: "read_hotspot_v1", arguments: "{}" },
                },
              ],
            }
          : {
              content: JSON.stringify({
                values:
                  r.messages.length > 2
                    ? JSON.parse(r.messages[3].content).values
                    : Array(16).fill(0.17),
              }),
            };
        return Response.json({
          model: "deepseek-flash",
          id: "id-" + bodies.length,
          usage: { total_tokens: 42 },
          choices: [
            {
              finish_reason: r.tools ? "tool_calls" : "stop",
              message: {
                role: "assistant",
                reasoning_content: "private-field",
                ...message,
              },
            },
          ],
        });
      },
    };
    const servers = [];
    try {
      const start = async (provider = fake) => {
        const srv = createApp(db, provider);
        servers.push(srv);
        srv.listen(0, "127.0.0.1");
        await once(srv, "listening");
        return "http://127.0.0.1:" + srv.address().port + "/api";
      };
      let base = await start();
      const get = async (path) => (await fetch(base + path)).json();
      const post = (path, body, h = {}) =>
        fetch(base + path, {
          method: "POST",
          headers: {
            "content-type": "application/json",
            origin: page,
            "sec-fetch-site": "same-origin",
            ...h,
          },
          body: JSON.stringify(body),
        });
      async function ticket(path) {
        const r = await post("/session", {
          pageOrigin: page,
          action: "/api" + path,
        });
        assert.equal(r.status, 200);
        return {
          cookie: r.headers.get("set-cookie").split(";")[0],
          "x-hydro-csrf": (await r.json()).token,
        };
      }
      const direct = "/hotspot/values-v2/direct",
        assisted = "/hotspot/values-v2/assisted";
      const fields = (path, mode = "live") => ({
        confirm:
          mode + "-" + data.case_id + "-values-v2-" + path.split("/").at(-1),
      });
      const launch = async (path, extra = {}) =>
        post(path, { ...fields(path), ...extra }, await ticket(path));
      // Seed both historical reservations as closed, in the same mode. Never copy them into v2.
      const legacy = ["direct", "assisted"].map((kind) => ({
        kind,
        mode: "live",
        status: "invalid",
        request: { legacy: true },
        calls: JSON.stringify([{ step: 1, status: "invalid", http: 200 }]),
        reference_sha256: "0".repeat(64),
      }));
      await db("hotspot_runs").insert(legacy);
      const previous = await db("hotspot_runs").orderBy("kind");
      await migrate(db);
      assert.equal((await get("/hotspot")).protocol, "values-v2");
      assert.equal((await get("/hotspot")).archive.length, 2);
      for (const { kind } of legacy) {
        const old = "/hotspot/" + kind;
        const archived = await get(old);
        assert.deepEqual(archived.request, { legacy: true });
        assert.equal(archived.protocol, undefined);
        assert.equal(
          (await post("/session", { pageOrigin: page, action: "/api" + old }))
            .status,
          403,
        );
        assert.equal(
          (
            await post(
              old,
              { case_id: data.case_id, confirm: "live-hotspot-v1-" + kind },
              await ticket(direct),
            )
          ).status,
          403,
        );
        assert.equal(
          (await fetch(base + "/hotspot/values-v2/" + kind)).status,
          404,
        );
      }
      assert.equal(
        (await launch(direct, { case_id: data.case_id })).status,
        400,
      );
      assert.equal(
        (await launch(direct, { confirm: "live-hotspot-v1-direct" })).status,
        409,
      );
      assert.equal((await get("")).mode, "off");
      assert.deepEqual((await get("/hotspot")).runs, []);
      assert.equal((await post(direct, fields(direct))).status, 403);
      assert.equal(
        (
          await post(
            "/session",
            { pageOrigin: page, action: "/api" + direct },
            { "sec-fetch-site": "cross-site" },
          )
        ).status,
        403,
      );
      assert.equal(
        (
          await post(direct, fields(direct), {
            ...(await ticket(direct)),
            origin: "https://wrong.invalid",
          })
        ).status,
        403,
      );
      assert.equal(
        (await post(direct, fields(direct), await ticket(assisted))).status,
        403,
      );
      assert.equal(
        (await post("/runs", {}, await ticket("/runs"))).status,
        403,
      );
      assert.equal(
        (await post("/samples", {}, await ticket("/samples"))).status,
        403,
      );
      assert.equal((await launch(direct, { points: [] })).status, 400);
      assert.equal(
        (await launch(assisted, { confirm: fields(direct).confirm })).status,
        409,
      );
      assert.equal(
        (await launch(direct, { confirm: fields(direct, "mock").confirm }))
          .status,
        409,
      );
      assert.equal(bodies.length, 0);
      const concurrent = await Promise.all(
        Array.from({ length: 6 }, () => launch(direct)),
      );
      assert.deepEqual(
        concurrent.map((r) => r.status).sort(),
        [201, 409, 409, 409, 409, 409],
      );
      const token = await ticket(assisted);
      assert.equal((await post(assisted, fields(assisted), token)).status, 201);
      assert.equal((await post(assisted, fields(assisted), token)).status, 403);
      assert.equal(bodies.length, 3);
      assert.deepEqual(audit, [
        ["pending", 1, "pending", false],
        ["pending", 1, "pending", false],
        ["pending", 2, "pending", true],
      ]);
      assert.deepEqual(bodies[0].messages, bodies[1].messages);
      for (const request of bodies.slice(0, 2))
        data.values.forEach((x) =>
          assert.ok(!JSON.stringify(request).includes(String(x))),
        );
      assert.deepEqual(
        JSON.parse(bodies[2].messages[3].content).values,
        data.values,
      );
      assert.ok(!bodies[2].tools);
      const result = await get(assisted),
        solo = await get(direct);
      assert.equal(result.metrics.max, 0);
      for (const r of [solo, result]) {
        assert.equal(r.protocol, "values-v2");
        assert.equal(r.case_id, data.case_id);
        assert.equal(r.reference_matches, true);
        assert.deepEqual(r.points, data.points);
        assert.deepEqual(Object.keys(r.result), ["values"]);
        assert.equal(r.comparison.length, 16);
        for (const [i, [x, y]] of data.points.entries()) {
          assert.deepEqual(r.comparison[i], {
            point: i + 1,
            x,
            y,
            numerical: data.values[i],
            model_value: r.result.values[i],
            absolute_error: Math.abs(r.result.values[i] - data.values[i]),
          });
        }
        const stale = exportValues(
          { ...r, reference_sha256: "f".repeat(64) },
          data,
        );
        assert.equal(stale.reference_matches, false);
        assert.equal(stale.comparison, null);
      }
      assert.equal(
        (await fetch(base + direct)).headers.get("content-disposition"),
        'attachment; filename="hotspot-v1-values-v2-live-direct.json"',
      );
      assert.deepEqual(await db("hotspot_runs").orderBy("kind"), previous);
      assert.equal(result.calls.length, 2);
      assert.ok(
        result.tool_called && !solo.tool_called && solo.metrics.rmse > 0,
      );
      assert.equal(result.calls[0].tool_call_id, "call_fixed");
      assert.doesNotMatch(
        JSON.stringify([result, solo]),
        /private-field|reasoning_content/,
      );
      assert.doesNotMatch(
        JSON.stringify(await db("hotspot_values_runs").select("*")),
        /private-field|reasoning_content/,
      );
      base = await start();
      assert.equal((await launch(assisted)).status, 409);
      assert.equal((await get("/hotspot")).runs.length, 2);
      base = await start({
        mode: "mock",
        send: () => {
          throw Error("mock must never send");
        },
      });
      assert.deepEqual((await get("/hotspot")).runs, []);
      assert.equal(
        (await launch(assisted, fields(assisted, "mock"))).status,
        201,
      );
      const mock = await get(assisted);
      assert.equal(mock.mode, "mock");
      assert.equal(mock.status, "valid");
      assert.equal(mock.metrics, null);
      assert.equal(mock.result, null);
      assert.equal(mock.comparison, null);
      assert.deepEqual((await get("/hotspot")).archive, []);
      assert.equal((await fetch(base + "/hotspot/assisted")).status, 404);
      assert.equal(bodies.length, 3);
      assert.equal((await db("runs")).length, 0);
      assert.equal((await db("sample_runs")).length, 0);
    } finally {
      for (const srv of servers) {
        srv.closeAllConnections();
        srv.close();
      }
    }
  }));
test("hotspot: timeout consumes a reservation", () =>
  isolated(async (db) => {
    let count = 0;
    const stalled = {
      mode: "live",
      send: async (_, signal) => {
        count++;
        return new Promise((_, reject) =>
          signal.addEventListener("abort", () => reject(signal.reason)),
        );
      },
    };
    assert.equal(
      (await attemptHotspot(db, stalled, "direct", reference().values, 30))
        .status,
      "timeout",
    );
    assert.equal(
      await attemptHotspot(db, stalled, "direct", reference().values),
      null,
    );
    assert.equal(count, 1);
  }));

test("hotspot: PostgreSQL retains only the failure category and keeps legacy slots closed", () =>
  isolated(async (db) => {
    const values = reference().values;
    const rows = () => db("hotspot_runs").orderBy("kind");
    const legacy = {
      mode: "live",
      kind: "assisted",
      status: "invalid",
      request: {},
      calls: JSON.stringify([{ step: 1, status: "invalid", http: 200 }]),
      reference_sha256: "0".repeat(64),
    };
    await db("hotspot_runs").insert(legacy);
    const [before] = await rows();
    let count = 0;
    const fake = {
      mode: "live",
      send: async () => {
        count++;
        return Response.json({
          model: "deepseek-flash",
          id: "offline-test",
          choices: [
            {
              finish_reason: "stop",
              message: {
                role: "assistant",
                reasoning_content: "discard-me-private",
                content: JSON.stringify({
                  values: [0],
                  method_summary: { check: "discard-me-answer" },
                }),
              },
            },
          ],
        });
      },
    };
    assert.equal(
      (await attemptHotspot(db, fake, "direct", values)).status,
      "invalid",
    );
    assert.equal(await attemptHotspot(db, fake, "direct", values), null);
    assert.equal(count, 1);
    const [old] = await rows();
    const [current] = await db("hotspot_values_runs");
    assert.deepEqual(old, before);
    assert.equal(current.calls[0].validation_error, "values_count");
    assert.equal(current.result, null);
    assert.equal(current.metrics, null);
    assert.doesNotMatch(
      JSON.stringify(current),
      /discard-me|reasoning_content/,
    );
  }));
