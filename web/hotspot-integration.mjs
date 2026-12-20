// Run only inside a local hotspot-mock deployment. The HTTP server, tickets
// and PostgreSQL are real; every provider response below is local test data.
import assert from "node:assert/strict";
import { createHash, randomUUID } from "node:crypto";
import { once } from "node:events";
import { setTimeout as delay } from "node:timers/promises";
import test from "node:test";
import { connect, migrate } from "./db.mjs";
import { createApp } from "./api.mjs";

const grids = [16, 32, 64];
const kinds = ["direct", "assisted"];
const pathFor = (n, kind) => `/hotspot/fields-v3/${n}/${kind}`;
const confirm = (n, kind, mode = "live") =>
  [mode, "hotspot-v1", "fields-v3", n, kind].join("-");
const privateData =
  /discard-me|reasoning_content|x-hydro-csrf|__Host-hydro-session/i;

async function isolated(run) {
  assert.equal(process.env.HYDRO_HOTSPOT, "1");
  assert.equal(process.env.DEEPSEEK_MODE, "mock");
  assert.ok(!process.env.DEEPSEEK_API_KEY);
  const schema = "hotspot_test_" + randomUUID().replaceAll("-", "");
  const admin = connect(process.env.DATABASE_URL);
  const db = connect(process.env.DATABASE_URL, [schema]);
  const servers = [];
  await admin.raw("create schema ??", [schema]);
  try {
    await migrate(db);
    await run(db, async (provider) => {
      const srv = createApp(db, provider);
      servers.push(srv);
      srv.listen(0, "127.0.0.1");
      await once(srv, "listening");
      return client(
        "http://127.0.0.1:" + srv.address().port + "/api",
        provider.mode,
      );
    });
  } finally {
    for (const srv of servers) {
      srv.closeAllConnections();
      srv.close();
    }
    await db.destroy();
    await admin.raw("drop schema ?? cascade", [schema]);
    await admin.destroy();
  }
}

function client(base, mode) {
  const page = process.env.HYDRO_ORIGIN;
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
  const session = (path, h) =>
    post("/session", { pageOrigin: page, action: "/api" + path }, h);
  async function ticket(path) {
    const r = await session(path);
    assert.equal(r.status, 200, path);
    return {
      cookie: r.headers.get("set-cookie").split(";")[0],
      "x-hydro-csrf": (await r.json()).token,
    };
  }
  async function get(path) {
    const r = await fetch(base + path);
    assert.equal(r.status, 200, path);
    const text = await r.text();
    assert.doesNotMatch(text, privateData);
    return JSON.parse(text);
  }
  async function launch(n, kind, extra = {}) {
    const path = pathFor(n, kind);
    const r = await post(
      path,
      { confirm: confirm(n, kind, mode), ...extra },
      await ticket(path),
    );
    assert.doesNotMatch(await r.text(), privateData);
    return r.status;
  }
  async function settled(n, kind) {
    const path = pathFor(n, kind);
    for (let i = 0; i < 200; i++) {
      const row = await get(path);
      if (row.status !== "pending") return row;
      await delay(25);
    }
    assert.fail("Still pending: " + path);
  }
  return {
    get,
    post,
    session,
    ticket,
    launch,
    settled,
    missing: async (path) =>
      assert.equal((await fetch(base + path)).status, 404),
  };
}

const synthetic = (n) =>
  Array.from({ length: n * n }, (_, i) => (i + 0.5) / (n * n));
function response(fields, reason = "stop") {
  return Response.json({
    id: "offline-" + randomUUID(),
    model: "deepseek-flash",
    usage: { total_tokens: 42, extra: "discard-me-usage" },
    choices: [
      {
        finish_reason: reason,
        message: {
          role: "assistant",
          reasoning_content: "discard-me-reasoning",
          ...fields,
        },
      },
    ],
  });
}

async function legacySnapshot(db) {
  return Promise.all(
    ["hotspot_runs", "hotspot_values_runs", "runs", "sample_runs"].map(
      (table) =>
        db(table).orderBy(table.startsWith("hotspot") ? "kind" : "mode"),
    ),
  );
}

async function seedArchives(db) {
  for (const table of ["hotspot_runs", "hotspot_values_runs"]) {
    await db(table).insert(
      kinds.map((kind) => ({
        kind,
        mode: "live",
        status: "invalid",
        request: { legacy: table },
        calls: JSON.stringify([{ step: 1, status: "invalid", http: 200 }]),
        reference_sha256: "0".repeat(64),
      })),
    );
  }
  const [exp] = await db("experiments")
    .insert({ n: 8, t: 0.05, dt: 0.005, result: {} })
    .returning("id");
  await db("runs").insert({
    experiment: exp.id,
    mode: "live",
    slot: 1,
    status: "invalid",
    request: {},
  });
  await db("sample_runs").insert({
    mode: "live",
    sample_id: "step-xx-n10",
    status: "invalid",
    request: {},
  });
}

async function checkGuards(c) {
  const path = pathFor(16, "direct");
  const body = { confirm: confirm(16, "direct") };
  for (const kind of kinds)
    for (const old of ["/hotspot/" + kind, "/hotspot/values-v2/" + kind]) {
      const saved = await c.get(old);
      const v2 = old.includes("values-v2");
      assert.deepEqual(saved.request, {
        legacy: v2 ? "hotspot_values_runs" : "hotspot_runs",
      });
      assert.equal(saved.kind, kind);
      assert.equal(saved.protocol, v2 ? "values-v2" : undefined);
      assert.equal((await c.session(old)).status, 403);
      assert.equal((await c.post(old, body, await c.ticket(path))).status, 403);
    }
  assert.equal((await c.post(path, body)).status, 403);
  assert.equal(
    (await c.session(path, { "sec-fetch-site": "cross-site" })).status,
    403,
  );
  assert.equal((await c.session(pathFor(8, "direct"))).status, 403);
  assert.equal(
    (
      await c.post(path, body, {
        ...(await c.ticket(path)),
        origin: "https://wrong.invalid",
      })
    ).status,
    403,
  );
  for (const other of [pathFor(16, "assisted"), pathFor(32, "direct")])
    assert.equal((await c.post(path, body, await c.ticket(other))).status, 403);
  for (const old of ["/runs", "/samples"])
    assert.equal((await c.post(old, {}, await c.ticket(old))).status, 403);
  assert.equal(await c.launch(16, "direct", { points: [] }), 400);
  for (const wrong of [
    "live-hotspot-v1-values-v2-direct",
    confirm(16, "direct", "mock"),
    confirm(32, "direct"),
    confirm(16, "assisted"),
  ])
    assert.equal(await c.launch(16, "direct", { confirm: wrong }), 409);
  const token = await c.ticket(path);
  assert.equal((await c.post(path, { confirm: "stale" }, token)).status, 409);
  assert.equal((await c.post(path, body, token)).status, 403);
}

function checkField(row, kind, field) {
  const { n, reference, numerical } = field;
  assert.equal(row.n, n);
  assert.equal(row.kind, kind);
  assert.equal(row.protocol, "fields-v3");
  assert.equal(row.status, "valid");
  assert.equal(row.mode, "live");
  assert.equal(row.reference_matches, true);
  assert.deepEqual(row.reference, reference);
  assert.equal(row.stored_bytes, 8 * n * n);
  assert.ok(!Object.hasOwn(row, "result_bytes"));
  assert.equal(row.calls.length, 1);
  assert.equal(row.calls[0].http, 200);
  assert.equal(row.calls[0].usage.total_tokens, 42);
  const assisted = kind === "assisted";
  assert.equal(row.source, assisted ? "solver" : "model");
  assert.equal(row.tool_called, assisted);
  if (assisted) {
    assert.ok(row.calculation_id);
    assert.equal(row.calls[0].tool_call_id, "call_" + n);
  } else assert.equal(row.calculation_id, null);
  const values = assisted ? numerical : synthetic(n);
  assert.equal(values.length, n * n);
  assert.equal(reference.length, n * n);
  assert.deepEqual(row.result, { values });
  // Independent sum of squares and maximum using every cell, not a profile.
  const errors = values.map((v, i) => Math.abs(v - reference[i]));
  assert.deepEqual(row.absolute_errors, errors);
  const rmse = Math.sqrt(errors.reduce((a, e) => a + e * e, 0) / errors.length);
  assert.ok(Math.abs(row.metrics.rmse - rmse) < 1e-12);
  assert.equal(row.metrics.max, Math.max(...errors));
}

test("fields-v3: six single requests, protected reservations, full exports and read-only archives", () =>
  isolated(async (db, start) => {
    await seedArchives(db);
    const previous = await legacySnapshot(db);
    await migrate(db);
    const audit = [];
    const fake = {
      mode: "live",
      send: async (body) => {
        const request = JSON.parse(body);
        const n = Number(
          /N=(16|32|64)\b/.exec(request.messages[1].content)?.[1],
        );
        const kind = request.tools ? "assisted" : "direct";
        const before = await db("hotspot_field_runs")
          .where({ mode: "live", kind, n })
          .first();
        audit.push({ request, n, kind, before });
        if (kind === "direct")
          return response({
            content: JSON.stringify({
              values: synthetic(n),
              case_id: "discard-me-extra",
              metrics: { rmse: 0 },
            }),
          });
        return response(
          {
            tool_calls: [
              {
                type: "function",
                id: "call_" + n,
                function: { name: "solve_hotspot_n" + n, arguments: "{}" },
              },
            ],
          },
          "tool_calls",
        );
      },
    };
    const c = await start(fake);
    const index = await c.get("/hotspot");
    assert.equal(index.protocol, "fields-v3");
    assert.equal(index.mode, "live");
    assert.deepEqual(
      index.fields.map((f) => f.n),
      grids,
    );
    assert.equal(index.archive.length, 2);
    assert.equal(index.valuesArchive.length, 2);
    assert.deepEqual(index.runs, []);
    assert.equal((await c.get("")).mode, "off");
    await checkGuards(c);
    assert.equal(audit.length, 0);
    assert.deepEqual(await db("hotspot_field_runs"), []);

    for (const field of index.fields)
      for (const kind of kinds) {
        const n = field.n;
        await c.missing(pathFor(n, kind));
        if (n === 16 && kind === "direct") {
          const statuses = await Promise.all(
            Array.from({ length: 6 }, () => c.launch(n, kind)),
          );
          assert.deepEqual(statuses.sort(), [202, 409, 409, 409, 409, 409]);
        } else assert.equal(await c.launch(n, kind), 202);
        const row = await c.settled(n, kind);
        checkField(row, kind, field);
        assert.equal(await c.launch(n, kind), 409);
        const { before, request } = audit.at(-1);
        assert.equal(before.status, "pending");
        assert.equal(before.calls.length, 1);
        assert.equal(before.calls[0].status, "pending");
        assert.equal(before.tool_called, false);
        assert.deepEqual(before.request, request);
        assert.equal(
          row.calls[0].request_sha256,
          createHash("sha256").update(JSON.stringify(request)).digest("hex"),
        );
        assert.equal(request.messages.length, 2);
        assert.deepEqual(
          request.messages.map((m) => m.role),
          ["system", "user"],
        );
        const raw = JSON.stringify(request);
        assert.doesNotMatch(
          raw,
          /reference|numerical|points=|reasoning_content|discard-me|RMSE/i,
        );
        for (const data of [field.reference, field.numerical])
          for (const x of data)
            if (String(x).length > 12) assert.ok(!raw.includes(String(x)));
        if (kind === "assisted")
          assert.equal(
            request.tool_choice.function.name,
            "solve_hotspot_n" + n,
          );
        else assert.ok(!request.tools && !request.tool_choice);
      }
    assert.deepEqual(
      audit.map(({ n, kind }) => [n, kind]),
      grids.flatMap((n) => kinds.map((k) => [n, k])),
    );
    const stored = await db("hotspot_field_runs").where({ mode: "live" });
    assert.equal(stored.length, 6);
    assert.doesNotMatch(JSON.stringify(stored), privateData);
    for (const row of stored) {
      const field = index.fields.find((f) => f.n === row.n);
      const expected =
        row.kind === "direct" ? synthetic(row.n) : field.numerical;
      assert.ok(Buffer.isBuffer(row.result_bytes));
      assert.equal(row.result_bytes.length, 8 * row.n * row.n);
      assert.equal(
        createHash("sha256").update(row.result_bytes).digest("hex"),
        row.result_sha256,
      );
      for (const [i, value] of expected.entries())
        assert.equal(row.result_bytes.readDoubleLE(8 * i), value);
    }
    const reopened = await start(fake);
    assert.equal((await reopened.get("/hotspot")).runs.length, 6);
    assert.equal(await reopened.launch(64, "assisted"), 409);
    checkField(
      await reopened.get(pathFor(64, "direct")),
      "direct",
      index.fields[2],
    );

    let attempted = 0;
    const mock = await start({
      mode: "mock",
      send: () => {
        attempted++;
        throw Error("No mock network");
      },
    });
    const empty = await mock.get("/hotspot");
    for (const key of ["archive", "valuesArchive", "runs"])
      assert.deepEqual(empty[key], []);
    for (const old of ["/hotspot/direct", "/hotspot/values-v2/direct"])
      await mock.missing(old);
    for (const n of grids)
      for (const kind of kinds) {
        await mock.missing(pathFor(n, kind));
        assert.equal(await mock.launch(n, kind), 201);
        const r = await mock.get(pathFor(n, kind));
        assert.equal(r.status, "valid");
        assert.equal(r.mode, "mock");
        assert.equal(r.metrics, null);
        assert.equal(r.result, null);
        assert.equal(r.source, null);
        assert.equal(r.stored_bytes, 0);
        assert.equal(r.absolute_errors, null);
        assert.equal(await mock.launch(n, kind), 409);
      }
    const simulations = await db("hotspot_field_runs").where({ mode: "mock" });
    assert.equal(simulations.length, 6);
    for (const r of simulations) {
      assert.equal(r.result_bytes, null);
      assert.equal(r.metrics, null);
    }
    assert.equal(attempted, 0);
    assert.equal(audit.length, 6);
    assert.deepEqual(await legacySnapshot(db), previous);
  }));

test("fields-v3: incomplete and truncated HTTP 200 consume their slots without storing values", () =>
  isolated(async (db, start) => {
    let count = 0;
    const c = await start({
      mode: "live",
      send: async () => {
        count++;
        const content = JSON.stringify({
          values: synthetic(16).slice(1),
          notes: "discard-me-partial",
        });
        return response({ content }, count === 1 ? "stop" : "length");
      },
    });
    for (const [n, code] of [
      [16, "values_count"],
      [32, "finish_length"],
    ]) {
      assert.equal(await c.launch(n, "direct"), 202);
      const row = await c.settled(n, "direct");
      assert.equal(row.status, "invalid");
      assert.equal(row.result, null);
      assert.equal(row.metrics, null);
      assert.equal(row.calls.length, 1);
      assert.equal(row.calls[0].validation_error, code);
      assert.equal(await c.launch(n, "direct"), 409);
    }
    const rows = await db("hotspot_field_runs");
    assert.equal(rows.length, 2);
    assert.ok(rows.every((r) => r.result_bytes === null && r.metrics === null));
    assert.doesNotMatch(JSON.stringify(rows), privateData);
    assert.equal(count, 2);
  }));
