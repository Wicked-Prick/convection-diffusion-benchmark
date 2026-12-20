// Run only on a local samples-mock container. No credentials or external calls.
import test from "node:test";
import assert from "node:assert/strict";
import { randomUUID } from "node:crypto";
import { once } from "node:events";
import { connect, migrate } from "./db.mjs";
import { createApp } from "./api.mjs";
import { STEP, TRANSPORT } from "./cases.ts";
import { sampleIds, attemptSample, loadProfiles } from "./samples.mjs";
import { sample, serializeSample } from "./refinement/sample-plan.mjs";
import { scoreSample } from "./refinement/sample-score.mjs";

test("private samples: protected writes, concurrent reservation, isolated exports and failures", async () => {
  assert.equal(process.env.DEEPSEEK_MODE, "mock");
  assert.equal(process.env.HYDRO_SAMPLES, "1");
  const page = process.env.HYDRO_ORIGIN;
  const schema = "test_samples_" + randomUUID().replaceAll("-", "");
  const admin = connect(process.env.DATABASE_URL);
  const db = connect(process.env.DATABASE_URL, [schema]);
  const [small, large, smooth] = sampleIds;
  const requests = [];
  const fake = {
    mode: "live",
    send: async (body) => {
      requests.push(body);
      const id = sampleIds.find((x) => serializeSample(x) === body);
      if (id === large) return new Response("private-error", { status: 429 });
      const values = sample(id).points.map(() => 7);
      const method_summary = {
        approach: "analytical",
        formula_or_scheme:
          id === small ? "100 при y>x, 0 при y<x" : "x^2-y^2-t",
        check: "Fixture",
      };
      return Response.json({
        id: "offline-fixture",
        model: "deepseek-flash",
        usage: { total_tokens: 123 },
        choices: [
          {
            finish_reason: "stop",
            message: {
              content: JSON.stringify({ values, method_summary }),
              reasoning_content: "not-exported",
            },
          },
        ],
      });
    },
  };
  const server = createApp(db, fake);
  await admin.raw("create schema ??", [schema]);
  try {
    await migrate(db);
    server.listen(0, "127.0.0.1");
    await once(server, "listening");
    const url = "http://127.0.0.1:" + server.address().port + "/api";
    const get = async (p) => (await fetch(url + p)).json();
    const headers = {
      "content-type": "application/json",
      origin: page,
      "sec-fetch-site": "same-origin",
    };
    const post = (path, body, h = {}) =>
      fetch(url + path, {
        method: "POST",
        headers: { ...headers, ...h },
        body: JSON.stringify(body),
      });
    async function token(path) {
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
    const launch = async (id, fields = {}) =>
      post(
        "/samples",
        { sample_id: id, confirm: "live-" + id, ...fields },
        await token("/samples"),
      );
    assert.equal((await get("/samples?case_id=" + STEP)).plans.length, 2);
    assert.equal((await get("/samples?case_id=" + TRANSPORT)).plans.length, 1);
    assert.equal((await get("?case_id=" + STEP)).sampleMode, "live");
    assert.equal(
      (await post("/samples", { sample_id: small, confirm: "live-" + small }))
        .status,
      403,
    );
    const t = await token("/origin-check");
    assert.equal(
      (
        await post(
          "/samples",
          { sample_id: small, confirm: "live-" + small },
          t,
        )
      ).status,
      403,
    );
    assert.equal(
      (
        await post(
          "/runs",
          { slot: 2, confirm: "live-2" },
          await token("/runs"),
        )
      ).status,
      403,
    );
    assert.equal((await launch("all")).status, 400);
    assert.equal((await launch(small, { extra: 1 })).status, 400);
    assert.equal(
      (await launch(small, { confirm: "mock-" + small })).status,
      409,
    );
    assert.equal(
      (await launch(small, { confirm: "live-" + large })).status,
      409,
    );
    assert.equal(requests.length, 0);
    const responses = await Promise.all(
      Array.from({ length: 6 }, () => launch(small)),
    );
    assert.deepEqual(
      responses.map((r) => r.status).sort(),
      [201, 409, 409, 409, 409, 409],
    );
    const csv = loadProfiles();
    const row = await get("/samples/" + small);
    assert.equal(row.status, "valid");
    assert.ok(!JSON.stringify(row).includes("not-exported"));
    assert.equal(row.metrics.exact.max, 93);
    assert.equal(row.metrics.points.length, 10);
    assert.match(row.method_check, /93/);
    assert.deepEqual(
      scoreSample(small, JSON.stringify(row), csv).points,
      row.metrics.points,
    );
    assert.equal((await (await launch(large)).json()).status, "http");
    assert.equal((await (await launch(smooth)).json()).status, "valid");
    assert.equal((await get("/samples/" + smooth)).metrics.points.length, 8);
    assert.deepEqual(requests, sampleIds.map(serializeSample));
    await migrate(db);
    for (const id of sampleIds) assert.equal((await launch(id)).status, 409);
    assert.equal(requests.length, 3);
    assert.equal((await db("runs")).length, 0);
    assert.equal((await db("experiments")).length, 0);
    assert.equal((await db("sample_runs")).length, 3);
    assert.equal(
      (await attemptSample(db, { mode: "mock" }, small, csv)).status,
      "valid",
    );
  } finally {
    server.close();
    await db.destroy();
    await admin.raw("drop schema ?? cascade", [schema]);
    await admin.destroy();
  }
});

test("timeout, invalid body and network failure all consume their distinct IDs", async () => {
  const schema = "test_fail_" + randomUUID().replaceAll("-", "");
  const admin = connect(process.env.DATABASE_URL);
  const db = connect(process.env.DATABASE_URL, [schema]);
  const csv = loadProfiles();
  await admin.raw("create schema ??", [schema]);
  try {
    await migrate(db);
    for (const [index, status] of ["timeout", "invalid", "network"].entries()) {
      let calls = 0;
      const provider = {
        mode: "live",
        send: async (_, signal) => {
          calls++;
          if (status === "timeout")
            return new Promise((_, reject) =>
              signal.addEventListener("abort", () => reject(signal.reason)),
            );
          if (status === "invalid") return Response.json({ choices: [] });
          throw Error("fixture");
        },
      };
      const run = () => attemptSample(db, provider, sampleIds[index], csv, 20);
      assert.equal((await run()).status, status);
      assert.equal(await run(), null);
      assert.equal(calls, 1);
    }
  } finally {
    await db.destroy();
    await admin.raw("drop schema ?? cascade", [schema]);
    await admin.destroy();
  }
});
