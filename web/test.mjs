import test from "node:test";
import assert from "node:assert/strict";
import { solve } from "./solver.ts";
import { validate } from "./validate.mjs";
for (const [i, rmse] of [
  0.00194513350487081, 0.000496917041777, 0.000125041170417, 0.0000313206978433,
].entries()) {
  const n = 8 * 2 ** i;
  test("SciPy N=" + n, () =>
    assert.ok(Math.abs(solve(n, 0.005, 0.25).rmse - rmse) < 1e-12),
  );
}
test("reject fractional steps", () =>
  assert.throws(() => solve(8, 0.005, 0.011)));
test("reject incomplete responses", () => {
  for (const raw of [
    "",
    "{}",
    '{"choices":[{"finish_reason":"length"}]}',
    '{"choices":[{"finish_reason":"stop","message":{"content":"{\\"values\\":[]}"}}]}',
  ])
    assert.throws(() => validate(raw, solve(8, 0.005, 0.05)));
});
import { assemble } from "./solver.ts";

test("one-step residual, diagonal dominance and conservative internal fluxes", () => {
  for (const n of [8, 16, 32, 64]) {
    const dt = 0.005;
    const { field } = solve(n, dt, dt);
    const { a, w, m, source, slope, mass, initial } = assemble(n, dt);
    for (let p = 0; p < m; p++) {
      const k = p * w + n;
      let sum = 0,
        off = 0;
      for (let d = -n; d <= n; d++) {
        if (!a[k + d]) continue;
        sum += a[k + d] * field[p + d];
        if (d) {
          assert.ok(a[k + d] < 0);
          off -= a[k + d];
        }
      }
      assert.ok(a[k] > off);
      assert.ok(
        Math.abs(sum - (mass * initial[p] + source[p] + dt * slope[p])) < 1e-12,
      );
      for (const d of [1, n]) {
        if (!a[k + d]) continue;
        const flux = ((d === 1 ? Math.floor(p / n) : p % n) + 0.5) / (n * n);
        assert.ok(Math.abs(a[k + d] - a[k + d * w - d] - flux) < 1e-12);
      }
    }
  }
});
import { serializeRequest } from "./prompt.mjs";
import { createHash } from "node:crypto";
import { liveProvider } from "./series.mjs";

test("exact serialized transport is restricted to the reviewed PDE, coordinates and output format", async () => {
  const hashes = [
    "5558ea1821eb2e83d4cf5d684c77de136eb6188d98f870350e8baf9a08215016",
    "0bc3fe5d12850b9b7e03676f7b4539f02f90c922fcd7ea1dbea037838a30e7de",
    "f48dc5d4941880d397e6e736b09a1a6dd3d37399e8dd4cb5baee9470f72ea4ff",
  ];
  for (let slot = 1; slot <= 9; slot++) {
    const ref = solve(8, 0.005, [0.05, 0.1, 0.25][Math.floor((slot - 1) / 3)]);
    const spy = liveProvider(
      "never-in-body",
      async (url, { body, redirect }) => {
        assert.equal(url, "https://api.deepseek.com/chat/completions");
        assert.equal(redirect, "error");
        assert.doesNotMatch(
          body,
          /never-in-body|CORPUS_MARKER|exact|reference|rmse|history|field|A_csr|x\*x-y\*y-t|x²−y²−t/i,
        );
        for (const a of [ref.field, ref.exact, ref.history])
          assert.ok(!body.includes(JSON.stringify(a)));
        assert.equal(
          createHash("sha256").update(body).digest("hex"),
          hashes[Math.floor((slot - 1) / 3)],
        );
      },
    );
    await spy.send(serializeRequest(slot, { ...ref, source: "CORPUS_MARKER" }));
  }
  for (const slot of [0, 10, 1.1, "2", null, {}])
    assert.throws(() => serializeRequest(slot));
});
test("reject malformed fields, overflow and duplicated values; score both references", () => {
  const ref = solve(8, 0.005, 0.25);
  const raw = (content) =>
    JSON.stringify({
      choices: [{ finish_reason: "stop", message: { content } }],
    });
  const a = JSON.stringify(ref.exact);
  for (const content of [
    '{"values":' + a + ',"values":' + a + "}",
    ...[
      [...ref.exact, 1],
      ref.exact.slice(1),
      ...["0", true, null, 1e308].map((x) => Array(64).fill(x)),
    ].map((values) => JSON.stringify({ values })),
  ])
    assert.throws(() => validate(raw(content), ref));
  const result = validate(raw(JSON.stringify({ values: ref.exact })), ref);
  assert.deepEqual(result.exact, { rmse: 0, max: 0 });
  assert.deepEqual(result.fvm, { rmse: ref.rmse, max: ref.max });
});

import { STEP, stepGrids } from "./cases.ts";
import { solveStep } from "./step.ts";
import { stepPlan } from "./step-plan.ts";

test("steady upwind balance, bounds, reflection and X–X front on the four source grids", () => {
  let previous = Infinity;
  for (const n of stepGrids) {
    const r = solveStep(n);
    assert.ok(r.rmse < previous);
    previous = r.rmse;
    assert.equal(r.t, null);
    assert.equal(r.dt, null);
    assert.equal(r.section.length, n);
    for (let j = 0; j < n; j++)
      for (let i = 0; i < n; i++) {
        const p = j * n + i,
          v = r.field[p];
        const west = i === 0 ? 100 : r.field[p - 1],
          south = j === 0 ? 0 : r.field[p - n];
        assert.ok(Math.abs(2 * v - west - south) < 1e-11);
        assert.ok(v >= 0 && v <= 100);
        assert.ok(Math.abs(v + r.field[i * n + j] - 100) < 1e-11);
        assert.equal(r.exact[p], j === i ? 50 : j > i ? 100 : 0);
        if (i === j) assert.ok(Math.abs(v - 50) < 1e-11);
      }
    for (const [i, s] of r.section.entries()) {
      assert.equal(s.x, (i + 0.5) / n);
      assert.ok(Math.abs(s.x + s.y - 1) < 1e-14);
      assert.equal(s.numerical, r.field[(n - i - 1) * n + i]);
      assert.equal(s.exact, i < n / 2 ? 100 : 0);
      if (i) assert.ok(s.numerical <= r.section[i - 1].numerical);
    }
    const a = r.section[n / 2 - 1],
      b = r.section[n / 2];
    assert.ok(a.numerical > 50 && b.numerical < 50);
    const crossing =
      a.x + ((50 - a.numerical) * (b.x - a.x)) / (b.numerical - a.numerical);
    assert.ok(Math.abs(crossing - 0.5) < 1e-13);
  }
  for (const n of [0, 8, 10.1, "10", null, 101])
    assert.throws(() => solveStep(n));
});

test("independent binomial solution of pure upwind transport on the 10 by 10 grid", () => {
  const { field } = solveStep(10);
  // Backtracking needs i+1 west steps before j+1 south steps to reach the hot inlet.
  for (let j = 0; j < 10; j++)
    for (let i = 0; i < 10; i++) {
      const steps = i + j + 1;
      let coefficient = 1,
        count = 0;
      for (let k = 0; k <= steps; k++) {
        if (k > i) count += coefficient;
        coefficient = (coefficient * (steps - k)) / (k + 1);
      }
      assert.equal(field[j * 10 + i], (100 * count) / 2 ** steps);
    }
});

test("step preview has only a reviewed problem and the actual cell-centre axes", () => {
  const snapshots = [
    "b02a7ecdcd5a42e84b840eb3dea04bd64f61ba10ede09d7ff2673d4b6af711c7",
    "84094302bc86a73869f0da44c7b07d47e5d6ca9794b30b34eaa6e1c9592afe59",
    "f0d409eaa9c6cc4bd08e4386db48bc6b3ae2eeae8a59a5e1a8e07323ad5ae966",
    "7eb926657f38fe3da29263ee1fed67682fd7ac08d83246c55195383caf6f3a38",
  ];
  for (const [i, n] of stepGrids.entries()) {
    const result = solveStep(n);
    const plan = stepPlan(n, { ...result, source: "PRIVATE_DATA" });
    const body = JSON.stringify(plan);
    assert.equal(plan.case_id, STEP);
    assert.equal(plan.dry_run, true);
    assert.equal(createHash("sha256").update(body).digest("hex"), snapshots[i]);
    assert.doesNotMatch(
      body,
      /PRIVATE_DATA|exact|reference|rmse|field|section|истинн|эталон|[xy]\s*[<>]\s*[xy]/i,
    );
    const points = result.section.map((p) => p.x).join(", ");
    for (const name of ["x", "y"])
      assert.ok(body.includes(name + "=[" + points + "]"));
    for (const a of [result.exact, result.field])
      assert.ok(!body.includes(JSON.stringify(a)));
  }
  assert.throws(() => stepPlan({ n: 10 }));
});

import { createProtection } from "./csrf.mjs";

const page = "https://demo-3000.app.github.dev";
const localHop = "http://localhost:3000";
const same = { "sec-fetch-site": "same-origin", origin: localHop };

test("proxy opt-in, ticket lifetime, single use, cookie and process binding", () => {
  let time = 0;
  const sessions = createProtection(page, true, () => time);
  const strict = createProtection(page, false);
  assert.equal(strict.sameSite(same), false);
  assert.ok(strict.sameSite({ ...same, origin: page }));
  assert.ok(sessions.sameSite(same));
  const issue = sessions.issue(undefined, "/api");
  const cookie = issue.setCookie.split(";")[0];
  const ticket = { cookie, "x-hydro-csrf": issue.token };
  assert.equal(strict.consume(ticket, "/api"), false);
  assert.equal(sessions.consume(ticket, "/api/runs"), false);
  assert.equal(sessions.consume(ticket, "/api"), true);
  assert.equal(sessions.consume(ticket, "/api"), false);
  const next = sessions.issue(cookie, "/api");
  assert.equal(next.setCookie, undefined);
  time = 60000;
  assert.equal(
    sessions.consume({ cookie, "x-hydro-csrf": next.token }, "/api"),
    false,
  );
  time = 899999;
  const last = sessions.issue(cookie, "/api");
  time++;
  assert.equal(
    sessions.consume({ cookie, "x-hydro-csrf": last.token }, "/api"),
    false,
  );
  assert.ok(sessions.issue(cookie, "/api").setCookie);
});

test("Codespaces protects every write even when the private tunnel rewrites Origin", async () => {
  const before = {
    HYDRO_ORIGIN: process.env.HYDRO_ORIGIN,
    HYDRO_PRIVATE_TUNNEL: process.env.HYDRO_PRIVATE_TUNNEL,
  };
  let server;
  const touched = [];
  try {
    process.env.HYDRO_ORIGIN = page;
    process.env.HYDRO_PRIVATE_TUNNEL = "1";
    const { createApp } = await import("./api.mjs?cloud-test");
    const db = Object.assign(() => touched.push("db"), {
      transaction: () => touched.push("reserve"),
    });
    // No provider credentials, database or upstream. Test only on loopback.
    server = createApp(db, {
      mode: "live",
      send: () => touched.push("network"),
    });
    await new Promise((resolve) => server.listen(0, "127.0.0.1", resolve));
    const base = "http://127.0.0.1:" + server.address().port;
    const post = (path, body, headers = same) =>
      fetch(base + path, {
        method: "POST",
        headers: { "Content-Type": "application/json", ...headers },
        body: JSON.stringify(body),
      });
    const run = "/api/runs",
      check = "/api/origin-check";
    const init = { pageOrigin: page, action: run };
    const issue = async (action, headers = same) => {
      const res = await post("/api/session", { ...init, action }, headers);
      assert.equal(res.status, 200);
      assert.equal(res.headers.get("cache-control"), "no-store");
      assert.equal(res.headers.get("access-control-allow-origin"), null);
      const cookie = res.headers.get("set-cookie");
      assert.ok(
        /^__Host-hydro-session=[a-f0-9]{64}; Path=\/; Secure; HttpOnly; SameSite=Strict; Max-Age=900$/.test(
          cookie,
        ),
      );
      const { token } = await res.json();
      assert.ok(/^[a-f0-9]{64}$/.test(token) && !cookie.includes(token));
      return {
        ...headers,
        cookie: cookie.split(";")[0],
        "x-hydro-csrf": token,
      };
    };
    const a = await issue(run);
    const b = await issue(run);
    const invalid = [
      {},
      { origin: localHop },
      { "sec-fetch-site": "same-origin" },
      ...["same-site", "cross-site", "none"].map((site) => ({
        ...same,
        "sec-fetch-site": site,
      })),
      ...[
        "null",
        "http://localhost:3001",
        page + ".example.org",
        page.replace("demo", "other"),
        "https://localhost.example.org",
      ].map((origin) => ({ ...same, origin })),
    ];
    for (const h of invalid) {
      const headers = {
        ...h,
        "x-forwarded-host": new URL(page).host,
        "x-forwarded-proto": "https",
        "x-forwarded-origin": page,
      };
      const blocked = await post("/api/session", init, headers);
      assert.equal(blocked.status, 403);
      assert.equal(blocked.headers.get("set-cookie"), null);
      assert.equal(
        (
          await post(
            run,
            { slot: 1, confirm: "mock-1" },
            { ...headers, cookie: a.cookie, "x-hydro-csrf": a["x-hydro-csrf"] },
          )
        ).status,
        403,
      );
    }
    assert.equal(
      (await post("/api/session", { ...init, pageOrigin: localHop })).status,
      403,
    );
    assert.equal(
      (await post("/api/session", { ...init, action: "/other" })).status,
      403,
    );
    assert.equal(
      (
        await post("/api/session", init, {
          ...same,
          "content-type": "text/plain",
        })
      ).status,
      415,
    );
    assert.equal(
      (await post("/api/session", { pageOrigin: "a".repeat(1025) })).status,
      413,
    );
    for (const path of [check, run, "/api"]) {
      for (const headers of [
        same,
        { ...same, origin: page },
        { ...same, cookie: a.cookie },
        { ...same, "x-hydro-csrf": a["x-hydro-csrf"] },
        { ...a, cookie: b.cookie },
        { ...a, cookie: a.cookie + "; " + b.cookie },
        { ...a, "x-hydro-csrf": "0".repeat(64) },
      ]) {
        assert.equal((await post(path, {}, headers)).status, 403);
      }
    }
    const probe = await issue(check);
    assert.equal((await post(run, {}, probe)).status, 403);
    const ok = await post(check, { pageOrigin: page }, probe);
    assert.deepEqual(await ok.json(), { ok: true });
    assert.equal((await post(check, { pageOrigin: page }, probe)).status, 403);
    assert.equal(
      (
        await post(
          check,
          { pageOrigin: page },
          await issue(check, { ...same, origin: page }),
        )
      ).status,
      200,
    );
    assert.equal(
      (await post(check, { pageOrigin: localHop }, await issue(check))).status,
      403,
    );
    // With a valid ticket only one request reaches the mismatched mode confirmation.
    const responses = await Promise.all(
      [1, 2].map(() => post(run, { slot: 1, confirm: "mock-1" }, a)),
    );
    assert.deepEqual(responses.map((r) => r.status).sort(), [403, 409]);
    assert.deepEqual(touched, []);
  } finally {
    server?.close();
    for (const [k, v] of Object.entries(before))
      if (v === undefined) delete process.env[k];
      else process.env[k] = v;
  }
});
