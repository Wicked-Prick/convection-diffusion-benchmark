// Hermetic fixtures only. The real PostgreSQL/HTTP checks live in hotspot integration tests.
import test from "node:test";
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import {
  hotspotRequest,
  readReply,
  scoreHotspot,
  withToolResult,
} from "./protocol.mjs";
import { attemptHotspot } from "./runs.mjs";
import scenario from "./scenario.json" with { type: "json" };

const hash = (obj) =>
  createHash("sha256").update(JSON.stringify(obj)).digest("hex");
const reference = Array(16).fill(0.123456789);
const method_summary = {
  approach: "other",
  formula_or_scheme: "fixture",
  check: "checked",
};
const answer = { values: Array(16).fill(0.25), method_summary };
const tool = {
  id: "call_1",
  type: "function",
  function: { name: "read_hotspot_v1", arguments: "{}" },
};
function message(fields, reason = "stop") {
  return {
    id: "test-id",
    model: "deepseek-flash",
    usage: { total_tokens: 10, extra: "private" },
    choices: [
      {
        finish_reason: reason,
        message: { role: "assistant", reasoning_content: "private", ...fields },
      },
    ],
  };
}
const finish = message({ content: JSON.stringify(answer) });
const invoke = message(
  { tool_calls: [tool], content: "private" },
  "tool_calls",
);
const read = (r, expect = false) =>
  readReply(JSON.stringify(r), { usage: {} }, expect);

test("hotspot: reviewed first bodies, same 16 points, no solution or local fields", () => {
  const direct = hotspotRequest("direct", { source: "private", reference });
  const assisted = hotspotRequest("assisted", { reference });
  assert.equal(
    hash(direct),
    "3e283c5a2c7ce10e1210d4f3ce90e14d68002a5de9b3639bc79e32c3b3bb2eee",
  );
  assert.equal(
    hash(assisted),
    "a7ea860bc89f5639391430d762409f338fb82ae5af4c73c4046467aaac6aea5d",
  );
  assert.deepEqual(direct.messages, assisted.messages);
  assert.equal(scenario.points.length, 16);
  assert.ok(
    direct.messages[1].content.includes(
      "points=" + JSON.stringify(scenario.points),
    ),
  );
  for (const req of [direct, assisted]) {
    assert.equal(req.thinking.type, "disabled");
    assert.doesNotMatch(
      JSON.stringify(req),
      /0\.123456789|reference|private|RMSE|exact|response_sha256/i,
    );
  }
  assert.ok(!direct.tools && !direct.tool_choice);
  assert.equal(assisted.tools.length, 1);
  assert.equal(assisted.tool_choice.function.name, tool.function.name);
  for (const k of [null, "all", "1", "mock", ["direct"], {}])
    assert.throws(() => hotspotRequest(k));
});

test("hotspot: only one named tool with an empty object can supply the 16 values", () => {
  const id = read(invoke, true);
  const step2 = withToolResult(id, reference);
  assert.equal(id, tool.id);
  assert.ok(!step2.tools && !step2.tool_choice);
  assert.doesNotMatch(JSON.stringify(step2), /private|reasoning_content/);
  assert.equal(step2.messages[3].tool_call_id, id);
  assert.deepEqual(JSON.parse(step2.messages[3].content).values, reference);
  assert.throws(() => read(finish, true));
  assert.throws(() => read(invoke));
  for (const calls of [
    [],
    [tool, tool],
    [{ ...tool, id: "bad\nid" }],
    [{ ...tool, type: "web" }],
    [{ ...tool, function: { ...tool.function, name: "read_file" } }],
    ...["", "null", "[]", "true", "0", '{"point":1}', '{"code":"private"}'].map(
      (args) => [{ ...tool, function: { ...tool.function, arguments: args } }],
    ),
  ])
    assert.throws(() =>
      read(message({ tool_calls: calls }, "tool_calls"), true),
    );
});

test("hotspot: reject incomplete/duplicate/unsafe answers; no clipping to physical range", () => {
  assert.deepEqual(read(finish), answer);
  const good = JSON.stringify(answer);
  for (const content of [
    null,
    "text" + good,
    good + "!",
    good.replace('"values":', '"va\\u006cues":[],"values":'),
    good.replace("0.25", "1e400"),
    JSON.stringify({ ...answer, extra: 1 }),
    JSON.stringify({ values: reference }),
    ...[
      [],
      reference.slice(1),
      [...reference, 0],
      ...["1", true, null, {}, 1e308].map((x) => Array(16).fill(x)),
    ].map((values) => JSON.stringify({ values, method_summary })),
    ...[
      { approach: "unknown" },
      { check: " " },
      { check: "\u202eunsafe" },
      { formula_or_scheme: "<code>hi</code>" },
      { check: "x".repeat(181) },
      { extra: 1 },
    ].map((p) =>
      JSON.stringify({
        ...answer,
        method_summary: { ...method_summary, ...p },
      }),
    ),
  ])
    assert.throws(() => read(message({ content })));
  for (const r of [
    { ...finish, model: "mock-only" },
    { ...finish, error: {} },
    message({ content: good }, "length"),
    message({ content: good, tool_calls: [tool] }),
    { ...finish, choices: [...finish.choices, ...finish.choices] },
  ])
    assert.throws(() => read(r));
  const outside = Array(16).fill(0);
  outside[1] = -1;
  assert.deepEqual(scoreHotspot(outside, Array(16).fill(0)), {
    rmse: 0.25,
    max: 1,
  });
});

// Stand-in for the two autocommit operations. Inspect the recorded state at
// dispatch time; concurrency and schema constraints require real PostgreSQL.
function store() {
  const rows = new Map();
  const db = (table) => {
    assert.equal(table, "hotspot_runs");
    return {
      insert(row) {
        const k = row.mode + row.kind;
        this.onConflict = this.ignore = () => this;
        this.returning = () => {
          if (rows.has(k)) return [];
          rows.set(k, { ...row, calls: JSON.parse(row.calls) });
          return [{ kind: row.kind }];
        };
        return this;
      },
      where({ mode, kind, status }) {
        const row = rows.get(mode + kind);
        this.update = (patch) => {
          if (db.fail) throw Error("DB failure");
          if (row.status !== status) return 0;
          Object.assign(row, patch, { calls: JSON.parse(patch.calls) });
          return 1;
        };
        return this;
      },
    };
  };
  db.rows = rows;
  return db;
}

test("hotspot: intent is durable before each mock transport call, no retries, sanitized audit", async () => {
  const db = store();
  for (const kind of ["direct", "assisted"]) {
    let sent = 0;
    const provider = {
      mode: "live",
      send: async (text) => {
        const req = JSON.parse(text);
        const row = db.rows.get("live" + kind);
        const pending = row.calls[sent++];
        assert.equal(row.status, "pending");
        assert.equal(pending.status, "pending");
        assert.equal(pending.step, sent);
        assert.equal(pending.request_sha256, hash(req));
        if (sent === 1) assert.ok(!text.includes("0.123456789"));
        else assert.equal(row.tool_called, true);
        return Response.json(req.tools ? invoke : finish);
      },
    };
    const run = () => attemptHotspot(db, provider, kind, reference);
    assert.equal((await run()).status, "valid");
    assert.equal(await run(), null);
    const row = db.rows.get("live" + kind);
    assert.equal(sent, kind === "assisted" ? 2 : 1);
    assert.equal(row.reference_sha256, hash(reference));
    assert.deepEqual(row.result, answer);
    assert.deepEqual(row.metrics, scoreHotspot(answer.values, reference));
    assert.doesNotMatch(JSON.stringify(row), /private|reasoning_content/);
    for (const c of row.calls) {
      assert.deepEqual(c.usage, { total_tokens: 10 });
      assert.equal(c.http, 200);
    }
    const mock = {
      mode: "mock",
      send: () => {
        sent++;
        throw Error("No network");
      },
    };
    assert.equal(
      (await attemptHotspot(db, mock, kind, reference)).status,
      "valid",
    );
    assert.equal(sent, kind === "assisted" ? 2 : 1);
    const m = db.rows.get("mock" + kind);
    assert.equal(m.model, "mock-only");
    assert.ok(!m.result && !m.metrics);
  }
});

test("hotspot: tool failure, extra tool, timeout and unknown outcomes consume slot", async () => {
  for (const [round, status, reply] of [
    [1, "invalid", () => Response.json(finish)],
    [
      1,
      "invalid",
      () => Response.json({ ...invoke, id: "test-private-marker" }),
    ],
    [
      1,
      "network",
      () => {
        throw Error("private");
      },
    ],
    [
      1,
      "timeout",
      async () => {
        await new Promise((r) => setTimeout(r, 15));
        return Response.json(invoke);
      },
    ],
    [2, "invalid", () => Response.json(invoke)],
    [2, "http", () => new Response("private", { status: 429 })],
    [
      2,
      "invalid",
      () =>
        Response.json(
          message({
            content: JSON.stringify(answer).replace(
              "checked",
              "test-priv\\u0061te-marker",
            ),
          }),
        ),
    ],
  ]) {
    const db = store();
    let sent = 0;
    const provider = {
      mode: "live",
      key: "test-private-marker",
      send: async () => (++sent === round ? reply() : Response.json(invoke)),
    };
    const run = () =>
      attemptHotspot(
        db,
        provider,
        "assisted",
        reference,
        status === "timeout" ? 3 : 5000,
      );
    assert.equal((await run()).status, status);
    assert.equal(await run(), null);
    assert.equal(sent, round);
    const row = db.rows.get("liveassisted");
    assert.equal(Boolean(row.tool_called), round === 2);
    assert.ok(!row.result && !row.metrics);
    assert.doesNotMatch(JSON.stringify(row), /private|reasoning_content/);
  }
});

test("hotspot: loss of audit before follow-up prevents second dispatch and re-use", async () => {
  const db = store();
  let sent = 0;
  const provider = {
    mode: "live",
    send: async () => {
      sent++;
      db.fail = true;
      return Response.json(invoke);
    },
  };
  const run = () => attemptHotspot(db, provider, "assisted", reference);
  await assert.rejects(run(), /DB failure/);
  assert.equal(await run(), null);
  assert.equal(sent, 1);
  assert.equal(db.rows.get("liveassisted").status, "pending");
});
