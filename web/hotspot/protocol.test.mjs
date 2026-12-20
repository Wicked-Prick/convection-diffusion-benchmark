// Hermetic fixtures only. The real PostgreSQL/HTTP checks live in hotspot integration tests.
import test from "node:test";
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import {
  hotspotRequest,
  readReply,
  validationCategory,
  scoreHotspot,
  withToolResult,
} from "./protocol.mjs";
import { attemptHotspot } from "./runs.mjs";
import scenario from "./scenario.json" with { type: "json" };

const hash = (obj) =>
  createHash("sha256").update(JSON.stringify(obj)).digest("hex");
const reference = Array(16).fill(0.123456789);
const answer = { values: Array(16).fill(0.25) };
const extras = {
  method_summary: { approach: "private", check: "<script>private</script>" },
  case_id: "private",
  notes: "private",
  reasoning_content: "private",
  metrics: { rmse: 1234, max: 1234 },
};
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
    "dc2255dc5e1333e389026bfbe7d623b547333af31a676353fc766251679d11b6",
  );
  assert.equal(
    hash(assisted),
    "d006f2d0e2655418e649b76fc2e1c693a4accff71439a8da404ae3622f9ae51c",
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
      /0\.123456789|reference|private|RMSE|exact|response_sha256|method_summary|case_id|formula_or_scheme/i,
    );
  }
  const example = direct.messages[1].content.match(
    /JSON.*(\{"values":\[[^\]]+\]\})/u,
  );
  assert.ok(example);
  assert.deepEqual(JSON.parse(example[1]), {
    values: Array.from({ length: 16 }, (_, i) => -21 - i),
  });
  assert.match(direct.messages[1].content, /ровно 16 конечных чисел/u);
  assert.equal(direct.max_tokens, 2048);
  assert.equal(assisted.max_tokens, 256);
  assert.deepEqual(direct.response_format, { type: "json_object" });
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
  assert.equal(step2.thinking.type, "disabled");
  assert.equal(step2.max_tokens, 2048);
  assert.deepEqual(step2.response_format, { type: "json_object" });
  assert.deepEqual(
    step2.messages.slice(0, 2),
    hotspotRequest("direct").messages,
  );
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
    "null",
    JSON.stringify(answer.values),
    JSON.stringify({ nested: answer }),
    JSON.stringify({ Values: answer.values }),
    JSON.stringify({ values: { values: answer.values } }),
    good.replace('"values":', '"x":1,"x":2,"values":'),
    ...[
      [],
      reference.slice(1),
      [...reference, 0],
      ...["1", true, null, {}, []].map((x) => Array(16).fill(x)),
    ].map((values) => JSON.stringify({ values })),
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

test("hotspot: only the numeric array survives, even with arbitrary auxiliary fields", () => {
  for (const extra of [
    extras,
    { method_summary: null },
    { method_summary: "private", case_id: 7 },
    { x: [], reference },
  ]) {
    const content = JSON.stringify({ ...answer, ...extra });
    assert.deepEqual(read(message({ content })), answer);
  }
  const call = { usage: {} };
  const envelope = message({
    content: JSON.stringify({ ...answer, ...extras }),
  });
  assert.deepEqual(readReply(JSON.stringify(envelope), call, false), answer);
  assert.doesNotMatch(
    JSON.stringify(call),
    /private|method_summary|case_id|reasoning_content|metrics/,
  );
});

test("hotspot: all finite JSON numbers are accepted and scaled RMSE avoids overflow", () => {
  const zeros = Array(16).fill(0);
  for (const x of [0, 1e308, -Number.MAX_VALUE, 1e-250, Number.MIN_VALUE]) {
    const values = Array(16).fill(x);
    assert.deepEqual(read(message({ content: JSON.stringify({ values }) })), {
      values,
    });
    assert.deepEqual(scoreHotspot(values, zeros), {
      rmse: Math.abs(x),
      max: Math.abs(x),
    });
  }
  const mixed = zeros.slice();
  mixed[0] = Number.MAX_VALUE;
  assert.deepEqual(scoreHotspot(mixed, zeros), {
    rmse: Number.MAX_VALUE / 4,
    max: Number.MAX_VALUE,
  });
});

// Stand-in for the two autocommit operations. Inspect the recorded state at
// dispatch time; concurrency and schema constraints require real PostgreSQL.
function store() {
  const rows = new Map();
  const db = (table) => {
    assert.equal(table, "hotspot_values_runs");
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
        return Response.json(
          req.tools
            ? invoke
            : message({ content: JSON.stringify({ ...answer, ...extras }) }),
        );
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
      assert.ok(!Object.hasOwn(c, "validation_error"));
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
            content: JSON.stringify({ ...answer, extra: "marker" }).replace(
              "marker",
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
    for (const call of row.calls)
      assert.equal(
        Object.hasOwn(call, "validation_error"),
        call.status === "invalid",
      );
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

test("hotspot: invalid HTTP 200 records only the allowlisted category on the failing call", async () => {
  const content = (data) => message({ content: JSON.stringify(data) });
  const toolReply = (calls) => message({ tool_calls: calls }, "tool_calls");
  for (const [code, bad, firstTool] of [
    ["provider_json", "private:malformed"],
    ["provider_envelope", { ...finish, error: "private" }],
    ["choices", { ...finish, choices: [] }],
    ["message_shape", message({ role: "private" })],
    ["finish_reason", message({ content: "private" }, "content_filter")],
    ["finish_length", message({ content: "private" }, "length")],
    ["finish_length", message({ tool_calls: [] }, "length"), true],
    ["answer_blank", message({ content: "" })],
    ["answer_blank", message({ content: "   \n\t   " })],
    ["unexpected_tool", invoke],
    ["tool_count", toolReply([tool, tool]), true],
    ["tool_identity", toolReply([{ ...tool, type: "private" }]), true],
    [
      "tool_arguments",
      toolReply([
        { ...tool, function: { ...tool.function, arguments: '{"private":1}' } },
      ]),
      true,
    ],
    ["answer_json", message({ content: "private" })],
    ["duplicate_key", message({ content: '{"values":"private","values":[]}' })],
    ["answer_keys", content({ extra: "private" })],
    ["values_count", content({ ...answer, values: [] })],
    ["values_type", content({ ...answer, values: Array(16).fill("private") })],
  ]) {
    const db = store();
    const kind = firstTool ? "assisted" : "direct";
    const provider = {
      mode: "live",
      send: async () =>
        typeof bad === "string" ? new Response(bad) : Response.json(bad),
    };
    assert.equal(
      (await attemptHotspot(db, provider, kind, reference)).status,
      "invalid",
    );
    const row = db.rows.get("live" + kind);
    assert.equal(row.calls.length, 1);
    assert.equal(row.calls[0].validation_error, code);
    assert.equal(row.calls[0].http, 200);
    assert.ok(!Object.hasOwn(row, "validation_error"));
    assert.ok(!row.result && !row.metrics);
    assert.doesNotMatch(
      JSON.stringify(row),
      /private|reasoning_content|Invalid hotspot|SyntaxError|stack|malformed/,
    );
  }
  const forged = Object.assign(new Error("private"), {
    category: "answer_json",
  });
  assert.equal(validationCategory(forged), "validation_other");
});

test("hotspot: assisted validation failure on turn two keeps first audit and cannot re-open an occupied slot", async () => {
  const db = store();
  let sent = 0;
  const provider = {
    mode: "live",
    send: async () =>
      Response.json(++sent === 1 ? invoke : message({ content: "private" })),
  };
  const run = () => attemptHotspot(db, provider, "assisted", reference);
  assert.equal((await run()).status, "invalid");
  const row = db.rows.get("liveassisted");
  assert.equal(row.tool_called, true);
  assert.equal(row.calls.length, 2);
  assert.equal(row.calls[0].status, "valid");
  assert.ok(!Object.hasOwn(row.calls[0], "validation_error"));
  assert.equal(row.calls[1].validation_error, "answer_json");
  assert.deepEqual(row.calls[1].usage, { total_tokens: 10 });
  assert.doesNotMatch(JSON.stringify(row), /private|reasoning_content/);
  const legacy = {
    mode: "live",
    kind: "direct",
    status: "invalid",
    calls: [{ http: 200, status: "invalid" }],
  };
  db.rows.set("livedirect", legacy);
  const before = structuredClone(db.rows);
  assert.equal(await run(), null);
  assert.equal(await attemptHotspot(db, provider, "direct", reference), null);
  assert.deepEqual(db.rows, before);
  assert.equal(sent, 2);
});
