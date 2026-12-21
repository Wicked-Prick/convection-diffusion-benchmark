// Hermetic fixtures, no remote provider or numerical fields.
import test from "node:test";
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import {
  stepRequest,
  readStepReply,
  stepValidationCategory,
} from "./step-protocol.mjs";

const grids = [10, 20, 50, 100, 200, 500, 1000];
const json = JSON.stringify;
const hidden = "PRIVATE_MARKER";
const fixture = (n) => Array.from({ length: n }, (_, i) => i + 0.125);
const envelope = (fields, finish_reason = "stop") => ({
  id: "offline-test",
  model: "deepseek-flash",
  private: hidden,
  choices: [
    {
      finish_reason,
      message: { role: "assistant", reasoning_content: hidden, ...fields },
    },
  ],
});
const direct = (data) => envelope({ content: json(data) });
const call = (n) => ({
  id: "call_1",
  type: "function",
  function: { name: "solve_step_xx_n" + n, arguments: "{}" },
});
const assisted = (...tools) =>
  envelope({ tool_calls: tools, content: hidden }, "tool_calls");
function reject(raw, reason, n = 10, kind = "direct") {
  assert.throws(
    () => readStepReply(typeof raw === "string" ? raw : json(raw), n, kind),
    (error) => {
      assert.equal(stepValidationCategory(error), reason);
      assert.doesNotMatch(
        String(error) + json(error),
        /PRIVATE_MARKER|reasoning_content|SyntaxError/,
      );
      return true;
    },
  );
}

test("all 14 reviewed request bodies describe only the N ordered points of X–X", () => {
  for (const [kind, digest] of [
    [
      "direct",
      "c6ef530f585c53c592cf0c79627030d11e49fe4f30e4cc5f66fff0885126d768",
    ],
    [
      "assisted",
      "d507eb1a676c513bbd00760d8dac040bf5f63bef65a53259ffa5d14d7d34b0a1",
    ],
  ]) {
    const requests = grids.map((n) =>
      stepRequest(n, kind, {
        exact: [9123456],
        fvm: [8765432],
        source: hidden,
      }),
    );
    const text = json(requests);
    assert.doesNotMatch(
      text,
      /PRIVATE_MARKER|9123456|8765432|reference|exact|fvm|RMSE|[xy]\s*[<>]\s*[xy]|y-x|x-y|характеристик|0\.5\s*[<>=]|method_summary|reasoning_content/i,
    );
    assert.equal(createHash("sha256").update(text).digest("hex"), digest);
  }
  for (const n of grids) {
    const d = stepRequest(n, "direct"),
      a = stepRequest(n, "assisted");
    assert.equal(
      d.messages[0].content.split("\n").slice(0, -1).join("\n"),
      a.messages[0].content.split("\n").slice(0, -1).join("\n"),
    );
    for (const request of [d, a]) {
      assert.equal(request.model, "deepseek-flash");
      assert.equal(request.thinking.type, "disabled");
      assert.deepEqual(
        request.messages.map((m) => m.role),
        ["user"],
      );
      const s = request.messages[0].content;
      for (const part of [
        "2*dphi/dx + 2*dphi/dy = 0",
        "phi(0,y)=100",
        "phi(x,0)=0",
        "N=" + n,
        "X–X из " + n + " центров",
        "x=(i+0.5)/N, y=1-x",
        "от 0 до N-1",
      ])
        assert.ok(s.includes(part));
    }
    assert.ok(!d.tools && !d.tool_choice);
    assert.deepEqual(d.response_format, { type: "json_object" });
    assert.equal(d.max_tokens, Math.max(512, 16 * n));
    assert.ok(
      d.messages[0].content.includes("ровно из " + n + " конечных чисел"),
    );
    assert.equal(a.max_tokens, 256);
    assert.equal(a.tools.length, 1);
    const name = "solve_step_xx_n" + n;
    assert.equal(a.tools[0].function.name, name);
    assert.deepEqual(a.tool_choice, { type: "function", function: { name } });
    assert.deepEqual(a.tools[0].function.parameters, {
      type: "object",
      properties: {},
      additionalProperties: false,
    });
  }
});

test("unsupported grids and modes cannot create or decode a request", () => {
  for (const [n, k] of [
    ...[0, 8, 16, 10.5, 101, 1001, "10", [10], {}, null, NaN, Infinity].map(
      (n) => [n, "direct"],
    ),
    ...[1, "mock", "all", "", null, ["direct"], {}].map((k) => [10, k]),
  ]) {
    assert.throws(
      () => stepRequest(n, k),
      (e) => stepValidationCategory(e) === "invalid_plan",
    );
    reject("", "invalid_plan", n, k);
  }
});

test("return N numbers in order or a single tool ID, never other response fields", () => {
  for (const n of grids) {
    const values = fixture(n);
    const reply = direct({
      values,
      method_summary: hidden,
      reference: hidden,
      case_id: hidden,
    });
    assert.deepEqual(readStepReply(json(reply), n, "direct"), { values });
    assert.deepEqual(readStepReply(json(assisted(call(n))), n, "assisted"), {
      tool_call_id: "call_1",
    });
    for (const length of [n - 1, n + 1])
      reject(direct({ values: fixture(length) }), "values_count", n);
  }
  reject(direct({ values: fixture(100) }), "values_count", 10);
  const values = Array(10).fill(-Number.MAX_VALUE);
  assert.deepEqual(readStepReply(json(direct({ values })), 10, "direct"), {
    values,
  });
});

test("provider envelope, finish, size and duplicate checks are strict and sanitized", () => {
  const r = direct({ values: fixture(10) });
  for (const patch of [
    { id: "" },
    { id: "a\nb" },
    { model: "mock-only" },
    { error: { message: hidden } },
  ])
    reject({ ...r, ...patch }, "provider_envelope");
  reject({ ...r, choices: [] }, "choices");
  reject({ ...r, choices: [...r.choices, ...r.choices] }, "choices");
  reject(envelope({ role: hidden }), "message_shape");
  reject(envelope({ content: " " }, "content_filter"), "finish_reason");
  for (const k of ["direct", "assisted"])
    reject(envelope({ content: " " }, "length"), "finish_length", 10, k);
  reject(assisted(call(10)), "unexpected_tool");
  reject(envelope({ server_tool_calls: [call(10)] }), "unexpected_tool");
  reject(hidden, "provider_json");
  reject(json(r) + " ".repeat(1_048_576), "provider_json");
  reject(
    json(r).replace('"id":', '"id":"PRIVATE_MARKER","id":'),
    "duplicate_key",
  );
  reject(
    envelope({ content: '{"va\\u006cues":[], "values":[]}' }),
    "duplicate_key",
  );
  assert.equal(
    stepValidationCategory({ category: "values_count" }),
    "validation_other",
  );
});

test("reject blank, truncated or non-numeric profiles with a bounded reason", () => {
  for (const s of ["", "   \n\t"])
    reject(envelope({ content: s }), "answer_blank");
  const good = json({ values: fixture(10) });
  for (const content of [null, good.slice(0, -1), good + good, hidden + good])
    reject(envelope({ content }), "answer_json");
  for (const payload of [
    null,
    [],
    fixture(10),
    { nested: { values: fixture(10) } },
  ])
    reject(direct(payload), "answer_keys");
  for (const v of [null, true, "1", [], {}])
    reject(direct({ values: [v, ...fixture(9)] }), "values_type");
  reject(direct({ values: "not an array" }), "values_type");
  reject(envelope({ content: good.replace("0.125", "1e999") }), "values_type");
});

test("only one matching read-only call with empty object arguments", () => {
  const fn = call(10);
  const invalid = (r, reason) => reject(r, reason, 10, "assisted");
  invalid(direct({ values: fixture(10) }), "finish_reason");
  for (const tools of [[], [fn, fn]]) invalid(assisted(...tools), "tool_count");
  for (const tool of [
    call(20),
    { ...fn, id: "" },
    { ...fn, id: "bad\nid" },
    { ...fn, type: "web" },
    { ...fn, function: { name: hidden, arguments: "{}" } },
  ])
    invalid(assisted(tool), "tool_identity");
  for (const args of [
    null,
    {},
    "",
    "[]",
    "false",
    "null",
    '{"n":10}',
    '{"code":"PRIVATE_MARKER"}',
  ])
    invalid(
      assisted({ ...fn, function: { ...fn.function, arguments: args } }),
      "tool_arguments",
    );
  invalid(
    assisted({
      ...fn,
      function: { ...fn.function, arguments: '{"k":1,"k":2}' },
    }),
    "duplicate_key",
  );
});
