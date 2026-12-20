// Offline protocol tests only. These fixtures are unrelated to numerical results.
import test from "node:test";
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import {
  fieldRequest,
  readFieldReply,
  fieldValidationCategory,
} from "./field-protocol.mjs";

const plans = [
  [
    16,
    4096,
    "2afe3880ef348dc88e3f93d48ba7f56c79aef82a6d770d5c904f7dec49cffc8a",
    "58edc6d1ccacf26bbce05ab9b5f2d3932220453b8bb573478b617116903b8f3f",
  ],
  [
    32,
    16384,
    "39092eb4f1f68b668e7ca364095fa1f35debeb412107e3208a033a215bbc412a",
    "76a06d7ae355ea6be10d4c5ead26ed7136ce14211feff119b8faa93954b8be7b",
  ],
  [
    64,
    65536,
    "f0f80e7e226e026fa9b12734f707fa469e0d1cbeaab38ffa6976a26860c95a50",
    "cb2a0b121be4a376226647c17d11d51bd4e4660c31d7e75eb672a1e289f2cccf",
  ],
];
const serialize = JSON.stringify;
const hidden = "PRIVATE_MARKER";
const valuesFor = (n) =>
  Array.from({ length: n * n }, (_, p) => (p + 1) / 8193);
function envelope(fields, reason = "stop") {
  return {
    model: "deepseek-flash",
    id: "fixture-1",
    usage: {
      prompt_tokens: 12,
      completion_tokens: 3,
      total_tokens: 15,
      extra: hidden,
    },
    choices: [
      {
        finish_reason: reason,
        message: { role: "assistant", reasoning_content: hidden, ...fields },
      },
    ],
  };
}
const direct = (data) => envelope({ content: serialize(data) });
const tool = (n) => ({
  id: "call_42",
  type: "function",
  function: { name: "solve_hotspot_n" + n, arguments: "{}" },
});
const assisted = (...tools) =>
  envelope({ tool_calls: tools, content: hidden }, "tool_calls");
const parse = (r, k = "direct", n = 16) =>
  readFieldReply(serialize(r), {}, k, n);
function rejects(r, category, kind = "direct", n = 16) {
  const call = {};
  const text = typeof r === "string" ? r : serialize(r);
  assert.throws(
    () => readFieldReply(text, call, kind, n, "sample-redaction-marker"),
    (e) => {
      assert.equal(fieldValidationCategory(e), category);
      assert.doesNotMatch(
        String(e) + serialize(call),
        /PRIVATE_MARKER|redaction-marker|reasoning_content/,
      );
      return true;
    },
  );
}

test("fields: six fixed request bodies have no sample, reference or prior answer", () => {
  for (const [n, budget, dh, ah] of plans) {
    const first = fieldRequest("direct", n, {
      reference: valuesFor(n),
      source: hidden,
    });
    const second = fieldRequest("assisted", n, {
      reference: valuesFor(n),
      source: hidden,
    });
    for (const [r, digest] of [
      [first, dh],
      [second, ah],
    ]) {
      const body = serialize(r);
      assert.equal(createHash("sha256").update(body).digest("hex"), digest);
      assert.doesNotMatch(
        body,
        /PRIVATE_MARKER|points=|method_summary|RMSE|reference|exact|reasoning_content|0\.5625|0\.000122/i,
      );
      assert.equal(r.model, "deepseek-flash");
      assert.deepEqual(r.thinking, { type: "disabled" });
      assert.deepEqual(
        r.messages.map((m) => m.role),
        ["system", "user"],
      );
      const task = r.messages[1].content;
      for (const fragment of [
        "t=0.18",
        "N=" + n,
        "x=(i+0.5)/N",
        "y=(j+0.5)/N",
        "p=j*N+i",
        "слева направо",
        "с юга на север",
        String(n * n),
      ])
        assert.ok(task.includes(fragment));
    }
    assert.deepEqual(
      first.messages[1].content.split("\n").slice(0, 8),
      second.messages[1].content.split("\n").slice(0, 8),
    );
    assert.equal(first.max_tokens, budget);
    assert.deepEqual(first.response_format, { type: "json_object" });
    assert.ok(!first.tools && !first.tool_choice);
    assert.equal(second.max_tokens, 256);
    assert.ok(!second.response_format);
    assert.equal(second.tools.length, 1);
    assert.deepEqual(second.tool_choice, {
      type: "function",
      function: { name: "solve_hotspot_n" + n },
    });
    assert.equal(
      second.tools[0].function.name,
      second.tool_choice.function.name,
    );
    assert.deepEqual(second.tools[0].function.parameters, {
      type: "object",
      properties: {},
      additionalProperties: false,
    });
  }
});

test("fields: only the three integer grids and two arms are supported", () => {
  for (const n of [
    0,
    8,
    16.5,
    "16",
    [16],
    null,
    undefined,
    128,
    {},
    NaN,
    Infinity,
  ]) {
    assert.throws(() => fieldRequest("direct", n));
    assert.throws(() =>
      readFieldReply(serialize(assisted(tool(16))), {}, "assisted", n),
    );
  }
  for (const k of ["mock", "live", "all", "", ["direct"], null, {}]) {
    assert.throws(() => fieldRequest(k, 16));
    assert.throws(() => parse(direct({ values: valuesFor(16) }), k));
  }
});

test("fields: full row-major arrays survive 64 KiB, every ancillary field is dropped", () => {
  for (const [n] of plans) {
    const values = valuesFor(n);
    const content = {
      values,
      case_id: hidden,
      method_summary: hidden,
      score: hidden,
      raw: hidden,
    };
    if (n === 64) assert.ok(serialize(content).length > 65536);
    for (const [kind, r, expected] of [
      ["direct", direct(content), { values }],
      ["assisted", assisted(tool(n)), { tool_call_id: "call_42" }],
    ]) {
      const call = { step: 1 };
      const actual = readFieldReply(serialize(r), call, kind, n);
      assert.deepEqual(actual, expected);
      assert.deepEqual(call, {
        step: 1,
        model: "deepseek-flash",
        id: "fixture-1",
        usage: { prompt_tokens: 12, completion_tokens: 3, total_tokens: 15 },
      });
      r.model = "mock-only";
      rejects(r, "provider_envelope", kind, n);
      assert.deepEqual(
        readFieldReply(serialize(r), {}, kind, n, undefined, true),
        expected,
      );
    }
  }
});

test("fields: wrong size, nested arrays, non-numeric values and damaged JSON fail closed", () => {
  const values = valuesFor(16),
    good = serialize({ values });
  rejects(direct({ values }), "values_count", "direct", 32);
  for (const xs of [values.slice(1), [...values, 0], Array(16).fill(0), []])
    rejects(direct({ values: xs }), "values_count");
  for (const v of ["1", null, true, {}, [1]])
    rejects(direct({ values: [v, ...values.slice(1)] }), "values_type");
  rejects(direct(values), "answer_keys");
  rejects(direct({ data: { values } }), "answer_keys");
  rejects(
    envelope({ content: good.replace(String(values[0]), "1e400") }),
    "values_type",
  );
  const extreme = Array(256).fill(-Number.MAX_VALUE);
  assert.deepEqual(parse(direct({ values: extreme })), { values: extreme });
  for (const content of ["", "  \n "])
    rejects(envelope({ content }), "answer_blank");
  for (const content of [good.slice(1), good + "!", null, good + good])
    rejects(envelope({ content }), "answer_json");
  rejects(
    envelope({
      content: good.replace('"values":', '"va\\u006cues":[],"values":'),
    }),
    "duplicate_key",
  );
  rejects(
    serialize(direct({ values })).replace(
      '"id":',
      '"id":"PRIVATE_MARKER","id":',
    ),
    "duplicate_key",
  );
  rejects(
    serialize(direct({ values })) + " ".repeat(1024 * 1024),
    "provider_json",
  );
});

test("fields: truncation, multiple completions, secrets and tools in direct answers are rejected", () => {
  const good = direct({ values: valuesFor(16) });
  for (const kind of ["direct", "assisted"])
    rejects(envelope({ content: " " }, "length"), "finish_length", kind);
  rejects(envelope({ content: " " }, "content_filter"), "finish_reason");
  rejects({ ...good, choices: [...good.choices, ...good.choices] }, "choices");
  rejects({ ...good, id: "sample-redaction-marker" }, "provider_json");
  rejects(
    envelope({
      content: serialize({
        values: valuesFor(16),
        extra: "sample-redaction-marker",
      }).replace("redaction", "redact\\u0069on"),
    }),
    "answer_json",
  );
  rejects(assisted(tool(16)), "unexpected_tool");
  rejects(
    envelope({
      content: good.choices[0].message.content,
      server_tool_calls: [tool(16)],
    }),
    "unexpected_tool",
  );
  assert.equal(
    fieldValidationCategory({ category: "answer_json" }),
    "validation_other",
  );
});

test("fields: exactly one matching argument-free function, never arbitrary requests", () => {
  const fn = tool(16);
  rejects(direct({ values: valuesFor(16) }), "finish_reason", "assisted");
  for (const args of [[], [fn, fn]])
    rejects(assisted(...args), "tool_count", "assisted");
  for (const wrong of [
    tool(32),
    tool(64),
    { ...fn, id: "bad\n" },
    { ...fn, type: "web" },
    { ...fn, function: { name: "read_hotspot_v1", arguments: "{}" } },
  ])
    rejects(assisted(wrong), "tool_identity", "assisted");
  for (const raw of [
    "",
    null,
    {},
    "[]",
    "true",
    "null",
    '{"n":16}',
    '{"path":"PRIVATE_MARKER"}',
  ])
    rejects(
      assisted({ ...fn, function: { ...fn.function, arguments: raw } }),
      "tool_arguments",
      "assisted",
    );
});
