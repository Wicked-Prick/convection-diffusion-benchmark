import assert from "node:assert/strict";
import { test } from "node:test";
import { readFileSync } from "node:fs";
import {
  decode,
  parseRows,
  accounting,
  runOne,
  mockReply,
} from "./protocol.mjs";
import { plan, slots, ids, inputReserve } from "./plan.mjs";
import { reference, fieldCsv, measure } from "./numerics.ts";
import { solve } from "../solver.ts";
import { solveStep } from "../step.ts";

test("six complete fields on identical centres, original PowerLaw and isolated benchmark sizes", () => {
  for (const id of ids) {
    const { solve: field, n, exact, task } = reference(id);
    const vals = Array.from(field());
    if (task === "transport") {
      const old = solve(n, 0.005, 0.05);
      assert.deepEqual(vals, old.field);
      assert.deepEqual(exact, old.exact);
    } else {
      assert.throws(() => solveStep(n));
      vals.forEach((v, p) => {
        const i = p % n,
          j = Math.floor(p / n);
        assert.equal(exact[p], j === i ? 50 : j > i ? 100 : 0);
        assert.equal(v, ((i ? vals[p - 1] : 100) + (j ? vals[p - n] : 0)) / 2);
      });
    }
  }
  const row = measure("step-8");
  assert.equal(row.samples_ms.length, 15);
  assert.equal(row.samples_ms.toSorted((a, b) => a - b)[7], row.median_ms);
  assert.equal(fieldCsv(row).trim().split("\n").length, 65);
  assert.throws(() => fieldCsv(row, [5]));
});

test("direct fixed task prompts only; protected archive and bounded single-shot budget", async () => {
  const source = readFileSync(new URL("./plan.mjs", import.meta.url), "utf8");
  assert.doesNotMatch(source, /^import |process\.|fetch\(/m);
  assert.deepEqual(slots, [
    "step-8",
    "step-16",
    "step-64",
    "transport-16",
    "transport-64",
  ]);
  for (const id of ids) {
    const { request, n } = plan(id);
    const s = JSON.stringify(request);
    assert.equal(
      s,
      JSON.stringify(
        plan(id, {
          exact: ["SENTINEL"],
          initial: "DO NOT SEND",
          file: "private.pdf",
        }).request,
      ),
    );
    assert.doesNotMatch(
      s,
      /SENTINEL|DO NOT SEND|pdf|analytic|exact\b|PowerLaw|reference|x\*x-y\*y-t|y\s*[<>]\s*x|\btool|method_summary|https:|values\s*["=:]|\d+\.\d+[, ]\d+\.\d+/i,
    );
    assert.deepEqual(Object.keys(request), [
      "model",
      "thinking",
      "max_tokens",
      "messages",
    ]);
    assert.equal(request.messages.length, 1);
    assert.equal(request.model, "deepseek-flash");
    assert.equal(request.thinking.type, "disabled");
    assert.ok(request.messages[0].content.includes("all " + n * n + " values"));
    assert.ok(Buffer.byteLength(s) < inputReserve);
    const good = decode(JSON.stringify(mockReply(n)), n, "mock");
    assert.deepEqual(
      good.values,
      Array.from({ length: n * n }, (_, p) => p + 7),
    );
  }
  assert.equal(
    slots.reduce((a, k) => a + plan(k).request.max_tokens, 0),
    110592,
  );
  for (const id of ["transport-8", "step-1000", "step-8/1", "__proto__"])
    await assert.rejects(runOne(id, { mode: "mock" }));
});

test("row grammar, actual counts, duplicate and swapped indices, incomplete length, no partial scores", () => {
  for (const n of [8, 16, 64]) {
    const content = mockReply(n).choices[0].message.content;
    const lines = content.split("\n");
    assert.equal(
      parseRows(content.replaceAll("\n", "\r\n") + "\r\n", n).values.length,
      n * n,
    );
    const bad = [
      ["column_count", content.replace(" 7 ", " "), n * n - 1],
      ["column_count", content.replace(" 7 ", " 7 7 "), n * n + 1],
      ["row_index", content.replace("0:", "1:"), n * n],
      ["row_index", content.replace("0:", "00:"), n * n],
      ["row_index", [lines[1], lines[0], ...lines.slice(2)].join("\n"), n * n],
      ["row_count", lines.slice(1).join("\n"), n * n - n],
      ["row_count", content + "\n" + lines[0], n * n + n],
      ...[
        "NaN",
        "true",
        "1e700",
        "-",
        "0.1.0",
        "3,14",
        '"7"',
        "∞",
        "01",
        "1.0000000000000",
      ].map((v) => [
        "number_format",
        content.replace(" 7 ", " " + v + " "),
        n * n,
      ]),
    ];
    for (const [reason, body, observed] of bad) {
      const { values, diagnostic } = parseRows(body, n);
      assert.equal(diagnostic.category, reason);
      assert.equal(diagnostic.observed, observed);
      assert.equal(values, undefined);
      assert.equal(diagnostic.lengths.length, diagnostic.rows);
    }
    const cut = parseRows(content.slice(0, 120), n, "length");
    assert.equal(cut.diagnostic.category, "finish_length");
    assert.ok(cut.diagnostic.numeric < n * n);
    assert.equal(cut.values, undefined);
  }
});
const usage = {
  prompt_tokens: 392,
  completion_tokens: 2487,
  total_tokens: 2879,
  prompt_cache_hit_tokens: 0,
  prompt_cache_miss_tokens: 392,
};
test("cache hit, miss, unknown and off-peak; incomplete usage is never guessed", () => {
  const peak = "2026-12-21T02:00:00Z",
    weekend = "2026-12-20T02:00:00Z";
  assert.equal(accounting(usage, weekend).usd, 0.001551);
  assert.equal(accounting(usage, peak).usd, 0.003102);
  assert.equal(
    accounting(
      { ...usage, prompt_cache_hit_tokens: 300, prompt_cache_miss_tokens: 92 },
      peak,
    ).usd,
    0.0030138,
  );
  const unknown = accounting(
    { ...usage, prompt_cache_hit_tokens: null, prompt_cache_miss_tokens: null },
    weekend,
  );
  assert.equal(unknown.usage.hit, null);
  assert.equal(unknown.cache, "all_miss_assumed");
  assert.equal(accounting({ ...usage, total_tokens: 1 }, peak).usd, null);
});
test("one fake dispatch per slot, usage retained on rejection, no raw, guesses or tool calls", async () => {
  for (const id of slots) {
    let count = 0;
    const { n } = plan(id),
      msg = mockReply(n);
    const mock = await runOne(id, {
      mode: "mock",
      send: () => {
        count++;
      },
    });
    assert.equal(mock.status, "valid");
    assert.equal(mock.values, undefined);
    assert.equal(mock.usd, null);
    const provider = {
      mode: "live",
      send: async (body) => {
        assert.deepEqual(JSON.parse(body), plan(id).request);
        count++;
        return Response.json({ ...msg, model: "deepseek-flash", usage });
      },
    };
    msg.choices[0].message.reasoning_content = "PRIVATE";
    const r = await runOne(id, provider);
    assert.equal(count, 1);
    assert.equal(r.values.length, n * n);
    assert.equal(r.status, "valid");
    assert.equal(r.usage.input, 392);
    assert.ok(!JSON.stringify(r).includes("PRIVATE"));
    msg.choices[0].finish_reason = "length";
    const cut = await runOne(id, provider);
    assert.equal(count, 2);
    assert.equal(cut.diagnostic.category, "finish_length");
    assert.equal(cut.status, "invalid");
    assert.equal(cut.usage.output, 2487);
    assert.ok(cut.usd > 0);
    assert.equal(cut.metrics, undefined);
    assert.equal(cut.diagnostic.observed, n * n);
    assert.equal(cut.values, undefined);
    msg.choices[0].message.tool_calls = [{}];
    assert.equal(
      (await runOne(id, provider)).diagnostic.category,
      "provider_envelope",
    );
  }
  let calls = 0;
  for (const [category, fn] of [
    [
      "timeout",
      () => {
        throw new DOMException("", "TimeoutError");
      },
    ],
    [
      "network",
      () => {
        throw Error("PRIVATE");
      },
    ],
    ["http", () => new Response("", { status: 429 })],
    ["invalid", () => new Response("not JSON")],
  ]) {
    const r = await runOne("step-8", {
      mode: "live",
      send: () => {
        calls++;
        return fn();
      },
    });
    assert.equal(r.status, category);
    assert.ok(!JSON.stringify(r).includes("PRIVATE"));
  }
  assert.equal(calls, 4);
});

test("five successful mock receipts required, reserve all remaining peak costs and close on unconfirmed usage", async () => {
  const { assess } = await import("./budget.mjs");
  const receipts = await Promise.all(
    slots.map((id) => runOne(id, { mode: "mock" })),
  );
  assert.equal(assess(receipts.slice(1)).allowed, false);
  assert.deepEqual(assess(receipts), {
    allowed: true,
    input: 10240,
    output: 110592,
    nanoUSD: 135782400,
  });
  const change = structuredClone(receipts);
  change[0].request.max_tokens++;
  assert.equal(assess(change).allowed, false);
  const r = await runOne("step-8", {
    mode: "live",
    send: () =>
      Response.json({
        ...mockReply(8),
        model: "deepseek-flash",
        usage: {
          prompt_tokens: 360,
          completion_tokens: 260,
          total_tokens: 620,
        },
      }),
  });
  assert.equal(r.status, "valid");
  assert.equal(r.actual_count, 64);
  assert.ok(r.response_ms <= r.ms && r.response_ms >= 0);
  assert.equal(assess([...receipts, r]).allowed, true);
  for (const mutation of [
    { usage: null },
    { usage: { input: 2049, output: 260, total: 2309 } },
    { status: "pending" },
    { status: "timeout" },
    { http: 500 },
    { returned_model: null },
    { finish_reason: null },
  ]) {
    assert.equal(assess([...receipts, { ...r, ...mutation }]).allowed, false);
  }
});
