import test from "node:test";
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { spawnSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import { sample, serializeSample } from "./sample-plan.mjs";
import {
  sampleReferences,
  scoreSample,
  validateSample,
} from "./sample-score.mjs";

const coarse = "step-xx-n10",
  fine = "step-xx-n1000",
  smooth = "transport-t005-n1000";
const ids = [coarse, fine, smooth];

test("only the named ordered samples, never legacy slots or Cartesian products", () => {
  for (const id of [1, 9, "1", "all", "", "__proto__", null, {}, [fine]])
    assert.throws(() => serializeSample(id));
  const xs = [
    Array.from({ length: 10 }, (_, i) => (i + 0.5) / 10),
    [
      0.0495, 0.2495, 0.4495, 0.4845, 0.4995, 0.5005, 0.5155, 0.5505, 0.7505,
      0.9505,
    ],
    Array.from({ length: 8 }, (_, i) => (i + 0.5) / 8),
  ];
  for (const [k, id] of ids.entries()) {
    const pairs = sample(id).points;
    assert.deepEqual(
      pairs.map((p) => p[0]),
      xs[k],
    );
    assert.deepEqual(
      pairs.map((p) => p[1]),
      k === 2 ? Array(8).fill(0.5625) : xs[k].toReversed(),
    );
    const prompt = JSON.parse(serializeSample(id)).messages[1].content;
    assert.ok(prompt.includes("points=" + JSON.stringify(pairs)));
    assert.ok(prompt.includes("ровно из " + pairs.length + " конечных чисел"));
    assert.match(prompt, /values и method_summary/u);
  }
});

test("reviewed request bytes contain no local inputs, references or scoring", () => {
  const hashes = [
    "2937242656659d12fe359ff6e666279adb9c31ec4526d6731290451353a20738",
    "ff17dd3ce033fffa614aae91d93d61cc0f0994a17a00012327d8260e063963fd",
    "6d17c2eadadf990b1b6945d6ee3ee9c6e829c216d61f0eb43bb5803d842ccee4",
  ];
  for (const [k, id] of ids.entries()) {
    const dirty = {
      source: "PRIVATE_MARKER",
      exact: [987654321],
      fvm: [123456789],
    };
    sample(id).points[0][0] = dirty.exact[0];
    const text = serializeSample(id, dirty);
    assert.doesNotMatch(
      text,
      /PRIVATE_MARKER|987654321|123456789|sample_id|slot|reference|exact|fvm|rmse|МКО|x\*x-y\*y-t|y>x|y<x/i,
    );
    assert.equal(createHash("sha256").update(text).digest("hex"), hashes[k]);
  }
});

// Synthetic in-memory data for parsing and arithmetic tests only.
const rows = [];
for (const [n, step] of [
  [10, true],
  [100, true],
  [100, false],
  [1000, true],
  [8, false],
  [1000, false],
]) {
  for (let i = 0; i < n; i++) {
    const x = (i + 0.5) / n,
      y = step ? 1 - x : n === 100 ? 0.565 : 0.5625;
    const exact = step ? (x < 0.5 ? 100 : 0) : x * x - y * y - 0.05;
    rows.push(
      [
        step ? "pure_convection_step" : "convection_diffusion",
        n,
        x,
        y,
        exact,
        step ? 25 : x,
      ].join(","),
    );
  }
}
const csv = ["case_id,n,x,y,exact,fvm", ...rows.toReversed()].join("\r\n");
const values = Array(10).fill(0);
const method_summary = {
  approach: "other",
  formula_or_scheme: "Тест: проверка структуры.",
  check: "Контроль длины.",
};
const body = JSON.stringify({ values, method_summary });
function record(id = coarse, content = body) {
  return {
    sample_id: id,
    request: JSON.parse(serializeSample(id)),
    response: {
      model: "deepseek-flash",
      id: "fixture",
      choices: [
        { finish_reason: "stop", message: { role: "assistant", content } },
      ],
      exact: values,
      fvm: values,
      private: "PRIVATE_MARKER",
    },
  };
}

test("match CSV coordinates in request order, recompute exact and ignore response extras", () => {
  for (const id of [coarse, fine]) {
    const s = scoreSample(id, JSON.stringify(record(id)), csv);
    assert.equal(s.count, 10);
    assert.equal(s.exact.rmse, Math.sqrt(5000));
    assert.equal(s.exact.max, 100);
    assert.deepEqual(s.fvm, { rmse: 25, max: 25 });
    assert.doesNotMatch(JSON.stringify(s), /PRIVATE_MARKER/);
    assert.deepEqual(
      s.points.map((p) => [p.x, p.y]),
      sample(id).points,
    );
  }
  const xs = sample(smooth).points.map(([x]) => x);
  const s = scoreSample(
    smooth,
    JSON.stringify(
      record(smooth, JSON.stringify({ values: xs, method_summary })),
    ),
    csv,
  );
  assert.deepEqual(s.method_summary, method_summary);
  assert.equal(s.count, 8);
  assert.equal(s.t, 0.05);
  assert.deepEqual(s.fvm, { rmse: 0, max: 0 });
  assert.equal(s.points[0].exact, -0.3625);
});

test("reject wrong request even when both step samples have length ten", () => {
  const a = record();
  const reject = () =>
    assert.throws(() => scoreSample(fine, JSON.stringify(a), csv));
  reject();
  a.sample_id = fine;
  reject();
  a.request = record(fine).request;
  a.request.extra = "private";
  reject();
  const raw = JSON.stringify(record());
  assert.throws(() =>
    scoreSample(coarse, raw.replace('"id":', '"id":"other","id":'), csv),
  );
});

test("reject incomplete responses, malformed JSON, wrong shapes, duplicate keys and overflow", () => {
  for (const content of [
    "",
    "text " + body,
    body + "!",
    null,
    '{"values":[1e400]}',
    body.replace('"values":', '"va\\u006cues":[],"values":'),
    body.replace('"approach":', '"approach":"other","approach":'),
    JSON.stringify({ values, method_summary, extra: 0 }),
    JSON.stringify({ values }),
    ...[
      values.slice(1),
      [...values, 0],
      ...["1", null, true, [], {}, 1e308].map((v) => Array(10).fill(v)),
    ].map((values) => JSON.stringify({ values, method_summary })),
  ])
    assert.throws(() =>
      scoreSample(coarse, JSON.stringify(record(coarse, content)), csv),
    );
  for (const patch of [
    { model: "mock-only" },
    { id: "" },
    { error: {} },
    { choices: [] },
    { choices: Array(2).fill(record().response.choices[0]) },
    { choices: [{ finish_reason: "length", message: { content: body } }] },
  ]) {
    const r = record();
    Object.assign(r.response, patch);
    assert.throws(() => scoreSample(coarse, JSON.stringify(r), csv));
  }
});

test("validate only saved response text, with no CSV, provider metadata or executable summary", () => {
  function raw(method_summary) {
    return JSON.stringify(
      record(coarse, JSON.stringify({ values, method_summary })).response,
    );
  }
  for (const approach of ["analytical", "discretization", "other"]) {
    const m = { ...method_summary, approach };
    assert.deepEqual(validateSample(raw(m), coarse), {
      values,
      method_summary: m,
    });
  }
  for (const patch of [
    { approach: "solver" },
    { check: null },
    { check: " " },
    { check: [] },
    { extra: "x" },
    { check: "x".repeat(181) },
    { formula_or_scheme: "x".repeat(241) },
    { check: "line\nbreak" },
    { check: "<script>code</script>" },
    { check: "\u202eabc" },
    { formula_or_scheme: "\x60code\x60" },
  ])
    assert.throws(() =>
      validateSample(raw({ ...method_summary, ...patch }), coarse),
    );
  assert.throws(() => validateSample(raw(method_summary), smooth));
  assert.throws(() => validateSample(raw(method_summary), 1));
  assert.throws(
    () => validateSample("PRIVATE_MARKER", coarse),
    /^Error: invalid JSON$/,
  );
});

test("reject missing, duplicated, shifted or mislabeled CSV data", () => {
  const row = rows[0];
  for (const bad of [
    csv.replace("exact,fvm", "fvm,exact"),
    csv.replace(row, ""),
    csv + "\n" + row,
    ...[
      "0.05,0.94,100,25",
      "0.05,0.95,0,25",
      "0.05,0.95,100,",
      "0.05,0.95,100,NaN",
    ].map((cells) => csv.replace(row, "pure_convection_step,10," + cells)),
  ])
    assert.throws(() => sampleReferences(coarse, bad));
});

test("CLI prints one body only and refuses batch, send and missing file arguments", () => {
  const run = (name, ...args) =>
    spawnSync(
      process.execPath,
      [
        fileURLToPath(new URL("./sample-" + name + ".mjs", import.meta.url)),
        ...args,
      ],
      { encoding: "utf8" },
    );
  const p = run("plan", fine);
  assert.equal(p.status, 0);
  assert.equal(p.stdout.trim(), serializeSample(fine));
  for (const child of [
    run("plan"),
    run("plan", coarse, fine),
    run("plan", fine, "--send"),
    run("score", fine),
  ]) {
    assert.equal(child.status, 1);
    assert.equal(child.stdout, "");
  }
});
