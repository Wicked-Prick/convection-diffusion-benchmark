// Local files only. Never use a response's own coordinates, references or scores.
import { readFileSync } from "node:fs";
import { isDeepStrictEqual } from "node:util";
import { STEP, TRANSPORT } from "../cases.ts";
import { sample, serializeSample } from "./sample-plan.mjs";

function check(ok, reason) {
  if (!ok) throw Error(reason);
}

function parseUnique(text) {
  check(typeof text === "string", "JSON");
  // In valid JSON each colon outside a string introduces one object member.
  // JSON.parse collapses duplicate names, including escaped variants.
  let members = 0;
  let parsed;
  try {
    parsed = JSON.parse(text, (_, value) => {
      if (value && typeof value === "object" && !Array.isArray(value))
        members += Object.keys(value).length;
      return value;
    });
  } catch {
    throw Error("invalid JSON");
  }
  const structure = text.replace(/"(?:[^"\\]|\\.)*"/gu, "");
  check(members === structure.split(":").length - 1, "duplicate key");
  return parsed;
}

function shortText(value, limit) {
  return (
    typeof value === "string" &&
    value.length > 0 &&
    value === value.trim() &&
    [...value].length <= limit &&
    !/[\p{Cc}\p{Cf}\p{Cs}\p{Zl}\p{Zp}\x60]|<\/?[a-z][\w:-]*(?:\s[^<>]*)?\/?>/iu.test(
      value,
    )
  );
}

function checkedResponse(plan, r) {
  check(
    r?.model === "deepseek-flash" &&
      typeof r.id === "string" &&
      r.id.trim() &&
      !Object.hasOwn(r, "error") &&
      Array.isArray(r.choices) &&
      r.choices.length === 1,
    "provider response",
  );
  const choice = r.choices[0];
  check(choice?.finish_reason === "stop", "incomplete");
  const obj = parseUnique(choice.message?.content);
  check(
    Array.isArray(obj?.values) &&
      Object.keys(obj).length === 2 &&
      obj.values.length === plan.points.length &&
      obj.values.every((v) => Number.isFinite(v) && Number.isFinite(v * v)),
    "values",
  );
  const m = obj.method_summary;
  check(
    m &&
      Object.keys(m).length === 3 &&
      ["analytical", "discretization", "other"].includes(m.approach) &&
      shortText(m.formula_or_scheme, 240) &&
      shortText(m.check, 180),
    "method_summary",
  );
  // Untrusted model description. Render as plain text only, never evaluate it.
  return { values: obj.values, method_summary: m };
}

export function validateSample(raw, id) {
  return checkedResponse(sample(id), parseUnique(raw));
}

function decimal(s) {
  check(
    /^-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?$/u.test(s) && Number.isFinite(+s),
    "number",
  );
  return +s;
}

export function sampleReferences(id, csv) {
  const plan = sample(id);
  const [header, ...rows] = csv.trim().split(/\r?\n/u);
  check(header === "case_id,n,x,y,exact,fvm", "profile header");
  const index = new Map();
  for (const row of rows) {
    const [type, size, ...cells] = row.split(",");
    const n = decimal(size);
    const step = type === STEP;
    check(
      (step || type === TRANSPORT) &&
        (n === 1000 || n === 100 || n === (step ? 10 : 8)) &&
        cells.length === 4,
      "profile grid",
    );
    const [x, y, supplied, fvm] = cells.map(decimal);
    const i = Math.floor(x * n);
    const xc = (i + 0.5) / n;
    const yc = step ? (n - i - 0.5) / n : n === 100 ? 0.565 : 0.5625;
    const exact = step ? (yc > xc ? 100 : 0) : xc * xc - yc * yc - 0.05;
    const key = [type, n, xc, yc].join(",");
    check(
      i >= 0 &&
        i < n &&
        Math.abs(x - xc) < 1e-14 &&
        Math.abs(y - yc) < 1e-14 &&
        (step ? supplied === exact : Math.abs(supplied - exact) < 1e-14) &&
        (!step || (fvm >= -1e-12 && fvm <= 100 + 1e-12)) &&
        !index.has(key),
      "profile point",
    );
    index.set(key, { exact, fvm });
  }
  check(index.size === 10 + 100 + 1000 + 8 + 100 + 1000, "incomplete profiles");
  return plan.points.map(([x, y]) => {
    const row = index.get([plan.case_id, plan.n, x, y].join(","));
    check(row, "missing point");
    return { x, y, ...row };
  });
}

function errors(rows, ref) {
  const errors = rows.map((p) => Math.abs(p.value - p[ref]));
  const rmse = Math.sqrt(errors.reduce((s, e) => s + e * e, 0) / rows.length);
  check(Number.isFinite(rmse), "overflow");
  return { rmse, max: Math.max(...errors) };
}

export function scoreSample(id, savedJson, profilesCsv) {
  const plan = sample(id);
  const download = parseUnique(savedJson);
  // A UI export also includes metrics. Recompute them from the original
  // request, final answer and independent profiles, ignoring stored scores.
  const saved =
    download?.mode === "live" &&
    download.status === "valid" &&
    download.http >= 200 &&
    download.http < 300
      ? {
          sample_id: download.sample_id,
          request: download.request,
          response: download.response,
        }
      : download;
  check(
    saved?.sample_id === id &&
      Object.keys(saved).length === 3 &&
      isDeepStrictEqual(saved.request, JSON.parse(serializeSample(id))),
    "sample/request mismatch",
  );
  const { values, method_summary } = checkedResponse(plan, saved.response);
  const points = sampleReferences(id, profilesCsv).map((p, k) => ({
    ...p,
    value: values[k],
  }));
  return {
    ...plan,
    scope: "Выборка в заданных точках, не полное поле",
    count: points.length,
    method_source: "Описание метода со слов модели",
    method_summary,
    exact: errors(points, "exact"),
    fvm: errors(points, "fvm"),
    points,
  };
}

if (import.meta.main) {
  try {
    const [id, file, csv] = process.argv.slice(2);
    if (
      process.argv.length !== 5 ||
      file.startsWith("-") ||
      csv.startsWith("-")
    )
      throw Error();
    sample(id);
    const result = scoreSample(
      id,
      readFileSync(file, "utf8"),
      readFileSync(csv, "utf8"),
    );
    console.log(JSON.stringify(result, null, 2));
  } catch {
    // The parser's error message may contain part of a private input file.
    console.error(
      "Проверьте sample_id, сохранённый JSON запроса и ответа, profiles.csv.",
    );
    process.exitCode = 1;
  }
}
