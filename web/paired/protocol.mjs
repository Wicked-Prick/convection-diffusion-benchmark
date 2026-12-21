import { plan, slots, inputReserve, version } from "./plan.mjs";
import { compute, engine } from "../native/run.mjs";
import { STEP, TRANSPORT } from "../cases.ts";
import { errors } from "../results.ts";
export { slots };
const count = (x) => Number.isSafeInteger(x) && x >= 0 && x <= 2_000_000;
// Never export arbitrary provider properties, prose or unsuccessful values.
export function accounting(u, date) {
  const p = u?.prompt_tokens,
    c = u?.completion_tokens,
    total = u?.total_tokens;
  if (![p, c, total].every(count) || p + c !== total)
    return { usage: null, usd: null };
  let hit = u.prompt_cache_hit_tokens ?? u.prompt_tokens_details?.cached_tokens,
    miss = u.prompt_cache_miss_tokens;
  if (hit == null && count(miss)) hit = p - miss;
  if (miss == null && count(hit)) miss = p - hit;
  const known = count(hit) && count(miss) && hit + miss === p;
  const d = new Date(date),
    h = d.getUTCHours();
  // In a weekday peak window assume a non-holiday (upper estimate).
  const peak =
    d.getUTCDay() >= 1 &&
    d.getUTCDay() <= 5 &&
    ((h >= 1 && h < 4) || (h >= 6 && h < 10));
  if (!Number.isFinite(d.valueOf())) throw Error("date");
  const charge =
    ((known ? hit : 0) * 6 + (known ? miss : p) * 300 + c * 1200) /
    (peak ? 1e9 : 2e9);
  return {
    usage: {
      input: p,
      output: c,
      total,
      hit: known ? hit : null,
      miss: known ? miss : null,
    },
    usd: charge,
    estimate: true,
    pricing_date: "2026-12-21",
    tariff: peak ? "peak_assumed" : "off_peak",
    cache: known ? "usage" : "all_miss_assumed",
  };
}
const decimal = /^-?(?:0|[1-9][0-9]*)(?:\.[0-9]{1,12})?$/;
export function parseRows(text, n, finish = "stop") {
  if (![8, 16, 64].includes(n)) throw RangeError("grid");
  const d = {
    expected: n * n,
    bytes: null,
    rows: null,
    lengths: null,
    observed: null,
    numeric: null,
  };
  const fail = (category) => ({ diagnostic: { ...d, category } });
  if (typeof text !== "string")
    return fail(finish === "length" ? "finish_length" : "missing_content");
  d.bytes = Buffer.byteLength(text);
  if (d.bytes > 512 * 1024) return fail("content_size");
  const lines =
    text === ""
      ? []
      : text.replace(/\r\n/g, "\n").replace(/\n$/, "").split("\n");
  d.rows = lines.length;
  if (lines.length > 256) return fail("too_many_rows");
  d.lengths = [];
  d.numeric = 0;
  d.observed = 0;
  const field = [];
  let reason = null;
  for (const [j, line] of lines.entries()) {
    const k = line.indexOf(":");
    if (k < 0 || line.slice(0, k) !== String(j)) reason ??= "row_index";
    if (k < 0) {
      d.lengths.push(null);
      continue;
    }
    const s = line.slice(k + 1).replace(/^ +| +$/g, "");
    const tokens = s ? s.split(/ +/) : [];
    d.lengths.push(tokens.length);
    d.observed += tokens.length;
    if (tokens.length !== n) reason ??= "column_count";
    for (const token of tokens) {
      const v = Number(token);
      if (token.length > 32 || !decimal.test(token) || !Number.isFinite(v)) {
        reason ??= "number_format";
        continue;
      }
      d.numeric++;
      field.push(v);
    }
  }
  if (finish === "length") return fail("finish_length");
  if (finish !== "stop") return fail("finish_reason");
  if (lines.length !== n) return fail("row_count");
  if (reason) return fail(reason);
  return { values: field, diagnostic: { ...d, category: "ok" } };
}

function envelope(text) {
  if (typeof text !== "string" || text.length > 1_048_576) return null;
  let members = 0;
  try {
    const root = JSON.parse(text, (_, v) => {
      if (v && typeof v === "object" && !Array.isArray(v))
        members += Object.keys(v).length;
      return v;
    });
    if (
      members !==
      text.replace(/"(?:[^"\\]|\\.)*"/gu, "").split(":").length - 1
    )
      return null;
    return root;
  } catch {
    return null;
  }
}
export function decode(text, n, mode) {
  const data = envelope(text),
    choice = data?.choices?.[0],
    message = choice?.message;
  if (
    !data ||
    data.model !== (mode === "live" ? "deepseek-flash" : "mock-only") ||
    data.error != null ||
    !Array.isArray(data.choices) ||
    data.choices.length !== 1 ||
    message?.role !== "assistant" ||
    (message.tool_calls != null &&
      (!Array.isArray(message.tool_calls) || message.tool_calls.length)) ||
    message.function_call != null ||
    message.server_tool_calls?.length ||
    typeof choice.finish_reason !== "string"
  )
    return { diagnostic: { category: "provider_envelope", expected: n * n } };
  return parseRows(message.content, n, choice.finish_reason);
}
export function mockReply(n) {
  return {
    model: "mock-only",
    choices: [
      {
        finish_reason: "stop",
        message: {
          role: "assistant",
          content: Array.from(
            { length: n },
            (_, j) =>
              j +
              ": " +
              Array.from({ length: n }, (_, i) => String(j * n + i + 7)).join(
                " ",
              ),
          ).join("\n"),
        },
      },
    ],
  };
}

export async function runOne(id, provider, timeoutMs = 600000) {
  if (!slots.includes(id) || !["mock", "live"].includes(provider.mode))
    throw RangeError("disabled");
  const { mode } = provider,
    { n, task, request } = plan(id);
  // Compute independently before any billable dispatch.
  const baseline =
    mode === "live"
      ? await compute(
          task === "step"
            ? { kind: STEP, n }
            : { kind: TRANSPORT, n, dt: 0.005, t: 0.05 },
        )
      : null;
  const created = new Date().toISOString();
  const audit = {
    id,
    protocol: version,
    mode,
    n,
    task,
    created,
    started_utc: created,
    response_ms: null,
    expected: n * n,
    actual_count: null,
    finish_reason: null,
    returned_model: null,
    model: mode === "mock" ? "mock-only" : request.model,
    request,
    max_input_estimate: inputReserve,
    timeout_ms: timeoutMs,
    scope: "full field",
    order: "p=j*N+i",
    centres: "((i+0.5)/N,(j+0.5)/N)",
    t: task === "step" ? null : 0.05,
    status: "network",
    http: null,
    ms: null,
    usage: null,
    usd: null,
    diagnostic: { category: "network", expected: n * n },
  };
  const signal = AbortSignal.timeout(timeoutMs),
    start = performance.now();
  try {
    const response =
      mode === "mock"
        ? Response.json(mockReply(n))
        : await provider.send(JSON.stringify(request), signal);
    audit.http = response.status;
    const text = await response.text();
    // Wall time to last byte includes serialization, transport and reading.
    audit.response_ms = performance.now() - start;
    audit.received_utc = new Date().toISOString();
    signal.throwIfAborted();
    const data = envelope(text);
    if (data?.model === audit.model) audit.returned_model = data.model;
    const finish = data?.choices?.[0]?.finish_reason;
    if (
      [
        "stop",
        "length",
        "content_filter",
        "tool_calls",
        "insufficient_system_resource",
      ].includes(finish)
    )
      audit.finish_reason = finish;
    if (mode === "live" && data?.model === request.model)
      Object.assign(audit, accounting(data.usage, created));
    if (!response.ok) {
      audit.status = "http";
      audit.diagnostic.category = "http";
    } else {
      const result = decode(text, n, mode);
      audit.diagnostic = result.diagnostic;
      // Count only valid numeric tokens from identifiable rows. A missing
      // index or an unreadable envelope is not evidence of a zero count.
      if (result.diagnostic.lengths?.every(Number.isInteger))
        audit.actual_count = result.diagnostic.numeric;
      audit.status = result.values ? "valid" : "invalid";
      // Test doubles prove parsing only. They cannot contribute scores or fields.
      if (result.values && mode === "live") {
        audit.values = result.values;
        audit.solver = engine;
        audit.metrics = {
          exact: errors(result.values, baseline.exact),
          powerlaw: errors(result.values, baseline.field),
        };
      }
    }
  } catch (e) {
    audit.status =
      signal.aborted || e?.name === "TimeoutError" ? "timeout" : "network";
    audit.diagnostic = { category: audit.status, expected: n * n };
    delete audit.values;
    delete audit.metrics;
  }
  audit.ms = performance.now() - start;
  audit.finished_utc = new Date().toISOString();
  return audit;
}
