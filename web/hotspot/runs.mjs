import { createHash } from "node:crypto";
import {
  hotspotRequest,
  readReply,
  validationCategory,
  withToolResult,
  checkValues,
  scoreHotspot,
} from "./protocol.mjs";

export const protocol = "values-v2";
const table = "hotspot_values_runs";
const columns = [
  "kind",
  "mode",
  "created",
  "status",
  "ms",
  "model",
  "calls",
  "tool_called",
  "result",
  "metrics",
  "reference_sha256",
];
const hash = (obj) =>
  createHash("sha256").update(JSON.stringify(obj)).digest("hex");

export async function hotspotPage(db, mode) {
  const runs = await db(table)
    .where({ mode })
    .select(...columns)
    .orderBy("kind");
  const archive = await db("hotspot_runs")
    .where({ mode })
    .select(...columns)
    .orderBy("kind");
  return { mode, protocol, runs, archive };
}

export async function hotspotRun(db, mode, kind, archived = false) {
  if (!["direct", "assisted"].includes(kind)) return null;
  return (
    (await db(archived ? "hotspot_runs" : table)
      .where({ mode, kind })
      .first(...columns, "request")) ?? null
  );
}

// Comparison is assembled locally, never included in a first provider request.
// Refuse to attach a rebuilt reference to an attempt with a different digest.
export function exportValues(row, study) {
  const { case_id, points, values } = study;
  const match = row.reference_sha256 === hash(values);
  const comparison =
    match && row.status === "valid" && row.mode === "live"
      ? points.map(([x, y], i) => ({
          point: i + 1,
          x,
          y,
          numerical: values[i],
          model_value: row.result.values[i],
          absolute_error: Math.abs(row.result.values[i] - values[i]),
        }))
      : null;
  return {
    ...row,
    case_id,
    protocol,
    scope: "16 fixed points",
    points,
    reference_matches: match,
    comparison,
  };
}

function pending(step, request) {
  return {
    step,
    status: "pending",
    request_sha256: hash(request),
    http: null,
    ms: null,
    model: null,
    id: null,
    usage: {},
  };
}

// Exercise the same parser and tool dispatcher with no transport or mock scores.
function mockReply(request, count) {
  const tool = request.tool_choice;
  const message = tool
    ? {
        tool_calls: [
          {
            id: "mock-tool",
            type: "function",
            function: { name: tool.function.name, arguments: "{}" },
          },
        ],
      }
    : {
        content: JSON.stringify({ values: Array(count).fill(0) }),
      };
  return JSON.stringify({
    id: "mock",
    model: "mock-only",
    choices: [
      {
        finish_reason: tool ? "tool_calls" : "stop",
        message: { role: "assistant", ...message },
      },
    ],
  });
}

async function issue(provider, request, call, signal, count) {
  const started = performance.now();
  call.status = "network";
  try {
    signal.throwIfAborted();
    const mock = provider.mode === "mock";
    let text;
    if (mock) {
      text = mockReply(request, count);
    } else {
      const res = await provider.send(JSON.stringify(request), signal);
      call.http = res.status;
      if (!res.ok) {
        call.status = "http";
        await res.body?.cancel();
        return;
      }
      text = await res.text();
    }
    signal.throwIfAborted();
    call.status = "invalid";
    const reply = readReply(
      text,
      call,
      Boolean(request.tools),
      provider.key,
      mock,
    );
    call.status = "valid";
    return reply;
  } catch (e) {
    if (signal.aborted || e?.name === "TimeoutError") call.status = "timeout";
    else if (call.status === "invalid")
      call.validation_error = validationCategory(e);
    // Error messages may contain provider or private request material.
  } finally {
    call.ms = Math.round(performance.now() - started);
  }
}

// No loops, retries, resumable slots, or outbound requests before a committed
// reservation. A crash can leave "pending" with an unknown billing outcome.
export async function attemptHotspot(
  db,
  provider,
  kind,
  values,
  timeoutMs = 120000,
) {
  const { mode } = provider;
  if (!["live", "mock"].includes(mode)) throw Error("Disabled");
  const request = hotspotRequest(kind);
  checkValues(values);
  const reference = [...values];
  const calls = [pending(1, request)];
  const [slot] = await db(table)
    .insert({
      mode,
      kind,
      status: "pending",
      request,
      calls: JSON.stringify(calls),
      reference_sha256: hash(reference),
    })
    .onConflict(["mode", "kind"])
    .ignore()
    .returning("kind");
  if (!slot) return null;

  const start = performance.now();
  const signal = AbortSignal.timeout(timeoutMs);
  async function persist(patch) {
    const changed = await db(table)
      .where({ mode, kind, status: "pending" })
      .update({
        ...patch,
        calls: JSON.stringify(calls),
        ms: Math.round(performance.now() - start),
      });
    if (changed !== 1) throw Error("Hotspot reservation lost");
  }
  let reply = await issue(
    provider,
    request,
    calls[0],
    signal,
    reference.length,
  );
  if (kind === "assisted" && calls[0].status === "valid") {
    // Execute the sole read-only lookup once. Persist the first response audit
    // and second request intent together; no transcript or reasoning is stored.
    const followup = withToolResult(reply, reference);
    calls[0].tool_call_id = reply;
    calls.push(pending(2, followup));
    await persist({ tool_called: true, model: calls[0].model });
    reply = await issue(provider, followup, calls[1], signal, reference.length);
  }
  const status = calls.at(-1).status;
  const record = { status, model: calls[0].model };
  if (status === "valid" && mode === "live") {
    record.result = reply;
    record.metrics = scoreHotspot(reply.values, reference);
  }
  await persist(record);
  return { mode, protocol, kind, status };
}
