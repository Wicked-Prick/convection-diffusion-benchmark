import { randomUUID } from "node:crypto";
import {
  fieldRequest,
  readFieldReply,
  fieldValidationCategory,
} from "./field-protocol.mjs";
import { metrics, solveField } from "./field-solver.mjs";
import {
  decodeField,
  encodeField,
  fields,
  hash,
  metadata,
  protocol,
} from "./field-reference.mjs";

const table = "hotspot_field_runs";
function study(n) {
  const f = fields().find((f) => f.n === n);
  if (!f) throw RangeError("Unknown study");
  return f;
}
function present(row, full = false) {
  const { request, result_bytes, ...audit } = row;
  const { n, kind } = row,
    ref = study(n);
  const match = hash(encodeField(ref.reference, n)) === row.reference_sha256;
  const values = result_bytes
    ? decodeField(result_bytes, n, row.result_sha256)
    : null;
  return {
    ...audit,
    case_id: row.metadata.case_id,
    protocol,
    reference_matches: match,
    source: values ? (kind === "direct" ? "model" : "solver") : null,
    stored_bytes: result_bytes?.length ?? 0,
    result: values ? { values } : null,
    ...(full
      ? {
          request,
          reference: match ? ref.reference : null,
          absolute_errors:
            match && values
              ? values.map((v, p) => Math.abs(v - ref.reference[p]))
              : null,
        }
      : {}),
  };
}
export async function fieldRuns(db, mode) {
  const rows = await db(table).where({ mode }).orderBy(["n", "kind"]);
  return rows.map((row) => present(row));
}
export async function fieldRun(db, mode, kind, n) {
  const row = await db(table).where({ mode, kind, n }).first();
  return row ? present(row, true) : null;
}

// Synthetic responses exercise parsing and dispatch but never become model data.
function mockAnswer(request, n) {
  const tool = request.tool_choice;
  const message = tool
    ? {
        tool_calls: [
          {
            id: "mock-solver",
            type: "function",
            function: { name: tool.function.name, arguments: "{}" },
          },
        ],
      }
    : { content: JSON.stringify({ values: Array(n * n).fill(0) }) };
  return JSON.stringify({
    model: "mock-only",
    id: "mock-field",
    choices: [
      {
        finish_reason: tool ? "tool_calls" : "stop",
        message: { role: "assistant", ...message },
      },
    ],
  });
}

async function receive(provider, request, kind, n, call, signal) {
  const start = performance.now();
  call.status = "network";
  try {
    const mock = provider.mode === "mock";
    let text;
    if (mock) text = mockAnswer(request, n);
    else {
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
    const reply = readFieldReply(text, call, kind, n, provider.key, mock);
    call.status = "valid";
    return reply;
  } catch (e) {
    if (signal.aborted || e?.name === "TimeoutError") call.status = "timeout";
    else if (call.status === "invalid")
      call.validation_error = fieldValidationCategory(e);
  } finally {
    call.ms = Math.round(performance.now() - start);
  }
}

// Commit one intent before the only permitted external request. The browser may
// disconnect while the job runs. A process crash leaves a closed pending slot.
export async function reserveField(
  db,
  provider,
  kind,
  n,
  { timeoutMs = 1800000, solver = solveField } = {},
) {
  const { mode } = provider;
  if (!["mock", "live"].includes(mode)) throw Error("Fields disabled");
  const request = fieldRequest(kind, n),
    ref = study(n);
  const id = { mode, kind, n };
  const call = {
    step: 1,
    status: "pending",
    http: null,
    ms: null,
    model: null,
    id: null,
    usage: {},
    request_sha256: hash(JSON.stringify(request)),
  };
  const [slot] = await db(table)
    .insert({
      ...id,
      metadata: metadata(n),
      request,
      status: "pending",
      calls: JSON.stringify([call]),
      reference_sha256: hash(encodeField(ref.reference, n)),
    })
    .onConflict(["mode", "kind", "n"])
    .ignore()
    .returning("n");
  if (!slot) return null;

  const started = performance.now();
  async function finish() {
    const reply = await receive(
      provider,
      request,
      kind,
      n,
      call,
      AbortSignal.timeout(timeoutMs),
    );
    const patch = { status: call.status, model: call.model };
    if (call.status === "valid") {
      let values;
      if (kind === "assisted") {
        // No continuation, shell, eval, tool registry or model-supplied values.
        // The local deterministic calculation is the final output of the tool.
        patch.tool_called = true;
        call.tool_call_id = reply.tool_call_id;
        try {
          const run = solver(n);
          const bytes = encodeField(run.numerical, n);
          if (
            !(run.residual < 1e-12) ||
            !bytes.equals(encodeField(ref.numerical, n))
          )
            throw Error("Solver check failed");
          values = run.numerical;
          patch.calculation_id = randomUUID();
        } catch {
          patch.status = "solver_error";
        }
      } else values = reply.values;
      if (patch.status === "valid" && mode === "live") {
        patch.result_bytes = encodeField(values, n);
        patch.result_sha256 = hash(patch.result_bytes);
        patch.metrics = metrics(values, ref.reference);
      }
    }
    const changed = await db(table)
      .where({ ...id, status: "pending" })
      .update({
        ...patch,
        calls: JSON.stringify([call]),
        ms: Math.round(performance.now() - started),
      });
    if (changed !== 1) throw Error("Field reservation lost");
    return { ...id, protocol, status: patch.status };
  }
  return { completion: finish() };
}
