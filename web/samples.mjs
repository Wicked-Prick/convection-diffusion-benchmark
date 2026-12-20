// Only an explicitly enabled private deployment can reserve an individual sample.
// The transport never receives the local profiles or the score.
import { readFileSync } from "node:fs";
import { sample, serializeSample } from "./refinement/sample-plan.mjs";
import {
  sampleReferences,
  validateSample,
  scoreSample,
} from "./refinement/sample-score.mjs";
import { checkDescription } from "./refinement/method-check.mjs";

export const sampleIds = Object.freeze([
  "step-xx-n10",
  "step-xx-n1000",
  "transport-t005-n1000",
]);

export function loadProfiles() {
  const csv = readFileSync(
    new URL("./refinement/profiles.csv", import.meta.url),
    "utf8",
  );
  for (const id of sampleIds) sampleReferences(id, csv);
  return csv;
}

export async function samplePage(db, mode, caseId) {
  const rows = await db("sample_runs")
    .where({ mode })
    .select(
      "sample_id",
      "status",
      "model",
      "http",
      "ms",
      "result",
      "metrics",
      "method_check",
    );
  const plans = sampleIds
    .map(sample)
    .filter((p) => p.case_id === caseId)
    .map((p) => ({
      ...p,
      run: rows.find((row) => row.sample_id === p.sample_id) ?? null,
    }));
  return { mode, plans };
}

function liveResult(text, sample_id, request, csv) {
  const result = validateSample(text, sample_id);
  const raw = JSON.parse(text);
  // Export only the final structured answer. Never persist any hidden reasoning.
  const { id, model, choices } = raw;
  const usage = {};
  for (const k of ["prompt_tokens", "completion_tokens", "total_tokens"]) {
    const n = raw.usage?.[k];
    if (Number.isSafeInteger(n) && n >= 0) usage[k] = n;
  }
  const response = {
    id,
    model,
    usage,
    choices: [
      {
        finish_reason: "stop",
        message: { content: choices[0].message.content },
      },
    ],
  };
  const { exact, fvm, points } = scoreSample(
    sample_id,
    JSON.stringify({ sample_id, request, response }),
    csv,
  );
  const metrics = { exact, fvm, points };
  return {
    status: "valid",
    model,
    result,
    response,
    metrics,
    method_check: checkDescription(
      sample(sample_id),
      result.method_summary,
      metrics,
    ),
  };
}

export async function attemptSample(
  db,
  provider,
  sample_id,
  csv,
  timeout = 300000,
) {
  const { mode } = provider;
  if (!["mock", "live"].includes(mode) || !sampleIds.includes(sample_id))
    throw Error("Invalid sample");
  const body = serializeSample(sample_id);
  const request = JSON.parse(body);
  // Standalone INSERT commits before any I/O. Unique conflict or lost response
  // cannot cause a second call. Pending and all failures remain consumed.
  const [reservation] = await db("sample_runs")
    .insert({ sample_id, mode, request, status: "pending" })
    .onConflict(["mode", "sample_id"])
    .ignore()
    .returning("sample_id");
  if (!reservation) return null;
  const start = performance.now();
  const record = { status: "network" };
  if (mode === "mock") {
    Object.assign(record, {
      status: "valid",
      model: "mock-only",
      result: {
        values: sample(sample_id).points.map(() => 0),
        method_summary: {
          approach: "other",
          formula_or_scheme: "Тестовые нули",
          check: "Проверка интерфейса без обращения к модели.",
        },
      },
    });
  } else {
    const signal = AbortSignal.timeout(timeout);
    try {
      const response = await provider.send(body, signal);
      record.http = response.status;
      record.status = response.ok ? "invalid" : "http";
      if (response.ok) {
        const text = await response.text();
        if (!provider.key || !text.includes(provider.key))
          Object.assign(record, liveResult(text, sample_id, request, csv));
      } else await response.body?.cancel();
    } catch (e) {
      if (signal.aborted || e.name === "TimeoutError")
        record.status = "timeout";
    }
  }
  record.ms = Math.round(performance.now() - start);
  await db("sample_runs")
    .where({ mode, sample_id, status: "pending" })
    .update(record);
  return { mode, sample_id, status: record.status };
}
