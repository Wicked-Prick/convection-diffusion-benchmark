// Offline rehearsal. No provider, credentials, HTTP endpoint or persistent
// slots are used here. The historical series cannot be touched from this CLI.
import { writeFileSync, mkdirSync } from "node:fs";
import { join } from "node:path";
import { studyGrids, sweepStep } from "../step.ts";
import {
  stepRequest,
  readStepReply,
  stepValidationCategory,
} from "./step-protocol.mjs";
import { profile, stepExact } from "./step-study.ts";

export function compareSection(n, values, local) {
  if (
    !studyGrids.includes(n) ||
    ![values, local].every(
      (a) =>
        Array.isArray(a) &&
        a.length === n &&
        Array.from(a).every(Number.isFinite),
    )
  )
    throw RangeError("section");
  const measure = (b) => {
    const e = values.map((v, i) => Math.abs(v - b[i]));
    const max = Math.max(...e);
    if (!Number.isFinite(max)) throw RangeError("error");
    return {
      max,
      rmse: max
        ? max * (Math.hypot(...e.map((x) => x / max)) / Math.sqrt(n))
        : 0,
    };
  };
  return {
    vs_exact: measure(
      Array.from({ length: n }, (_, i) => stepExact(i, n - 1 - i)),
    ),
    vs_mko: measure(local),
  };
}

function mockReply(body) {
  const q = JSON.parse(body),
    name = q.tool_choice?.function.name;
  const count = Number(q.messages[0].content.match(/N=(\d+)/)[1]);
  const fixture = name
    ? {
        tool_calls: [
          {
            id: "mock-tool",
            type: "function",
            function: { name, arguments: "{}" },
          },
        ],
      }
    : { content: JSON.stringify({ values: Array(count).fill(17) }) };
  return JSON.stringify({
    id: "mock",
    model: "deepseek-flash",
    choices: [
      {
        finish_reason: name ? "tool_calls" : "stop",
        message: { role: "assistant", ...fixture },
      },
    ],
  });
}

// Simulate both timer boundaries with a single response fixture. No retries.
// A mock result is reduced to diagnostics, never exported as a model estimate.
export function rehearsal(reply = mockReply) {
  const seen = new Set();
  return async (n, kind) => {
    const q = stepRequest(n, kind);
    const slot = "step-xx-profile-v1:" + kind + ":" + n;
    if (seen.has(slot)) throw Error("mock slot closed");
    seen.add(slot);
    const audit = {
      slot,
      n,
      kind,
      mode: "mock",
      requested: n,
      scope: "X-X",
      observed: null,
      tool_called: false,
      sweep_ms: null,
      end_to_end_ms: null,
    };
    const start = performance.now();
    try {
      const r = readStepReply(await reply(JSON.stringify(q)), n, kind);
      let values;
      if (kind === "assisted") {
        if (!r.tool_call_id) throw Error("unverified");
        audit.tool_called = true;
        const field = new Float64Array(n * n);
        const begin = performance.now();
        sweepStep(n, field);
        audit.sweep_ms = performance.now() - begin;
        values = profile(n, field);
      } else values = r.values;
      audit.observed = values.length;
      audit.end_to_end_ms = performance.now() - start;
      // Scoring is downstream of receiving a complete profile, outside both timers.
      const scores = compareSection(
        n,
        values,
        profile(n, sweepStep(n, new Float64Array(n * n))),
      );
      if (
        kind === "assisted" &&
        (scores.vs_mko.max !== 0 || scores.vs_mko.rmse !== 0)
      )
        throw Error("solver mismatch");
      return { ...audit, status: "mock_ok" };
    } catch (e) {
      const status = stepValidationCategory(e);
      if (status === "values_count") audit.observed = e.observed;
      return { ...audit, status, end_to_end_ms: performance.now() - start };
    }
  };
}

if (import.meta.main) {
  if (process.argv.length !== 3)
    throw Error("node refinement/step-mock.mjs OUT");
  const dir = process.argv[2],
    plan = join(dir, "plans");
  mkdirSync(plan, { recursive: true });
  const run = rehearsal(),
    audit = [];
  for (const n of studyGrids)
    for (const k of ["direct", "assisted"]) {
      writeFileSync(
        join(plan, n + "-" + k + ".json"),
        JSON.stringify(stepRequest(n, k), null, 2),
      );
      const record = await run(n, k);
      if (record.status !== "mock_ok") throw Error(record.status);
      audit.push(record);
    }
  writeFileSync(
    join(dir, "offline-audit.json"),
    JSON.stringify(audit, null, 2),
  );
  console.log("14 offline fixtures checked. No external requests.");
}
