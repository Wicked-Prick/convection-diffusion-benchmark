import { parentPort, workerData } from "node:worker_threads";
import { createRequire } from "node:module";
import { STEP, TRANSPORT, studyGrids } from "../cases.ts";
import { stepResult, errors } from "../results.ts";
import { ids, plan } from "../paired/plan.mjs";
import { timeField } from "../paired/measure.ts";
import { timeStep } from "../refinement/step-metrics.ts";
import { header, checkedField } from "../field.ts";
import { engine } from "./run.mjs";

const addon = createRequire(import.meta.url)("./powerlaw.node");

function verify(raw, count) {
  const { frames, ...stats } = raw;
  if (
    frames.length !== count ||
    !frames.every(Number.isFinite) ||
    !(stats.residual <= stats.tolerance)
  )
    throw Error("Invalid native field");
  return stats;
}

function describe(case_id, result, duration, solver) {
  const grid = { case_id, n: result.n, t: result.t, dt: result.dt };
  const fieldMeta = header(
    grid,
    { source: "powerlaw-native", engine },
    duration,
  );
  checkedField(grid, fieldMeta, result.field);
  return { ...result, fieldMeta, solver };
}

function step(n) {
  const start = performance.now();
  const raw = addon.step(n);
  const duration = performance.now() - start;
  const solver = verify(raw, n * n);
  return describe(
    STEP,
    stepResult(n, Array.from(raw.frames)),
    duration,
    solver,
  );
}

function transport(n, dt, t) {
  const start = performance.now();
  const raw = addon.transport(n, dt, t);
  const duration = performance.now() - start;
  const m = n * n,
    steps = Math.round(t / dt);
  const solver = verify(raw, steps * m);
  const initial = Array.from({ length: m }, (_, p) => {
    const x = ((p % n) + 0.5) / n,
      y = (Math.floor(p / n) + 0.5) / n;
    return x * x - y * y;
  });
  const history = [];
  for (let k = 1; k <= steps; k++) {
    const time = k * dt;
    const values = raw.frames.subarray((k - 1) * m, k * m);
    history.push({
      time,
      ...errors(
        Array.from(values),
        initial.map((v) => v - time),
      ),
    });
  }
  return describe(
    TRANSPORT,
    {
      n,
      dt,
      t,
      field: Array.from(raw.frames.subarray(-m)),
      exact: initial.map((v) => v - t),
      history,
      ...history.at(-1),
    },
    duration,
    solver,
  );
}

function paired(id) {
  const { task, n } = plan(id);
  const solve =
    task === "step"
      ? () => addon.step(n).frames
      : () => addon.transport(n, 0.005, 0.05).frames.subarray(-n * n);
  return { ...timeField(id, solve), engine };
}

function dispatch({ kind, n, dt, t }) {
  switch (kind) {
    case STEP:
      return step(n);
    case TRANSPORT:
      return transport(n, dt, t);
    case "paired":
      return ids.map(paired);
    case "series":
      return studyGrids.map((size) => timeStep(size, addon.step).row);
    case "convergence":
      return [8, 16, 32, 64].map((size) => {
        const { rmse, max } = transport(size, 0.005, 0.25);
        return { n: size, rmse, max };
      });
    default:
      throw Error("Unknown native task");
  }
}
parentPort.postMessage(dispatch(workerData));
