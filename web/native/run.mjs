import { Worker } from "node:worker_threads";
import { STEP, TRANSPORT, stepGrids } from "../cases.ts";

export const engine = "powerlaw-cpp-xy-v1";
export class SolverError extends Error {}

let active = 0;
export async function compute(job) {
  if (active >= 4) throw new SolverError("Решатель PowerLaw занят");
  active++;
  try {
    return await new Promise((resolve, reject) => {
      const worker = new Worker(new URL("./worker.mjs", import.meta.url), {
        workerData: job,
        env: {},
        execArgv: [],
      });
      worker.once("message", resolve);
      worker.once("error", reject);
      worker.once("exit", () =>
        reject(Error("No result from PowerLaw worker")),
      );
    });
  } catch (e) {
    if (e instanceof RangeError && e.message.startsWith("Проверьте")) throw e;
    console.error("PowerLaw:", e.message);
    throw new SolverError(
      "Ошибка C++ PowerLaw. Проверьте сборку аддона и сходимость.",
    );
  } finally {
    active--;
  }
}

export function calculateStep(n) {
  if (!stepGrids.includes(n))
    throw new RangeError("Проверьте сетку для ступеньки");
  return compute({ kind: STEP, n });
}
export function calculate(n, dt, t) {
  return compute({ kind: TRANSPORT, n, dt, t });
}
