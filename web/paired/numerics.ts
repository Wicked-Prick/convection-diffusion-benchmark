import { exactField, timeField } from "./measure.ts";
import { solveNumerical } from "../solver.ts";
import { sweepStep } from "../step.ts";
import { plan } from "./plan.mjs";

export function reference(id: string) {
  const { task, n } = plan(id);
  const solve =
    task === "step"
      ? () => sweepStep(n, new Float64Array(n * n))
      : () => solveNumerical(n, 0.005, 0.05);
  return { solve, exact: exactField(id), n, task };
}

export { fieldCsv, type Row } from "./measure.ts";
export const measure = (id: string) => timeField(id, reference(id).solve);
