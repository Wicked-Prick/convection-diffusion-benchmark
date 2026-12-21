import { solveNumerical, errors } from "../solver.ts";
import { sweepStep } from "../step.ts";
import { plan } from "./plan.mjs";

export function reference(id: string) {
  const { task, n } = plan(id);
  const solve =
    task === "step"
      ? () => sweepStep(n, new Float64Array(n * n))
      : () => solveNumerical(n, 0.005, 0.05);
  const exact = Array.from({ length: n * n }, (_, p) => {
    const i = p % n,
      j = Math.floor(p / n);
    if (task === "step") return i === j ? 50 : j > i ? 100 : 0;
    const x = (i + 0.5) / n,
      y = (j + 0.5) / n;
    return x * x - y * y - 0.05;
  });
  return { solve, exact, n, task };
}

export function measure(id: string) {
  const { solve, exact, n, task } = reference(id);
  // One complete field per iteration including all numerical allocations.
  // Keep the last output alive. No norms, histories or I/O in this loop.
  const batch =
    task === "step"
      ? Math.ceil(2_000_000 / (n * n))
      : n === 8
        ? 128
        : n === 16
          ? 24
          : 1;
  let field = solve();
  for (let i = 1; i < 8 + batch; i++) field = solve();
  const samples_ms = Array.from({ length: 15 }, () => {
    const start = performance.now();
    for (let i = 0; i < batch; i++) field = solve();
    return (performance.now() - start) / batch;
  });
  const numerical = Array.from(field);
  if (!numerical.every(Number.isFinite) || samples_ms.some((t) => t <= 0))
    throw Error("Invalid measurement");
  return {
    id,
    task,
    n,
    batch,
    samples_ms,
    median_ms: samples_ms.toSorted((a, b) => a - b)[7],
    numerical,
    exact,
    ...errors(numerical, exact),
  };
}
export type Row = ReturnType<typeof measure>;
export function fieldCsv(row: Row, model?: number[]) {
  const { exact, numerical, n } = row;
  if (model && (model.length !== n * n || !model.every(Number.isFinite)))
    throw Error("Incomplete field");
  return (
    [
      "p,i,j,x,y,exact,numerical,deepseek",
      ...exact.map((e, p) => {
        const i = p % n,
          j = Math.floor(p / n);
        return [
          p,
          i,
          j,
          (i + 0.5) / n,
          (j + 0.5) / n,
          e,
          numerical[p],
          model?.[p] ?? "",
        ].join(",");
      }),
    ].join("\r\n") + "\r\n"
  );
}
