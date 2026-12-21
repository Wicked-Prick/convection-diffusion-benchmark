import { checkedField, header } from "./field.ts";

// JSONB keeps one numeric array in the historical 'field' column of result.
// The v1 projection exposes that same array under 'values', without provider logs.
export function nativeView(grid, result) {
  const { field, fieldMeta, ...details } = result;
  const meta = fieldMeta ?? header(grid, { source: "legacy" }, null);
  return { ...details, solution: checkedField(grid, meta, field) };
}
export function providerMeta(grid, run) {
  const { model, usage } = run.metadata;
  return header(
    grid,
    {
      source: "deepseek",
      mode: run.mode,
      model,
      inputTokens: usage?.prompt_tokens,
      outputTokens: usage?.completion_tokens,
    },
    run.ms,
  );
}
function modelView(grid, run) {
  const { mode, slot, ms, status, experiment, created, http, metadata } = run;
  const info = { mode, slot, ms, status, experiment, created, http };
  const meta = metadata.fieldMeta ?? providerMeta(grid, run);
  if (status !== "valid")
    return {
      ...info,
      solution: { ...meta, status, reason: metadata.reason ?? status },
    };
  const { field, ...result } = run.result;
  return { ...info, result, solution: checkedField(grid, meta, field) };
}
export function historyView(exp, runs) {
  return {
    ...exp,
    result: nativeView(exp, exp.result),
    runs: runs.map((r) => modelView(exp, r)),
  };
}
