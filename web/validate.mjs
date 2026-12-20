import { errors } from "./solver.ts";
export function validate(raw, reference) {
  const data = JSON.parse(raw),
    choice = data.choices[0];
  if (choice.finish_reason !== "stop") throw Error("incomplete");
  const body = JSON.parse(choice.message.content),
    a = body.values;
  if (
    Object.keys(body).length !== 1 ||
    !Array.isArray(a) ||
    a.length !== 64 ||
    !a.every(Number.isFinite)
  )
    throw Error("format");
  const fvm = errors(a, reference.field),
    exact = errors(a, reference.exact);
  if (!Number.isFinite(fvm.rmse + exact.rmse)) throw Error("overflow");
  return {
    field: a,
    fvm,
    exact,
    model: data.model,
    usage: data.usage,
    fingerprint: data.system_fingerprint,
    finish: choice.finish_reason,
  };
}
