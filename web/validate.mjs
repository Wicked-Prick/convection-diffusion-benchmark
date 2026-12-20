import { errors } from "./solver.ts";
export function parseField(raw) {
  const data = JSON.parse(raw);
  if (!Array.isArray(data?.choices) || data.choices.length !== 1)
    throw Error("choices");
  const choice = data.choices[0];
  if (choice?.finish_reason !== "stop") throw Error("incomplete");
  const text = choice.message?.content;
  // Reject duplicate keys as well as prose and nested objects.
  if (
    typeof text !== "string" ||
    !/^\s*\{\s*"values"\s*:\s*\[[^\[\]]*\]\s*\}\s*$/u.test(text)
  )
    throw Error("format");
  const { values } = JSON.parse(text);
  if (
    !Array.isArray(values) ||
    values.length !== 64 ||
    !values.every(Number.isFinite)
  )
    throw Error("field");
  return values;
}
export function validate(raw, reference) {
  const field = parseField(raw);
  const fvm = errors(field, reference.field),
    exact = errors(field, reference.exact);
  if (!Number.isFinite(fvm.rmse + exact.rmse)) throw Error("overflow");
  return { field, fvm, exact };
}
