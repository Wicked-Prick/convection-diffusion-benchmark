import { isDeepStrictEqual } from "node:util";
import { plan, slots, inputReserve, version } from "./plan.mjs";

// All monetary comparisons use integer billionths of one USD. Reserve peak
// rates for all remaining calls, even if the clock currently says off-peak.
export const ceiling = Object.freeze({
  requests: 5,
  input: 10240,
  output: 110592,
  nanoUSD: 140000000,
});
export function assess(records) {
  const cost = (input, output) => 300 * input + 1200 * output;
  let input = 0,
    output = 0;
  const deny = (reason) => ({ allowed: false, reason });
  if (slots.length !== ceiling.requests || new Set(slots).size !== slots.length)
    return deny("plan");
  for (const id of slots) {
    const { n, request } = plan(id);
    const matches = (r, mode) => r.mode === mode && r.id === id;
    const completed = (r) =>
      r?.protocol === version &&
      r.http === 200 &&
      isDeepStrictEqual(r.request, request);
    const mock = records.find((r) => matches(r, "mock"));
    if (
      !completed(mock) ||
      mock.status !== "valid" ||
      mock.diagnostic?.category !== "ok" ||
      mock.diagnostic?.numeric !== n * n ||
      mock.diagnostic.expected !== n * n
    )
      return deny("mock_required");
    const r = records.find((r) => matches(r, "live"));
    if (!r) {
      input += inputReserve;
      output += request.max_tokens;
      continue;
    }
    if (
      !completed(r) ||
      !["valid", "invalid"].includes(r.status) ||
      r.returned_model !== request.model ||
      !r.finish_reason
    )
      return deny("unconfirmed");
    const u = r.usage;
    if (
      !u ||
      ![u.input, u.output, u.total].every(Number.isSafeInteger) ||
      u.input <= 0 ||
      u.output < 0 ||
      u.input + u.output !== u.total ||
      u.input > inputReserve ||
      u.output > request.max_tokens
    )
      return deny("usage");
    input += u.input;
    output += u.output;
  }
  if (
    input > ceiling.input ||
    output > ceiling.output ||
    cost(input, output) > ceiling.nanoUSD
  )
    return deny("ceiling");
  return { allowed: true, input, output, nanoUSD: cost(input, output) };
}
