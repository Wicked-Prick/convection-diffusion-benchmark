// Private local verification only. Whitelist what leaves this module.
import { readFileSync } from "node:fs";
import { isDeepStrictEqual as equal } from "node:util";
import { validate } from "../validate.mjs";
import { solve } from "../solver.ts";
import { serializeRequest } from "../prompt.mjs";
import { accounting } from "./protocol.mjs";

export function archive(path) {
  const source = JSON.parse(readFileSync(path, "utf8"));
  const ref = solve(8, 0.005, 0.05);
  const r = source.runs?.find((row) => row.slot === 1 && row.mode === "live");
  if (
    !r ||
    source.n !== 8 ||
    source.dt !== 0.005 ||
    source.t !== 0.05 ||
    source.ordering !== "iy*n+ix" ||
    source.case_id !== "convection_diffusion" ||
    r.case_id !== source.case_id ||
    source.id !== r.experiment ||
    r.http !== 200 ||
    r.status !== "valid" ||
    !equal(source.result, ref) ||
    !equal(r.request, JSON.parse(serializeRequest(1))) ||
    !Number.isFinite(r.ms) ||
    r.ms <= 0
  )
    throw Error("archive mismatch");
  const data = JSON.parse(r.raw),
    result = validate(r.raw, ref);
  const costs = accounting(data.usage, r.created);
  if (
    !equal(r.result, result) ||
    data.model !== "deepseek-flash" ||
    !equal(data.usage, r.metadata.usage) ||
    !costs.usage ||
    r.metadata.protocol !== "pde-v1" ||
    r.metadata.provider_id !== data.id
  )
    throw Error("unverified response");
  return {
    id: "transport-8",
    n: 8,
    mode: "live",
    status: "valid",
    http: r.http,
    ms: r.ms,
    created: r.created,
    model: data.model,
    protocol: "pde-v1",
    scope: "full field",
    values: result.field,
    metrics: { exact: result.exact, powerlaw: result.fvm },
    ...costs,
  };
}
