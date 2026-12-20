import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import scenario from "./scenario.json" with { type: "json" };

// Guard the server-only readout against a stale build or a changed solver.
// The hash pins the independently checked v1 numerical samples to nine
// decimal places. These are a numerical comparator, not a closed-form answer.
const fingerprint =
  "5476257de8b0f5a77d70f377975b4ee2720adcca6ae2d28acca57c395a82b2e2";

export function validateStudy(r) {
  const hash = createHash("sha256")
    .update(
      JSON.stringify([scenario, r.values.map((x) => Math.round(1e9 * x))]),
    )
    .digest("hex");
  if (
    hash !== fingerprint ||
    r.n !== 800 ||
    r.steps !== 360 ||
    !(r.residual < 1e-12) ||
    Object.keys(scenario).some(
      (k) => JSON.stringify(r[k]) !== JSON.stringify(scenario[k]),
    ) ||
    !scenario.points.every(
      ([x, y], i) =>
        r.field[Math.round(y * 100)][Math.round(x * 100)] === r.values[i] &&
        (y !== 0.5 || r.profile[Math.round(x * r.n)] === r.values[i]) &&
        r.uncertainty[i] >= 0 &&
        r.uncertainty[i] < 2e-5,
    )
  )
    throw Error(
      "Hotspot numerical checks failed. Rebuild from the fixed study.",
    );
  return r;
}

let cached;
export function reference() {
  return (cached ??= validateStudy(
    JSON.parse(
      readFileSync(new URL("./output/reference.json", import.meta.url), "utf8"),
    ),
  ));
}
