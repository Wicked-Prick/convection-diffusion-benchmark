import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import scenario from "./scenario.json" with { type: "json" };
import { grids, scheme, steps, metrics } from "./field-solver.mjs";

export const protocol = "fields-v3";
export const hash = (bytes) => createHash("sha256").update(bytes).digest("hex");

// Pin the independently checked study without including field data in source.
// Round only for this cross-platform build check, never for scoring or storage.
const fingerprints = [
  "22641056a6b46b376b2ac13bc1d47d6809ea4661cd4f91c5a2a09465acea1341",
  "b80136c79b2eac119da07567055759f55a91dd37e5bea9f3d4f9dae297c25d4e",
  "47fac7f4f05a9370232230be40419fa0321347dcc3ad495ef9539434ced867b3",
];

export function encodeField(values, n) {
  if (!grids.includes(n) || !Array.isArray(values) || values.length !== n * n)
    throw RangeError("Invalid grid");
  const bytes = Buffer.alloc(n * n * 8);
  for (let i = 0; i < values.length; i++) {
    if (!Number.isFinite(values[i])) throw RangeError("Invalid number");
    bytes.writeDoubleLE(values[i] || 0, 8 * i);
  }
  return bytes;
}
export function decodeField(bytes, n, digest) {
  if (
    !grids.includes(n) ||
    !Buffer.isBuffer(bytes) ||
    bytes.length !== n * n * 8 ||
    hash(bytes) !== digest
  )
    throw Error("Field integrity check failed");
  const values = Array.from({ length: n * n }, (_, i) =>
    bytes.readDoubleLE(8 * i),
  );
  if (!values.every(Number.isFinite)) throw Error("Invalid stored value");
  return values;
}

export function validateFields(rows) {
  if (rows.length !== grids.length) throw Error("Missing grids");
  for (const [index, n] of grids.entries()) {
    const r = rows[index];
    const rounded = [r.reference, r.numerical].map((a) => {
      encodeField(a, n);
      return a.map((v) => Math.round(v * 1e8));
    });
    const digest = hash(
      JSON.stringify([scenario, r.n, r.steps, r.scheme, ...rounded]),
    );
    const check = metrics(r.numerical, r.reference);
    if (
      r.n !== n ||
      r.steps !== steps ||
      r.scheme !== scheme ||
      r.dt !== scenario.t / steps ||
      !(
        r.residual < 1e-12 &&
        r.reference_delta.max < 1e-6 &&
        r.time_delta.max < 1e-6
      ) ||
      check.max !== r.metrics.max ||
      Math.abs(check.rmse - r.metrics.rmse) > 1e-15 ||
      digest !== fingerprints[index]
    )
      throw Error("Wrong field study");
  }
  return rows;
}
let cached;
export function fields() {
  return (cached ??= validateFields(
    JSON.parse(
      readFileSync(new URL("./output/fields.json", import.meta.url), "utf8"),
    ),
  ));
}

export function metadata(n) {
  if (!grids.includes(n)) throw RangeError("Unknown grid");
  const { case_id, t, velocity, kappa, center, radius } = scenario;
  return {
    case_id,
    protocol,
    n,
    shape: [n, n],
    domain: [
      [0, 1],
      [0, 1],
    ],
    nodes: "cell_centers",
    order: "p=j*N+i, x=(i+0.5)/N, y=(j+0.5)/N, i,j=0..N-1",
    velocity,
    kappa_base_slope: kappa,
    center,
    radius,
    dirichlet: 0,
    t,
    solver: { scheme, steps, dt: t / steps },
    reference_method:
      "nodal PR-ADI, Richardson h and dt; 256/512 intervals, 360/720 steps",
    encoding: "Float64LE",
    expected_bytes: 8 * n * n,
  };
}
