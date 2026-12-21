import { mkdirSync, writeFileSync } from "node:fs";
import { join } from "node:path";
import { createHash } from "node:crypto";
import { cpus, platform, arch, release } from "node:os";
import { studyGrids } from "../step.ts";
import {
  measureStep,
  repeats,
  warmups,
  stepExact,
  summaryCsv,
} from "./step-study.ts";

if (process.argv.length !== 3)
  throw Error("node refinement/bench-step.mjs OUT");
const out = process.argv[2];
mkdirSync(out, { recursive: true });
const write = (name, data) => writeFileSync(join(out, name), data);
const cpu = cpus()[0]?.model.trim() || "CPU unknown";
const runtime = [
  "Node.js " + process.versions.node,
  platform() + " " + arch(),
  cpu,
].join(" · ");
const measured = studyGrids.map(measureStep);
const rows = measured.map(({ row }) => row);
const checks = [];
for (const {
  field,
  row: { n },
} of measured) {
  const bytes = Buffer.alloc(field.length * 8);
  for (let i = 0; i < field.length; i++) bytes.writeDoubleLE(field[i], i * 8);
  const name = "step-" + n + ".f64";
  write(name, bytes);
  checks.push({
    n,
    name,
    bytes: bytes.length,
    sha256: createHash("sha256").update(bytes).digest("hex"),
  });
}
const result = {
  runtime,
  os_release: release(),
  v8: process.versions.v8,
  measured_utc: new Date().toISOString(),
  scheme:
    "steady finite volume, zero-diffusion limit of Power Law, velocity (2,2)",
  storage: "Float64LE, p=j*N+i, x=(i+0.5)/N, y=(j+0.5)/N, 0<=i,j<N",
  section: "j=N-1-i, x increases, width_x=x10-x90, width_xx=sqrt(2)*width_x",
  clock:
    "performance.now, ms per full sweep, existing field, no allocation/metrics/I/O",
  warmups,
  extra_warmup_batches: 1,
  repeats,
  checks,
  rows,
};
write("study.json", JSON.stringify(result, null, 2) + "\n");
write("summary.csv", summaryCsv(rows));
write(
  "xx.csv",
  [
    "n,i,j,x,y,numerical,exact,abs_error",
    ...rows.flatMap(({ n, values }) =>
      values.map((v, i) => {
        const j = n - 1 - i,
          e = stepExact(i, j);
        return [
          n,
          i,
          j,
          (i + 0.5) / n,
          (j + 0.5) / n,
          v,
          e,
          Math.abs(v - e),
        ].join(",");
      }),
    ),
  ].join("\r\n") + "\r\n",
);
console.log(runtime);
console.log(summaryCsv(rows));
