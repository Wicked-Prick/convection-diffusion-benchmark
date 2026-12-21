// Extend an offline study with numerical scale checks and optional historical
// direct point samples. Never expand a point sample to a field.
import { readFileSync, writeFileSync } from "node:fs";
import { join } from "node:path";
import { scoreSample } from "../refinement/sample-score.mjs";
import { accounting } from "./protocol.mjs";
import { ids } from "./plan.mjs";

const [dir, folder, profileFile] = process.argv.slice(2);
if (!dir || !!folder !== !!profileFile || process.argv.length > 5)
  throw Error("node paired/ledger.mjs OUT [PRIVATE_SAMPLE_DIR PROFILES_CSV]");
const read = (p) => readFileSync(p, "utf8");
const { rows, runs } = JSON.parse(read(join(dir, "study.json")));
const { tasks } = JSON.parse(read(join(dir, "scale.json")));
const samples = [];
if (folder) {
  const profiles = read(profileFile);
  for (const id of ["step-xx-n10", "step-xx-n1000", "transport-t005-n1000"]) {
    const text = read(join(folder, id + ".json")),
      s = JSON.parse(text),
      r = scoreSample(id, text, profiles);
    const costs = accounting(s.response.usage, s.created);
    if (
      !costs.usage ||
      s.http !== 200 ||
      s.mode !== "live" ||
      s.status !== "valid" ||
      s.model !== "deepseek-flash" ||
      !Number.isFinite(s.ms) ||
      s.ms <= 0
    )
      throw Error("sample mismatch");
    samples.push({
      id,
      scope: "points only",
      n: r.n,
      count: r.count,
      http: s.http,
      ms: s.ms,
      mode: s.mode,
      status: s.status,
      model: s.model,
      created: s.created,
      ...costs,
      exact: r.exact,
      powerlaw: r.fvm,
      points: r.points,
    });
  }
}
writeFileSync(
  join(dir, "samples-only.json"),
  JSON.stringify(samples, null, 2) + "\n",
);
const summary = [
  "id,cells,PowerLaw_engine,PowerLaw_ms,PowerLaw_rmse,PowerLaw_max,api_scope,api_count,api_status,http,model,wall_ms,input,hit,miss,output,total,cache_basis,usd_estimate,api_rmse,api_max,api_vs_PowerLaw_rmse,api_vs_PowerLaw_max,created_utc",
];
for (const id of [
  ...ids,
  "step-1000",
  "transport-1000",
  ...(folder ? ["step-10"] : []),
]) {
  const [task, size] = id.split("-"),
    n = Number(size);
  const ref = n === 1000 ? tasks[task] : rows.find((a) => a.id === id);
  const r =
    runs.find((a) => a.id === id) ??
    samples.find((a) => a.id.startsWith(task + "-") && a.n === n);
  if (r && r.mode !== "live") throw Error("mixed mode");
  const u = r?.usage,
    m = r?.metrics ?? r;
  summary.push(
    [
      id,
      ref ? n * n : null,
      ref ? (id === "transport-1000" ? "SciPy" : "Node.js") : null,
      ref?.median_ms,
      ref?.rmse,
      ref?.max ?? ref?.max_abs,
      r?.scope,
      r?.count ?? r?.values?.length,
      r?.status,
      r?.http,
      r?.model,
      r?.ms,
      u?.input,
      u?.hit,
      u?.miss,
      u?.output,
      u?.total,
      r?.cache,
      r?.usd,
      m?.exact.rmse,
      m?.exact.max,
      m?.powerlaw.rmse,
      m?.powerlaw.max,
      r?.created,
    ].join(","),
  );
}
writeFileSync(join(dir, "PowerLaw.csv"), summary.join("\r\n") + "\r\n");
