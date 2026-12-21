// Rebuild the two comparisons offline. Optional input is the private export of
// pde-v1 slot 1. Its raw provider message never goes to dist or the browser.
import { readFileSync, mkdirSync, writeFileSync } from "node:fs";
import { join } from "node:path";
import { cpus, arch, platform } from "node:os";
import { measure, fieldCsv } from "./numerics.ts";
import { archive } from "./archive.mjs";
import { ids, slots, plan, inputReserve } from "./plan.mjs";
import { mockReply, decode } from "./protocol.mjs";
const [out, input] = process.argv.slice(2);
if (!out || process.argv.length > 5)
  throw Error("node paired/study.mjs OUT [PRIVATE_SLOT_01]");
const runs = input ? [archive(input)] : [];
mkdirSync(join(out, "plans"), { recursive: true });
const save = (file, data) =>
  writeFileSync(
    join(out, file),
    typeof data === "string" ? data : JSON.stringify(data, null, 2) + "\n",
  );
const mock = [];
for (const id of ids) {
  const { n, request } = plan(id);
  const { values, diagnostic } = decode(
    JSON.stringify(mockReply(n)),
    n,
    "mock",
  );
  if (values?.length !== n * n) throw Error("offline parser failed");
  mock.push({ mode: "mock", id, ...diagnostic });
  if (slots.includes(id)) save("plans/" + id + ".json", request);
}
save("mock-format.json", mock);
const budget = slots.map((id) => {
  const { n, request } = plan(id);
  return [
    id,
    n * n,
    Buffer.byteLength(JSON.stringify(request)),
    inputReserve,
    request.max_tokens,
    (inputReserve * 300 + request.max_tokens * 1200) / 1e9,
  ];
});
save(
  "budget.csv",
  [
    "id,cells,body_bytes,input_reserve,max_tokens_output,peak_usd_estimate",
    ...budget.map((b) => b.join(",")),
  ].join("\r\n") + "\r\n",
);
const rows = ids.map(measure);
const study = {
  measured_utc: new Date().toISOString(),
  node: process.version,
  cpu: cpus()[0].model,
  os: platform() + " " + arch(),
  rows,
  runs,
};
save("study.json", study);
const summary = [
  "id,n,cells,PowerLaw_ms,PowerLaw_rmse,PowerLaw_max,api_status,http,model,api_ms,input_tokens,cache_hit,cache_miss,output_tokens,total_tokens,usd_estimate,api_rmse,api_max,api_vs_PowerLaw_rmse,api_vs_PowerLaw_max,started_utc,protocol",
];
for (const row of rows) {
  const { id, n, median_ms, rmse, max } = row;
  const r = runs.find((v) => v.id === id),
    u = r?.usage,
    scores = r?.metrics;
  save(id + ".csv", fieldCsv(row, r?.values));
  summary.push(
    [
      id,
      n,
      n * n,
      median_ms,
      rmse,
      max,
      r?.status,
      r?.http,
      r?.model,
      r?.ms,
      u?.input,
      u?.hit,
      u?.miss,
      u?.output,
      u?.total,
      r?.usd,
      scores?.exact.rmse,
      scores?.exact.max,
      scores?.powerlaw.rmse,
      scores?.powerlaw.max,
      r?.created,
      r?.protocol,
    ].join(","),
  );
}
save("summary.csv", summary.join("\r\n") + "\r\n");
console.log(summary.join("\n"));
if (process.env.PAIRED_DATA_ONLY !== "1") {
  const html = readFileSync(
      new URL("../dist-static/index.html", import.meta.url),
      "utf8",
    ),
    head = '<html lang="ru">';
  if (!html.includes(head) || !html.includes("paired-study"))
    throw Error("build the UI first");
  const embed =
    head +
    '<meta charset="utf-8"><meta http-equiv="Content-Security-Policy" content="connect-src \'none\'; frame-src \'none\'; object-src \'none\'; base-uri \'none\'"><script type="application/json" id="paired-study">' +
    JSON.stringify(study).replaceAll("<", "\\u003c") +
    "</script>";
  save(
    "PowerLaw.html",
    html
      .replace(head, () => embed)
      .replace(/<title>[^<]*<\/title>/, "<title>PowerLaw · две задачи</title>"),
  );
}
