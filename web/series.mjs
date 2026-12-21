import { TRANSPORT } from "./cases.ts";
import { providerMeta } from "./history.mjs";
import { checkedField } from "./field.ts";
import { timeFor, serializeRequest } from "./prompt.mjs";
import { save } from "./db.mjs";
import { validate } from "./validate.mjs";
import { readFileSync } from "node:fs";

const endpoint = "https://api.deepseek.com/chat/completions";
const timeoutMs = 300000;
export function configuredProvider() {
  if ((process.env.DEEPSEEK_MODE ?? "mock") === "mock")
    return {
      mode: "mock",
      send: async () =>
        Response.json({
          model: "mock-only",
          choices: [
            {
              finish_reason: "stop",
              message: {
                content: JSON.stringify({ values: Array(64).fill(0) }),
              },
            },
          ],
        }),
    };
  if (process.env.DEEPSEEK_MODE !== "live") return { mode: "off" };
  let key;
  try {
    key = (
      process.env.DEEPSEEK_API_KEY_FILE
        ? readFileSync(process.env.DEEPSEEK_API_KEY_FILE, "utf8")
        : process.env.DEEPSEEK_API_KEY
    )?.trim();
  } catch {
    return { mode: "off" };
  }
  return key ? liveProvider(key) : { mode: "off" };
}
export function liveProvider(key, transport = fetch) {
  return {
    mode: "live",
    key,
    send: (body, signal) =>
      transport(endpoint, {
        method: "POST",
        headers: {
          Authorization: "Bearer " + key,
          "Content-Type": "application/json",
        },
        body,
        signal,
        redirect: "error",
      }),
  };
}
async function reserve(db, mode, slot, request) {
  const t = timeFor(slot),
    first = slot - ((slot - 1) % 3);
  return db.transaction(async (trx) => {
    // Serialize only this time group. Release locks before any network I/O.
    await trx.raw("select pg_advisory_xact_lock(?, ?)", [
      mode === "live" ? 4191 : 4192,
      first,
    ]);
    const prior = await trx("runs")
      .where({ mode })
      .whereBetween("slot", [first, first + 2]);
    if (prior.some((r) => r.slot === slot)) return;
    const experiment = prior[0]?.experiment ?? (await save(trx, 8, 0.005, t));
    const row = await trx("experiments")
      .where({ id: experiment, n: 8, dt: 0.005, t })
      .first("result");
    if (!row) throw Error("Inconsistent reference");
    const [inserted] = await trx("runs")
      .insert({ mode, slot, experiment, request, status: "pending" })
      .onConflict(["mode", "slot"])
      .ignore()
      .returning("id");
    if (inserted) return { id: inserted.id, experiment, reference: row.result };
  });
}
export async function attempt(db, provider, slot, timeout = timeoutMs) {
  const { mode } = provider;
  if (!["live", "mock"].includes(mode)) throw Error("Disabled");
  const body = serializeRequest(slot);
  const job = await reserve(db, mode, slot, JSON.parse(body));
  if (!job) return null;
  const start = performance.now();
  const signal = AbortSignal.timeout(timeout);
  const metadata = {
    endpoint: mode === "live" ? endpoint : null,
    timeoutMs: timeout,
    protocol: "pde-v1",
    solver: job.reference.fieldMeta?.engine ?? "power-law-v1",
    node: process.version,
  };
  const record = { status: "network", metadata };
  try {
    const response = await provider.send(body, signal);
    record.http = response.status;
    const text = await response.text();
    record.raw = provider.key
      ? text.replaceAll(provider.key, "[redacted]")
      : text;
    record.raw = record.raw.replaceAll("\0", "\\u0000");
    record.status = response.ok ? "invalid" : "http";
    const data = JSON.parse(record.raw);
    const choice = data?.choices?.[0];
    Object.assign(metadata, {
      model: data?.model,
      usage: data?.usage,
      finish_reason: choice?.finish_reason,
      system_fingerprint: data?.system_fingerprint,
      provider_id: data?.id,
    });
    if (response.ok) {
      record.result = validate(record.raw, job.reference);
      record.status = "valid";
    }
  } catch (e) {
    if (signal.aborted || e.name === "TimeoutError") record.status = "timeout";
    metadata.reason =
      record.status === "invalid"
        ? ["choices", "incomplete", "format", "field", "overflow"].includes(
            e.message,
          )
          ? e.message
          : "json"
        : record.status;
  }
  record.ms = Math.round(performance.now() - start);
  const grid = { case_id: TRANSPORT, ...job.reference };
  metadata.fieldMeta = providerMeta(grid, { mode, ...record });
  if (record.status === "valid")
    checkedField(grid, metadata.fieldMeta, record.result.field);
  await db("runs").where({ id: job.id }).update(record);
  return { experiment: job.experiment, mode, slot, status: record.status };
}
if (import.meta.main) {
  if (process.argv.includes("--send"))
    throw Error("Запускайте по одному слоту через интерфейс.");
  for (const slot of [1, 4, 7])
    console.log(
      "Без отправки",
      JSON.parse(serializeRequest(slot)).model,
      timeFor(slot),
      "× 3",
    );
}
