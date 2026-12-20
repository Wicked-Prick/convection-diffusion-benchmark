import { readFile } from "node:fs/promises";
import { validate } from "./validate.mjs";
import { connect, migrate, save } from "./db.mjs";
const db = connect(process.env.DATABASE_URL);
await migrate(db);
const key = process.env.DEEPSEEK_API_KEY;
try {
  for (const [i, name] of ["005", "010", "025"].entries()) {
    const request = JSON.parse(
      await readFile("requests/pde_n8_t" + name + ".json", "utf8"),
    );
    const t = Number(name) / 100;
    if (!process.argv.includes("--send") || !key) {
      console.log("Без отправки", request.model, t, "× 3");
      continue;
    }
    const prior = await db("runs")
      .where({ slot: i * 3 + 1 })
      .first();
    const experiment = prior?.experiment ?? (await save(db, 8, 0.005, t));
    const { result } = await db("experiments")
      .where({ id: experiment })
      .first();
    for (let j = 1; j <= 3; j++) {
      const slot = i * 3 + j;
      const [run] = await db("runs")
        .insert({ slot, experiment, request, status: "pending" })
        .onConflict("slot")
        .ignore()
        .returning("id");
      if (!run) continue;
      const start = performance.now(),
        record = { status: "network" };
      try {
        const response = await fetch(
          "https://api.deepseek.com/chat/completions",
          {
            method: "POST",
            headers: {
              Authorization: "Bearer " + key,
              "Content-Type": "application/json",
            },
            body: JSON.stringify(request),
            signal: AbortSignal.timeout(300000),
            redirect: "error",
          },
        );
        record.http = response.status;
        record.raw = await response.text();
        record.status = response.ok ? "invalid" : "http";
        if (response.ok) {
          record.result = validate(record.raw, result);
          record.status = "valid";
        }
      } catch {
        /* Preserve the raw response and failure category. */
      }
      record.ms = Math.round(performance.now() - start);
      await db("runs").where({ id: run.id }).update(record);
      console.log(slot, record.status, record.ms);
      if ([401, 402, 403, 429].includes(record.http))
        throw Error("Серия остановлена, HTTP " + record.http);
    }
  }
} finally {
  await db.destroy();
}
