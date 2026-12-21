import { STEP, TRANSPORT } from "./cases.ts";
import { calculateStep, calculate } from "./native/run.mjs";
import knex from "knex";
import { readdir, readFile } from "node:fs/promises";

export function connect(connection, searchPath) {
  if (!connection) throw Error("Задайте DATABASE_URL");
  return knex({ client: "pg", connection, searchPath });
}
export async function migrate(db) {
  const dir = new URL("./migrations/", import.meta.url);
  const files = (await readdir(dir)).filter((x) => x.endsWith(".sql")).sort();
  await db.transaction(async (trx) => {
    await trx.raw("select pg_advisory_xact_lock(4809839)");
    await trx.raw(
      "CREATE TABLE IF NOT EXISTS schema_versions (name text PRIMARY KEY, applied timestamptz DEFAULT now())",
    );
    for (const name of files) {
      if (await trx("schema_versions").where({ name }).first()) continue;
      await trx.raw(await readFile(new URL(name, dir), "utf8"));
      await trx("schema_versions").insert({ name });
    }
  });
}
export async function save(db, n, dt, t) {
  return insertExperiment(db, TRANSPORT, await calculate(n, dt, t));
}
export async function saveStep(db, n) {
  return insertExperiment(db, STEP, await calculateStep(n));
}
async function insertExperiment(db, case_id, result) {
  const { n, dt, t } = result;
  const [row] = await db("experiments")
    .insert({ case_id, n, dt, t, result })
    .returning("id");
  return row.id;
}
