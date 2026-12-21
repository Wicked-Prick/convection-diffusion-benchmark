import { runOne } from "./protocol.mjs";
import { slots, version } from "./plan.mjs";

const table = "paired_v1_runs";

function present({ audit, ...reservation }) {
  return { ...audit, ...reservation, protocol: version };
}

export async function pairedRuns(db, mode) {
  const rows = await db(table).where({ mode }).orderBy("created");
  return rows.map(present);
}

export async function pairedRun(db, mode, id) {
  const row = await db(table).where({ mode, id }).first();
  return row && present(row);
}

export async function reservePaired(db, provider, id) {
  const { mode } = provider;
  if (!slots.includes(id) || !["mock", "live"].includes(mode))
    throw RangeError("Unknown paired slot");

  // Commit before sending. PostgreSQL checks both the durable key and
  // the partial unique index protecting different simultaneous live slots.
  const [slot] = await db(table)
    .insert({ mode, id })
    .onConflict()
    .ignore()
    .returning("id");
  if (!slot) return null;

  async function finish() {
    const audit = await runOne(id, provider);
    const [row] = await db(table)
      .where({ mode, id, status: "pending" })
      .update({ status: audit.status, audit })
      .returning("*");
    if (!row) throw Error("Paired reservation lost");
    return present(row);
  }
  return { completion: finish() };
}
