import knex from "knex";
import { solve } from "./solver.ts";
if (!process.env.DATABASE_URL) throw Error("Задайте DATABASE_URL");
export const db = knex({ client: "pg", connection: process.env.DATABASE_URL });
await db.raw(`
CREATE TABLE IF NOT EXISTS experiments(
 id serial primary key, created timestamptz default now(), n int not null,
 dt float8 not null, t float8 not null, result jsonb not null);
CREATE TABLE IF NOT EXISTS runs(
 id serial primary key, experiment int references experiments(id) not null,
 created timestamptz default now(), slot int unique check(slot between 1 and 9),
 request jsonb not null, raw text, result jsonb, status text not null, ms int, http int);
`);
export async function save(n, dt, t) {
  const result = solve(n, dt, t);
  const [row] = await db("experiments")
    .insert({ n, dt, t, result })
    .returning("id");
  return row.id;
}
