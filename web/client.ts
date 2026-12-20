import type { solve } from "./solver";
export type Metrics = { rmse: number; max: number };
export type Item = {
  id: number;
  n: number;
  t: number;
  dt: number;
  created: string;
};
export type Run = {
  slot: number;
  status: string;
  experiment: number;
  ms: number;
  result?: { field: number[]; exact: Metrics; fvm: Metrics };
};
export type View = {
  id: number;
  result: ReturnType<typeof solve>;
  runs: Run[];
};
export const local = location.protocol === "file:";
export async function request(path: string, body?: object) {
  const r = await fetch(
    "/api" + path,
    body
      ? {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify(body),
        }
      : {},
  );
  const data = await r.json();
  if (!r.ok) throw Error(data.error || "Запуск недоступен");
  return data;
}
