/// <reference types="vite/client" />
import type { CaseId } from "./cases";
import type { solveStep } from "./step";
import type { solve } from "./solver";
export type Metrics = { rmse: number; max: number };
export type Item = {
  id: number;
  n: number;
  case_id: CaseId;
  t: number | null;
  dt: number | null;
  created: string;
};
export type Mode = "off" | "mock" | "live";
export type Run = {
  mode: "mock" | "live";
  http: number | null;
  created: string;
  slot: number;
  status: string;
  experiment: number;
  ms: number | null;
  result?: { field: number[]; exact: Metrics; fvm: Metrics };
};
export type View = {
  id: number;
  case_id: CaseId;
  result: ReturnType<typeof solve> | ReturnType<typeof solveStep>;
  runs: Run[];
};
export const local =
  import.meta.env.MODE === "demo" || location.protocol === "file:";
export async function request(path: string, body?: object) {
  if (local) throw Error("Демо работает без API");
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
