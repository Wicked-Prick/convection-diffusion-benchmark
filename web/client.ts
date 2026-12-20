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
export const standalone = document.getElementById("offline-study")?.textContent;
export const local = Boolean(standalone) || location.protocol === "file:";
async function exchange(path: string, body?: object, token?: string) {
  const r = await fetch("/api" + path, {
    mode: "same-origin",
    credentials: "same-origin",
    redirect: "error",
    cache: "no-store",
    ...(body
      ? {
          method: "POST",
          headers: {
            "Content-Type": "application/json",
            ...(token ? { "X-Hydro-CSRF": token } : {}),
          },
          body: JSON.stringify(body),
        }
      : {}),
  });
  const data = await r.json();
  if (!r.ok) throw Error(data.error || "Запуск недоступен");
  return data;
}

export async function request(path: string, body?: object, codespaces = false) {
  if (!codespaces || !body) return exchange(path, body);
  const { token } = await exchange("/session", {
    pageOrigin: location.origin,
    action: "/api" + path,
  });
  if (typeof token !== "string" || !/^[a-f0-9]{64}$/.test(token))
    throw Error("Защищённая сессия не подтверждена");
  return exchange(path, body, token);
}
