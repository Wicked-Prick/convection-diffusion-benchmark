import { STEP, TRANSPORT, type CaseId } from "./cases.ts";

export const order = "j bottom-up, i left-right, p=j*nx+i";
type Grid = { case_id: CaseId; n: number; dt: number | null; t: number | null };
type Origin =
  | { source: "powerlaw-native"; engine: string }
  | {
      source: "deepseek";
      mode: "mock" | "live";
      model?: string;
      inputTokens?: number;
      outputTokens?: number;
    }
  | { source: "legacy" };
type Header = Origin & {
  version: 1;
  case_id: CaseId;
  dt: number | null;
  t: number | null;
  nx: number;
  ny: number;
  order: typeof order;
  duration_ms: number | null;
};
export type FieldResult = Header &
  (
    | { status: "valid"; values: number[] }
    | {
        status: "invalid" | "http" | "timeout" | "network" | "pending";
        reason: string;
      }
  );
export function header(
  grid: Grid,
  origin: Origin,
  duration_ms: number | null,
): Header {
  return {
    ...origin,
    version: 1,
    case_id: grid.case_id,
    nx: grid.n,
    ny: grid.n,
    t: grid.t,
    dt: grid.dt,
    order,
    duration_ms,
  };
}
export function finiteField(
  values: unknown,
  nx: number,
  ny: number,
): values is number[] {
  if (!Array.isArray(values) || values.length !== nx * ny) return false;
  for (const value of values) if (!Number.isFinite(value)) return false;
  return true;
}

export function checkedField(
  grid: Grid,
  meta: Header,
  values: unknown,
): FieldResult & { status: "valid" } {
  if (
    meta.version !== 1 ||
    meta.order !== order ||
    meta.case_id !== grid.case_id ||
    ![STEP, TRANSPORT].includes(grid.case_id) ||
    meta.t !== grid.t ||
    meta.dt !== grid.dt ||
    !Number.isSafeInteger(grid.n) ||
    grid.n <= 0 ||
    meta.nx !== grid.n ||
    meta.ny !== grid.n ||
    (meta.duration_ms !== null &&
      (!Number.isFinite(meta.duration_ms) || meta.duration_ms < 0)) ||
    !finiteField(values, meta.nx, meta.ny)
  )
    throw Error("Invalid field-v1 layout or values");
  return { ...meta, status: "valid", values };
}
