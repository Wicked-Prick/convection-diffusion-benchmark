import { STEP, TRANSPORT } from "../cases.ts";

const unknown =
  "Описание не распознано. Автоматически проверены только значения на выборке.";
const invalid = "Не удалось сверить описание с точками выборки.";
const schemes = {
  [STEP]: new Set([
    "upwind",
    "first-order upwind",
    "upwind finite volume",
    "first-order upwind finite volume",
    "противоточная схема",
    "противоточная схема первого порядка",
    "мко с противоточной схемой",
  ]),
  [TRANSPORT]: new Set([
    "power-law",
    "patankar power-law",
    "power-law / backward euler",
    "степенная схема патанкара",
    "степенная схема патанкара, неявный эйлер",
  ]),
};

// Recognise only entire expressions. Do not interpret code or the free-text check.
function formula(text, step) {
  if (/\d +\d/u.test(text)) return;
  const s = text
    .replaceAll(" ", "")
    .replace(/[φϕ]|\\(?:var)?phi/gu, "phi")
    .replaceAll("−", "-")
    .replace(/[·⋅×]/gu, "*")
    .replace(/²|\^\{2\}|\*\*2/gu, "^2");
  if (!step) {
    if (/^(?:phi(?:\(x,y,t\))?=)?(?:x\^2-y\^2|x\*x-y\*y)-t$/u.test(s))
      return "Формула удовлетворяет уравнению, начальным и граничным условиям.";
    if (
      /^(?:phi(?:\(x,y(?:,0[.,]05)?\))?=)?(?:x\^2-y\^2|x\*x-y\*y)-0[.,]05$/u.test(
        s,
      )
    )
      return "Формула совпала с точным срезом при t = 0,05. Временная зависимость не проверена.";
    return;
  }
  if (
    /^(?:phi(?:\(x,y\))?=)?(?:50\*\(1\+(?:sign|sgn)\(y-x\)\)|50\+50\*(?:sign|sgn)\(y-x\))$/u.test(
      s,
    )
  )
    return "Знак разности координат задаёт точное решение вдоль характеристик. На самом разрыве точек нет.";

  // Strict inequalities only. The selected centres never lie on the jump.
  const parts = s.split(/[,;](?=phi|100|0|50)/u);
  const pieces = new Set();
  for (const part of parts) {
    const m =
      /^(?:phi(?:\(x,y\))?=)?(100|0|50)(?:(?:,?(?:при|если|if|for|when)|,)([xy][<>=][xy])|\(([xy][<>=][xy])\))$/u.exec(
        part,
      );
    if (!m) return;
    const condition = m[2] ?? m[3];
    if (m[1] === "100" && ["y>x", "x<y"].includes(condition)) pieces.add(100);
    else if (m[1] === "0" && ["y<x", "x>y"].includes(condition)) pieces.add(0);
    else if (m[1] === "50" && ["y=x", "x=y"].includes(condition))
      pieces.add(50);
    else return;
  }
  if (pieces.size === parts.length && pieces.has(100) && pieces.has(0))
    return "Формула согласуется с характеристиками и условиями на входе. На самом разрыве точек нет.";
}

export function checkDescription(plan, summary, metrics) {
  const step = plan?.case_id === STEP;
  if (
    !(step ? plan.t === null : plan?.case_id === TRANSPORT && plan.t === 0.05)
  )
    return invalid;
  const text = summary?.formula_or_scheme;
  const analytic = summary?.approach === "analytical";

  const rows = metrics?.points;
  if (
    !Array.isArray(rows) ||
    !Array.isArray(plan.points) ||
    rows.length !== (step ? 10 : 8) ||
    rows.length !== plan.points.length
  )
    return invalid;
  let max = 0;
  for (const [i, p] of rows.entries()) {
    if (!Array.isArray(plan.points[i])) return invalid;
    const [x, y] = plan.points[i];
    if (
      !Number.isFinite(x) ||
      !Number.isFinite(y) ||
      (step && x === y) ||
      p?.x !== x ||
      p.y !== y ||
      !Number.isFinite(p.value)
    )
      return invalid;
    const exact = step
      ? y > x
        ? 100
        : y < x
          ? 0
          : 50
      : x * x - y * y - plan.t;
    if (
      !Number.isFinite(p.exact) ||
      Math.abs(p.exact - exact) > 1e-14 ||
      !Number.isFinite(p.fvm)
    )
      return invalid;
    max = Math.max(max, Math.abs(p.value - (analytic ? exact : p.fvm)));
  }
  if (!Number.isFinite(max)) return invalid;
  if (typeof text !== "string" || text.length > 240) return unknown;
  const statement = analytic
    ? formula(text, step)
    : summary.approach === "discretization" &&
      schemes[plan.case_id].has(text.toLowerCase()) &&
      "Название схемы распознано. По значениям нельзя установить, как получен ответ.";
  if (!statement) return unknown;
  const ref = analytic ? "точным решением" : "МКО";
  const verdict =
    max === 0
      ? "Все значения в выборке совпали с " + ref + "."
      : "Максимальное расхождение с " +
        ref +
        " на выборке — " +
        max.toPrecision(4).replace(".", ",") +
        ".";
  return statement + " " + verdict;
}
