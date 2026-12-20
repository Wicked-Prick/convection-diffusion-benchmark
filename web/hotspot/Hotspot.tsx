import { useEffect, useRef, useState } from "react";
import { HotspotPlots, type HotspotData } from "./HotspotPlots";
import { standalone, request, type Mode } from "../client";

const arms = ["direct", "assisted"] as const;
type Arm = (typeof arms)[number];
type Attempt = {
  kind: Arm;
  mode: "live" | "mock";
  model: string | null;
  status: string;
  tool_called: boolean;
  calls: {
    step: number;
    status: string;
    http: number | null;
    ms: number | null;
    usage: { total_tokens?: number };
  }[];
  result: null | {
    values: number[];
    method_summary: {
      approach: string;
      formula_or_scheme: string;
      check: string;
    };
  };
  metrics: null | { rmse: number; max: number };
};
type Page = {
  mode: Mode;
  data: HotspotData & {
    peakX: number;
    peakY: number;
    cx: number;
    cy: number;
    comparisons: {
      axis: string;
      n: number;
      steps: number;
      to_n: number;
      to_steps: number;
      rmse: number;
      max: number;
      order: number | null;
    }[];
  };
  runs: Attempt[];
};
const fmt = (x: number) => x.toPrecision(5).replace(".", ",");
const sci = (x: number) => x.toExponential(2).replace(".", ",");
const cell = (x: number) => (Math.abs(x) < 0.01 && x !== 0 ? sci(x) : fmt(x));
const short = (x: number) => String(x).replace(".", ",");
const title = { direct: "Без инструментов", assisted: "С решателем" };
const statuses: Record<string, string> = {
  valid: "Завершено",
  pending: "Попытка зарезервирована",
  invalid: "Ответ не прошёл проверку",
  timeout: "Тайм-аут",
  http: "Ошибка HTTP",
  network: "Сбой связи",
};
function saveStudy(data: Page["data"]) {
  const a = document.createElement("a");
  a.download = data.case_id + ".json";
  a.href = URL.createObjectURL(
    new Blob([JSON.stringify(data)], { type: "application/json" }),
  );
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 5000);
}
function ArmResult({ r }: { r: Attempt }) {
  const m = r.result?.method_summary;
  return (
    <>
      <strong>{statuses[r.status] ?? "Проверьте историю"}</strong>
      {r.mode === "mock" ? (
        <p>Проверка заглушкой. Ответа DeepSeek нет.</p>
      ) : (
        <p>
          {r.model ?? "Модель не подтверждена"} ·{" "}
          {r.tool_called ? "Решатель вызван" : "Вызов решателя не зафиксирован"}
        </p>
      )}
      {r.mode === "live" &&
        r.calls.map((c) => (
          <div key={c.step}>
            Этап {c.step} · {c.http ?? statuses[c.status]} · {c.ms ?? "—"} мс ·
            токенов {c.usage.total_tokens ?? "—"}
          </div>
        ))}
      {r.metrics && (
        <p>
          Расхождение с МКО по 16 точкам
          <br />
          RMSE {fmt(r.metrics.rmse)} · максимум {fmt(r.metrics.max)}
        </p>
      )}
      {m && (
        <details>
          <summary>Метод по описанию модели</summary>
          <p>
            {m.approach} · {m.formula_or_scheme}
          </p>
          <p>{m.check}</p>
        </details>
      )}
      <p>
        <a href={"/api/hotspot/" + r.kind} download>
          Скачать запись JSON
        </a>
      </p>
    </>
  );
}

export function Hotspot() {
  const [page, set] = useState<Page | null>(
    standalone ? { mode: "off", runs: [], data: JSON.parse(standalone) } : null,
  );
  const [busy, wait] = useState(false),
    [error, fail] = useState(""),
    [checked, check] = useState(false);
  const lock = useRef(false);
  async function update(action: "check" | "read" | Arm) {
    if (lock.current || standalone) return;
    lock.current = true;
    wait(true);
    fail("");
    try {
      if (action === "check") {
        check(false);
        const response = await request(
          "/origin-check",
          { pageOrigin: location.origin },
          true,
        );
        check(response.ok === true);
        return;
      }
      if (action !== "read") {
        if (
          !page ||
          page.mode === "off" ||
          !checked ||
          page.runs.some((r) => r.kind === action)
        )
          return;
        const cost =
          page.mode === "mock"
            ? "Заглушка без внешнего API."
            : action === "direct"
              ? "Один платный запрос."
              : "До двух платных запросов. На втором шаге модель получит 16 значений решателя.";
        if (
          !window.confirm(
            title[action] +
              " · " +
              page.mode +
              ". " +
              cost +
              " Повтор заблокирован даже при сбое. Подтвердить?",
          )
        )
          return;
        check(false);
        const case_id = page.data.case_id;
        await request(
          "/hotspot/" + action,
          { case_id, confirm: page.mode + "-" + case_id + "-" + action },
          true,
        );
      }
      set(await request("/hotspot"));
    } catch {
      check(false);
      fail(
        "Не удалось подтвердить результат. Обновите историю перед продолжением. Повтор автоматически не отправляется.",
      );
    } finally {
      lock.current = false;
      wait(false);
    }
  }
  useEffect(() => {
    if (!standalone) void update("read");
  }, []);
  const refresh = (
    <button
      type="button"
      disabled={busy}
      className="link"
      onClick={() => void update("read")}
    >
      Обновить историю
    </button>
  );
  if (!page)
    return (
      <>
        {busy && <p>Загружаем расчёт…</p>}
        {error && <p role="alert">{error}</p>}
        {refresh}
      </>
    );
  const { data: d, mode, runs } = page;
  const result = (k: Arm) =>
    runs.find((r) => r.mode === "live" && r.kind === k && r.status === "valid")
      ?.result?.values;
  const direct = result("direct"),
    assisted = result("assisted");
  return (
    <div className="hotspot">
      <h1>Перенос горячего пятна</h1>
      <p>
        Поток переносит пятно вправо и вверх. Справа диффузия сильнее, поэтому
        тепло расходится там быстрее. В 16 узлах проверяем температуру при t =
        0,18.
      </p>
      <details>
        <summary>Уравнение, начальное поле и границы</summary>
        <p>
          В единичном квадрате ∂φ/∂t + 0,6 ∂φ/∂x + 0,2 ∂φ/∂y = ∇·(κ∇φ), где κ =
          0,01 + 0,04x. На всех сторонах φ = 0.
        </p>
        <p>
          Вначале ρ — расстояние от (0,28, 0,46), делённое на 0,16. При ρ &lt; 1
          значение φ = exp(1 − 1/(1 − ρ²)), вне круга φ = 0. Источников нет.
        </p>
      </details>
      <div className="metrics">
        <span>
          МКО · {d.n} × {d.n} интервалов
        </span>
        <span>{d.steps} шагов · Δt = 0,0005</span>
        <strong>Пик {fmt(d.peak)}</strong>
      </div>
      <HotspotPlots data={d} direct={direct} assisted={assisted} />
      <p>
        Максимум снизился с 1 до {fmt(d.peak)}. Центр массы переместился из
        (0,28, 0,46) в ({fmt(d.cx)}, {fmt(d.cy)}). Пик находится левее центра
        массы. Справа от пика профиль убывает медленнее.
      </p>
      <details>
        <summary>Сходимость по сетке и времени</summary>
        <p>
          Центральные потоки на гранях, неявная схема переменных направлений
          Писмена — Рэкфорда. Максимальная невязка полушага {fmt(d.residual)}.
          Ниже показаны разности последовательных решений по 16 узлам.
        </p>
        <table>
          <thead>
            <tr>
              <th>Интервалы N</th>
              <th>Шаги</th>
              <th>RMSE</th>
              <th>Макс.</th>
            </tr>
          </thead>
          <tbody>
            {d.comparisons.map((c, i) => (
              <tr key={i}>
                <td>
                  {c.n}
                  {c.to_n !== c.n ? " → " + c.to_n : ""}
                </td>
                <td>
                  {c.steps}
                  {c.to_steps !== c.steps ? " → " + c.to_steps : ""}
                </td>
                <td>{sci(c.rmse)}</td>
                <td>{sci(c.max)}</td>
              </tr>
            ))}
          </tbody>
        </table>
        <p>
          При делении шага пополам RMSE снижается примерно в четыре раза. Оценка
          по последним разностям сетки и времени рассчитана для второго порядка
          и не гарантирует верхнюю границу ошибки.
        </p>
      </details>
      <article>
        <div className="bar">
          <h2>DeepSeek Flash · 16 точек</h2>
          {mode !== "off" && refresh}
        </div>
        <p>
          Прямой ответ проверяет оценку модели по условиям. С инструментом
          модель получает готовые числа. В этом случае измеряем точность их
          передачи.
        </p>
        {mode === "off" ? (
          <p>Доступен численный расчёт. Вызовы модели отключены.</p>
        ) : (
          <>
            <strong>
              {mode === "mock"
                ? "Заглушка · без внешних запросов"
                : "Платный режим · deepseek-flash"}
            </strong>
            <p>
              На каждый способ отведена одна попытка в текущем режиме. Для
              каждого запуска требуется отдельное подтверждение.
            </p>
            <button
              type="button"
              onClick={() => void update("check")}
              disabled={busy}
            >
              Проверить источник без запуска
            </button>
            {checked && (
              <p role="status">Источник подтверждён. Выберите один опыт.</p>
            )}
            <div className="charts">
              {arms.map((kind) => {
                const r = runs.find((row) => row.kind === kind);
                return (
                  <section key={kind}>
                    <h3>{title[kind]}</h3>
                    {r ? (
                      <ArmResult r={r} />
                    ) : (
                      <>
                        <small>
                          {mode === "mock"
                            ? "0 запросов к API"
                            : kind === "direct"
                              ? "1 запрос к API"
                              : "1–2 запроса к API"}
                        </small>
                        <button
                          type="button"
                          data-testid={"run-" + kind}
                          disabled={!checked || busy}
                          onClick={() => void update(kind)}
                        >
                          {mode === "mock"
                            ? "Проверить на заглушке"
                            : "Запустить платно"}
                        </button>
                      </>
                    )}
                  </section>
                );
              })}
            </div>
          </>
        )}
        {error && <p role="alert">{error}</p>}
      </article>
      <article>
        <div className="bar">
          <h2>Контрольные узлы</h2>
          <button className="link" onClick={() => saveStudy(d)}>
            Скачать расчёт JSON
          </button>
        </div>
        <small>
          Все координаты лежат в узлах. Оценка чувствительности МКО приведена
          для каждого значения. Прочерк означает отсутствие ответа.
        </small>
        <table>
          <thead>
            <tr>
              <th>x / y</th>
              <th>
                МКО
                <br />
                оценка
              </th>
              <th>Прямой</th>
              <th>С МКО</th>
            </tr>
          </thead>
          <tbody>
            {d.points.map(([x, y], i) => (
              <tr key={i}>
                <td>
                  {short(x)} / {short(y)}
                </td>
                <td>
                  {cell(d.values[i])}
                  <br />
                  <small>{sci(d.uncertainty[i])}</small>
                </td>
                <td>{direct ? cell(direct[i]) : "—"}</td>
                <td>{assisted ? cell(assisted[i]) : "—"}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </article>
    </div>
  );
}
