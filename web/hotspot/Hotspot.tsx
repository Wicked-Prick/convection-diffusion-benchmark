import { useEffect, useRef, useState } from "react";
import { HotspotPlots, type HotspotData } from "./HotspotPlots";
import { standalone, request, type Mode } from "../client";

const arms = ["direct", "assisted"] as const;
const supported = "values-v2";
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
    validation_error?: string;
  }[];
  result: null | {
    values: number[];
    method_summary?: {
      approach: string;
      formula_or_scheme: string;
      check: string;
    };
  };
  metrics: null | { rmse: number; max: number };
};
type Page = {
  mode: Mode;
  protocol?: string;
  archive?: Attempt[];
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
const validation: Record<string, string> = {
  provider_json: "Некорректный JSON от API",
  provider_envelope: "Не подтверждены данные ответа API",
  choices: "Ожидался один вариант ответа",
  message_shape: "Некорректная структура сообщения",
  finish_reason: "Неожиданное завершение этапа",
  finish_length: "Ответ оборван по лимиту токенов",
  answer_blank: "В ответе нет содержимого JSON",
  unexpected_tool: "Непредусмотренный вызов инструмента",
  tool_count: "Ожидался один вызов решателя",
  tool_identity: "Не подтверждён вызов решателя",
  tool_arguments: "Неверные параметры вызова решателя",
  answer_json: "Некорректный JSON в ответе модели",
  duplicate_key: "В ответе повторяется ключ JSON",
  answer_keys: "Неверный набор полей ответа",
  values_count: "Ожидалось ровно 16 значений",
  values_type: "Ожидался массив конечных чисел",
  summary_keys: "Неверные поля описания метода",
  summary_approach: "Неверное обозначение метода",
  summary_formula: "Неверный формат формулы",
  summary_check: "Неверный формат проверки",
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
function ArmResult({ r, archive = false }: { r: Attempt; archive?: boolean }) {
  const m = archive && r.mode === "live" && r.result?.method_summary;
  return (
    <>
      <strong>{statuses[r.status] ?? "Проверьте историю"}</strong>
      <p>
        {r.mode === "mock"
          ? "Проверка заглушкой. Ответа DeepSeek нет."
          : (r.model ?? "Модель не подтверждена")}
        <br />
        {r.calls.length === 1 ? "1 этап" : r.calls.length + " этапа"} ·{" "}
        {r.tool_called ? "Решатель вызван" : "Вызов решателя не зафиксирован"}
      </p>
      {r.calls.map((c) => (
        <div key={c.step}>
          {r.mode === "live" && (
            <>
              Этап {c.step} · {c.http ?? statuses[c.status]} · {c.ms ?? "—"} мс
              · токенов {c.usage?.total_tokens ?? "—"}
            </>
          )}
          {c.validation_error && (
            <p className="note">
              Этап {c.step} ·{" "}
              {validation[c.validation_error] ?? "Ошибка проверки ответа"}
            </p>
          )}
        </div>
      ))}
      {r.mode === "live" && r.metrics && (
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
        <a
          href={
            archive
              ? "/api/hotspot/" + r.kind
              : "/api/hotspot/" + supported + "/" + r.kind
          }
          download
        >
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
          page.protocol !== supported ||
          (page.mode !== "live" && page.mode !== "mock") ||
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
              page.protocol +
              " · " +
              page.mode +
              ". " +
              cost +
              " Повтор заблокирован даже при сбое. Подтвердить?",
          )
        )
          return;
        check(false);
        await request(
          "/hotspot/" + page.protocol + "/" + action,
          {
            confirm: [page.mode, page.data.case_id, page.protocol, action].join(
              "-",
            ),
          },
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
  const { data: d, mode, archive = [], protocol } = page;
  const runs =
    protocol === supported ? page.runs.filter((r) => r.mode === mode) : [];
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
        ) : protocol !== supported ? (
          <p role="alert">
            Сервер не подтвердил протокол values-v2. Запуск отключён.
          </p>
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
                    <h3>
                      {title[kind]} · {protocol}
                    </h3>
                    <p>
                      Обязательное поле ответа — <code>values</code>. В нём
                      ровно 16 чисел. Описание метода не требуется.
                    </p>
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
        {mode !== "off" && (
          <details>
            <summary>Архив v1</summary>
            <p>
              Записи первой версии доступны только для просмотра и выгрузки. Они
              не входят в графики и таблицу текущего опыта.
            </p>
            {archive.length === 0 && <p>В этом режиме записей пока нет.</p>}
            <div className="charts">
              {archive.map((r) => (
                <section key={r.kind}>
                  <h3>
                    {title[r.kind]} · v1 · {r.mode}
                  </h3>
                  <ArmResult r={r} archive />
                </section>
              ))}
            </div>
          </details>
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
