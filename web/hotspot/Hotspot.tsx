import { useEffect, useRef, useState } from "react";
import { FieldPlots, type FieldData } from "./FieldPlots";
import { standalone, request, type Metrics, type Mode } from "../client";

const arms = ["direct", "assisted"] as const;
const supported = "fields-v3";
const sizes = [16, 32, 64];
const budget: Record<number, number> = { 16: 4096, 32: 16384, 64: 65536 };
type Field = FieldData & {
  scheme: string;
  time_delta: Metrics;
  reference_delta: Metrics;
};
type Arm = (typeof arms)[number];
type Attempt = {
  kind: Arm;
  n?: number;
  ms: number | null;
  calculation_id?: string | null;
  reference_matches?: boolean;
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
  protocol: string;
  fields: Field[];
  runs: Attempt[];
  archive: Attempt[];
  valuesArchive: Attempt[];
};
const fmt = (x: number) =>
  (x === 0 ? "0" : x < 0.001 ? x.toExponential(3) : x.toPrecision(5)).replace(
    ".",
    ",",
  );
const title = { direct: "Прямой ответ", assisted: "Вызов решателя" };
const statuses: Record<string, string> = {
  valid: "Завершено",
  pending: "Попытка зарезервирована",
  invalid: "Ответ не прошёл проверку",
  timeout: "Тайм-аут",
  http: "Ошибка HTTP",
  network: "Сбой связи",
  solver_error: "Ошибка локального решателя",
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
  values_count: "Неверное число значений",
  values_type: "Ожидался массив конечных чисел",
  summary_keys: "Неверные поля описания метода",
  summary_approach: "Неверное обозначение метода",
  summary_formula: "Неверный формат формулы",
  summary_check: "Неверный формат проверки",
};
function saveStudy(field: Field) {
  const { n } = field;
  const data = {
    ...field,
    case_id: "hotspot-v1",
    protocol: supported,
    shape: [n, n],
    nodes: "cell_centers",
    p: "j*N+i",
    t: 0.18,
    xmin: 0,
    ymin: 0,
    xmax: 1,
    ymax: 1,
  };
  const a = document.createElement("a");
  a.download = "hotspot-field-" + n + ".json";
  a.href = URL.createObjectURL(
    new Blob([JSON.stringify(data)], { type: "application/json" }),
  );
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 5000);
}

function ArmResult({ r, archive }: { r: Attempt; archive?: "v1" | "v2" }) {
  const count = archive ? 16 : r.n! ** 2;
  const method =
    archive === "v1" && r.mode === "live" && r.result?.method_summary;
  const prefix =
    archive === "v1"
      ? ""
      : archive === "v2"
        ? "values-v2/"
        : supported + "/" + r.n + "/";
  return (
    <>
      <strong>{statuses[r.status] ?? "Проверьте историю"}</strong>
      {!archive && r.status === "pending" && (
        <p className="note">
          Расчёт может занять до 30 минут. Не выключайте стенд до завершения.
          Нажмите «Обновить историю», чтобы узнать статус без повторного
          запуска.
        </p>
      )}
      {r.mode === "mock" ? (
        <p>
          Проверка заглушкой. Ответа DeepSeek нет.
          {r.kind === "assisted" &&
            r.tool_called &&
            " Заглушка вызвала локальный решатель без внешнего обращения."}
        </p>
      ) : (
        <>
          <p>
            {r.model ?? "Модель не подтверждена"}
            {r.ms != null && " · " + r.ms + " мс"}
          </p>
          {r.kind === "assisted" && (
            <p>
              {r.tool_called
                ? "Решатель вызван"
                : "Вызов решателя не зафиксирован"}
              {r.calculation_id && " · Расчёт " + r.calculation_id}
            </p>
          )}
        </>
      )}
      {r.calls.map((c) => (
        <div key={c.step}>
          {r.mode === "live" && (
            <small>
              {archive && "Этап " + c.step + " · "}
              {c.http === null ? statuses[c.status] : "HTTP " + c.http}
              {c.ms != null && " · " + c.ms + " мс"} · токенов{" "}
              {c.usage?.total_tokens ?? "—"}
            </small>
          )}
          {c.validation_error && (
            <p className="note">
              {c.validation_error === "values_count"
                ? "Ожидалось чисел — " + count
                : (validation[c.validation_error] ?? "Ошибка проверки ответа")}
            </p>
          )}
        </div>
      ))}
      {r.mode === "live" && !archive && r.reference_matches === false && (
        <p role="alert">
          Эталон этой попытки отличается от текущего. Поле и метрики исключены
          из сравнения.
        </p>
      )}
      {r.mode === "live" &&
        r.status === "valid" &&
        r.reference_matches !== false &&
        r.metrics && (
          <p>
            {archive
              ? "Расхождение с МКО по 16 точкам"
              : "Ошибка относительно численного эталона по всем центрам ячеек"}
            <br />
            RMSE {fmt(r.metrics.rmse)} · максимум {fmt(r.metrics.max)}
          </p>
        )}
      {method && (
        <details>
          <summary>Метод по описанию модели</summary>
          <p>
            {method.approach} · {method.formula_or_scheme}
          </p>
          <p>{method.check}</p>
        </details>
      )}
      <a href={"/api/hotspot/" + prefix + r.kind} download>
        Скачать запись JSON
      </a>
    </>
  );
}

function Archive({
  version,
  records,
}: {
  version: "v1" | "v2";
  records: Attempt[];
}) {
  return (
    <details data-testid={"archive-" + version}>
      <summary>Архив {version} · 16 точек</summary>
      <p>
        Только просмотр и выгрузка. Эти записи не участвуют в сравнении полей.
      </p>
      {!records.length && <p>В этом режиме записей пока нет.</p>}
      <div className="charts">
        {records.map((r) => (
          <section key={r.mode + r.kind}>
            <h3>
              {title[r.kind]} · {r.mode}
            </h3>
            <ArmResult r={r} archive={version} />
          </section>
        ))}
      </div>
    </details>
  );
}

function Study({ fields, selected }: { fields: Field[]; selected: Field }) {
  return (
    <article>
      <h2>Ошибки МКО на трёх сетках</h2>
      <small>
        Сравнение с численным эталоном в каждом центре ячейки. Все центры имеют
        одинаковый вес.
      </small>
      <table data-testid="field-metrics">
        <thead>
          <tr>
            <th>Сетка</th>
            <th>RMSE</th>
            <th>max |Δφ|</th>
          </tr>
        </thead>
        <tbody>
          {fields.map((f) => (
            <tr key={f.n} aria-current={f.n === selected.n}>
              <th scope="row">
                {f.n} × {f.n}
              </th>
              <td>{fmt(f.metrics.rmse)}</td>
              <td>{fmt(f.metrics.max)}</td>
            </tr>
          ))}
        </tbody>
      </table>
      <details>
        <summary>Как получен и проверен эталон</summary>
        <p>
          Для эталона применена экстраполяция Ричардсона по времени (360 и 720
          шагов) и пространству (256 и 512 интервалов). Центры расчётных ячеек
          совпадают с узлами обеих сеток.
        </p>
        <p>
          Независимая проверка в SciPy использует метод прямых четвёртого
          порядка по пространству и матричную экспоненту. На 5376 центрах
          максимальное расхождение эталона с решением при 384 интервалах
          составило 6,75·10⁻⁸.
        </p>
        <p>
          Для N = {selected.n} максимальная невязка полушага МКО равна{" "}
          {fmt(selected.residual)}. Ниже приведены изменения расчётов при
          уточнении. Они не задают строгую границу ошибки.
        </p>
        <table>
          <thead>
            <tr>
              <th>Сравнение</th>
              <th>RMSE</th>
              <th>max |Δφ|</th>
            </tr>
          </thead>
          <tbody>
            <tr>
              <th scope="row">
                МКО
                <br />
                360 → 720 шагов
              </th>
              <td>{fmt(selected.time_delta.rmse)}</td>
              <td>{fmt(selected.time_delta.max)}</td>
            </tr>
            <tr>
              <th scope="row">
                Эталон
                <br />
                128/256 → 256/512
              </th>
              <td>{fmt(selected.reference_delta.rmse)}</td>
              <td>{fmt(selected.reference_delta.max)}</td>
            </tr>
          </tbody>
        </table>
      </details>
    </article>
  );
}

// Preserve an unresolved submission across a page reload. The server owns
// the reservation. Never persist a request body, token or model response.
const uncertain = new Set<string>();
function unresolved(key: string) {
  try {
    if (sessionStorage.getItem(key)) return true;
  } catch {}
  return uncertain.has(key);
}
function mark(key: string, unknown: boolean) {
  if (unknown) uncertain.add(key);
  else uncertain.delete(key);
  try {
    if (unknown) sessionStorage.setItem(key, "1");
    else sessionStorage.removeItem(key);
  } catch {
    /* Keep the in-memory guard if browser storage is unavailable. */
  }
}
const confirmation = (mode: Mode, n: number, kind: Arm) =>
  [mode, "hotspot-v1", supported, n, kind].join("-");

function readPage(data: Page): Page {
  if (
    data.protocol !== supported ||
    !sizes.every((n) =>
      data.fields.some(
        (f) =>
          f.n === n &&
          f.numerical.length === n * n &&
          f.reference.length === n * n,
      ),
    )
  )
    throw Error("Unsupported field data");
  return data;
}

export function Hotspot() {
  const [page, set] = useState<Page | null>(() =>
    standalone ? readPage(JSON.parse(standalone)) : null,
  );
  const [n, select] = useState(16);
  const [busy, wait] = useState(false);
  const [error, fail] = useState("");
  const [checked, check] = useState<number | null>(null);
  const lock = useRef(false);
  const mode = page?.mode ?? "off";
  const enabled = !standalone && (mode === "live" || mode === "mock");
  const run = (kind: Arm) =>
    page?.runs.find((r) => r.mode === mode && r.kind === kind && r.n === n);
  const blocked = (kind: Arm) => unresolved(confirmation(mode, n, kind));
  const live = (kind: Arm) => {
    const r = run(kind);
    const v = r?.result?.values;
    if (
      r?.mode === "live" &&
      r.status === "valid" &&
      r.reference_matches !== false &&
      r.model === "deepseek-flash" &&
      (kind === "direct" || r.tool_called) &&
      Array.isArray(v) &&
      v.length === n * n &&
      v.every(Number.isFinite)
    )
      return v;
  };

  async function update(action: "read" | "check" | Arm) {
    if (lock.current || standalone) return;
    lock.current = true;
    wait(true);
    fail("");
    check(null);
    try {
      if (action === "check") {
        if (!enabled) return;
        const response = await request(
          "/origin-check",
          { pageOrigin: location.origin },
          true,
        );
        if (response.ok !== true) throw Error("Origin not confirmed");
        check(n);
        return;
      }
      if (action !== "read") {
        if (!enabled || checked !== n || run(action) || blocked(action)) return;
        const tokens = action === "direct" ? budget[n] : 256;
        const cost =
          mode === "mock"
            ? "Заглушка без внешнего API и списания."
            : "Один платный запрос DeepSeek. Лимит ответа — " +
              tokens +
              " токенов. Стоимость зависит от числа токенов.";
        if (
          !window.confirm(
            `${title[action]} · ${n} × ${n} · ${action} · ${supported} · ${mode}. ${cost} Повтор заблокирован даже при сбое. Подтвердить?`,
          )
        )
          return;
        const confirm = confirmation(mode, n, action);
        mark(confirm, true);
        try {
          await request(
            `/hotspot/${supported}/${n}/${action}`,
            { confirm },
            true,
          );
        } catch {
          // A lost response is ambiguous. Reconcile by GET only.
        }
      }
      const next = readPage(await request("/hotspot"));
      for (const r of next.runs)
        if (r.n) mark(confirmation(r.mode, r.n, r.kind), false);
      set(next);
    } catch {
      fail(
        action === "check"
          ? "Источник не подтверждён. Запуск не отправлен."
          : "Не удалось обновить историю. Проверьте состояние стенда. Повтор автоматически не отправляется.",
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
        {busy && <p>Загружаем расчёты…</p>}
        {error && <p role="alert">{error}</p>}
        {refresh}
      </>
    );
  const selected = page.fields.find((f) => f.n === n)!;
  return (
    <div className="hotspot">
      <h1>Перенос горячего пятна</h1>
      <p>
        Поток смещает пятно вправо и вверх. Сравниваем температуру во всех
        центрах ячеек при t = 0,18.
      </p>
      <details>
        <summary>Уравнение, начальное поле и метод</summary>
        <p>
          В единичном квадрате ∂φ/∂t + 0,6 ∂φ/∂x + 0,2 ∂φ/∂y = ∇·(κ∇φ), где κ(x)
          = 0,01 + 0,04x. На всех четырёх сторонах φ = 0. Источников нет.
        </p>
        <p>
          В начальный момент ρ² = ((x − 0,28)² + (y − 0,46)²)/0,16². При ρ &lt;
          1 температура равна exp(1 − 1/(1 − ρ²)), вне круга и на границе круга
          равна нулю.
        </p>
        <p>
          В методе контрольного объёма (МКО) используется гибридный поток и
          схема переменных направлений Писмена — Рэкфорда. Шаг Δt = 0,0005,
          всего 360 шагов.
        </p>
        <p>
          Центры ячеек имеют координаты x = (i + ½)/N и y = (j + ½)/N. Индекс p
          = jN + i начинается с нуля. Внутри строки x растёт слева направо,
          строки идут снизу вверх.
        </p>
      </details>
      <div className="bar" style={{ marginTop: 14 }}>
        <label>
          Сетка N × N
          <select
            data-testid="field-size"
            value={n}
            disabled={busy}
            onChange={(e) => {
              check(null);
              fail("");
              select(+e.target.value);
            }}
          >
            {sizes.map((size) => (
              <option key={size} value={size}>
                {size} × {size}
              </option>
            ))}
          </select>
        </label>
        <button
          type="button"
          className="link"
          data-testid="field-json"
          onClick={() => saveStudy(selected)}
        >
          Скачать расчёт JSON
        </button>
      </div>
      <div className="metrics" aria-live="polite">
        <strong>МКО · {n * n} ячеек</strong>
        <span>Δt = 0,0005 · 360 шагов</span>
      </div>
      <FieldPlots
        data={selected}
        direct={live("direct")}
        assisted={live("assisted")}
      />
      <Study fields={page.fields} selected={selected} />
      <article>
        <div className="bar">
          <h2>
            DeepSeek · {n} × {n}
          </h2>
          {!standalone && refresh}
        </div>
        {!enabled ? (
          <p>Доступен численный расчёт. Вызовы модели отключены.</p>
        ) : (
          <>
            <strong>
              {mode === "mock"
                ? "Заглушка · без внешних запросов"
                : "Платный режим · deepseek-flash"}
            </strong>
            <p>
              На каждой сетке доступна одна попытка для каждого способа. Перед
              запуском проверьте источник и подтвердите запрос. Сбой не
              освобождает попытку.
            </p>
            <button
              type="button"
              disabled={busy}
              onClick={() => void update("check")}
            >
              Проверить источник без запуска
            </button>
            {checked === n && (
              <p role="status">
                Источник подтверждён для {n} × {n}. Выберите один опыт.
              </p>
            )}
            <div className="charts">
              {arms.map((kind) => {
                const r = run(kind);
                return (
                  <section key={kind} data-testid={"attempt-" + kind}>
                    <h3>{title[kind]}</h3>
                    <p>
                      {kind === "direct"
                        ? `Модель возвращает ${n * n} чисел без инструментов. Лимит ответа — ${budget[n]} токенов.`
                        : "Модель вызывает локальный решатель для выбранной сетки. Лимит ответа — 256 токенов. Массив модели не передаётся."}
                    </p>
                    {r ? (
                      <ArmResult r={r} />
                    ) : blocked(kind) ? (
                      <p className="note">
                        Исход попытки не подтверждён. Нажмите «Обновить
                        историю». Повтор заблокирован.
                      </p>
                    ) : (
                      <>
                        <small>
                          {mode === "mock"
                            ? "0 запросов к API"
                            : "1 платный запрос к API"}
                        </small>
                        <button
                          type="button"
                          data-testid={"run-" + kind}
                          disabled={!enabled || busy || checked !== n}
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
        {!standalone && (
          <>
            <Archive version="v1" records={page.archive} />
            <Archive version="v2" records={page.valuesArchive} />
          </>
        )}
      </article>
    </div>
  );
}
