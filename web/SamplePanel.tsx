import { useEffect, useRef, useState } from "react";
import type { CaseId } from "./cases";
import { request, type Metrics, type Mode } from "./client";

type Props = { caseId: CaseId; mode: Mode; codespaces: boolean };
const approaches = {
  analytical: "Аналитическое решение",
  discretization: "Дискретизация",
  other: "Другой подход",
};
type SampleRun = {
  status: string;
  method_check: string | null;
  model: string | null;
  http: number | null;
  ms: number | null;
  result: null | {
    values: number[];
    method_summary: {
      approach: keyof typeof approaches;
      formula_or_scheme: string;
      check: string;
    };
  };
  metrics: null | {
    exact: Metrics;
    fvm: Metrics;
    points: {
      x: number;
      y: number;
      exact: number;
      fvm: number;
      value: number;
    }[];
  };
};
type Plan = {
  sample_id: string;
  case_id: CaseId;
  n: number;
  t: number | null;
  points: [number, number][];
  run: SampleRun | null;
};

// A lost POST response must not make a sample look available again.
// Persist only the attempt marker. The server owns the atomic reservation.
const attempts = new Set<string>();
function attempted(key: string) {
  try {
    if (localStorage.getItem(key)) return true;
  } catch {
    // Storage may be unavailable. Still guard repeated clicks in this page.
  }
  return attempts.has(key);
}
function remember(key: string) {
  attempts.add(key);
  try {
    localStorage.setItem(key, "1");
  } catch {
    // In-memory marker remains set.
  }
}

function Results({ run, mock }: { run: SampleRun; mock: boolean }) {
  if (!run.metrics || !run.result)
    return (
      <p>
        {mock
          ? "Проверена запись тестовой выборки. Метрики модели отсутствуют."
          : "Нет данных для сравнения."}
      </p>
    );
  const { metrics } = run;
  const summary = run.result.method_summary;
  return (
    <>
      <p>
        <b>Ошибки по выбранным точкам</b>
        {mock && " · тестовые данные заглушки"}
      </p>
      <div style={{ overflowX: "auto" }}>
        <table style={{ borderSpacing: "12px 4px", textAlign: "right" }}>
          <thead>
            <tr>
              <th>Сравнение</th>
              <th>RMSE</th>
              <th>max |Δφ|</th>
            </tr>
          </thead>
          <tbody>
            {(["exact", "fvm"] as const).map((key) => (
              <tr key={key}>
                <th scope="row">
                  {key === "exact" ? "С аналитикой" : "С МКО"}
                </th>
                <td>{metrics[key].rmse.toPrecision(6)}</td>
                <td>{metrics[key].max.toPrecision(6)}</td>
              </tr>
            ))}
          </tbody>
        </table>
        <table style={{ borderSpacing: "12px 4px", textAlign: "right" }}>
          <thead>
            <tr>
              <th>x</th>
              <th>y</th>
              <th>Аналитика</th>
              <th>МКО</th>
              <th>{mock ? "Заглушка" : "DeepSeek"}</th>
            </tr>
          </thead>
          <tbody>
            {metrics.points.map(({ x, y, exact, fvm, value }, i) => (
              <tr key={i}>
                <td>{x}</td>
                <td>{y}</td>
                <td>{exact}</td>
                <td>{fvm}</td>
                <td>{value}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
      <h3>Метод по описанию модели</h3>
      <small>
        {mock && "Образец заглушки. "}Описание требует отдельной сверки.
      </small>
      <div className="plan">
        <b>{approaches[summary.approach]}</b>
        <p>{summary.formula_or_scheme}</p>
        <b>Проверка</b>
        <p>{summary.check}</p>
      </div>
      {run.method_check && (
        <p>
          <b>Независимая сверка. </b>
          {run.method_check}
        </p>
      )}
    </>
  );
}

export function SamplePanel(props: Props) {
  return (
    <Plans
      key={props.caseId + ":" + props.mode + ":" + props.codespaces}
      {...props}
    />
  );
}

function Plans({ caseId, mode, codespaces }: Props) {
  const [plans, setPlans] = useState<Plan[]>([]);
  const [busy, setBusy] = useState(false);
  const [message, setMessage] = useState("");
  const [error, setError] = useState("");
  const lock = useRef(false);
  const mounted = useRef(false);
  const marker = (id: string) => `hydro-sample-v1:${mode}:${caseId}:${id}`;
  const enabled = mode === "mock" || mode === "live";

  async function refresh() {
    const data: { mode: Mode; plans: Plan[] } = await request(
      "/samples?case_id=" + caseId,
    );
    if (data.mode !== mode)
      throw Error("Режим сервера изменился. Обновите страницу.");
    setPlans(data.plans.filter((p) => p.case_id === caseId));
  }

  async function download(id: string) {
    try {
      const row = await request("/samples/" + encodeURIComponent(id));
      if (row.mode !== mode || row.sample_id !== id || row.status !== "valid")
        throw Error();
      const link = document.createElement("a");
      const url = URL.createObjectURL(
        new Blob([JSON.stringify(row)], { type: "application/json" }),
      );
      link.href = url;
      link.download = id + ".json";
      link.click();
      setTimeout(() => URL.revokeObjectURL(url), 5000);
    } catch {
      setError("Не удалось получить JSON. Проверьте режим и обновите статус.");
    }
  }

  async function act(action: "refresh" | "check" | Plan) {
    if (lock.current) return;
    lock.current = true;
    setBusy(true);
    setError("");
    setMessage("");
    try {
      if (action === "refresh") return await refresh();
      if (
        action !== "check" &&
        (!enabled ||
          action.run !== null ||
          action.case_id !== caseId ||
          attempted(marker(action.sample_id)))
      )
        return;
      const check = await request(
        "/origin-check",
        { pageOrigin: location.origin },
        codespaces,
      );
      if (check.ok !== true)
        throw Error("Источник не подтверждён. Запуск не отправлен.");
      if (!mounted.current) return;
      if (action === "check") {
        setMessage("Источник подтверждён. Запрос модели не отправлялся.");
        return;
      }
      const { sample_id, points } = action;
      const label =
        mode === "live"
          ? "Платный запрос DeepSeek (live)"
          : "Тест заглушки (mock)";
      if (
        !window.confirm(
          `${label} · ${sample_id} · точек: ${points.length}. Повтор отключён даже при ошибке. Запустить?`,
        )
      )
        return;
      if (attempted(marker(sample_id))) return;
      remember(marker(sample_id));
      setMessage("Ожидаем ответ. Повтор отключён.");
      try {
        await request(
          "/samples",
          { sample_id, confirm: mode + "-" + sample_id },
          codespaces,
        );
      } catch {
        // A transport failure is ambiguous. Reconcile by GET only.
      }
      setMessage("");
      await refresh();
    } catch (e) {
      setError(
        e instanceof Error
          ? e.message
          : "Не удалось проверить состояние опытов.",
      );
      if (action === "refresh") setPlans([]);
    } finally {
      lock.current = false;
      setBusy(false);
    }
  }

  useEffect(() => {
    mounted.current = true;
    void act("refresh");
    return () => {
      mounted.current = false;
    };
  }, []);

  return (
    <article style={{ overflowWrap: "anywhere" }}>
      <div className="bar">
        <h2>Выборка, не полное поле</h2>
        <button
          type="button"
          className="link"
          disabled={busy}
          onClick={() => void act("refresh")}
        >
          Обновить
        </button>
      </div>
      <p>
        {mode === "mock"
          ? "Заглушка · тест без обращения к DeepSeek"
          : mode === "live"
            ? "DeepSeek Flash (deepseek-flash) · каждый запуск платный и требует подтверждения"
            : "Запуск отключён"}
      </p>
      {mode === "live" && (
        <p>
          Версия по документации DeepSeek-V4.1-Flash-1214. Имя модели из API
          отображается после ответа.
        </p>
      )}
      <button
        type="button"
        className="link"
        disabled={busy}
        onClick={() => void act("check")}
      >
        Проверить источник без запуска
      </button>
      <p role="status">{message}</p>
      {error && <p role="alert">{error}</p>}
      {!busy && !error && !plans.length && (
        <p>Для задачи нет выборочных опытов.</p>
      )}
      {plans.map((plan) => {
        const { sample_id: id, n, t, points, run } = plan;
        return (
          <section
            key={id}
            style={{ borderTop: "1px solid #cddbd6", padding: "16px 0" }}
          >
            <h3>
              {id} · {n} × {n} · {t === null ? "стационарно" : "t = " + t}
            </h3>
            <details>
              <summary>
                Точек в выборке — {points.length}. Координаты (x, y)
              </summary>
              <p>{points.map(([x, y]) => `(${x}, ${y})`).join(" · ")}</p>
            </details>
            {run ? (
              <>
                <p>
                  {run.status} {run.model && " · " + run.model}
                  {run.http !== null && " · HTTP " + run.http}
                  {run.ms !== null && " · " + run.ms + " мс"} · Повтор отключён.
                </p>
                {run.status === "valid" && (
                  <>
                    <button
                      type="button"
                      className="link"
                      onClick={() => void download(id)}
                    >
                      Скачать JSON
                    </button>
                    <Results run={run} mock={mode === "mock"} />
                  </>
                )}
              </>
            ) : attempted(marker(id)) ? (
              <p className="note">
                Исход не подтверждён. Повтор отключён. Обновите статус.
              </p>
            ) : (
              <>
                <p>Свободен</p>
                {enabled && (
                  <button
                    type="button"
                    disabled={busy}
                    onClick={() => void act(plan)}
                  >
                    {mode === "live"
                      ? "Платный запуск"
                      : "Запустить тест заглушки"}
                  </button>
                )}
              </>
            )}
          </section>
        );
      })}
    </article>
  );
}
