import { Study } from "./paired/Study";
import { StepStudy } from "./refinement/StepStudy";
import { Hotspot } from "./hotspot/Hotspot";
import { SamplePanel } from "./SamplePanel";
import { STEP, TRANSPORT, stepGrids, type CaseId } from "./cases";
import { solveStep } from "./step";
import { StepPlan, StepProfile, type Profiles } from "./StepView";
import { useEffect, useRef, useState } from "react";
import { createRoot } from "react-dom/client";
import { Field, Plot, TransportProfile, fmt } from "./charts";
import { solve } from "./solver";
import {
  local,
  standalone,
  modelValues,
  request,
  type Mode,
  type Item,
  type Run,
  type View,
} from "./client";
import "./style.css";

const grids = [8, 16, 32, 64];

const localCurve = __STATIC_DEMO__
  ? grids.map((n) => {
      const { rmse, max } = solve(n, 0.005, 0.25);
      return { n, rmse, max };
    })
  : [];
const pageSize = 10;
const time = (slot: number) => [0.05, 0.1, 0.25][Math.floor((slot - 1) / 3)];
type Selection = CaseId | "hotspot-v1" | "paired-v1";
function Selector({
  caseId,
  choose,
  busy,
}: {
  caseId: Selection;
  choose: (id: Selection) => void;
  busy: boolean;
}) {
  return (
    <>
      <header>
        <b>
          <svg viewBox="0 0 34 34" width="34" height="34" aria-hidden="true">
            <rect width="34" height="34" rx="9" fill="#006962" />
            <path
              d="M5 15Q10 7 17 13T29 11M5 21Q10 13 17 19T29 17M5 27Q10 19 17 25T29 23"
              stroke="white"
              fill="none"
              strokeWidth="2"
            />
          </svg>
          Лаборатория переноса
        </b>
        <span>
          {standalone
            ? "Численное демо"
            : local
              ? "Автономное демо · TypeScript"
              : "PostgreSQL 15"}
        </span>
      </header>
      <label className="case-select">
        Задача
        <select
          disabled={busy}
          value={caseId}
          onChange={(e) => choose(e.target.value as Selection)}
        >
          <option value={STEP}>§ 3.1 · Ступенька 0/100</option>
          <option value={TRANSPORT}>§ 3.2 · Конвекция и диффузия</option>
          <option value="paired-v1">§ 3.1 и § 3.2 · Полные поля</option>
          {(!local || standalone) && (
            <option value="hotspot-v1">3 · Горячее пятно</option>
          )}
        </select>
      </label>
    </>
  );
}
const archivedStudy = document.getElementById("step-series")?.textContent;
function App() {
  const paired = document.getElementById("paired-study")?.textContent;
  if (__STATIC_DEMO__ && paired)
    return (
      <main>
        <header>
          <b>Лаборатория переноса</b>
          <span>Автономное сравнение</span>
        </header>
        <Study online={false} snapshot={JSON.parse(paired)} />
      </main>
    );
  if (__STATIC_DEMO__ && archivedStudy)
    return (
      <main>
        <header>
          <b>Лаборатория переноса</b>
          <span>§ 3.1 · Численное демо</span>
        </header>
        <h1>Ступенька 0/100</h1>
        <StepStudy snapshot={JSON.parse(archivedStudy)} />
      </main>
    );
  return <InteractiveApp />;
}
function InteractiveApp() {
  const [caseId, choose] = useState<Selection>(
    standalone ? "hotspot-v1" : STEP,
  );
  if (caseId === "paired-v1")
    return (
      <main>
        <Selector caseId={caseId} choose={choose} busy={false} />
        <Study online={!local} />
      </main>
    );
  if (caseId === "hotspot-v1")
    return (
      <main>
        <Selector caseId={caseId} choose={choose} busy={false} />
        <Hotspot />
      </main>
    );
  return <Preview key={caseId} caseId={caseId} choose={choose} />;
}

type Props = { caseId: CaseId; choose: (id: Selection) => void };
type Initial = { preview: View["result"]; profiles?: Profiles };
function Preview({ caseId, choose }: Props) {
  const [initial, set] = useState<Initial>();
  const [failure, fail] = useState("");
  useEffect(() => {
    if (__STATIC_DEMO__) {
      set(
        caseId === STEP
          ? {
              preview: solveStep(10),
              profiles: stepGrids.map((n) => solveStep(n).section),
            }
          : { preview: solve(16, 0.005, 0.25) },
      );
      return;
    }
    request("/preview?case_id=" + caseId)
      .then(set)
      .catch((e) => fail(e.message));
  }, [caseId]);
  if (!initial)
    return (
      <main>
        <Selector caseId={caseId} choose={choose} busy={false} />
        <p role={failure ? "alert" : "status"}>
          {failure || "Подготовка поля PowerLaw…"}
        </p>
      </main>
    );
  return <Experiment caseId={caseId} choose={choose} {...initial} />;
}
function Experiment({ caseId, choose, preview, profiles }: Props & Initial) {
  const step = caseId === STEP;
  const historyKey = step ? "hydro-step-v1" : "hydro-v1";
  const recordPrefix = step ? "step-exp-" : "exp-";
  const [n, setN] = useState(preview.n),
    [dt, setDt] = useState(preview.dt ?? 0.005),
    [t, setT] = useState(String(preview.t ?? 0.25));
  const [view, setView] = useState<View>({
    id: 0,
    case_id: caseId,
    result: preview,
    runs: [],
  });
  const [items, setItems] = useState<Item[]>([]),
    [page, setPage] = useState(1),
    [total, setTotal] = useState(0);
  const [curve, setCurve] = useState(localCurve);
  const [codespaces, setCodespaces] = useState(false);
  const [originStatus, setOriginStatus] = useState("");
  const [sampleMode, setSampleMode] = useState<Mode>("off");
  const [mode, setMode] = useState<Mode>("off");
  const [runs, setRuns] = useState<Run[]>([]),
    [slot, setSlot] = useState(0);
  const [message, msg] = useState(""),
    [busy, wait] = useState(false),
    [tab, show] = useState("calc");
  const lock = useRef(false);
  async function load(
    id?: number,
    save = false,
    requestedSlot = 0,
    targetPage = 1,
    onlyList = false,
  ) {
    if (lock.current) return;
    lock.current = true;
    wait(true);
    msg("");
    try {
      let selected: View | undefined;
      if (__STATIC_DEMO__) {
        let list: Item[] = JSON.parse(localStorage.getItem(historyKey) || "[]");
        list = list
          .map((i) => ({ ...i, case_id: i.case_id ?? TRANSPORT }))
          .filter((i) => i.case_id === caseId);
        if (save) {
          const result = step ? solveStep(n) : solve(n, dt, Number(t));
          id = Date.now();
          const record = {
            id,
            n,
            case_id: caseId,
            dt: result.dt,
            t: result.t,
            created: new Date().toISOString(),
          };
          list = [record, ...list];
          localStorage.setItem(
            recordPrefix + id,
            JSON.stringify({ ...record, result, runs: [] }),
          );
          localStorage.setItem(historyKey, JSON.stringify(list));
        }
        setItems(
          list.slice((targetPage - 1) * pageSize, targetPage * pageSize),
        );
        setTotal(list.length);
        id ??= list[0]?.id;
        if (id && !onlyList)
          selected = JSON.parse(
            localStorage.getItem(recordPrefix + id) || "null",
          );
      } else {
        if (save)
          id = (
            await request(
              "",
              step
                ? { case_id: caseId, n }
                : { case_id: caseId, n, dt, t: Number(t) },
              codespaces,
            )
          ).id;
        const data = await request(
          "?case_id=" + caseId + "&page=" + targetPage,
        );
        setItems(data.items);
        setTotal(data.total);
        setCodespaces(data.codespaces === true);
        setMode(data.mode);
        setSampleMode(data.sampleMode ?? "off");
        setRuns(data.runs);
        setCurve(data.convergence);
        id ??= data.items[0]?.id;
        if (id && !onlyList)
          selected = await request(
            "/" + id + "?format=field-v1&case_id=" + caseId,
          );
      }
      setPage(targetPage);
      if (selected) {
        // Only the original local format predates case_id.
        if (local && selected.case_id === undefined)
          selected.case_id = TRANSPORT;
        if (
          selected.case_id !== caseId ||
          step !== Object.hasOwn(selected.result, "section")
        )
          throw Error("Сохранена другая задача");
        setView(selected);
        setSlot(requestedSlot);
        show("calc");
        setN(selected.result.n);
        if (selected.result.dt !== null) {
          setDt(selected.result.dt);
          setT(String(selected.result.t));
        }
      }
    } catch (e) {
      msg(e instanceof Error ? e.message : "Не удалось загрузить расчёт");
    } finally {
      lock.current = false;
      wait(false);
    }
  }
  useEffect(() => {
    void load();
  }, []);
  const s = view.result;
  const run = view.runs.find((r) => r.slot === slot);
  const model = run?.result;
  const source = run?.mode === "mock" ? "Заглушка" : "DeepSeek";
  const active = runs.filter((r) => r.mode === mode);
  const completed = active.filter((r) => r.status !== "pending");
  async function checkPage() {
    if (lock.current) return false;
    lock.current = true;
    wait(true);
    msg("");
    setOriginStatus("");
    try {
      const data = await request(
        "/origin-check",
        {
          pageOrigin: location.origin,
        },
        codespaces,
      );
      if (data.ok !== true) throw Error("Проверка не подтверждена");
      setOriginStatus("Источник подтверждён. Проверка не расходует слот.");
      return true;
    } catch (e) {
      msg(
        (e instanceof Error ? e.message : "Проверка недоступна") +
          ". Запуск не отправлен.",
      );
      return false;
    } finally {
      wait(false);
      lock.current = false;
    }
  }
  async function launch(slot: number) {
    if (
      step ||
      lock.current ||
      mode === "off" ||
      active.some((r) => r.slot === slot)
    )
      return;
    if (codespaces && !(await checkPage())) return;
    if (
      !window.confirm(
        (mode === "live" ? "Платный запрос DeepSeek" : "Тест заглушки") +
          " · слот " +
          slot +
          " · t = " +
          time(slot) +
          ". Слот останется занятым даже при ошибке. Запустить?",
      )
    )
      return;
    lock.current = true;
    wait(true);
    msg("");
    setOriginStatus("");
    let warning = "";
    try {
      const data = await request(
        "/runs",
        {
          case_id: caseId,
          slot,
          confirm: mode + "-" + slot,
        },
        codespaces,
      );
      if (data.status !== "valid")
        warning = "Слот " + slot + " · " + data.status + ". Повтор отключён.";
    } catch (e) {
      warning =
        (e instanceof Error ? e.message : "Не удалось получить статус") +
        ". Сверьте историю перед продолжением.";
    } finally {
      lock.current = false;
      wait(false);
    }
    await load(undefined, false, 0, 1, true);
    if (warning) msg(warning);
  }
  const first = s.solution?.values ?? s.field!;
  const second = modelValues(run) ?? s.exact;
  const err = first.map((v, i) => Math.abs(v - second[i]));
  const limit = Math.max(...first.map(Math.abs), ...second.map(Math.abs));
  const pages = Math.max(1, Math.ceil(total / pageSize));
  const changed = n !== s.n || (!step && (dt !== s.dt || Number(t) !== s.t));
  function download() {
    const a = document.createElement("a");
    a.href = URL.createObjectURL(
      new Blob(
        [
          JSON.stringify({
            ...view,
            selectedSlot: slot || null,
            ordering: "iy*n+ix",
            scheme: step
              ? "steady upwind / pure convection / cell centres"
              : "power-law / backward Euler / cell centres",
          }),
        ],
        { type: "application/json" },
      ),
    );
    a.download = view.id ? "experiment-" + view.id + ".json" : "preview.json";
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
  }
  return (
    <main>
      <Selector caseId={caseId} choose={choose} busy={busy} />
      <h1>{step ? "Чистая конвекция" : "Конвекция и диффузия"}</h1>
      {step ? (
        <details>
          <summary>2 ∂φ/∂x + 2 ∂φ/∂y = 0　·　Установившийся баланс</summary>
          <p>
            Единичный квадрат. Скорость (2, 2) м/с. На входе φ = 100 слева и 0
            снизу. Верхний и правый края — выходы с точными следами 100 и 0. На
            концах диагонали (0, 0) и (1, 1) задано 50.
          </p>
          <p>
            При y &gt; x точное значение равно 100, при y &lt; x — 0. На линии
            разрыва принимаем 50. Метод контрольного объёма с противоточным
            потоком при нулевой диффузии.
          </p>
          <p>
            В § 3.1 ВКР указаны t = 10 и Δt = 0,001 без начального поля. Здесь
            решается стационарная задача. Ошибки рассчитаны заново.
          </p>
        </details>
      ) : (
        <details>
          <summary>
            ∂φ/∂t + y ∂φ/∂x + x ∂φ/∂y = Δφ − 1　·　Условия задачи
          </summary>
          <p>
            Единичный квадрат, скорость (y, x). При t = 0 поле φ = x² − y².
            Слева φ = −t − y², снизу φ = x² − t. Справа ∂φ/∂x = 2, сверху ∂φ/∂y
            = −2. Точное решение φ = x² − y² − t.
          </p>
          Метод контрольного объёма · Степенная схема Патанкара · Неявный Эйлер
        </details>
      )}
      <nav className={step ? "step-tabs" : undefined}>
        {[
          ["calc", "Расчёт"],
          ...(step ? [["study", "Серия X–X"]] : []),
          ["history", "История · " + total],
          ["series", "DeepSeek"],
        ].map(([key, title]) => (
          <button
            key={key}
            aria-pressed={tab === key}
            disabled={busy}
            onClick={() => {
              show(key);
              msg("");
              if (key === "history" || (key === "series" && !step))
                void load(undefined, false, 0, 1, true);
            }}
          >
            {title}
          </button>
        ))}
      </nav>
      {message && <p role="alert">{message}</p>}
      {step && tab === "study" && <StepStudy />}
      {tab === "history" && (
        <article>
          <div className="bar">
            <h2>Сохранённые расчёты · {step ? "§ 3.1" : "§ 3.2"}</h2>
            <button
              className="link"
              disabled={busy}
              onClick={() => load(undefined, false, 0, page, true)}
            >
              Обновить
            </button>
          </div>
          {!total && <p>История пуста. Выполните первый расчёт.</p>}
          {items.map((i) => (
            <button
              className="row"
              key={i.id}
              disabled={busy}
              onClick={() => load(i.id, false, 0, page)}
            >
              <strong>
                № {i.id}　 {i.n} × {i.n}
              </strong>
              <span>
                {i.case_id === STEP ? (
                  "Ступенька · стационарно"
                ) : (
                  <>
                    t = {i.t} · Δt = {i.dt}
                  </>
                )}
              </span>
              <small>{new Date(i.created).toLocaleString("ru")}</small>
              <b>Открыть →</b>
            </button>
          ))}
          {pages > 1 && (
            <div className="bar">
              <button
                className="link"
                disabled={busy || page <= 1}
                onClick={() => load(undefined, false, 0, page - 1, true)}
              >
                ← Назад
              </button>
              {page} / {pages}
              <button
                className="link"
                disabled={busy || page >= pages}
                onClick={() => load(undefined, false, 0, page + 1, true)}
              >
                Далее →
              </button>
            </div>
          )}
        </article>
      )}
      {tab === "series" && sampleMode !== "off" && (
        <SamplePanel
          caseId={caseId}
          codespaces={codespaces}
          mode={sampleMode}
        />
      )}
      {tab === "series" && sampleMode === "off" && step && <StepPlan n={n} />}
      {tab === "series" && sampleMode === "off" && !step && (
        <article>
          <div className="bar">
            <h2>
              {mode === "mock"
                ? "Заглушка · без обращения к DeepSeek"
                : mode === "live"
                  ? "DeepSeek Flash · платные запросы"
                  : "Запуск отключён"}
            </h2>
            {!local && (
              <button
                disabled={busy}
                className="link"
                onClick={() => load(undefined, false, 0, 1, true)}
              >
                Обновить
              </button>
            )}
          </div>
          {local ? (
            <p>Для проведения опытов откройте серверную версию.</p>
          ) : (
            <>
              {mode !== "off" && (
                <>
                  <p>
                    8 × 8 · по три повтора. Занято {active.length} из 9. Формат
                    корректен у{" "}
                    {completed.filter((r) => r.status === "valid").length} из{" "}
                    {completed.length} завершённых попыток.
                  </p>
                  <p>
                    {mode === "mock"
                      ? "Тестовые нули проверяют передачу массива. Слоты реальной серии сохраняются свободными."
                      : "Каждое подтверждение запускает один запрос."}{" "}
                    Ошибка или прерывание не освобождает слот.
                  </p>
                  {codespaces && (
                    <div>
                      <button
                        className="link"
                        disabled={busy}
                        onClick={checkPage}
                      >
                        Проверить источник без запуска
                      </button>
                      <small role="status">{originStatus}</small>
                    </div>
                  )}
                  {Array.from({ length: 9 }, (_, i) => {
                    const slot = i + 1,
                      r = active.find((x) => x.slot === slot);
                    return (
                      <button
                        className="row"
                        key={slot}
                        disabled={busy}
                        onClick={() =>
                          r ? load(r.experiment, false, r.slot) : launch(slot)
                        }
                      >
                        <strong>
                          Слот {slot} · t = {time(slot)}
                        </strong>
                        <span>
                          {r
                            ? r.status +
                              (r.http ? " · HTTP " + r.http : "") +
                              (r.ms !== null ? " · " + r.ms + " мс" : "")
                            : "Свободен"}
                        </span>
                        <b>
                          {r
                            ? "Открыть →"
                            : mode === "mock"
                              ? "Запустить тест"
                              : "Платный запуск"}
                        </b>
                      </button>
                    );
                  })}
                </>
              )}
              {runs
                .filter((r) => r.mode !== mode)
                .map((r) => (
                  <button
                    className="link"
                    disabled={busy}
                    key={r.mode + r.slot}
                    onClick={() => load(r.experiment, false, r.slot)}
                  >
                    {r.mode === "mock" ? "Заглушка" : "DeepSeek"} № {r.slot} ·{" "}
                    {r.status}
                  </button>
                ))}
            </>
          )}
        </article>
      )}
      {tab === "calc" && (
        <>
          <form
            onSubmit={(e) => {
              e.preventDefault();
              void load(undefined, true);
            }}
          >
            <label>
              Сетка N × N
              <select
                disabled={busy}
                value={n}
                onChange={(e) => setN(+e.target.value)}
              >
                {(step ? stepGrids : grids).map((x) => (
                  <option key={x} value={x}>
                    {x} × {x}
                  </option>
                ))}
              </select>
            </label>
            {!step && (
              <>
                <label>
                  Шаг Δt
                  <select
                    disabled={busy}
                    value={dt}
                    onChange={(e) => setDt(+e.target.value)}
                  >
                    {[0.0025, 0.005, 0.01].map((x) => (
                      <option key={x}>{x}</option>
                    ))}
                  </select>
                </label>
                <label>
                  Время t
                  <input
                    disabled={busy}
                    required
                    type="number"
                    step={dt}
                    min={dt}
                    max={1}
                    value={t}
                    onChange={(e) => setT(e.target.value)}
                  />
                </label>
              </>
            )}
            <button disabled={busy}>
              {busy ? "Загрузка…" : "Рассчитать и сохранить"}
            </button>
          </form>
          {changed && (
            <p className="note">
              Параметры изменены. Ниже показан предыдущий результат.
            </p>
          )}
          <div className="bar">
            <h2 aria-live="polite">
              {view.id ? "Расчёт № " + view.id : "Предпросмотр"} · {s.n} × {s.n}{" "}
              {step ? (
                "· установившийся баланс"
              ) : (
                <>
                  · t = {s.t} · Δt = {s.dt}
                </>
              )}
            </h2>
            <button className="link" onClick={download}>
              Скачать JSON ↓
            </button>
          </div>
          <div className="metrics">
            <b>PowerLaw и точное решение</b>
            <span data-testid="solver">
              {local
                ? "Демо · TypeScript"
                : s.solution?.source === "powerlaw-native"
                  ? "C++ · " + fmt(s.solution.duration_ms!) + " мс"
                  : "Архив · версия не указана"}
            </span>
            <span>RMSE　{fmt(s.rmse)}</span>
            <span>max |Δφ|　{fmt(s.max)}</span>
          </div>
          {view.runs.length > 0 && (
            <label>
              Сравнение
              <select value={slot} onChange={(e) => setSlot(+e.target.value)}>
                <option value={0}>Точное решение</option>
                {view.runs.map((r) => (
                  <option key={r.slot} value={r.slot}>
                    {" "}
                    {r.mode === "mock" ? "Заглушка" : "DeepSeek"} № {r.slot} ·{" "}
                    {r.status}
                  </option>
                ))}
              </select>
            </label>
          )}
          {run && (
            <p>
              {source} · {run.status} ·{" "}
              {new Date(run.created).toLocaleString("ru")}{" "}
              {run.http && " · HTTP " + run.http}{" "}
              {run.ms !== null && " · " + run.ms + " мс"}
              {!model && " · Проверенного массива нет, показана аналитика."}
            </p>
          )}
          {model && (
            <p>
              {source} · RMSE и максимум относительно МКО　{fmt(model.fvm.rmse)}{" "}
              / {fmt(model.fvm.max)} · относительно аналитики　
              {fmt(model.exact.rmse)} / {fmt(model.exact.max)}
            </p>
          )}
          <div
            className="fields"
            id={step ? "step-fields" : "transport-fields"}
          >
            <Field
              title="Численное поле"
              a={first}
              limit={limit}
              step={step}
              diagonal={step}
            />
            <Field
              title={model ? source : "Точное решение"}
              step={step}
              a={second}
              limit={limit}
            />
            <Field
              title="Абсолютное расхождение"
              absolute
              a={err}
              limit={Math.max(...err)}
            />
          </div>
          {"section" in s ? (
            profiles && <StepProfile profiles={profiles} />
          ) : (
            <div className="charts">
              <TransportProfile result={s} run={run} />
              <Plot
                title="Ошибка МКО по времени"
                lines={[
                  ["RMSE", s.history.map((h) => h.rmse)],
                  ["max |Δφ|", s.history.map((h) => h.max)],
                ]}
                labels={s.history.map((h) => fmt(h.time))}
              />
              {curve.length > 0 && (
                <Plot
                  title="Сходимость при t = 0,25 и Δt = 0,005"
                  labels={grids.map((x) => "N=" + x)}
                  lines={[
                    ["RMSE", curve.map((v) => v.rmse)],
                    ["max |Δφ|", curve.map((v) => v.max)],
                  ]}
                  report={{
                    id: "transport-convergence",
                    csv: [
                      "n,t,dt,rmse,max_abs",
                      ...curve.map((v) =>
                        [v.n, 0.25, 0.005, v.rmse, v.max].join(","),
                      ),
                    ].join("\r\n"),
                  }}
                />
              )}
              <article>
                <h3>Как читать результат</h3>
                <p>
                  Цвет показывает значение φ в центре ячейки. Наведите указатель
                  на поле для просмотра координат. Оси идут вправо и вверх.
                </p>
                <p>
                  Первая пара полей имеет общую шкалу. Справа показан модуль их
                  разности на отдельной шкале. Ошибки МКО вычислены относительно
                  аналитики.
                </p>
              </article>
            </div>
          )}
        </>
      )}
    </main>
  );
}
createRoot(document.getElementById("root")!).render(<App />);
