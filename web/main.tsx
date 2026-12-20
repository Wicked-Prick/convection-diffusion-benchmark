import { useEffect, useRef, useState } from "react";
import { createRoot } from "react-dom/client";
import { Field, Plot, fmt } from "./charts";
import { solve } from "./solver";
import {
  local,
  request,
  type Mode,
  type Item,
  type Run,
  type View,
} from "./client";
import "./style.css";

const grids = [8, 16, 32, 64];
const preview = solve(16, 0.005, 0.25);
const localCurve = local ? grids.map((n) => solve(n, 0.005, 0.25).rmse) : [];
const pageSize = 10;
const time = (slot: number) => [0.05, 0.1, 0.25][Math.floor((slot - 1) / 3)];
function App() {
  const [n, setN] = useState(preview.n),
    [dt, setDt] = useState(preview.dt),
    [t, setT] = useState(String(preview.t));
  const [view, setView] = useState<View>({ id: 0, result: preview, runs: [] });
  const [items, setItems] = useState<Item[]>([]),
    [page, setPage] = useState(1),
    [total, setTotal] = useState(0);
  const [curve, setCurve] = useState(localCurve);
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
      if (local) {
        let list: Item[] = JSON.parse(localStorage.getItem("hydro-v1") || "[]");
        if (save) {
          const result = solve(n, dt, Number(t));
          id = Date.now();
          const record = {
            id,
            n,
            dt,
            t: Number(t),
            created: new Date().toISOString(),
          };
          list = [record, ...list];
          localStorage.setItem(
            "exp-" + id,
            JSON.stringify({ ...record, result, runs: [] }),
          );
          localStorage.setItem("hydro-v1", JSON.stringify(list));
        }
        setItems(
          list.slice((targetPage - 1) * pageSize, targetPage * pageSize),
        );
        setTotal(list.length);
        id ??= list[0]?.id;
        if (id && !onlyList)
          selected = JSON.parse(localStorage.getItem("exp-" + id) || "null");
      } else {
        if (save) id = (await request("", { n, dt, t: Number(t) })).id;
        const data = await request("?page=" + targetPage);
        setItems(data.items);
        setTotal(data.total);
        setMode(data.mode);
        setRuns(data.runs);
        setCurve(data.convergence.map((v: { rmse: number }) => v.rmse));
        id ??= data.items[0]?.id;
        if (id && !onlyList) selected = await request("/" + id);
      }
      setPage(targetPage);
      if (selected) {
        setView(selected);
        setSlot(requestedSlot);
        show("calc");
        setN(selected.result.n);
        setDt(selected.result.dt);
        setT(String(selected.result.t));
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
  async function launch(slot: number) {
    if (lock.current || mode === "off" || active.some((r) => r.slot === slot))
      return;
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
    let warning = "";
    try {
      const data = await request("/runs", { slot, confirm: mode + "-" + slot });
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
  const second = model?.field || s.exact;
  const err = s.field.map((v, i) => Math.abs(v - second[i]));
  const limit = Math.max(...s.field.map(Math.abs), ...second.map(Math.abs));
  const section = (a: number[]) =>
    a.slice((s.n * s.n) / 2, (s.n * s.n) / 2 + s.n);
  const pages = Math.max(1, Math.ceil(total / pageSize));
  const changed = n !== s.n || dt !== s.dt || Number(t) !== s.t;
  function download() {
    const a = document.createElement("a");
    a.href = URL.createObjectURL(
      new Blob(
        [
          JSON.stringify({
            ...view,
            selectedSlot: slot || null,
            ordering: "iy*n+ix",
            scheme: "power-law / backward Euler / cell centres",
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
        <span>{local ? "Локальная история" : "PostgreSQL 15"}</span>
      </header>
      <h1>Конвекция и диффузия</h1>
      <details>
        <summary>∂φ/∂t + y ∂φ/∂x + x ∂φ/∂y = Δφ − 1　·　Условия задачи</summary>
        <p>
          Единичный квадрат, скорость (y, x). При t = 0 поле φ = x² − y². Слева
          φ = −t − y², снизу φ = x² − t. Справа ∂φ/∂x = 2, сверху ∂φ/∂y = −2.
          Точное решение φ = x² − y² − t.
        </p>
        Метод контрольного объёма · Степенная схема Патанкара · Неявный Эйлер
      </details>
      <nav>
        {[
          ["calc", "Расчёт"],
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
              if (key !== "calc") void load(undefined, false, 0, 1, true);
            }}
          >
            {title}
          </button>
        ))}
      </nav>
      {message && <p role="alert">{message}</p>}
      {tab === "history" && (
        <article>
          <div className="bar">
            <h2>Сохранённые расчёты</h2>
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
                t = {i.t} · Δt = {i.dt}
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
      {tab === "series" && (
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
                {grids.map((x) => (
                  <option key={x} value={x}>
                    {x} × {x}
                  </option>
                ))}
              </select>
            </label>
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
              · t = {s.t} · Δt = {s.dt}
            </h2>
            <button className="link" onClick={download}>
              Скачать JSON ↓
            </button>
          </div>
          <div className="metrics">
            <b>МКО и точное решение</b>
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
          <div className="fields">
            <Field title="Численное поле" a={s.field} limit={limit} />
            <Field
              title={model ? source : "Точное решение"}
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
          <div className="charts">
            <Plot
              title={"Сечение при y = " + fmt(0.5 + 0.5 / s.n)}
              labels={section(s.field).map((_, i) => fmt((i + 0.5) / s.n))}
              lines={[
                [model ? source : "Аналитика", section(second)],
                ["МКО", section(s.field)],
              ]}
            />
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
                lines={[["RMSE по сеткам", curve]]}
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
        </>
      )}
    </main>
  );
}
createRoot(document.getElementById("root")!).render(<App />);
