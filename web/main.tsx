import { useEffect, useState } from "react";
import { createRoot } from "react-dom/client";
import { solve } from "./solver";
import "./style.css";

type Metrics = { rmse: number; max: number };
type Item = { id: number; n: number; t: number; dt: number; created: string };
type Run = {
  slot: number;
  status: string;
  experiment: number;
  ms: number;
  result?: { field: number[]; exact: Metrics; fvm: Metrics };
};
type View = { id: number; result: ReturnType<typeof solve>; runs: Run[] };
const local = location.protocol === "file:";
const grids = [8, 16, 32, 64],
  colors = ["#006f68", "#eb743c", "#6047ae"];
const fmt = (x: number) => x.toPrecision(4);
const reference = grids.map((n) => solve(n, 0.005, 0.25));
const diff = (a: number[], b: number[]) => a.map((v, i) => Math.abs(v - b[i]));
function Field({
  title,
  a,
  limit,
  absolute = false,
}: {
  title: string;
  a: number[];
  limit: number;
  absolute?: boolean;
}) {
  const n = Math.sqrt(a.length),
    low = absolute ? 0 : -limit;
  const [index, hover] = useState(0);
  const p = Math.min(index, a.length - 1);
  return (
    <article>
      <h3>{title}</h3>
      <svg
        className="map"
        viewBox={`0 0 ${n} ${n}`}
        shapeRendering="crispEdges"
        aria-label={title}
        onPointerMove={(e) => {
          const b = e.currentTarget.getBoundingClientRect();
          const cell = (x: number) =>
            Math.max(0, Math.min(n - 1, Math.floor(x * n)));
          hover(
            cell((e.clientX - b.left) / b.width) +
              n * (n - 1 - cell((e.clientY - b.top) / b.height)),
          );
        }}
      >
        {a.map((v, i) => (
          <rect
            key={i}
            x={i % n}
            y={n - 1 - Math.floor(i / n)}
            width="1"
            height="1"
            fill={`color-mix(in srgb, ${v < 0 ? "#184d91" : "#df4921"} ${(100 * Math.abs(v)) / (limit || 1)}%, #faf6df)`}
          />
        ))}
      </svg>
      <div className="scale">
        {fmt(low)}
        <i className={absolute ? "abs" : ""} />
        {fmt(limit)}
      </div>
      <small>
        x {fmt(((p % n) + 0.5) / n)} · y {fmt((Math.floor(p / n) + 0.5) / n)} ·{" "}
        {fmt(a[p])}
      </small>
    </article>
  );
}
function Plot({
  title,
  lines,
  labels,
}: {
  title: string;
  lines: [string, number[]][];
  labels: string[];
}) {
  const all = lines.flatMap((l) => l[1]),
    min = Math.min(...all),
    max = Math.max(...all);
  const x = (i: number) => 82 + (350 * i) / Math.max(1, labels.length - 1);
  return (
    <article>
      <h3>{title}</h3>
      <svg viewBox="0 0 460 185">
        {[0, 0.5, 1].map((f) => (
          <g key={f}>
            <path d={`M82 ${15 + 140 * f}h350`} stroke="#d7e1df" />
            <text x="0" y={19 + 140 * f}>
              {fmt(max - (max - min) * f)}
            </text>
          </g>
        ))}
        {lines.map(([name, a], j) => (
          <g key={name}>
            <polyline
              fill="none"
              stroke={colors[j]}
              strokeWidth="2.7"
              points={a
                .map(
                  (v, i) =>
                    x(i) + "," + (15 + (140 * (max - v)) / (max - min || 1)),
                )
                .join(" ")}
            />
            {a.map((v, i) => (
              <circle
                key={i}
                cx={x(i)}
                cy={15 + (140 * (max - v)) / (max - min || 1)}
                r={a.length < 20 ? 3 : 1.6}
                fill={colors[j]}
              >
                <title>
                  {labels[i]} · {v}
                </title>
              </circle>
            ))}
          </g>
        ))}
        {labels.map(
          (v, i) =>
            (labels.length <= 5 ||
              !i ||
              i === labels.length - 1 ||
              i === Math.floor(labels.length / 2)) && (
              <text key={i} x={x(i)} y="177" textAnchor="middle">
                {v}
              </text>
            ),
        )}
      </svg>
      {lines.map(([name], i) => (
        <small key={name} style={{ color: colors[i] }}>
          ● {name}　
        </small>
      ))}
    </article>
  );
}
async function request(path: string, body?: object) {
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
function App() {
  const [n, setN] = useState(32),
    [dt, setDt] = useState(0.005),
    [t, setT] = useState(0.25);
  const [items, setItems] = useState<Item[]>([]),
    [runs, setRuns] = useState<Run[]>([]);
  const [view, setView] = useState<View>({
    id: 0,
    result: reference[2],
    runs: [],
  });
  const [slot, setSlot] = useState(0),
    [message, msg] = useState(""),
    [busy, wait] = useState(false);
  async function load(id?: number, save = false, requestedSlot?: number) {
    wait(true);
    msg("");
    try {
      let list: Item[], selected: View | undefined;
      if (local) {
        list = JSON.parse(localStorage.getItem("hydro-v1") || "[]");
        if (save) {
          const result = solve(n, dt, t);
          id = Date.now();
          list = [{ id, n, dt, t, created: new Date().toISOString() }, ...list];
          localStorage.setItem(
            "exp-" + id,
            JSON.stringify({ result, id, runs: [] }),
          );
          localStorage.setItem("hydro-v1", JSON.stringify(list));
        }
        id ??= list[0]?.id;
        if (id)
          selected = JSON.parse(localStorage.getItem("exp-" + id) || "null");
      } else {
        if (save) id = (await request("", { n, dt, t })).id;
        const data = await request("");
        list = data.items;
        setRuns(data.runs);
        id ??= list[0]?.id;
        if (id) selected = await request("/" + id);
      }
      setItems(list);
      if (selected) {
        setView(selected);
        setSlot(
          requestedSlot ||
            selected.runs.find((r) => r.status === "valid")?.slot ||
            0,
        );
        setN(selected.result.n);
        setT(selected.result.t);
        setDt(selected.result.dt);
      }
    } catch (e) {
      msg(e instanceof Error ? e.message : "Ошибка сохранения");
    } finally {
      wait(false);
    }
  }
  useEffect(() => {
    load();
  }, []);
  const s = view.result,
    model = view.runs.find((r) => r.slot === slot)?.result;
  const second = model?.field || s.exact,
    err = diff(s.field, second),
    limit = Math.max(...s.field.map(Math.abs), ...second.map(Math.abs));
  const section = (a: number[]) =>
    a.slice((s.n * s.n) / 2, (s.n * s.n) / 2 + s.n);
  const valid = runs.filter((r) => r.status === "valid").length;
  const download = () => {
    const a = document.createElement("a");
    a.href = URL.createObjectURL(
      new Blob([JSON.stringify(view)], { type: "application/json" }),
    );
    a.download = "experiment-" + view.id + ".json";
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
  };
  return (
    <main>
      <header>
        <b>∿　Лаборатория переноса</b>
        <span>{local ? "Локальная история" : "PostgreSQL 15"}</span>
      </header>
      <h1>Конвекция и диффузия</h1>
      <details>
        <summary>∂φ/∂t + y ∂φ/∂x + x ∂φ/∂y = Δφ − 1　·　Условия задачи</summary>
        <p>
          Единичный квадрат. При t = 0 поле φ = x² − y². Слева φ = −t − y²,
          снизу φ = x² − t. Справа ∂φ/∂x = 2, сверху ∂φ/∂y = −2. Точное решение
          φ = x² − y² − t.
        </p>
        Метод контрольного объёма · Степенная схема Патанкара · Неявный Эйлер
      </details>
      <form
        onSubmit={(e) => {
          e.preventDefault();
          load(undefined, true);
        }}
      >
        <label>
          Сетка
          <select value={n} onChange={(e) => setN(+e.target.value)}>
            {grids.map((x) => (
              <option key={x} value={x}>
                {x} × {x}
              </option>
            ))}
          </select>
        </label>
        <label>
          Шаг Δt
          <select value={dt} onChange={(e) => setDt(+e.target.value)}>
            {[0.0025, 0.005, 0.01].map((x) => (
              <option key={x}>{x}</option>
            ))}
          </select>
        </label>
        <label>
          Время t
          <input
            required
            type="number"
            step={dt}
            min={dt}
            max={1}
            value={t || ""}
            onChange={(e) => setT(+e.target.value)}
          />
        </label>
        <button disabled={busy}>Рассчитать и сохранить</button>
        <label>
          История ({items.length})
          <select
            disabled={busy || !items.length}
            value={view.id}
            onChange={(e) => load(+e.target.value)}
          >
            {!items.length && <option>Нет запусков</option>}
            {items.map((i) => (
              <option key={i.id} value={i.id}>
                {i.n}² · {i.t} · {new Date(i.created).toLocaleString("ru")}
              </option>
            ))}
          </select>
        </label>
      </form>
      {message && <p role="alert">{message}</p>}
      <div className="bar">
        <h2>
          {view.id ? "Результат" : "Предпросмотр"} · {s.n} × {s.n} · t = {s.t} ·
          Δt = {s.dt}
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
        <select value={slot} onChange={(e) => setSlot(+e.target.value)}>
          <option value={0}>Точное решение</option>
          {view.runs.map((r) => (
            <option key={r.slot} disabled={!r.result} value={r.slot}>
              DeepSeek #{r.slot} · {r.status} · API {r.ms} мс
            </option>
          ))}
        </select>
      )}
      {model && (
        <p>
          DeepSeek относительно МКО и аналитики соответственно · RMSE{" "}
          {fmt(model.fvm.rmse)} / {fmt(model.exact.rmse)} · max{" "}
          {fmt(model.fvm.max)} / {fmt(model.exact.max)}
        </p>
      )}
      <div className="fields">
        <Field title="Численное поле" a={s.field} limit={limit} />
        <Field
          title={model ? "DeepSeek" : "Точное решение"}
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
            [model ? "DeepSeek" : "Аналитика", section(second)],
            ["МКО", section(s.field)],
          ]}
        />
        <Plot
          title="Ошибка по времени"
          lines={[
            ["RMSE относительно аналитики", s.history.map((h) => h.rmse)],
          ]}
          labels={s.history.map((h) => fmt(h.time))}
        />
        <Plot
          title="Сходимость при t = 0,25 и Δt = 0,005"
          labels={grids.map((x) => "N=" + x)}
          lines={[["RMSE по сеткам", reference.map((x) => x.rmse)]]}
        />
        <article>
          <h3>DeepSeek Flash</h3>
          <p>
            {runs.length
              ? "Корректных ответов " + valid + " из " + runs.length
              : "Нет ответов модели"}
          </p>
          Сетка 8 × 8 · три повтора для каждого момента времени.
          <p>
            {local
              ? "Серия запускается в серверной версии."
              : "Запуск серии через терминал сервера. Для просмотра обновите страницу."}
          </p>
          {runs.map((r) => (
            <button
              key={r.slot}
              className="link"
              onClick={() => load(r.experiment, false, r.slot)}
            >
              #{r.slot} · {r.status}
            </button>
          ))}
        </article>
      </div>
    </main>
  );
}
createRoot(document.getElementById("root")!).render(<App />);
