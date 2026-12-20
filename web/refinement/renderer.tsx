import { createRoot } from "react-dom/client";
import { ChartDownloads } from "../ChartDownloads";

type Point = { x: number; y: number; exact: number; fvm: number };
type Chart = {
  step: boolean;
  rows: Point[];
  model: (Point & { value: number })[];
};
const ink = "#142c41",
  teal = "#007c87",
  orange = "#d95200";
const ru = (v: number) =>
  String(+v.toPrecision(5)).replace(".", ",").replace("-", "−");
const superDigits = (n: number) =>
  [...String(n)].map((d) => "⁰¹²³⁴⁵⁶⁷⁸⁹"[+d] ?? "⁻").join("");
const dash = "18 13";

function Marker({ x, y }: { x: number; y: number }) {
  return (
    <g fill="none">
      <circle cx={x} cy={y} r={13} stroke="white" strokeWidth={10} />
      <circle cx={x} cy={y} r={13} stroke={orange} strokeWidth={6} />
    </g>
  );
}

function Legend({ step, rows, model }: Chart) {
  const direct = rows.length === 8;
  const scheme = step
    ? ["МКО, противоточная схема", "(предел степенной схемы при D=0)"]
    : ["МКО, степенная схема Патанкара", "(Power Law)"];
  const labels = direct
    ? ["DeepSeek Flash (deepseek-flash),", "прямой ответ, 8×8"]
    : ["DeepSeek Flash (deepseek-flash) ·", "выборка, не полное поле"];
  return (
    <>
      <path d="M34 149h78" stroke={teal} strokeWidth={9} />
      <text x="130" y="158" aria-label={scheme.join(" ")}>
        {scheme[0]}{" "}
        <tspan x="130" dy="36">
          {scheme[1]}
        </tspan>
      </text>
      <path
        d="M34 229h78"
        stroke="black"
        strokeWidth={5}
        strokeDasharray={dash}
      />
      <text x="130" y="238">
        {step
          ? "Аналитика · при x = 0,5 принято φ = 50"
          : "Аналитика · φ = x² − y² − t"}
      </text>
      {model.length ? (
        <>
          <Marker x={73} y={276} />
          <text x="130" y="286" aria-label={labels.join(" ")}>
            {labels[0]}{" "}
            <tspan x="130" dy="36">
              {labels[1]}
            </tspan>
          </text>
          <text x="34" y="369" fontSize="28">
            DeepSeek-V4.1-Flash-1214 · версия по документации
          </text>
          <text x="34" y="415" fontWeight="bold">
            {model.every((p) => p.value === p.exact)
              ? `Все ${model.length} точек ответа совпали с аналитикой.`
              : `Точек ответа — ${model.length}. Между ними нет интерполяции.`}
          </text>
        </>
      ) : (
        <text x="34" y="287" fontWeight="bold" fill="#465d70">
          DeepSeek: нет данных
        </text>
      )}
    </>
  );
}

const diff = (p: Point) => Math.abs(p.fvm - p.exact);

// Plot errors relative to the exact solution. Scale each error panel separately.
function errorAxis(chart: Chart) {
  const max = Math.max(
    ...chart.rows.map(diff),
    ...chart.model.map((p) => Math.abs(p.value - p.exact)),
  );
  const exponent = max < 0.1 && max > 0 ? Math.floor(Math.log10(max)) : 0;
  const peak = max / 10 ** exponent;
  const unit = 10 ** Math.floor(Math.log10(peak || 1));
  const tick =
    ([0.2, 0.25, 0.5, 1, 2].find((d) => peak <= d * unit * 5) ?? 2) * unit;
  const ticks = Array.from(
    { length: Math.max(3, Math.ceil(peak / tick)) + 1 },
    (_, i) => i * tick,
  );
  return { ticks, exponent };
}

function Panel({
  chart,
  kind,
  height,
}: {
  chart: Chart;
  kind: "profile" | "front" | "error";
  height: number;
}) {
  const { step, rows, model } = chart;
  const n = rows.length,
    zoom = kind === "front",
    error = kind === "error";
  const { ticks, exponent } = errorAxis(chart);
  const ymin = step ? 0 : -0.4,
    ymax = step ? 100 : 0.7;
  const lo = Math.min(ymin, ...model.map((p) => p.value)),
    hi = Math.max(ymax, ...model.map((p) => p.value));
  const yt = error
    ? ticks
    : lo < ymin || hi > ymax
      ? Array.from({ length: 5 }, (_, i) => lo + ((hi - lo) * i) / 4)
      : step
        ? [0, 25, 50, 75, 100]
        : [-0.4, -0.2, 0, 0.2, 0.4, 0.6, 0.7];
  const xt = zoom
    ? n === 10
      ? [0.35, 0.5, 0.65]
      : n === 100
        ? [0.4, 0.5, 0.6]
        : [0.45, 0.5, 0.55]
    : [0, 0.25, 0.5, 0.75, 1];
  const x = (v: number) => 106 + (603 * (v - xt[0])) / (xt.at(-1)! - xt[0]);
  const y = (v: number) =>
    height - (height * (v - yt[0])) / (yt.at(-1)! - yt[0]);
  const visible = (p: Point) => p.x >= xt[0] && p.x <= xt.at(-1)!;
  const visibleRows = rows.filter(visible);
  const scale = error ? 10 ** exponent : 1;
  const fvm = (p: Point) => y(error ? diff(p) / scale : p.fvm);
  const label = error
    ? "Абсолютная ошибка" + (exponent ? "  ·  ×10" + superDigits(exponent) : "")
    : zoom
      ? "Область скачка"
      : "Профиль на сечении";
  const offset = -(rows[0].y ** 2) - 0.05;
  return (
    <g data-panel={kind}>
      <text x="34" y="-42" fontSize="34" fontWeight="bold">
        {label}
      </text>
      {!error && (
        <text x="10" y="9" fontStyle="italic">
          φ
        </text>
      )}
      {xt.map((v) => (
        <g key={v}>
          <path d={`M${x(v)} 0V${height}`} stroke="#c9d7df" strokeWidth="2" />
          <text x={x(v)} y={height + 48} textAnchor="middle">
            {ru(v)}
          </text>
        </g>
      ))}
      {yt.map((v) => (
        <g key={v}>
          <path
            d={`M106 ${y(v)}H709`}
            stroke={v === 0 ? "#91a7b6" : "#c9d7df"}
            strokeWidth="2"
          />
          <text x="88" y={y(v) + 10} textAnchor="end">
            {ru(v)}
          </text>
        </g>
      ))}
      <text x="752" y={height + 48} textAnchor="middle" fontStyle="italic">
        x
      </text>
      <g fill="none" strokeLinejoin="round">
        <polyline
          data-grid={n}
          stroke={teal}
          strokeWidth="9"
          points={visibleRows.map((p) => x(p.x) + "," + fvm(p)).join(" ")}
        />
        {n <= 10 &&
          visibleRows.map((p) => (
            <circle key={p.x} cx={x(p.x)} cy={fvm(p)} r="7" fill={teal} />
          ))}
        {!error && (
          <path
            stroke="black"
            strokeDasharray={dash}
            strokeWidth="4.5"
            d={
              step
                ? `M106 ${y(100)}H${x(0.5)}V${y(0)}H709`
                : `M106 ${y(offset)}Q${x(0.5)} ${y(offset)} 709 ${y(1 + offset)}`
            }
          />
        )}
      </g>
      {step && !error && (
        <circle
          cx={x(0.5)}
          cy={y(50)}
          r="8"
          fill="black"
          stroke="white"
          strokeWidth="2"
        />
      )}
      {model.filter(visible).map((p) => (
        <g key={p.x} data-model-x={p.x}>
          <Marker
            x={x(p.x)}
            y={y(error ? Math.abs(p.value - p.exact) / scale : p.value)}
          />
        </g>
      ))}
    </g>
  );
}

function Figure({ id, chart }: { id: string; chart: Chart }) {
  const { rows, step, model } = chart;
  const n = rows.length,
    nearby = !step && n === 100;
  const title = step ? "Чистая конвекция" : "Конвекция и диффузия";
  const extra = nearby ? 44 : 0;
  const top = extra + (model.length ? 525 : 397);
  const h = step ? 252 : 348;
  const inset = top + h + 146;
  const errorTop = step ? inset + 202 + 146 : inset;
  const errorHeight = step ? 218 : 260;
  const bottom = errorTop + errorHeight;
  const csv = [
    "n,x,y,exact,fvm,deepseek",
    ...rows.map((p) =>
      [
        n,
        p.x,
        p.y,
        p.exact,
        p.fvm,
        model.find((m) => Math.abs(m.x - p.x) < 1e-14)?.value ?? "",
      ].join(","),
    ),
  ].join("\r\n");
  const peak = Math.max(...rows.map(diff));
  const peakLabel =
    peak < 0.001
      ? peak
          .toExponential(3)
          .replace(".", ",")
          .replace(/e(-?\d+)/, (_, e) => " × 10" + superDigits(+e))
      : ru(peak);
  return (
    <article>
      <svg
        id={id}
        role="img"
        aria-label={`${title}, ${n}×${n}`}
        viewBox={`0 0 780 ${bottom + 140}`}
        style={{ font: "30px Arial, sans-serif", fill: ink, display: "block" }}
      >
        <rect width="100%" height="100%" fill="white" />
        <text x="34" y="54" fontSize="38" fontWeight="bold">
          {title}
        </text>
        <text x="746" y="54" fontSize="35" fontWeight="bold" textAnchor="end">
          {n}×{n}
        </text>
        <text x="34" y="101" fontSize="32">
          {step
            ? "Установившийся режим · X–X, y = 1 − x"
            : `y = ${ru(rows[0].y)}  ·  t = 0,05  ·  Δt = 0,005`}
        </text>
        {nearby && (
          <text x="34" y="143" fill={teal}>
            Ближайший ряд j = 56, без интерполяции
          </text>
        )}
        <g transform={`translate(0 ${extra})`}>
          <Legend {...chart} />
        </g>
        <g transform={`translate(0 ${top})`}>
          <Panel chart={chart} kind="profile" height={h} />
        </g>
        {step && (
          <g transform={`translate(0 ${inset})`}>
            <Panel chart={chart} kind="front" height={202} />
          </g>
        )}
        <g transform={`translate(0 ${errorTop})`}>
          <Panel chart={chart} kind="error" height={errorHeight} />
        </g>
        <text x="390" y={bottom + 106} textAnchor="middle" fontWeight="bold">
          Максимум ошибки МКО на сечении — {peakLabel}
        </text>
      </svg>
      <ChartDownloads id={id} csv={csv} />
    </article>
  );
}

type Metric = { n: number; rms: number; peak: number };
function ConvergencePanel({ step, rows }: { step: boolean; rows: Metric[] }) {
  const x = (n: number) =>
    116 + (575 * Math.log(n / rows[0].n)) / Math.log(1000 / rows[0].n);
  const y = (e: number) => 300 * (step ? 1 - e / 50 : (-2 - Math.log10(e)) / 5);
  const ticks = step ? [0, 10, 20, 30, 40, 50] : [-2, -3, -4, -5, -6, -7];
  return (
    <g>
      <text x="34" y="-102" fontWeight="bold" fontSize="36">
        {step ? "Чистая конвекция" : "Конвекция и диффузия"}
      </text>
      <text x="34" y="-53">
        {step
          ? "Противоточная схема · D = 0 · стационарно"
          : "Степенная схема Патанкара (Power Law)"}
      </text>
      {ticks.map((v) => (
        <g key={v} transform={`translate(0 ${y(step ? v : 10 ** v)})`}>
          <path d="M116 0H691" stroke="#c9d7df" strokeWidth="2" />
          <text x="99" y="10" textAnchor="end">
            {step ? v : "10" + superDigits(v)}
          </text>
        </g>
      ))}
      {rows.map(({ n }) => (
        <g key={n} transform={`translate(${x(n)} 0)`}>
          <path d="M0 0V300" stroke="#c9d7df" strokeWidth="2" />
          <text x="0" y="348" textAnchor="middle">
            {n}
          </text>
        </g>
      ))}
      <text x="739" y="348" fontStyle="italic">
        N
      </text>
      {(["rms", "peak"] as const).map((key) => {
        const color = key === "rms" ? teal : "#822c78";
        return (
          <g key={key} fill={color}>
            <polyline
              fill="none"
              stroke={color}
              strokeWidth="7"
              points={rows.map((r) => x(r.n) + "," + y(r[key])).join(" ")}
            />
            {rows.map((r) => (
              <g key={r.n} transform={`translate(${x(r.n)} ${y(r[key])})`}>
                {key === "rms" ? (
                  <circle r="10" />
                ) : (
                  <rect x="-10" y="-10" width="20" height="20" />
                )}
              </g>
            ))}
          </g>
        );
      })}
    </g>
  );
}
function Convergence({ metrics }: { metrics: Metric[] }) {
  const csv = [
    "case_id,n,rmse,max_abs",
    ...metrics.map(({ n, rms, peak }, i) =>
      [
        i < 3 ? "pure_convection_step" : "convection_diffusion",
        n,
        rms,
        peak,
      ].join(","),
    ),
  ].join("\r\n");
  return (
    <article>
      <svg
        id="convergence"
        role="img"
        aria-label="Ошибки МКО по всему полю"
        viewBox="0 0 780 1370"
        style={{ font: "30px Arial, sans-serif", fill: ink, display: "block" }}
      >
        <rect width="100%" height="100%" fill="white" />
        <text x="34" y="56" fontSize="41" fontWeight="bold">
          МКО и аналитическое решение
        </text>
        <text x="34" y="106">
          Ошибки по всем N × N центрам ячеек
        </text>
        <path d="M34 156h78" stroke={teal} strokeWidth="7" />
        <circle cx="73" cy="156" r="10" fill={teal} />
        <text x="134" y="166" fontWeight="bold">
          RMSE
        </text>
        <path d="M325 156h78" stroke="#822c78" strokeWidth="7" />
        <rect x="354" y="146" width="20" height="20" fill="#822c78" />
        <text x="425" y="166" fontWeight="bold">
          Максимум |ошибки|
        </text>
        <g transform="translate(0 340)">
          <ConvergencePanel step rows={metrics.slice(0, 3)} />
        </g>
        <g transform="translate(0 900)">
          <ConvergencePanel step={false} rows={metrics.slice(3)} />
        </g>
        <text x="34" y="1309">
          Для второй задачи t = 0,05 и Δt = 0,005.
        </text>
        <text x="34" y="1351" fontSize="28">
          Шкала N логарифмическая на обоих графиках.
        </text>
      </svg>
      <ChartDownloads id="convergence" csv={csv} />
    </article>
  );
}
Object.assign(window, {
  renderCharts: ({
    charts,
    metrics,
  }: {
    charts: Record<string, Chart>;
    metrics: Metric[];
  }) =>
    createRoot(document.getElementById("root")!).render(
      <>
        {Object.entries(charts).map(([id, chart]) => (
          <Figure key={id} id={id} chart={chart} />
        ))}
        <Convergence metrics={metrics} />
      </>,
    ),
});
