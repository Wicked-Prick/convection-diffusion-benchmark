import { useMemo } from "react";
import { ChartDownloads } from "../ChartDownloads";

export type FieldData = {
  n: number;
  reference: number[];
  numerical: number[];
  metrics: { rmse: number; max: number };
  residual: number;
  steps: number;
  dt: number;
};
type Props = { data: FieldData; direct?: number[]; assisted?: number[] };

// Fixed across all three resolutions, never rescaled to fit the latest answer.
const heat = {
  max: 0.5,
  ticks: [0, 0.1, 0.2, 0.3, 0.4, 0.5],
  colors: ["#e8f3fa", "#a9d6df", "#fcdf88", "#fa924a", "#d43c23", "#8a1538"],
  fraction: (v: number) => v,
};
const error = {
  max: 0.05,
  ticks: [0, 0.005, 0.02, 0.05],
  colors: ["#f1f6f6", "#a2dcd4", "#3db3ac", "#097b8e", "#20457a", "#231a52"],
  fraction: Math.sqrt,
};
const below = "#204aff",
  above = "#ec0088",
  ink = "#142e41";
const side = 182,
  left = 32,
  right = 270;
const decimal = (v: number) => String(v).replace(".", ",");
function metric(v: number) {
  if (!v) return "0";
  return (
    v < 0.001 || v >= 100 ? v.toExponential(3) : v.toPrecision(4)
  ).replace(".", ",");
}

// Divide by the peak *before* squaring. Even a complete field of the
// largest finite double has a finite RMS, although its norm overflows.
function measure(deltas: number[]) {
  const max = Math.max(...deltas);
  const rms = max
    ? Math.sqrt(deltas.reduce((s, v) => s + (v / max) ** 2, 0) / deltas.length)
    : 0;
  return { max, rmse: max * rms };
}
function prepare({ data, direct, assisted }: Props) {
  const { n, reference } = data;
  const rows = [
    {
      name: "МКО · локальный расчёт",
      values: data.numerical,
      column: "numerical",
      errorColumn: "abs_error",
    },
  ];
  const complete = (v?: number[]): v is number[] =>
    !!v && v.length === n * n && Array.from(v).every(Number.isFinite);
  if (complete(direct))
    rows.push({
      name: "deepseek-flash · прямой ответ",
      values: direct,
      column: "deepseek_flash_direct",
      errorColumn: "direct_abs_error",
    });
  if (complete(assisted))
    rows.push({
      name: "Решатель по вызову DeepSeek",
      values: assisted,
      column: "solver_via_deepseek",
      errorColumn: "assisted_abs_error",
    });
  let height = 294;
  const panels = rows.map((row, i) => {
    const deltas = row.values.map((v, p) => Math.abs(v - reference[p]));
    const outside = row.values.filter((v) => v < 0 || v > heat.max).length;
    const over = deltas.filter((v) => v > error.max).length;
    const y = height;
    height += 292 + (outside || over ? 27 : 0);
    return {
      ...row,
      deltas,
      metrics: i === 0 ? data.metrics : measure(deltas),
      outside,
      over,
      y,
    };
  });
  const csv = [
    [
      "x",
      "y",
      "p",
      "reference",
      ...panels.flatMap((r) => [r.column, r.errorColumn]),
    ].join(","),
    ...reference.map((v, p) =>
      [
        ((p % n) + 0.5) / n,
        (Math.floor(p / n) + 0.5) / n,
        p,
        v,
        ...panels.flatMap((r) => [r.values[p], r.deltas[p]]),
      ].join(","),
    ),
  ].join("\r\n");
  return { panels, csv, height };
}

// One SVG path per shade rather than one React element per cell. The
// bottom-left cell is p=0. Painting uses fixed bins; CSV uses raw numbers.
function tiles(values: number[], n: number, scale: typeof heat) {
  const stops = scale.colors.map((hex) =>
    hex
      .slice(1)
      .match(/../g)!
      .map((s) => parseInt(s, 16)),
  );
  const paths = new Map<number, string>();
  values.forEach((v, p) => {
    const bin =
      v < 0
        ? -1
        : v > scale.max
          ? 201
          : Math.round(200 * scale.fraction(v / scale.max));
    const i = p % n,
      j = n - 1 - Math.floor(p / n);
    paths.set(bin, (paths.get(bin) ?? "") + `M${i} ${j}h1v1h-1Z`);
  });
  return Array.from(paths, ([bin, d]) => {
    let color = bin < 0 ? below : above;
    if (bin >= 0 && bin <= 200) {
      const t = (bin * (stops.length - 1)) / 200,
        k = Math.min(Math.floor(t), stops.length - 2);
      const rgb = stops[k].map((a, i) =>
        Math.round(a + (t - k) * (stops[k + 1][i] - a)),
      );
      color = "rgb(" + rgb.join(",") + ")";
    }
    return <path key={bin} fill={color} d={d} />;
  });
}
function MapPanel({
  x,
  y,
  n,
  values,
  scale,
}: {
  x: number;
  y: number;
  n: number;
  values: number[];
  scale: typeof heat;
}) {
  return (
    <g transform={`translate(${x} ${y})`}>
      <g shapeRendering="crispEdges" transform={`scale(${side / n})`}>
        {tiles(values, n, scale)}
      </g>
      <rect width={side} height={side} fill="none" stroke="#76939f" />
      <text x="-9" y="6" textAnchor="end">
        1
      </text>
      <text x="-14" y={side / 2 + 5} textAnchor="middle" fontStyle="italic">
        y
      </text>
      <text y={side + 19} textAnchor="middle">
        0
      </text>
      <text x={side / 2} y={side + 19} textAnchor="middle" fontStyle="italic">
        x
      </text>
      <text x={side} y={side + 19} textAnchor="middle">
        1
      </text>
    </g>
  );
}
function Scale({
  id,
  scale,
  y,
  title,
}: {
  id: string;
  scale: typeof heat;
  y: number;
  title: string;
}) {
  return (
    <g transform={`translate(${right - 6} ${y})`}>
      <defs>
        <linearGradient id={id}>
          {scale.colors.map((color, i) => (
            <stop
              key={color}
              offset={i / (scale.colors.length - 1)}
              stopColor={color}
            />
          ))}
        </linearGradient>
      </defs>
      <text y="-13" fontSize="18" fontWeight="bold">
        {title}
      </text>
      <rect width="188" height="16" fill={`url(#${id})`} />
      {scale.ticks.map((v) => (
        <g
          key={v}
          transform={`translate(${188 * scale.fraction(v / scale.max)} 16)`}
        >
          <path d="M0 0v4" stroke={ink} />
          <text y="22" fontSize="16" textAnchor="middle">
            {decimal(v)}
          </text>
        </g>
      ))}
    </g>
  );
}

export function FieldPlots({ data, direct, assisted }: Props) {
  const { n } = data;
  const id = "hotspot-field-" + n;
  const { panels, csv, height } = useMemo(
    () => prepare({ data, direct, assisted }),
    [data, direct, assisted],
  );
  return (
    <article
      data-testid="field-plots"
      aria-label={"Поля на сетке " + n + " × " + n}
      style={{ maxWidth: 700, marginInline: "auto" }}
    >
      <svg
        id={id}
        role="img"
        aria-label={`Численный эталон, поля и абсолютные ошибки в ${n * n} центрах ячеек. ${panels.map((r) => r.name).join(". ")}.`}
        viewBox={`0 0 480 ${height}`}
        style={{
          font: "17px Arial, sans-serif",
          fill: ink,
        }}
      >
        <rect width="480" height={height} fill="white" />
        <text x="8" y="26" fontSize="23" fontWeight="bold">
          Горячее пятно
        </text>
        <text x="470" y="26" textAnchor="end" fontSize="20">
          {n} × {n} · t = 0,18
        </text>
        <text x="10" y="65" fontSize="19" fontWeight="bold">
          Численный эталон
        </text>
        <MapPanel x={left} y={78} n={n} values={data.reference} scale={heat} />
        <Scale id={id + "-heat"} scale={heat} y={78} title="Температура φ" />
        <Scale id={id + "-error"} scale={error} y={161} title="Ошибка |Δφ|" />
        <text x="264" y="224">
          Корневая шкала |Δφ|
        </text>
        <rect x="264" y="237" width="15" height="15" fill={below} />
        <text x="288" y="250">
          φ ниже нуля
        </text>
        <rect x="264" y="264" width="15" height="15" fill={above} />
        <text x="288" y="277">
          Выше шкалы
        </text>
        {panels.map(
          ({ column, name, values, deltas, metrics, outside, over, y }) => (
            <g key={column} transform={`translate(0 ${y})`}>
              <path d="M8 0h464" stroke="#c4d4d8" strokeWidth="1.5" />
              <text x="10" y="29" fontWeight="bold" fontSize="19">
                {name}
              </text>
              <text
                x="455"
                y="29"
                fontWeight="bold"
                fontSize="18"
                textAnchor="end"
              >
                Ошибка |Δφ|
              </text>
              <MapPanel x={left} y={44} n={n} values={values} scale={heat} />
              <MapPanel x={right} y={44} n={n} values={deltas} scale={error} />
              <text x="12" y="277" fontWeight="bold">
                RMSE {metric(metrics.rmse)}
              </text>
              <text x="248" y="277" fontWeight="bold">
                Макс. {metric(metrics.max)}
              </text>
              {(outside > 0 || over > 0) && (
                <text x="12" y="304" fill="#8b124e">
                  Вне шкалы φ — {outside} · вне шкалы |Δφ| — {over}
                </text>
              )}
            </g>
          ),
        )}
      </svg>
      <ChartDownloads id={id} csv={csv} />
      <small>
        Слева показаны поля, справа — модули отклонений от локального численного
        эталона. Для всех сеток шкалы одинаковы. CSV содержит значения в центрах
        всех {n * n} ячеек без округления.
      </small>
    </article>
  );
}
