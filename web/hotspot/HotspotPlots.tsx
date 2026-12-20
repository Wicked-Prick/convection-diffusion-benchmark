import { useMemo } from "react";
import { ChartDownloads } from "../ChartDownloads";

export type HotspotData = {
  case_id: string;
  t: number;
  n: number;
  steps: number;
  points: number[][];
  values: number[];
  uncertainty: number[];
  field: number[][];
  profile: number[];
  peak: number;
  mass: number;
  residual: number;
};

type Props = { data: HotspotData; direct?: number[]; assisted?: number[] };
const ink = "#142e41",
  teal = "#006c73",
  orange = "#cf4b00",
  violet = "#7336ba";
const style = { font: "15px Arial, sans-serif", fill: ink };
const left = 54,
  width = 320,
  top = 76;
const fractions = [0, 0.25, 0.5, 0.75, 1];
const fmt = (v: number) => String(Number(v.toPrecision(6))).replace(".", ",");
const px = (x: number) => left + width * x;
const yCut = 0.5;

// The two downloads use precisely the displayed mesh and section. Empty
// sample columns are intentional: the model does not return a spatial field.
function csv({ data: d, direct, assisted }: Props, map: boolean) {
  const rows = [
    [
      "t",
      "n",
      "steps",
      "x",
      "y",
      "fvm",
      "point_id",
      "estimated_error",
      ...(direct ? ["deepseek_flash_direct"] : []),
      ...(assisted ? ["deepseek_flash_assisted"] : []),
    ].join(","),
  ];
  const ids = new Map(d.points.map(([x, y], i) => [x + "," + y, i]));
  const field = map ? d.field : [d.profile];
  field.forEach((row, j) =>
    row.forEach((v, i) => {
      const x = i / (row.length - 1),
        y = map ? j / (field.length - 1) : yCut;
      const p = ids.get(x + "," + y);
      rows.push(
        [
          d.t,
          d.n,
          d.steps,
          x,
          y,
          v,
          p === undefined ? "" : p + 1,
          p === undefined ? "" : d.uncertainty[p],
          ...(direct ? [p === undefined ? "" : direct[p]] : []),
          ...(assisted ? [p === undefined ? "" : assisted[p]] : []),
        ].join(","),
      );
    }),
  );
  return rows.join("\r\n");
}

const ramp = ["#e8f3fa", "#a9d6df", "#fcdf88", "#fa924a", "#d43c23", "#8a1538"];
// Group equally coloured nodes into paths. Each pixel is centred on its
// sample location and clipped at the domain edges, including the boundary.
function tiles(field: number[][], limit: number) {
  const stops = ramp.map((s) =>
    s
      .slice(1)
      .match(/../g)!
      .map((x) => parseInt(x, 16)),
  );
  const bins = Array.from({ length: 201 }, (_, i) => {
    const p = (i * (stops.length - 1)) / 200;
    const k = Math.min(Math.floor(p), stops.length - 2);
    const rgb = stops[k].map((v, j) =>
      Math.round(v + (stops[k + 1][j] - v) * (p - k)),
    );
    return { color: "rgb(" + rgb.join(",") + ")", path: "" };
  });
  const n = field.length - 1;
  field.forEach((row, j) =>
    row.forEach((v, i) => {
      const bin = Math.max(0, Math.min(200, Math.round((v / limit) * 200)));
      const x = Math.max(0, 2 * i - 1),
        y = Math.max(0, 2 * (n - j) - 1);
      const w = i === 0 || i === n ? 1 : 2,
        h = j === 0 || j === n ? 1 : 2;
      bins[bin].path += `M${x} ${y}h${w}v${h}h-${w}Z`;
    }),
  );
  return bins.filter((b) => b.path);
}

function Heading({ data, title }: { data: HotspotData; title: string }) {
  return (
    <>
      <text x="4" y="22" fontSize="21" fontWeight="bold">
        {title}
      </text>
      <text x="404" y="22" textAnchor="end">
        t = {fmt(data.t)}
      </text>
      <text x="4" y="48">
        МКО · N = {data.n} · {data.steps} шагов по времени
      </text>
    </>
  );
}
function HorizontalAxis({ bottom }: { bottom: number }) {
  return (
    <>
      {fractions.map((x) => (
        <text key={x} x={px(x)} y={bottom + 23} textAnchor="middle">
          {fmt(x)}
        </text>
      ))}
      <text x="391" y={bottom + 5} fontSize="18" fontStyle="italic">
        x
      </text>
    </>
  );
}
function Dot({ x, y, hint }: { x: number; y: number; hint?: string }) {
  return (
    <circle cx={x} cy={y} r="4.5" fill={ink} stroke="white" strokeWidth="1.8">
      {hint && <title>{hint}</title>}
    </circle>
  );
}
function hint(d: HotspotData, i: number) {
  const [x, y] = d.points[i];
  return `№ ${i + 1} · x = ${fmt(x)} · y = ${fmt(y)} · φ = ${fmt(d.values[i])}`;
}
function Heatmap(props: Props) {
  const d = props.data;
  const limit = Math.ceil(d.peak * 10) / 10;
  const cells = useMemo(() => tiles(d.field, limit), [d.field, limit]);
  const values = useMemo(
    () => csv(props, true),
    [d, props.direct, props.assisted],
  );
  const id = "hotspot-map",
    bottom = top + width;
  return (
    <article
      data-testid={id + "-card"}
      aria-label="Тепловая карта и её выгрузка"
    >
      <svg
        id={id}
        data-testid={id}
        role="img"
        aria-label="Карта температуры МКО и 16 контрольных точек. Начало координат слева внизу."
        viewBox="0 0 408 522"
        style={style}
      >
        <rect width="408" height="522" fill="white" />
        <Heading data={d} title="Тепловая карта" />
        <defs>
          <linearGradient id="hotspot-scale">
            {ramp.map((color, i) => (
              <stop
                key={color}
                offset={i / (ramp.length - 1)}
                stopColor={color}
              />
            ))}
          </linearGradient>
        </defs>
        <g
          transform={`translate(${left} ${top}) scale(${width / (2 * (d.field.length - 1))})`}
          shapeRendering="crispEdges"
        >
          {cells.map(({ color, path }) => (
            <path key={color} fill={color} d={path} />
          ))}
        </g>
        <rect
          x={left}
          y={top}
          width={width}
          height={width}
          stroke="#658594"
          fill="none"
        />
        <text x="7" y={top + 5} fontSize="18" fontStyle="italic">
          y
        </text>
        {fractions.map((v) => (
          <text
            key={v}
            x={left - 9}
            y={bottom - width * v + 5}
            textAnchor="end"
          >
            {fmt(v)}
          </text>
        ))}
        <HorizontalAxis bottom={bottom} />
        <path
          d={`M${left} ${bottom - width * yCut}h${width}`}
          stroke={ink}
          strokeDasharray="7 5"
          strokeWidth="1.7"
        />
        {d.points.map(([x, y], i) => (
          <Dot key={i} x={px(x)} y={bottom - width * y} hint={hint(d, i)} />
        ))}
        <Dot x={left + 3} y={446} />
        <text x={left + 16} y="451">
          16 точек
        </text>
        <path
          d="M186 446h33"
          stroke={ink}
          strokeDasharray="7 5"
          strokeWidth="1.7"
        />
        <text x="226" y="451">
          Сечение y = 0,5
        </text>
        <text x="19" y="485" fontStyle="italic" fontSize="19">
          φ
        </text>
        <rect
          x={left}
          y="471"
          width={width}
          height="16"
          fill="url(#hotspot-scale)"
        />
        {ramp
          .map((_, i) => i / (ramp.length - 1))
          .map((f) => (
            <text key={f} x={px(f)} y={509} textAnchor="middle">
              {fmt(f * limit)}
            </text>
          ))}
      </svg>
      <ChartDownloads id={id} csv={values} />
      <small>
        По обеим осям показан каждый {d.n / (d.field.length - 1)}-й узел
        расчётной сетки. В CSV сохранена вся карта 101 × 101.
      </small>
    </article>
  );
}

function Marker({
  x,
  y,
  tool,
  hint,
}: {
  x: number;
  y: number;
  tool: boolean;
  hint?: string;
}) {
  return (
    <g
      transform={`translate(${x} ${y})`}
      stroke={tool ? violet : orange}
      strokeWidth="2.4"
      fill="none"
    >
      {hint && <title>{hint}</title>}
      {tool ? <path d="M0 -4L4 0L0 4L-4 0Z" /> : <circle r="6.6" />}
    </g>
  );
}
function Profile(props: Props) {
  const { data: d, direct, assisted } = props;
  const csvText = useMemo(() => csv(props, false), [d, direct, assisted]);
  const ids = d.points.map((_, i) => i).filter((i) => d.points[i][1] === yCut);
  const series = [
    { tool: false, values: direct, name: "прямой ответ" },
    { tool: true, values: assisted, name: "с решателем" },
  ].filter((s) => s.values !== undefined);
  const plotted = [
    ...d.profile,
    ...series.flatMap((s) => ids.map((i) => s.values![i])),
  ];
  // Every finite JSON number is accepted. Scale before subtracting extremes
  // so even opposite signs near Number.MAX_VALUE cannot break the SVG axis.
  const magnitude = Math.max(...plotted.map(Math.abs));
  const exponent = magnitude >= 100 ? Math.floor(Math.log10(magnitude)) : 0;
  const scale = 10 ** exponent;
  const lower = Math.min(0, ...plotted) / scale,
    upper = Math.max(...plotted) / scale;
  const step = Math.ceil((upper - lower) * 2) / 10;
  const lo = Math.floor(lower / step) * step;
  const count = Math.ceil((upper - lo) / step);
  const bottom = 310,
    id = "hotspot-profile",
    height = 398 + series.length * 28;
  const axisY = (v: number) =>
    bottom - ((bottom - top) * (v - lo)) / (count * step);
  const py = (v: number) => axisY(v / scale);
  return (
    <article data-testid={id + "-card"} aria-label="Сечение и его выгрузка">
      <svg
        id={id}
        data-testid={id}
        role="img"
        aria-label="Температура на горизонтальном сечении при y = 0,5 и 12 контрольных точек"
        viewBox={`0 0 408 ${height}`}
        style={style}
      >
        <rect width="408" height={height} fill="white" />
        <Heading data={d} title="Сечение при y = 0,5" />
        {exponent > 0 && (
          <text x="404" y="67" textAnchor="end">
            φ / 10
            <tspan dy="-5" fontSize="11">
              {exponent}
            </tspan>
          </text>
        )}
        <text x="5" y={top + 5} fontSize="18" fontStyle="italic">
          φ
        </text>
        {Array.from({ length: count + 1 }, (_, i) => {
          const value = lo + i * step;
          return (
            <g key={i}>
              <path d={`M${left} ${axisY(value)}h${width}`} stroke="#cddce3" />
              <text x={left - 9} y={axisY(value) + 5} textAnchor="end">
                {fmt(value)}
              </text>
            </g>
          );
        })}
        {fractions.map((x) => (
          <path key={x} d={`M${px(x)} ${top}V${bottom}`} stroke="#cddce3" />
        ))}
        <HorizontalAxis bottom={bottom} />
        <polyline
          points={d.profile.map((v, i) => px(i / d.n) + "," + py(v)).join(" ")}
          stroke={teal}
          strokeWidth="3.6"
          strokeLinejoin="round"
          fill="none"
        />
        {ids.map((i) => (
          <Dot
            key={i}
            x={px(d.points[i][0])}
            y={py(d.values[i])}
            hint={hint(d, i)}
          />
        ))}
        <path d="M30 363h34" strokeWidth="3.6" stroke={teal} />
        <text x="72" y="368">
          МКО
        </text>
        <Dot x={143} y={363} />
        <text x="155" y="368">
          12 контрольных точек
        </text>
        {series.map(({ tool, values, name }, j) => (
          <g key={name}>
            {ids.map((i) => (
              <Marker
                key={i}
                x={px(d.points[i][0])}
                y={py(values![i])}
                tool={tool}
                hint={`№ ${i + 1} · ${name} · φ = ${fmt(values![i])}`}
              />
            ))}
            <Marker x={48} y={391 + 28 * j} tool={tool} />
            <text x={72} y={396 + 28 * j}>
              deepseek-flash · {name}
            </text>
          </g>
        ))}
      </svg>
      <ChartDownloads id={id} csv={csvText} />
      <small>
        Кривая построена по всем узлам сечения. Ещё четыре точки вне сечения
        отмечены на карте.
      </small>
    </article>
  );
}

export function HotspotPlots(props: Props) {
  return (
    <div className="charts">
      <Heatmap {...props} />
      <Profile {...props} />
    </div>
  );
}
