import type { Row } from "./numerics";
import { ChartDownloads } from "../ChartDownloads";

export function Profile({
  rows,
  model,
}: {
  rows: Row[];
  model: (id: string) => number[] | undefined;
}) {
  const step = rows[0].task === "step",
    name = step ? "step" : "transport",
    id = "paired-" + name;
  const colors = ["#00736b", "#7546b7", "#2875ca"];
  const csv = ["n,i,j,x,y,exact,PowerLaw,deepseek"];
  const series = rows.map((r) => {
    const values = model(r.id),
      n = r.n;
    const pts = Array.from({ length: n }, (_, i) => {
      const j = n - 1 - i,
        p = j * n + i,
        x = (i + 0.5) / n;
      csv.push(
        [n, i, j, x, 1 - x, r.exact[p], r.numerical[p], values?.[p] ?? ""].join(
          ",",
        ),
      );
      const ordinate = (v: number) => (step ? v : (v - r.exact[p]) * 1e3);
      return {
        x,
        y: ordinate(r.numerical[p]),
        llm: values ? ordinate(values[p]) : undefined,
      };
    });
    return { n, pts, has: !!values };
  });
  const withData = series.filter((s) => s.has);
  const px = (x: number) => 86 + x * 650,
    lo = step ? 0 : -4,
    hi = step ? 100 : 4,
    py = (y: number) => 379 - ((y - lo) / (hi - lo)) * 266;
  const ticks = step ? [0, 25, 50, 75, 100] : [-4, -2, 0, 2, 4];
  const outside = series.some((s) =>
    s.pts.some((p) => p.llm !== undefined && (p.llm > hi || p.llm < lo)),
  );
  const shown = withData.filter(
    (s) =>
      !s.pts.some((p) => p.llm !== undefined && (p.llm > hi || p.llm < lo)),
  );
  const same = shown.every((s) =>
    s.pts.every(
      (p) => Math.abs(p.llm! - (step ? (p.x < 0.5 ? 100 : 0) : 0)) < 1e-11,
    ),
  );
  const marker = (k: number, x: number, y: number) => {
    const args = { fill: "none", stroke: "#de5c00", strokeWidth: 4 };
    if (k === 0) return <circle cx={x} cy={y} r={9} {...args} />;
    if (k === 1)
      return <rect x={x - 7} y={y - 7} width={14} height={14} {...args} />;
    return <path d={`M${x} ${y - 6}l6 6 -6 6 -6 -6z`} {...args} />;
  };
  return (
    <article data-plot={name}>
      <svg
        id={id}
        xmlns="http://www.w3.org/2000/svg"
        viewBox="0 0 800 605"
        role="img"
        aria-label={
          step
            ? "Ступенька в сечении X–X"
            : "Отклонение от аналитики в сечении X–X"
        }
        style={{ font: "24px Arial, sans-serif", fill: "#122d3e" }}
      >
        <rect width="800" height="605" fill="white" />
        <text
          x={400}
          y={38}
          fontSize={30}
          fontWeight="bold"
          textAnchor="middle"
        >
          {step
            ? "Ступенька 0/100 · значение φ"
            : "Конвекция и диффузия · (φ − φточн) × 10³"}
        </text>
        <text x={400} y={77} textAnchor="middle" fill="#415d6d">
          {step
            ? "Стационарное сечение X–X   ·   y = 1 − x"
            : "X–X   ·   y = 1 − x   ·   t = 0,05   ·   Δt = 0,005"}
        </text>
        {ticks.map((t) => (
          <g key={t}>
            <path d={`M86 ${py(t)}h650`} stroke="#cbd9df" strokeWidth={1.5} />
            <text x={68} y={py(t) + 8} textAnchor="end">
              {t}
            </text>
          </g>
        ))}
        {[0, 0.25, 0.5, 0.75, 1].map((x) => (
          <g key={x}>
            <path d={`M${px(x)} 113V379`} stroke="#cbd9df" strokeWidth={1.5} />
            <text x={px(x)} y={414} textAnchor="middle">
              {String(x).replace(".", ",")}
            </text>
          </g>
        ))}
        <text x={769} y={411} fontStyle="italic">
          x
        </text>
        {series.map(({ pts, n }, k) => (
          <g key={n}>
            <polyline
              points={pts.map((p) => [px(p.x), py(p.y)].join(",")).join(" ")}
              fill="none"
              stroke={colors[k]}
              strokeWidth={5.5 - k}
              strokeLinejoin="round"
            />
            {k === 0 &&
              pts.map((p) => (
                <circle
                  key={p.x}
                  fill={colors[k]}
                  cx={px(p.x)}
                  cy={py(p.y)}
                  r={5}
                />
              ))}
            <path
              d={`M${[24, 275, 535][k]} 462h40`}
              stroke={colors[k]}
              strokeWidth={5.5 - k}
            />
            <text x={[73, 324, 584][k]} y={470}>
              PowerLaw {n}×{n}
            </text>
          </g>
        ))}
        <path
          d={step ? "M86 113H411V379H736" : "M86 246H736"}
          stroke="#10171b"
          strokeWidth={3}
          strokeDasharray="10 7"
          fill="none"
        />
        <path
          d="M24 514h40"
          stroke="#10171b"
          strokeWidth={3}
          strokeDasharray="10 7"
        />
        <text x={73} y={522}>
          Аналитика
        </text>
        {shown.map(({ n, pts }, k) => (
          <g key={n}>
            {pts.map((p) => (
              <g key={p.x}>{marker(k, px(p.x), py(p.llm!))}</g>
            ))}
            {marker(k, 501 + 94 * k, 514)}
            <text x={517 + 94 * k} y={522} fontSize={21}>
              {n}×{n}
            </text>
          </g>
        ))}
        <text x={275} y={522} fill="#a34400">
          {shown.length
            ? "DeepSeek Flash"
            : outside
              ? "DeepSeek · см. CSV"
              : "DeepSeek · нет данных поля"}
        </text>
        <text textAnchor="middle" x={400} y={574} fontSize={22} fill="#415d6d">
          {outside
            ? "Часть ответов вне шкалы. Эти сетки приведены в CSV."
            : shown.length
              ? same
                ? "Маркеры deepseek-flash совпадают с аналитикой."
                : "Маркеры deepseek-flash показаны только в центрах ячеек."
              : step
                ? "Скачок расположен между центрами при x = 0,5."
                : "Нулевая линия соответствует точному решению."}
        </text>
      </svg>
      <ChartDownloads id={id} csv={csv.join("\r\n") + "\r\n"} />
    </article>
  );
}
