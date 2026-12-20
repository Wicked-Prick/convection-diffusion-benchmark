import { useState } from "react";
const colors = ["#006f68", "#c55019", "#6047ae"];
export const fmt = (x: number) => x.toPrecision(4);
export function Field({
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
        role="img"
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
      <div className="axes">
        ↑ y <span>x →</span>
      </div>
      <div className="scale">
        {fmt(low)}
        <i className={absolute ? "abs" : ""} />
        {fmt(limit)}
      </div>
      <small>
        x = {fmt(((p % n) + 0.5) / n)} · y ={" "}
        {fmt((Math.floor(p / n) + 0.5) / n)} · {fmt(a[p])}
      </small>
    </article>
  );
}
export function Plot({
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
  const x = (i: number) => 86 + (338 * i) / Math.max(1, labels.length - 1);
  return (
    <article>
      <h3>{title}</h3>
      <svg viewBox="0 0 460 185">
        {[0, 0.5, 1].map((f) => (
          <g key={f}>
            <path d={`M86 ${15 + 140 * f}h338`} stroke="#d7e1df" />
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
