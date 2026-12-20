import { useState } from "react";
import { ChartDownloads } from "./ChartDownloads";
import type { Run } from "./client";
import type { solve } from "./solver";
function fieldColor(value: number, limit: number) {
  const color = value < 0 ? "#184d91" : "#df4921";
  return (
    "color-mix(in srgb, " +
    color +
    " " +
    (100 * Math.abs(value)) / (limit || 1) +
    "%, #faf6df)"
  );
}
const colors = ["#006f68", "#c55019", "#6047ae"];
export const fmt = (x: number) => x.toPrecision(4);
export function Field({
  title,
  a,
  limit,
  absolute = false,
  step = false,
  diagonal = false,
}: {
  title: string;
  a: number[];
  limit: number;
  absolute?: boolean;
  step?: boolean;
  diagonal?: boolean;
}) {
  const n = Math.sqrt(a.length),
    low = absolute || step ? 0 : -limit;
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
            fill={fieldColor(step ? 2 * v - 100 : v, limit)}
          />
        ))}
        {diagonal && (
          <line
            x1="0"
            y1="0"
            x2={n}
            y2={n}
            stroke="#132e34"
            strokeDasharray="6 5"
            strokeWidth="1.6"
            vectorEffect="non-scaling-stroke"
            pointerEvents="none"
          />
        )}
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
export function TransportProfile({
  result,
  run,
}: {
  result: ReturnType<typeof solve>;
  run?: Run;
}) {
  const { n, t, dt, field, exact } = result;
  const row = Math.floor(n / 2);
  const y = (row + 0.5) / n;
  const section = (a: number[]) => a.slice(row * n, (row + 1) * n);
  const x = Array.from({ length: n }, (_, i) => (i + 0.5) / n);
  const model = run?.result?.field;
  const valid =
    run?.status === "valid" &&
    n === 8 &&
    Array.isArray(model) &&
    model.length === n * n &&
    Array.from(model).every(Number.isFinite);
  const fvm = section(field);
  const analytical = section(exact);
  if (valid && run.mode === "live") {
    const deepseek = section(model);
    return (
      <Plot
        title={`φ(x) · y = ${y} · t = ${t} · Δt = ${dt} · ${n} × ${n} · слот ${run.slot}`}
        labels={x.map(String)}
        lines={[
          ["Аналитика", analytical],
          ["МКО", fvm],
          ["DeepSeek", deepseek],
        ]}
        report={{
          id: "transport-profile-live-" + run.slot,
          csv: [
            "slot,n,t,dt,x,y,exact,fvm,deepseek",
            ...x.map((xi, i) =>
              [
                run.slot,
                n,
                t,
                dt,
                xi,
                y,
                analytical[i],
                fvm[i],
                deepseek[i],
              ].join(","),
            ),
          ].join("\r\n"),
        }}
      />
    );
  }
  return (
    <Plot
      title={"Сечение при y = " + fmt(y)}
      labels={x.map(fmt)}
      lines={[
        valid && run.mode === "mock"
          ? ["Заглушка", section(model)]
          : ["Аналитика", analytical],
        ["МКО", fvm],
      ]}
    />
  );
}

export function Plot({
  title,
  lines,
  labels,
  report,
}: {
  title: string;
  lines: [string, number[]][];
  labels: string[];
  report?: { id: string; csv: string };
}) {
  const all = lines.flatMap((l) => l[1]),
    min = report ? Math.min(0, ...all) : Math.min(...all),
    max = Math.max(...all);
  // Distinguish even nearly coincident profiles in the exported figure.
  const dash = lines.length === 3 ? [undefined, "10 8", "2 4"] : [];
  const x = (i: number) => 86 + (338 * i) / Math.max(1, labels.length - 1);
  return (
    <article>
      {!report && <h3>{title}</h3>}
      <svg
        id={report?.id}
        viewBox={report ? "0 -34 460 254" : "0 0 460 185"}
        role="img"
        aria-label={title}
        style={
          report
            ? { font: "12px Arial, sans-serif", fill: "#193746" }
            : undefined
        }
      >
        {report && (
          <>
            <rect x="0" y="-34" width="460" height="254" fill="white" />
            <text
              x="230"
              y="-11"
              textAnchor="middle"
              fontSize="15"
              fontWeight="bold"
            >
              {title}
            </text>
            {lines.map(([name], i) => (
              <g
                key={name}
                transform={`translate(${240 + (i - lines.length / 2) * 120} 202)`}
              >
                <path
                  d="M0 0h24"
                  stroke={colors[i]}
                  strokeWidth="2.7"
                  strokeDasharray={dash[i]}
                />
                <text x="32" y="4">
                  {name}
                </text>
              </g>
            ))}
          </>
        )}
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
              strokeDasharray={dash[j]}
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
                r={lines.length === 3 ? 4.5 - 1.3 * j : a.length < 20 ? 3 : 1.6}
                fill={colors[j]}
              >
                <title>{`${name} · ${labels[i]} · ${v}`}</title>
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
      {report ? (
        <ChartDownloads {...report} />
      ) : (
        lines.map(([name], i) => (
          <small key={name} style={{ color: colors[i] }}>
            ● {name}　
          </small>
        ))
      )}
    </article>
  );
}
