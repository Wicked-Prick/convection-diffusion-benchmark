import { ChartDownloads } from "../ChartDownloads";

const id = "step-study-chart";
const curves = [
  { n: 10, color: "#006e74", width: 4.6 },
  { n: 100, color: "#8644b0", width: 3.9 },
  { n: 1000, color: "#dc510a", width: 3.2 },
];
const left = 56,
  top = 78,
  width = 362,
  height = 227;
const x = (v: number) => left + width * ((v - 0.2) / 0.6);
const y = (phi: number) => top + height * (1 - phi / 100);
const decimal = (v: number) => String(v).replace(".", ",");

export function StepChart({
  profiles,
}: {
  profiles: { n: number; values: number[] }[];
}) {
  // Crop the drawing only. Export every actual centre on all seven grids.
  const csv = [
    "n,x,y,phi_upwind,phi_exact",
    ...profiles.flatMap(({ n, values }) =>
      values.map((phi, i) => {
        const xi = (i + 0.5) / n;
        return [
          n,
          xi,
          (n - i - 0.5) / n,
          phi,
          xi < 0.5 ? 100 : xi > 0.5 ? 0 : 50,
        ].join(",");
      }),
    ),
  ].join("\r\n");

  const shown = curves.map((c) => ({
    ...c,
    values: profiles.find((p) => p.n === c.n)!.values,
  }));
  return (
    <article className="profile-section">
      <svg
        id={id}
        role="img"
        aria-label="Температура на сечении X–X от x = 0,2 до x = 0,8. Аналитический скачок и три профиля МКО на сетках 10, 100 и 1000 ячеек по каждой оси."
        viewBox="0 0 456 414"
        style={{ font: "17px Arial, sans-serif", fill: "#142e41" }}
      >
        <rect width="456" height="414" fill="white" />
        <text
          x="228"
          y="26"
          textAnchor="middle"
          fontSize="22"
          fontWeight="bold"
        >
          Температура на сечении X–X
        </text>
        <text x="228" y="53" textAnchor="middle">
          y = 1 − x · 0,2 ≤ x ≤ 0,8
        </text>
        {[0, 25, 50, 75, 100].map((v) => (
          <g key={v}>
            <path d={`M${left} ${y(v)}h${width}`} stroke="#cfdee3" />
            <text x={left - 10} y={y(v) + 6} textAnchor="end">
              {v}
            </text>
          </g>
        ))}
        {[0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8].map((v) => (
          <g key={v}>
            <path d={`M${x(v)} ${top}v${height}`} stroke="#cfdee3" />
            <text
              x={x(v)}
              y="330"
              textAnchor="middle"
              fontWeight={v === 0.5 ? "bold" : "normal"}
            >
              {decimal(v)}
            </text>
          </g>
        ))}
        <text x="16" y="57" fontSize="20" fontStyle="italic">
          φ
        </text>
        <text x="440" y="311" fontSize="20" fontStyle="italic">
          x
        </text>
        <defs>
          <clipPath id={id + "-window"}>
            <rect x={left} y={top - 7} width={width} height={height + 14} />
          </clipPath>
        </defs>
        <g clipPath={`url(#${id}-window)`}>
          {shown.map(({ n, color, width, values }) => (
            <g key={n} data-grid={n}>
              <polyline
                points={values
                  .map((v, i) => x((i + 0.5) / n) + "," + y(v))
                  .join(" ")}
                stroke={color}
                strokeWidth={width}
                strokeLinejoin="round"
                fill="none"
              />
              {n === 10 &&
                values.map((v, i) => {
                  const xi = (i + 0.5) / n;
                  return (
                    <circle key={i} cx={x(xi)} cy={y(v)} r="4.6" fill={color}>
                      <title>{`x = ${decimal(xi)} · МКО = ${decimal(v)}`}</title>
                    </circle>
                  );
                })}
            </g>
          ))}
        </g>
        <path
          d={`M${left} ${y(100)}H${x(0.5)}V${y(0)}H${left + width}`}
          fill="none"
          stroke="black"
          strokeWidth="2.6"
          strokeDasharray="8 6"
        />
        <path
          d={`M${x(0.5)} ${y(50)}L277 153h18`}
          stroke="#142e41"
          strokeWidth="1.5"
          fill="none"
        />
        <circle
          cx={x(0.5)}
          cy={y(50)}
          r="5.5"
          fill="black"
          stroke="white"
          strokeWidth="1.7"
        />
        <text x="303" y="159" fontWeight="bold">
          φ = 50
        </text>

        <g transform="translate(15 360)">
          <path
            d="M0 0h36"
            stroke="black"
            strokeWidth="2.6"
            strokeDasharray="8 6"
          />
          <text x="45" y="6">
            Аналитика
          </text>
        </g>
        {shown.map(({ n, color, width }, i) => (
          <g
            key={n}
            transform={`translate(${i === 1 ? 15 : 231} ${i === 0 ? 360 : 393})`}
          >
            <path d="M0 0h36" stroke={color} strokeWidth={width} />
            {n === 10 && <circle cx="18" r="4.6" fill={color} />}
            <text x="45" y="6">
              МКО · {n} × {n}
            </text>
          </g>
        ))}
      </svg>
      <ChartDownloads id={id} csv={csv} />
    </article>
  );
}
