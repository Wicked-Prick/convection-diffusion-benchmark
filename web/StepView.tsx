import { ChartDownloads } from "./ChartDownloads";
import { stepGrids } from "./cases";
import type { solveStep } from "./step";
import { stepPlan } from "./step-plan";

export function StepPlan({ n }: { n: number }) {
  return (
    <article>
      <h2>План DeepSeek · без отправки</h2>
      <p>
        Установившаяся конвекция · {n} × {n}. Предпросмотр строится в браузере.
        Для этой задачи нет сетевого запуска, ответов модели и резервирования
        слотов.
      </p>
      <p>
        Координаты совпадают с центрами ячеек выбранной сетки. Перед реальной
        серией нужно отдельно проверить лимит ответа для {n * n} чисел. Девять
        слотов относятся только к § 3.2.
      </p>
      <pre className="plan">{JSON.stringify(stepPlan(n), null, 2)}</pre>
    </article>
  );
}

const palette = ["#b5430d", "#6745a6", "#007266", "#1673c4"];
// Each curve uses its own grid centres. Do not interpolate onto a shared grid.
export type Profiles = ReturnType<typeof solveStep>["section"][];
export function StepProfile({ profiles }: { profiles: Profiles }) {
  const csv = [
    "n,x,y,phi_upwind,phi_exact",
    ...profiles.flatMap((section) =>
      section.map((p) =>
        [section.length, p.x, p.y, p.numerical, p.exact].join(","),
      ),
    ),
  ].join("\r\n");

  const x = (v: number) => 60 + 660 * v;
  const y = (v: number) => 318 - 2.6 * v;
  return (
    <article className="profile-section">
      <svg
        id="step-profile"
        role="img"
        aria-label="Сечение X–X. Аналитическая ступенька и четыре решения МКО"
        viewBox="0 0 760 414"
        style={{ font: "17px Arial, sans-serif", fill: "#193746" }}
      >
        <rect width="760" height="414" fill="white" />
        <text
          x="380"
          y="28"
          textAnchor="middle"
          fontSize="21"
          fontWeight="bold"
        >
          Сечение X–X при y = 1 − x
        </text>
        {[0, 25, 50, 75, 100].map((v) => (
          <g key={v}>
            <path d={"M60 " + y(v) + "h660"} stroke="#d5dfdf" />
            <text x="49" y={y(v) + 5} textAnchor="end">
              {v}
            </text>
          </g>
        ))}
        {[0, 0.25, 0.5, 0.75, 1].map((v) => (
          <g key={v}>
            <path d={"M" + x(v) + " 58v260"} stroke="#d5dfdf" />
            <text x={x(v)} y="345" textAnchor="middle">
              {v.toLocaleString("ru")}
            </text>
          </g>
        ))}
        <text x="17" y="45" fontSize="20">
          φ
        </text>
        <text x="744" y="345" fontSize="20">
          x
        </text>
        {profiles.map((section, i) => (
          <g key={section.length} data-grid={section.length}>
            <polyline
              points={section
                .map((p) => x(p.x) + "," + y(p.numerical))
                .join(" ")}
              fill="none"
              stroke={palette[i]}
              strokeWidth="3"
              strokeLinejoin="round"
            />
            {section.map((p) => (
              <circle
                key={p.x}
                cx={x(p.x)}
                cy={y(p.numerical)}
                r={[4, 3.4, 2.6, 2][i]}
                fill={palette[i]}
              >
                <title>
                  N = {section.length} · x = {p.x} · y = {p.y} · МКО{" "}
                  {p.numerical.toPrecision(5)} · точное {p.exact}
                </title>
              </circle>
            ))}
          </g>
        ))}
        <path
          d="M60 58H390V318H720"
          fill="none"
          stroke="#17212e"
          strokeWidth="2.8"
          strokeDasharray="8 6"
        />
        <circle
          cx={x(0.5)}
          cy={y(50)}
          r="5"
          stroke="white"
          strokeWidth="1.5"
          fill="#17212e"
        >
          <title>На разрыве принято φ = 50</title>
        </circle>
        <path
          d="M38 382h39"
          stroke="#17212e"
          strokeWidth="3"
          strokeDasharray="8 6"
        />
        <text x="87" y="388">
          Точное решение
        </text>
        {stepGrids.map((n, i) => (
          <g key={n} transform={"translate(" + (248 + i * 124) + " 382)"}>
            <path d="M0 0h34" stroke={palette[i]} strokeWidth="3" />
            <circle cx="17" r="4" fill={palette[i]} />
            <text x="42" y="6">
              N = {n}
            </text>
          </g>
        ))}
      </svg>
      <ChartDownloads id="step-profile" csv={csv} />
      <details>
        <summary>Почему фронт размыт</summary>
        <p>
          Поток направлен вдоль y = x. Пунктир на численном поле показывает
          сечение от (0, 1) до (1, 0). Оно пересекает фронт при x = 0,5. Точки
          МКО лежат в центрах ячеек каждой сетки.
        </p>
        <p>
          При равных входных расходах МКО даёт среднее западного и южного
          значений. Возникает схемная диффузия. Физическая диффузия равна нулю.
        </p>
        <p>
          Ошибки вычислены по всем центрам ячеек. Вблизи разрыва максимум может
          расти при уменьшении RMSE.
        </p>
      </details>
    </article>
  );
}
