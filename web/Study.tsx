import { Plot } from "./charts";
import { fronts, times } from "./experiments";

function report(id: string, rows: Record<string, number>[]) {
  return {
    id,
    csv: [
      Object.keys(rows[0]).join(","),
      ...rows.map((r) => Object.values(r).join(",")),
    ].join("\r\n"),
  };
}
const f = (v: number, d: number) => v.toFixed(d).replace(".", ",");
export function Study({ step }: { step: boolean }) {
  const a = fronts(),
    b = times();
  const rows = step ? a : b;
  return (
    <>
      <h2>
        {step
          ? "Ширина фронта на сечении X–X"
          : "Ошибка МКО в три момента времени"}
      </h2>
      <p>Фиксированная серия · расчёт в браузере. DeepSeek не запускался.</p>
      <div className="charts">
        {step ? (
          <Plot
            title="Ширина фронта 90–10 по оси x"
            positions={a.map((r) => r.n)}
            labels={a.map((r) => "N=" + r.n)}
            lines={[
              ["МКО", a.map((r) => r.width_x)],
              ["Точный скачок", a.map((r) => r.exact_width)],
            ]}
            report={report("front-width", a)}
          />
        ) : (
          <Plot
            title="Ошибка МКО при N = 8 и Δt = 0,005"
            positions={b.map((r) => r.t)}
            labels={b.map((r) => "t=" + f(r.t, 2))}
            lines={[
              ["RMSE", b.map((r) => r.rmse)],
              ["max |Δφ|", b.map((r) => r.max)],
            ]}
            report={report("transport-times", b)}
          />
        )}
        <article>
          <h3>
            {step ? "Погрешность на X–X" : "Погрешность в 64 центрах ячеек"}
          </h3>
          <table>
            <thead>
              <tr>
                <th>{step ? "N" : "t"}</th>
                {step && <th>Δx</th>}
                <th>RMSE</th>
                <th>max |Δφ|</th>
              </tr>
            </thead>
            <tbody>
              {rows.map((r) =>
                "width_x" in r ? (
                  <tr key={r.n}>
                    <td>{r.n}</td>
                    <td>{f(r.width_x, 5)}</td>
                    <td>{f(r.section_rmse, 3)}</td>
                    <td>{f(r.section_max, 3)}</td>
                  </tr>
                ) : (
                  <tr key={r.t}>
                    <td>{f(r.t, 2)}</td>
                    <td>{f(r.rmse, 8)}</td>
                    <td>{f(r.max, 8)}</td>
                  </tr>
                ),
              )}
            </tbody>
          </table>
          {step ? (
            <>
              <p>
                На линии y = 1 − x находим x₉₀ и x₁₀ линейной интерполяцией
                между соседними центрами. Ширина Δx = x₁₀ − x₉₀. Вдоль самой
                диагонали расстояние равно √2 Δx. Для точного скачка обе ширины
                равны нулю.
              </p>
              <p>
                Фронт сужается, а сеточная норма L∞ растёт. При сгущении
                ближайшие центры оказываются ближе к разрыву, где ошибка
                особенно велика.
              </p>
            </>
          ) : (
            <p>
              Сравнение с точным решением в центрах сетки 8 × 8 при постоянном
              шаге Δt = 0,005. Моменты времени соответствуют плану будущего
              сравнения с моделью.
            </p>
          )}
        </article>
      </div>
    </>
  );
}
