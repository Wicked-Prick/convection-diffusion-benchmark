import { useRef, useState } from "react";
import { studyGrids } from "../cases";
import { request } from "../client";
import { StepChart } from "./StepChart";
import {
  measureStep,
  repeats,
  summaryCsv,
  type StepData,
  type StepRow,
} from "./step-study";
import { stepRequest } from "./step-protocol.mjs";

const fmt = (x: number, d = 2) => x.toFixed(d).replace(".", ",");
function save(name: string, body: string) {
  const a = document.createElement("a");
  a.href = URL.createObjectURL(
    new Blob([body], {
      type: name.endsWith(".csv")
        ? "text/csv;charset=utf-8"
        : "application/json",
    }),
  );
  a.download = name;
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 5000);
}
function Protocol() {
  const [n, setN] = useState(100);
  const direct = stepRequest(n, "direct"),
    assisted = stepRequest(n, "assisted");
  return (
    <details className="step-requests">
      <summary>Два режима DeepSeek · только план</summary>
      <p>
        Оба режима сравниваются по одним и тем же N центрам сечения. Новых
        ответов модели здесь нет. Просмотр и выгрузка не отправляют запросы.
      </p>
      <label>
        Сетка для плана
        <select value={n} onChange={(e) => setN(+e.target.value)}>
          {studyGrids.map((g) => (
            <option value={g} key={g}>
              {g} × {g}
            </option>
          ))}
        </select>
      </label>
      <p>
        <b>Прямой ответ.</b> Модель должна вернуть {n} чисел без доступа к
        решателю. Лимит — {direct.max_tokens} выходных токенов.
      </p>
      <p>
        <b>С решателем.</b> Вызов единственной функции обязателен. Сервер
        вычислит МКО на сетке {n} × {n} и выделит {n} значений. Это результат
        нашего решателя. Массив не возвращается модели. Лимит —{" "}
        {assisted.max_tokens} токенов.
      </p>
      <div className="bar">
        {(
          [
            ["direct", direct, "Прямой"],
            ["assisted", assisted, "С решателем"],
          ] as const
        ).map(([id, plan, label]) => (
          <button
            className="link"
            key={id}
            onClick={() =>
              save(
                "step-xx-" + n + "-" + id + ".json",
                JSON.stringify(plan, null, 2),
              )
            }
          >
            {label} · JSON
          </button>
        ))}
      </div>
    </details>
  );
}
export function StepStudy({ snapshot }: { snapshot?: StepData }) {
  const [study, setStudy] = useState(snapshot);
  const [active, setActive] = useState(0),
    [failure, fail] = useState(false);
  const lock = useRef(false);
  async function time() {
    if (lock.current) return;
    lock.current = true;
    fail(false);
    try {
      if (!__STATIC_DEMO__) {
        setActive(-1);
        setStudy({
          runtime: "Сервер · C++ PowerLaw",
          rows: await request("/measure/step"),
        });
      } else {
        const rows: StepRow[] = [];
        for (const n of studyGrids) {
          setActive(n);
          await new Promise((done) => setTimeout(done, 20));
          rows.push(measureStep(n).row);
        }
        setStudy({ runtime: "Этот браузер · TypeScript", rows });
      }
    } catch {
      fail(true);
    } finally {
      setActive(0);
      lock.current = false;
    }
  }
  return (
    <section className="step-study">
      <div className="bar">
        <h2>Семь сеток · сечение X–X</h2>
        <button onClick={time} disabled={active !== 0}>
          {active
            ? active === -1
              ? "Расчёт на сервере…"
              : "Сетка " + active + " × " + active + "…"
            : study
              ? __STATIC_DEMO__
                ? "Измерить на этом устройстве"
                : "Повторить замер C++"
              : "Рассчитать семь сеток"}
        </button>
      </div>
      <p>
        Слева входит поток с температурой 100, снизу — 0. При скорости (2, 2)
        фронт идёт по диагонали y = x. Профиль берём поперёк фронта от (0, 1) до
        (1, 0).
      </p>
      {!study && (
        <p>
          PowerLaw ·{" "}
          {__STATIC_DEMO__ ? "TypeScript в браузере" : "C++ на сервере"}. Будут
          рассчитаны полные поля от 10 × 10 до 1000 × 1000. Без запросов к
          модели.
        </p>
      )}
      {failure && (
        <p role="alert">
          Измерение не удалось. Проверьте доступность решателя.
        </p>
      )}
      {study && (
        <>
          <div className="study-columns">
            <StepChart profiles={study.rows} />
            <article className="study-summary">
              <h3>Ошибки и время МКО</h3>
              <table aria-label="Сравнение семи сеток">
                <thead>
                  <tr>
                    <th>N</th>
                    <th>
                      Поле
                      <br />
                      RMSE
                    </th>
                    <th>
                      Поле
                      <br />
                      макс.
                    </th>
                    <th>
                      X–X
                      <br />
                      RMSE
                    </th>
                    <th>
                      Ширина
                      <br />
                      по x
                    </th>
                    <th>
                      Время
                      <br />
                      мкс
                    </th>
                  </tr>
                </thead>
                <tbody>
                  {study.rows.map((r) => (
                    <tr key={r.n}>
                      <th>{r.n}</th>
                      <td>{fmt(r.field_rmse)}</td>
                      <td>{fmt(r.field_max)}</td>
                      <td>{fmt(r.xx_rmse)}</td>
                      <td>{fmt(r.width_x, 5)}</td>
                      <td>
                        {fmt(
                          1000 * r.median_ms,
                          r.median_ms < 0.01 ? 2 : r.median_ms < 1 ? 1 : 0,
                        )}
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
              <p>
                Один проход по N × N ячейкам после прогрева. Медиана {repeats}{" "}
                серий, без выделения памяти поля, аналитики, вывода и сети.
              </p>
              <small data-testid="step-runtime">{study.runtime}</small>
              <div className="bar">
                <button
                  className="link"
                  onClick={() => save("summary.csv", summaryCsv(study.rows))}
                >
                  Таблица CSV
                </button>
                <button
                  className="link"
                  onClick={() =>
                    save("study.json", JSON.stringify(study, null, 2))
                  }
                >
                  Замеры JSON
                </button>
                {snapshot && study !== snapshot && (
                  <button className="link" onClick={() => setStudy(snapshot)}>
                    Вернуть замеры Node.js
                  </button>
                )}
              </div>
            </article>
          </div>
          <p>
            <b>Фронт становится уже, а наибольшая ошибка растёт.</b> На мелкой
            сетке ближайшие центры ячеек подходят к разрыву быстрее, чем
            сужается зона размытия. За пределами этой зоны температура близка к
            точному решению.
          </p>
          <details>
            <summary>Метод и границы сравнения</summary>
            <p>
              При нулевой физической диффузии степенная схема Патанкара (Power
              Law) даёт противоточный поток. Температура в каждой ячейке равна
              среднему западного и южного значений. Начального поля для
              временного расчёта нет.
            </p>
            <p>
              Аналитика даёт 100 при y &gt; x и 0 при y &lt; x. При y = x
              принято 50. Все сетки чётные, поэтому в сечении центр не попадает
              на скачок. Чёрная точка обозначает соглашение. CSV графика
              включает все 1 880 точек семи профилей.
            </p>
            <p>
              Ширина по x равна x₁₀ − x₉₀. Пересечения с уровнями 90 и 10
              найдены линейной интерполяцией. Длина вдоль X–X больше в √2 раза.
            </p>
          </details>
        </>
      )}
      <Protocol />
    </section>
  );
}
