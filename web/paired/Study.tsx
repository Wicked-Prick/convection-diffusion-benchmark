import { useState, useRef, useEffect } from "react";
import { request, type Mode } from "../client";
import { measure, fieldCsv, type Row } from "./numerics";
import { plan, ids, slots, version, inputReserve } from "./plan.mjs";
import { Profile } from "./Plot";
type Run = {
  id: string;
  mode: Mode;
  status: string;
  http?: number;
  ms?: number;
  response_ms?: number;
  actual_count?: number;
  finish_reason?: string;
  usd?: number;
  values?: number[];
  usage?: {
    input: number;
    output: number;
    total: number;
    hit: number | null;
    miss: number | null;
  };
  diagnostic?: { category: string; observed?: number; expected: number };
  metrics?: { exact: { rmse: number; max: number } };
};
type Snapshot = { rows: Row[]; runs: Run[]; node: string; cpu: string };
const title = (id: string) => {
  const { task, n } = plan(id);
  return (task === "step" ? "§ 3.1" : "§ 3.2") + " · " + n + "×" + n;
};
const num = (v?: number) =>
  v == null ? "" : v.toPrecision(4).replace(".", ",");
function save(text: string, file: string) {
  const a = document.createElement("a");
  a.download = file;
  a.href = URL.createObjectURL(
    new Blob([text], {
      type: file.endsWith(".csv")
        ? "text/csv;charset=utf-8"
        : "application/json",
    }),
  );
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 5000);
}
export function Study({
  snapshot,
  online,
}: {
  snapshot?: Snapshot;
  online: boolean;
}) {
  const [rows, setRows] = useState<Row[]>(snapshot?.rows ?? []),
    [runs, setRuns] = useState<Run[]>(snapshot?.runs ?? []),
    [mode, setMode] = useState<Mode>("off"),
    [note, setNote] = useState(""),
    [busy, lock] = useState(false),
    [blocked, setBlocked] = useState(""),
    [slot, choose] = useState(slots[0]),
    [ready, arm] = useState(false),
    [device, deviceSet] = useState(false);
  const guard = useRef(false);
  const live = (id: string) =>
    runs.find((r) => r.id === id && r.mode === "live");
  const values = (id: string) => {
    const r = live(id);
    return r?.status === "valid" ? r.values : undefined;
  };
  const reserved = runs.find((r) => r.id === slot);
  const pending = runs.some((r) => r.status === "pending");
  const cap = plan(slot).request.max_tokens,
    usd = (inputReserve * 300 + cap * 1200) / 1e9;
  async function action(cb: () => Promise<void>) {
    if (guard.current) return;
    guard.current = true;
    lock(true);
    setNote("");
    try {
      await cb();
    } catch (e) {
      setNote(
        (e instanceof Error ? e.message : "Ошибка") +
          ". Проверьте историю перед продолжением.",
      );
      arm(false);
    } finally {
      lock(false);
      guard.current = false;
    }
  }
  async function refresh() {
    arm(false);
    const data = await request("/paired");
    setRuns(data.runs);
    setMode(data.mode);
    setBlocked(
      data.mode === "live" && data.budget?.allowed !== true
        ? data.budget?.reason === "mock_required"
          ? "Сначала нужны успешные проверки всех пяти сеток в режиме paired-mock."
          : "Запуск заблокирован до проверки статуса и расхода. Обновите статус."
        : "",
    );
  }
  useEffect(() => {
    if (online) void action(refresh);
  }, [online]);
  function launch() {
    if (blocked || !ready || reserved || pending || mode === "off" || !online)
      return;
    if (
      !confirm(
        title(slot) +
          " · " +
          (mode === "live"
            ? "Один платный запрос deepseek-flash, до " +
              cap +
              " выходных токенов"
            : "Одна локальная проверка без API") +
          ". Повтор недоступен. Продолжить?",
      )
    )
      return;
    void action(async () => {
      arm(false);
      await request(
        "/paired/" + slot,
        { confirm: [mode, version, slot].join("-") },
        true,
      );
      await refresh();
    });
  }
  return (
    <section className="paired">
      <h1>Сравнение полных полей</h1>
      <p>
        PowerLaw — степенная схема Патанкара на основе метода конечных объёмов.
        В § 3.1 при нулевой диффузии она даёт противоточный поток. В § 3.2
        используем неявный Эйлер, t = 0,05 и Δt = 0,005.
      </p>
      <p>
        Сравниваем все центры ячеек с аналитикой. Для ступеньки на диагонали
        принято 50. Время PowerLaw — медиана 15 серий после прогрева, включая
        выделение памяти. Время API включает получение ответа, проверку и
        сравнение принятого поля.
      </p>
      <div className="bar">
        <button
          disabled={busy}
          onClick={() =>
            action(async () => {
              await new Promise((r) => setTimeout(r, 40));
              setRows(
                __STATIC_DEMO__
                  ? ids.map(measure)
                  : await request("/measure/paired"),
              );
              deviceSet(true);
            })
          }
        >
          {busy
            ? "Подождите…"
            : rows.length
              ? __STATIC_DEMO__
                ? "Измерить на этом устройстве"
                : "Повторить замер C++"
              : "Рассчитать шесть полей"}
        </button>
        {snapshot && device && (
          <button
            className="link"
            onClick={() => {
              setRows(snapshot.rows);
              deviceSet(false);
            }}
          >
            Вернуть замеры Node.js
          </button>
        )}
      </div>
      {rows.length > 0 && (
        <>
          <p>
            {device
              ? __STATIC_DEMO__
                ? "Замер в браузере · TypeScript"
                : "Сервер · C++ PowerLaw"
              : snapshot?.node + " · " + snapshot?.cpu}
            . Нажмите на сетку для загрузки CSV. Пустые ячейки означают
            отсутствие измерения.
          </p>
          <div className="pair-table">
            <table>
              <thead>
                <tr>
                  {[
                    "Задача · CSV",
                    "PowerLaw, мс",
                    "RMSE",
                    "Макс.",
                    "API, мс",
                    "Вход / выход / всего",
                    "USD¹",
                    "Статус API",
                  ].map((s) => (
                    <th key={s}>{s}</th>
                  ))}
                </tr>
              </thead>
              <tbody>
                {rows.map((r) => {
                  const a = live(r.id),
                    u = a?.usage;
                  return (
                    <tr key={r.id}>
                      <td>
                        <button
                          className="link"
                          onClick={() =>
                            save(fieldCsv(r, values(r.id)), r.id + ".csv")
                          }
                        >
                          {title(r.id)}
                        </button>
                      </td>
                      <td data-col="PowerLaw, мс">{num(r.median_ms)}</td>
                      <td data-col="RMSE">{num(r.rmse)}</td>
                      <td data-col="Макс.">{num(r.max)}</td>
                      <td data-col="API, мс">{num(a?.ms)}</td>
                      <td data-col="Вход / выход / всего">
                        {u && [u.input, u.output, u.total].join(" / ")}
                      </td>
                      <td data-col="USD¹">
                        {a?.usd != null && String(a.usd).replace(".", ",")}
                      </td>
                      <td data-col="Статус API">
                        {a && [a.http, a.status].join(" ")}
                      </td>
                    </tr>
                  );
                })}
              </tbody>
            </table>
          </div>
          <small>
            ¹ Оценка по тарифу deepseek-flash от 21.12.2026. При неизвестной
            доле кэша весь вход учтён по цене промаха. Ошибки в таблице
            относятся к PowerLaw.
          </small>
          {runs
            .filter((r) => r.mode === "live" && r.metrics)
            .map((r) => (
              <p key={r.id}>
                {title(r.id)} · DeepSeek Flash (deepseek-flash), прямой ответ.
                По всему полю RMSE {num(r.metrics?.exact.rmse)}, максимум{" "}
                {num(r.metrics?.exact.max)}. Вход из кэша / без кэша —{" "}
                {r.usage?.hit ?? "?"} / {r.usage?.miss ?? "?"}.
              </p>
            ))}
          <h2>§ 3.1 · Перенос ступеньки</h2>
          <p>
            Смотрим от верхнего левого угла к нижнему правому. На мелкой сетке
            переход между уровнями 100 и 0 становится уже.
          </p>
          <Profile rows={rows.slice(0, 3)} model={values} />
          <h2>§ 3.2 · Конвекция и диффузия</h2>
          <p>
            В том же сечении профили почти совпадают. Для наглядности показана
            знаковая разность с аналитикой, увеличенная в 1000 раз.
          </p>
          <Profile rows={rows.slice(3)} model={values} />
        </>
      )}
      {note && <p role="alert">{note}</p>}
      {online && mode !== "off" && (
        <article>
          <h2>
            Прямой ответ ·{" "}
            {mode === "mock"
              ? "Заглушка без API"
              : "Платный режим deepseek-flash"}
          </h2>
          <p>
            Один запрос на сетку без инструментов. § 3.2 на 8×8 уже получен в
            прошлом опыте и закрыт для запуска. Открытие страницы и обновление
            статуса ничего не отправляют модели.
          </p>
          <label>
            Задача и сетка
            <select
              data-testid="pair-select"
              value={slot}
              disabled={busy}
              onChange={(e) => {
                choose(e.target.value);
                arm(false);
                setNote("");
              }}
            >
              {slots.map((id) => (
                <option key={id} value={id}>
                  {title(id)}
                </option>
              ))}
            </select>
          </label>
          <p>
            До {cap} токенов на выходе. Оценка до {usd.toFixed(7)} USD при{" "}
            {inputReserve} входных токенах без кэша в пиковые часы. Тайм-аут 600
            с. Повтор заблокирован при любом исходе.
          </p>
          <div className="bar">
            <button
              disabled={busy || !!reserved || pending}
              onClick={() =>
                action(async () => {
                  await request(
                    "/origin-check",
                    { pageOrigin: location.origin },
                    true,
                  );
                  arm(true);
                  setNote("Источник подтверждён");
                })
              }
            >
              Проверить источник без запуска
            </button>
            <button
              data-testid="pair-launch"
              disabled={!!blocked || busy || !ready || !!reserved || pending}
              onClick={launch}
            >
              {mode === "mock" ? "Проверить формат" : "Отправить один запрос"}
            </button>
            <button
              className="link"
              disabled={busy}
              onClick={() => action(refresh)}
            >
              Обновить статус
            </button>
          </div>
          {blocked && <p role="alert">{blocked}</p>}
          <button
            className="link"
            onClick={() =>
              save(
                JSON.stringify(plan(slot).request, null, 2),
                slot + "-plan.json",
              )
            }
          >
            План запроса JSON
          </button>
          {runs.map((r) => (
            <p key={r.id} data-testid={"run-" + r.id}>
              {title(r.id)} · {r.mode} · {r.status}{" "}
              {r.diagnostic &&
                "· " +
                  r.diagnostic.category +
                  " · чисел " +
                  (r.actual_count ?? "?") +
                  " из " +
                  r.diagnostic.expected}{" "}
              {r.mode === "live" && r.ms != null && (
                <span>
                  · {r.finish_reason ?? "?"} · с проверкой {num(r.ms)} мс{" "}
                  {r.response_ms != null &&
                    "· до получения тела " + num(r.response_ms) + " мс "}
                  {r.usage &&
                    "· вход / выход / всего " +
                      [r.usage.input, r.usage.output, r.usage.total].join(
                        " / ",
                      )}{" "}
                  {r.usd != null &&
                    "· оценка " + r.usd.toFixed(8) + " USD"}{" "}
                </span>
              )}
              ·{" "}
              <a download href={"/api/paired/" + r.id}>
                JSON
              </a>
            </p>
          ))}
        </article>
      )}
    </section>
  );
}
