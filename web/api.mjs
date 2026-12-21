import { slots, version as pairedVersion } from "./paired/plan.mjs";
import {
  pairedBudget,
  pairedRun,
  pairedRuns,
  reservePaired,
} from "./paired/runs.mjs";
import { hotspotPage, hotspotRun, exportValues } from "./hotspot/runs.mjs";
import { fields, protocol } from "./hotspot/field-reference.mjs";
import { reserveField, fieldRun, fieldRuns } from "./hotspot/field-runs.mjs";
import { reference } from "./hotspot/reference.mjs";
import { STEP, TRANSPORT, stepGrids } from "./cases.ts";
import { createProtection } from "./csrf.mjs";
import {
  sampleIds,
  samplePage,
  attemptSample,
  loadProfiles,
} from "./samples.mjs";
import { attempt } from "./series.mjs";
import { createServer } from "node:http";
import { readFile } from "node:fs/promises";
import { historyView, nativeView } from "./history.mjs";
import { save, saveStep } from "./db.mjs";
import {
  compute,
  calculateStep,
  calculate,
  SolverError,
} from "./native/run.mjs";

// Only fixed previews are cached. Rejected calculations never poison the cache.
const cache = new Map();
function cached(key, make) {
  if (!cache.has(key))
    cache.set(
      key,
      make().catch((error) => {
        cache.delete(key);
        throw error;
      }),
    );
  return cache.get(key);
}
async function previews(caseId) {
  if (caseId === TRANSPORT)
    return { preview: await calculate(16, 0.005, 0.25) };
  const rows = [];
  for (const size of stepGrids) rows.push(await calculateStep(size));
  return { preview: rows[0], profiles: rows.map((row) => row.section) };
}
const pageSize = 10;
class InputError extends Error {
  constructor(status, message) {
    super(message);
    this.status = status;
  }
}
const cloud = process.env.HYDRO_ORIGIN;
if (
  cloud !== undefined &&
  !/^https:\/\/[a-z0-9-]+-3000\.app\.github\.dev$/.test(cloud)
)
  throw Error("Invalid Codespaces origin");

async function readJson(req) {
  if (
    req.headers["content-type"]?.split(";")[0].trim().toLowerCase() !==
    "application/json"
  )
    throw new InputError(415, "Требуется JSON");
  const chunks = [];
  let size = 0;
  for await (const part of req) {
    size += part.length;
    if (size > 1024) throw new InputError(413, "Слишком большой запрос");
    chunks.push(part);
  }
  let data;
  try {
    data = JSON.parse(Buffer.concat(chunks).toString());
  } catch {}
  if (!data || typeof data !== "object" || Array.isArray(data))
    throw new InputError(400, "Проверьте поля запроса");
  return data;
}

function checkLocalOrigin(req) {
  if (
    req.headers.origin &&
    !["https://" + req.headers.host, "http://" + req.headers.host].includes(
      req.headers.origin,
    )
  )
    throw new InputError(403, "Другой источник запроса");
}

async function input(req, shapes) {
  const data = await readJson(req);
  // Missing case_id retains the original §3.2 HTTP contract.
  const { case_id = TRANSPORT, ...fields } = data;
  if (typeof case_id !== "string" || !Object.hasOwn(shapes, case_id))
    throw new InputError(400, "Проверьте тип задачи");
  const required = shapes[case_id];
  if (
    Object.keys(fields).length !== required.length ||
    required.some((k) => !Object.hasOwn(fields, k))
  )
    throw new InputError(400, "Проверьте параметры задачи");
  return { ...data, case_id };
}
export function createApp(db, provider = { mode: "off" }) {
  const tunnel = process.env.HYDRO_PRIVATE_TUNNEL === "1";
  if (tunnel && !cloud) throw Error("Missing Codespaces origin");
  const samples = process.env.HYDRO_SAMPLES === "1";
  if (
    samples &&
    (!cloud || !tunnel || !["mock", "live"].includes(provider.mode))
  )
    throw Error("Sample mode requires the private Codespaces deployment");
  const hotspot = process.env.HYDRO_HOTSPOT === "1";
  if (
    hotspot &&
    (samples || !cloud || !tunnel || !["mock", "live"].includes(provider.mode))
  )
    throw Error(
      "Hotspot mode requires an isolated private Codespaces deployment",
    );
  const paired = process.env.HYDRO_PAIRED === "1";
  if (
    paired &&
    (samples ||
      hotspot ||
      !cloud ||
      !tunnel ||
      !["mock", "live"].includes(provider.mode))
  )
    throw Error(
      "Paired mode requires an isolated private Codespaces deployment",
    );
  if (hotspot) {
    reference();
    fields();
  }
  const profiles = samples ? loadProfiles() : null;
  const protection =
    cloud && createProtection(cloud, tunnel, Date.now, paired ? slots : []);
  return createServer(async (req, res) => {
    const send = (
      data,
      status = 200,
      type = "application/json; charset=utf-8",
    ) => {
      res.writeHead(status, {
        "Content-Type": type,
        "Cache-Control": "no-store",
        "X-Content-Type-Options": "nosniff",
        "Cross-Origin-Resource-Policy": "same-origin",
        "Content-Security-Policy":
          "frame-ancestors 'none'; connect-src 'self'; base-uri 'none'",
      });
      res.end(Buffer.isBuffer(data) ? data : JSON.stringify(data));
    };
    try {
      const url = new URL(req.url, "http://localhost");
      const path = url.pathname;
      const requestedCase = url.searchParams.get("case_id");
      if (
        requestedCase !== null &&
        (req.method !== "GET" ||
          ![STEP, TRANSPORT].includes(requestedCase) ||
          url.searchParams.getAll("case_id").length !== 1)
      )
        throw new InputError(400, "Проверьте тип задачи");
      if (req.method === "POST") {
        if (!protection) checkLocalOrigin(req);
        else {
          if (!protection.sameSite(req.headers))
            throw new InputError(
              403,
              "Не подтверждён источник. Откройте порт 3000 в отдельной вкладке и проверьте Sec-Fetch-Site и Origin",
            );
          if (path === "/api/session") {
            const data = await readJson(req);
            if (data.pageOrigin !== cloud)
              throw new InputError(
                403,
                "Адрес вкладки отличается от настроенного. Откройте приватный порт 3000 через Ports → Open in Browser",
              );
            const issued = protection.issue(req.headers.cookie, data.action);
            if (!issued)
              throw new InputError(403, "Не удалось подготовить действие");
            if (issued.setCookie) res.setHeader("Set-Cookie", issued.setCookie);
            return send({ token: issued.token });
          }
          if (!protection.consume(req.headers, path))
            throw new InputError(
              403,
              "Защищённая сессия не подтверждена. Проверьте cookie и обновите страницу",
            );
        }
      }
      if (cloud && req.method === "POST" && path === "/api/origin-check") {
        const data = await readJson(req);
        if (data.pageOrigin !== cloud)
          throw new InputError(
            403,
            "Адрес вкладки отличается от настроенного. Откройте приватный порт 3000 через Ports → Open in Browser",
          );
        return send({ ok: true });
      }
      if (path === "/api/paired" || path.startsWith("/api/paired/")) {
        if (url.search) throw new InputError(400, "Лишние параметры");
        const mode = paired ? provider.mode : "off";
        if (req.method === "GET" && path === "/api/paired")
          return send({
            mode,
            runs: paired ? await pairedRuns(db, mode) : [],
            budget: mode === "live" ? await pairedBudget(db) : null,
          });
        if (!paired) throw new InputError(403, "Сравнение полей отключено");
        const id = path.slice("/api/paired/".length);
        if (!slots.includes(id)) return send({}, 404);
        if (req.method === "GET") {
          const row = await pairedRun(db, mode, id);
          if (!row) return send({}, 404);
          res.setHeader(
            "Content-Disposition",
            'attachment; filename="' +
              [pairedVersion, mode, id].join("-") +
              '.json"',
          );
          return send(row);
        }
        if (req.method !== "POST") return send({}, 405);
        const data = await readJson(req);
        if (Object.keys(data).length !== 1 || !Object.hasOwn(data, "confirm"))
          throw new InputError(400, "Проверьте поля запроса");
        if (data.confirm !== [mode, pairedVersion, id].join("-"))
          throw new InputError(409, "Подтвердите режим, задачу и сетку");
        const job = await reservePaired(db, provider, id);
        if (!job)
          throw new InputError(
            409,
            "Слот занят или серия заблокирована. Проверьте пять пробных запусков, историю и расход.",
          );
        if (mode === "mock") return send(await job.completion, 201);
        job.completion.catch(() =>
          console.error("Paired audit incomplete. Reservation retained."),
        );
        return send(
          { mode, id, protocol: pairedVersion, status: "pending" },
          202,
        );
      }
      if (req.method === "GET" && path === "/api/hotspot") {
        const {
          mode,
          runs: valuesArchive,
          archive,
        } = hotspot
          ? await hotspotPage(db, provider.mode)
          : { mode: "off", runs: [], archive: [] };
        const runs = hotspot ? await fieldRuns(db, mode) : [];
        return send({
          mode,
          protocol,
          fields: fields(),
          runs,
          archive,
          valuesArchive,
        });
      }
      // Only retrieval is supported for the two generations of 16-point runs.
      const old = /^\/api\/hotspot\/(values-v2\/)?(direct|assisted)$/.exec(
        path,
      );
      const full =
        /^\/api\/hotspot\/fields-v3\/(16|32|64)\/(direct|assisted)$/.exec(path);
      if (old || full) {
        if (!hotspot)
          throw new InputError(403, "Запуски третьего опыта отключены");
        if (url.search) throw new InputError(400, "Лишние параметры");
        const arm = (old || full)[2],
          n = full ? Number(full[1]) : null;
        const { mode } = provider;
        if (req.method === "GET") {
          const row = full
            ? await fieldRun(db, mode, arm, n)
            : await hotspotRun(db, mode, arm, !old[1]);
          if (!row) return send({}, 404);
          const version = full
            ? protocol + "-n" + n + "-"
            : old[1]
              ? "values-v2-"
              : "";
          res.setHeader(
            "Content-Disposition",
            'attachment; filename="hotspot-v1-' +
              version +
              mode +
              "-" +
              arm +
              '.json"',
          );
          if (full) return send(row);
          return send(
            old[1]
              ? exportValues(row, reference())
              : {
                  ...row,
                  case_id: reference().case_id,
                  scope: "16 fixed points",
                },
          );
        }
        if (req.method === "POST") {
          if (!full)
            throw new InputError(403, "Архив доступен только для чтения");
          const data = await readJson(req);
          if (Object.keys(data).length !== 1 || !Object.hasOwn(data, "confirm"))
            throw new InputError(400, "Проверьте поля запроса");
          if (
            data.confirm !==
            [mode, reference().case_id, protocol, n, arm].join("-")
          )
            throw new InputError(
              409,
              "Подтвердите режим, сетку и способ решения",
            );
          const job = await reserveField(db, provider, arm, n);
          if (!job)
            throw new InputError(409, "Попытка уже занята. Обновите историю.");
          if (mode === "mock") return send(await job.completion, 201);
          // A long direct reply must not rely on the lifetime of a proxy connection.
          // On an uncertain DB outcome retain the original reservation. Never resend.
          job.completion.catch(() =>
            console.error("Field audit incomplete. Reservation retained."),
          );
          return send({ mode, kind: arm, n, protocol, status: "pending" }, 202);
        }
      }
      if (req.method === "POST" && path === "/api") {
        const { n, dt, t, case_id } = await input(req, {
          [TRANSPORT]: ["n", "dt", "t"],
          [STEP]: ["n"],
        });
        const id =
          case_id === STEP ? await saveStep(db, n) : await save(db, n, dt, t);
        return send({ id }, 201);
      }
      if (
        samples &&
        req.method === "GET" &&
        path === "/api/samples" &&
        requestedCase
      )
        return send(await samplePage(db, provider.mode, requestedCase));
      if (samples && req.method === "GET" && path.startsWith("/api/samples/")) {
        const sample_id = path.slice("/api/samples/".length);
        if (!sampleIds.includes(sample_id)) return send({}, 404);
        const row = await db("sample_runs")
          .where({ mode: provider.mode, sample_id })
          .first();
        if (!row) return send({}, 404);
        res.setHeader(
          "Content-Disposition",
          'attachment; filename="' + sample_id + '.json"',
        );
        return send({ ...row, scope: "Выборка, не полное поле" });
      }
      if (req.method === "POST" && path === "/api/samples") {
        if (!samples) throw new InputError(403, "Выборочные опыты отключены");
        const data = await readJson(req);
        const { sample_id, confirm } = data;
        if (Object.keys(data).length !== 2 || !sampleIds.includes(sample_id))
          throw new InputError(400, "Проверьте идентификатор выборки");
        if (confirm !== provider.mode + "-" + sample_id)
          throw new InputError(409, "Подтвердите режим и выборку");
        const row = await attemptSample(db, provider, sample_id, profiles);
        if (!row) throw new InputError(409, "Эта попытка уже занята");
        return send(row, 201);
      }
      if (req.method === "POST" && path === "/api/runs") {
        if (samples || hotspot || paired)
          throw new InputError(403, "Прежняя серия отключена в этом режиме");
        const { slot, confirm } = await input(req, {
          [TRANSPORT]: ["slot", "confirm"],
        });
        if (!Number.isInteger(slot) || slot < 1 || slot > 9)
          throw new InputError(400, "Недопустимый слот");
        if (provider.mode === "off")
          throw new InputError(403, "Запуск отключён");
        if (
          provider.mode === "live" &&
          !cloud &&
          (!/^(localhost|127\.0\.0\.1|\[::1\])(:\d+)?$/.test(
            req.headers.host,
          ) ||
            req.headers.origin !== "http://" + req.headers.host)
        )
          throw new InputError(
            403,
            "Для платного запуска откройте локальный стенд",
          );
        if (confirm !== provider.mode + "-" + slot)
          throw new InputError(409, "Подтвердите текущий режим и слот");
        const result = await attempt(db, provider, slot);
        if (!result)
          throw new InputError(
            409,
            "Слот уже зарезервирован. Обновите список.",
          );
        return send(result, 201);
      }
      if (req.method !== "GET") return send({}, 405);
      if (path === "/api/preview" && requestedCase) {
        const { preview, profiles } = await cached(requestedCase, () =>
          previews(requestedCase),
        );
        return send({
          preview: nativeView({ case_id: requestedCase, ...preview }, preview),
          profiles,
        });
      }
      if (path === "/api/measure/step")
        return send(await compute({ kind: "series" }));
      if (path === "/api/measure/paired")
        return send(await compute({ kind: "paired" }));
      if (path === "/api/health") {
        await db.raw("select 1");
        return send({ ok: true });
      }
      if (path === "/api") {
        const case_id = requestedCase ?? TRANSPORT;
        const value = url.searchParams.get("page") ?? "1";
        if (!/^[1-9]\d{0,8}$/.test(value))
          throw new InputError(400, "Неверная страница");
        const page = Number(value);
        const [items, count, runs] = await Promise.all([
          db("experiments")
            .where({ case_id })
            .select("id", "created", "n", "dt", "t", "case_id")
            .orderBy("id", "desc")
            .limit(pageSize)
            .offset((page - 1) * pageSize),
          db("experiments").where({ case_id }).count("* as total").first(),
          paired
            ? []
            : db("runs")
                .where({ case_id })
                .select(
                  "experiment",
                  "status",
                  "ms",
                  "slot",
                  "mode",
                  "created",
                  "http",
                )
                .orderBy("slot"),
        ]);
        return send({
          page,
          pageSize,
          total: Number(count.total),
          items,
          case_id,
          convergence:
            case_id === STEP
              ? []
              : await cached("convergence", () =>
                  compute({ kind: "convergence" }),
                ),
          codespaces: Boolean(cloud),
          sampleMode: samples ? provider.mode : "off",
          pairedMode: paired ? provider.mode : "off",
          mode:
            samples || hotspot || paired || case_id === STEP
              ? "off"
              : provider.mode,
          runs,
        });
      }
      if (/^\/api\/[1-9]\d{0,9}$/.test(path)) {
        const id = Number(path.slice(5));
        const exp =
          id <= 2147483647 && (await db("experiments").where({ id }).first());
        if (!exp || (requestedCase && exp.case_id !== requestedCase))
          return send({ error: "Расчёт не найден" }, 404);
        const runs = paired
          ? []
          : await db("runs").where({ experiment: id }).orderBy("slot");
        return send(
          url.searchParams.get("format") === "field-v1"
            ? historyView(exp, runs)
            : { ...exp, runs },
        );
      }
      if (path === "/")
        return send(
          await readFile(new URL("./dist/index.html", import.meta.url)),
          200,
          "text/html; charset=utf-8",
        );
      return send({}, 404);
    } catch (e) {
      if (e instanceof SolverError) return send({ error: e.message }, 503);
      if (e instanceof InputError) return send({ error: e.message }, e.status);
      if (e instanceof RangeError && e.message.startsWith("Проверьте"))
        return send({ error: e.message }, 400);
      return send(
        { error: "Сервер недоступен. Проверьте сборку и подключение к БД." },
        500,
      );
    }
  });
}
