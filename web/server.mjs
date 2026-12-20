import { createServer } from "node:http";
import { readFile } from "node:fs/promises";
import { db, save } from "./db.mjs";
import { solve } from "./solver.ts";
const convergence = [8, 16, 32, 64].map((n) => {
  const { rmse, max } = solve(n, 0.005, 0.25);
  return { n, rmse, max };
});
createServer(async (req, res) => {
  const send = (data, status = 200, type = "application/json") => {
    res.writeHead(status, {
      "Content-Type": type,
      "Cache-Control": "no-store",
    });
    res.end(Buffer.isBuffer(data) ? data : JSON.stringify(data));
  };
  try {
    const path = req.url;
    if (req.method === "POST" && path === "/api") {
      if (req.headers["content-type"] !== "application/json")
        return send({}, 415);
      let body = "";
      for await (const part of req) {
        body += part;
        if (body.length > 1024) return send({}, 413);
      }
      try {
        const { n, dt, t } = JSON.parse(body);
        return send({ id: await save(n, dt, t) }, 201);
      } catch (e) {
        if (e instanceof SyntaxError || e.message.startsWith("Проверьте"))
          return send(
            { error: "Проверьте параметры. Время должно быть кратно шагу." },
            400,
          );
        throw e;
      }
    }
    if (req.method !== "GET") return send({}, 405);
    if (path === "/api") {
      const items = await db("experiments")
        .select("id", "created", "n", "dt", "t")
        .orderBy("id", "desc");
      const runs = await db("runs")
        .select("experiment", "status", "ms", "slot")
        .orderBy("slot");
      return send({ items, convergence, runs });
    }
    if (/^\/api\/\d+$/.test(path)) {
      const id = Number(path.slice(5));
      const exp = await db("experiments").where({ id }).first();
      if (!exp) return send({}, 404);
      return send({
        ...exp,
        runs: await db("runs").where({ experiment: id }).orderBy("slot"),
      });
    }
    if (path === "/")
      return send(
        await readFile("dist/index.html"),
        200,
        "text/html; charset=utf-8",
      );
    if (/^\/assets\/[\w-]+\.(js|css)$/.test(path))
      return send(
        await readFile("dist" + path),
        200,
        path.endsWith(".js") ? "text/javascript" : "text/css",
      );
    send({}, 404);
  } catch {
    send(
      { error: "Ошибка сервера. Проверьте сборку и подключение к БД." },
      500,
    );
  }
}).listen(3000, process.env.HOST || "127.0.0.1");
