// Optional portable numerical viewer. Keep all credentials and run records out.
import { readFileSync, writeFileSync } from "node:fs";
import { fields, protocol } from "./field-reference.mjs";
const source = readFileSync(
  new URL("../dist-static/index.html", import.meta.url),
  "utf8",
);
const json = JSON.stringify({
  mode: "off",
  protocol,
  fields: fields(),
  runs: [],
  archive: [],
  valuesArchive: [],
}).replaceAll("<", "\\u003c");
const offline =
  "<meta http-equiv=\"Content-Security-Policy\" content=\"connect-src 'none'; frame-src 'none'; object-src 'none'; base-uri 'none'\"><script type=\"application/json\" id=\"offline-study\">" +
  json +
  "</script>";
const html = '<html lang="ru">';
if (!source.includes(html)) throw Error("Unexpected index");
writeFileSync(
  process.argv[2] || "dist/hotspot.html",
  source.replace(html, html + '<meta charset="utf-8">' + offline),
);
