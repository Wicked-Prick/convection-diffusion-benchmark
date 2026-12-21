// Embed the Node timing snapshot into the same single-file build as the UI.
import { readFileSync, writeFileSync } from "node:fs";
import { join } from "node:path";
import { studyGrids } from "../step.ts";
if (process.argv.length !== 3)
  throw Error("node refinement/offline-step.mjs OUT");
const dir = process.argv[2];
const json = readFileSync(join(dir, "study.json"), "utf8"),
  study = JSON.parse(json);
if (
  study.rows.length !== studyGrids.length ||
  study.rows.some(
    ({ n, values }, i) =>
      n !== studyGrids[i] ||
      values.length !== n ||
      !values.every(Number.isFinite),
  )
)
  throw Error("invalid study");
const original = readFileSync(
  new URL("../dist-static/index.html", import.meta.url),
  "utf8",
);
const head = '<html lang="ru">';
if (!original.includes(head)) throw Error("missing document root");
const payload =
  head +
  '<meta charset="utf-8"><meta http-equiv="Content-Security-Policy" content="connect-src \'none\'; frame-src \'none\'; object-src \'none\'; base-uri \'none\'"><script type="application/json" id="step-series">' +
  json.replaceAll("<", "\\u003c") +
  "</script>";
writeFileSync(
  join(dir, "Step-XX.html"),
  original
    .replace(head, () => payload)
    .replace(
      /<title>[^<]*<\/title>/,
      "<title>Ступенька 0/100 · семь сеток</title>",
    ),
);
