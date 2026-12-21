"""Offline scenario for a hypothetical 1000² blocked direct response.

python3 -B paired/forecast.py [EXPORT.json ...] > forecast.csv
Directories select paired-v1-live-*.json only. With no compatible input
the output is explicitly scenario-based. No network or provider client.

An accepted full-field export supplies an average output density (including
row labels and separators). Repeat its input plus an assumed 32 tokens for
tile coordinates on each request. Neither quantity is a guaranteed cap.
T(w,h) is server wall time including validation and scoring, never pure
generation time. Its dependence on tile shape is unknown.
"""
import argparse
import csv
from decimal import Decimal
import json
import math
from pathlib import Path
import sys


GRID = 1000
SIDE = 64
FULL, EDGE = divmod(GRID, SIDE)
TILES = ((FULL**2, SIDE, SIDE), (FULL, SIDE, EDGE),
         (FULL, EDGE, SIDE), (1, EDGE, EDGE))
BLOCKS = sum(count for count, _, _ in TILES)
DENSITY = {"step": 3, "transport": 8}
LIMITS = {"step-8": 2048, "step-16": 4096, "step-64": 32768,
          "transport-16": 6144, "transport-64": 65536}


def finite(x):
    return type(x) in (int, float) and abs(x) < 1e308 and math.isfinite(x)


def eligible(r):
    """Check an unmodified UI audit, never a pilot, failed or partial sample."""
    if not isinstance(r, dict):
        return False
    task, n = r.get("task"), r.get("n")
    key = f"{task}-{n}"
    if type(n) is not int or key not in LIMITS:
        return False
    fields = dict(id=key, protocol="paired-v1", mode="live", status="valid",
                  http=200, model="deepseek-flash", scope="full field",
                  order="p=j*N+i", centres="((i+0.5)/N,(j+0.5)/N)",
                  t=None if task == "step" else 0.05)
    if any(k not in r or r[k] != v for k, v in fields.items()):
        return False
    if (r.get("returned_model") != r["model"] or r.get("finish_reason") != "stop"
            or r.get("actual_count") != n*n or r.get("expected") != n*n):
        return False
    d, u, req = (r.get(k) for k in ("diagnostic", "usage", "request"))
    if not all(isinstance(obj, dict) for obj in (d, u, req)):
        return False
    if (set(req) != {"model", "thinking", "max_tokens", "messages"}
            or req["model"] != r["model"] or req["thinking"] != {"type": "disabled"}
            or req["max_tokens"] != LIMITS[key]):
        return False
    msgs = req["messages"]
    if not (isinstance(msgs, list) and len(msgs) == 1 and isinstance(msgs[0], dict)
            and msgs[0].get("role") == "user" and isinstance(msgs[0].get("content"), str)
            and f"Return ONLY {n} plain text lines" in msgs[0]["content"]):
        return False
    values = r.get("values")
    return (
        d.get("category") == "ok" and d.get("rows") == n and d.get("lengths") == [n]*n
        and all(d.get(k) == n*n for k in ("expected", "observed", "numeric"))
        and isinstance(values, list) and len(values) == n*n and all(map(finite, values))
        and finite(r.get("ms")) and r["ms"] > 0
        and all(type(u.get(k)) is int and 0 < u[k] <= 2_000_000
                for k in ("input", "output", "total"))
        and u["input"] + u["output"] == u["total"] and u["output"] <= LIMITS[key]
    )


def select(records):
    best, seen = {}, set()
    for r in records:
        if not eligible(r):
            continue
        if r["id"] in seen:
            raise ValueError(f"Duplicate calibration slot: {r['id']}")
        seen.add(r["id"])
        task = r["task"]
        if task not in best or r["n"] > best[task]["n"]:
            best[task] = r
    return best


def forecast(records):
    best = select(records)
    for task, default in DENSITY.items():
        r = best.get(task, {})
        usage = r.get("usage", {})
        per_block = usage["input"] + 32 if r else 512
        density = Decimal(usage["output"]) / r["n"]**2 if r else Decimal(default)
        inp = BLOCKS * per_block
        # An individual response always consumes a whole number of tokens.
        out = sum(count * math.ceil(density*w*h) for count, w, h in TILES)
        peak = (Decimal("0.30")*inp + Decimal("1.20")*out) / 1_000_000
        yield dict(
            task=task, basis="extrapolated" if r else "assumed",
            source_id=r.get("id"), source_server_wall_ms=r.get("ms"),
            source_input=usage.get("input"), source_output=usage.get("output"),
            source_total=usage.get("total"), target_n=GRID, cells=GRID**2, blocks=BLOCKS,
            input_per_block_est=per_block, output_per_cell_est=density,
            input_est=inp, output_est=out, total_est=inp+out,
            tariff_date="2026-12-21", cache="all_miss_assumed",
            usd_peak_est=f"{peak:.8f}", usd_offpeak_est=f"{peak/2:.8f}",
            serial_server_wall_formula=" + ".join(
                (f"{count}*" if count > 1 else "") + f"T({w}x{h})"
                for count, w, h in TILES),
        )


def read_exports(paths):
    for p in paths:
        files = sorted(p.glob("paired-v1-live-*.json")) if p.is_dir() else [p]
        if not files:
            raise ValueError("No paired-v1-live-*.json exports in supplied directory")
        for path in files:
            row = json.loads(path.read_text(encoding="utf-8-sig"))
            if not eligible(row):
                print(f"Excluded incompatible calibration file: {path.name}", file=sys.stderr)
                continue
            yield row


def main(paths, stream):
    rows = list(forecast(read_exports(paths)))
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exports", nargs="*", type=Path)
    main(parser.parse_args().exports, sys.stdout)
