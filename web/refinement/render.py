"""Render six mobile charts offline next to profiles.csv.

From web/ with Node 24, web/node_modules, Python Playwright and local Chromium:
    python refinement/render.py /private/slot-01.json /private/profiles.csv [--samples-dir /private/samples]
"""
import argparse
import csv
import json
import math
from pathlib import Path
import shutil
import subprocess

from playwright.sync_api import sync_playwright

WEB = Path(__file__).resolve().parents[1]
SMOOTH, STEP = "convection_diffusion", "pure_convection_step"
MODEL = "deepseek-flash"
SAMPLES = {
    "step-10": "step-xx-n10",
    "step-1000": "step-xx-n1000",
    "transport-1000": "transport-t005-n1000",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def scored_points(sample_id, directory, profiles):
    path = directory / (sample_id + ".json")
    if not path.exists():
        return []
    with path.open(encoding="utf-8") as src:
        saved = json.load(src)
    require(saved.get("mode") == "live" and saved.get("status") == "valid"
            and saved.get("sample_id") == sample_id and saved.get("model") == MODEL
            and 200 <= saved["http"] < 300, "Not a successful live export")
    # Rebuild coordinates, reference and scores from the pinned request,
    # the provider's final structured answer and the independent CSV.
    result = subprocess.run(
        ["node", "refinement/sample-score.mjs", sample_id, path.resolve(), profiles.resolve()],
        cwd=WEB, capture_output=True, text=True, timeout=30,
    )
    require(result.returncode == 0 and result.stdout, "Sample verification failed: " + sample_id)
    points = json.loads(result.stdout)["points"]
    values = saved["result"]["values"]
    require(isinstance(values, list) and all(type(v) in (int, float) for v in values)
            and values == [p["value"] for p in points], "Structured sample differs from scored answer")
    return points


def profile_data(slot, profiles, samples_dir=None):
    # Allow only fields needed to validate the saved experiment. The browser
    # receives only section values and verified model ordinates.
    allow = {"selectedSlot", "id", "experiment", "ordering", "n", "t", "dt",
             "result", "field", "exact", "runs", "mode", "status", "slot",
             "metadata", "model", "finish_reason", "case_id", "http"}
    with slot.open(encoding="utf-8") as file:
        data = json.load(file, object_hook=lambda d: {k: v for k, v in d.items() if k in allow})
    require(data["case_id"] == SMOOTH and data["ordering"] == "iy*n+ix"
            and data["selectedSlot"] == 1, "Wrong experiment or slot")
    for obj in (data, data["result"]):
        require((obj["n"], obj["t"], obj["dt"]) == (8, 0.05, 0.005), "Expected 8×8, t=0.05, dt=0.005")
    run, = [r for r in data["runs"] if r["slot"] == 1 and r["mode"] == "live"]
    require(run["experiment"] == data["id"] and run["case_id"] == SMOOTH
            and run["status"] == "valid" and 200 <= run["http"] < 300
            and run["metadata"]["model"] == MODEL and run["metadata"]["finish_reason"] == "stop",
            "Expected a completed, valid live deepseek-flash run")
    model = run["result"]["field"]
    for field in (model, data["result"]["field"], data["result"]["exact"]):
        require(isinstance(field, list) and len(field) == 64
                and all(type(v) in (float, int) and math.isfinite(v) for v in field),
                "Invalid 8×8 field")

    sections = {STEP: {10: [], 100: [], 1000: []}, SMOOTH: {8: [], 100: [], 1000: []}}
    with profiles.open(encoding="utf-8-sig", newline="") as file:
        for row in csv.DictReader(file):
            case, n = row["case_id"], int(row["n"])
            series = sections[case][n]
            i = len(series)
            x, y, exact, fvm = (float(row[k]) for k in ("x", "y", "exact", "fvm"))
            require(all(map(math.isfinite, (x, y, exact, fvm))), "Non-finite section")
            require(abs(x - (i + 0.5) / n) < 1e-14, "Not a complete ordered cell-centre section")
            if case == SMOOTH:
                require(y == (0.565 if n == 100 else 0.5625)
                        and abs(exact - (x*x - y*y - 0.05)) < 1e-14,
                        "Wrong transport row or time")
                if n == 8:
                    require(exact == data["result"]["exact"][32+i]
                            and abs(fvm - data["result"]["field"][32+i]) < 2e-13,
                            "Coarse transport section disagrees with slot 1")
            else:
                require(abs(x + y - 1) < 1e-14 and exact == (100 if x < 0.5 else 0)
                        and -1e-12 <= fvm <= 100 + 1e-12, "Wrong X–X section")
            series.append(dict(x=x, y=y, exact=exact, fvm=fvm))
    require(all(len(rows) == n for case in sections.values() for n, rows in case.items()),
            "Missing profile points")
    if samples_dir is not None:
        require(samples_dir.is_dir(), "Expected a directory of sample exports")
    charts = {}
    for case, grids in sections.items():
        for n, rows in grids.items():
            name = ("step-" if case == STEP else "transport-") + str(n)
            points = []
            if name == "transport-8":
                points = [dict(row, value=v) for row, v in zip(rows, model[32:40])]
            elif samples_dir is not None and name in SAMPLES:
                points = scored_points(SAMPLES[name], samples_dir, profiles)
            charts[name] = dict(step=case == STEP, rows=rows, model=points)
    return charts


def metrics(path):
    with path.open(encoding="utf-8-sig", newline="") as file:
        rows = list(csv.DictReader(file))
    require([(r["case_id"], int(r["n"])) for r in rows] ==
            [(STEP, n) for n in (10, 100, 1000)] + [(SMOOTH, n) for n in (8, 100, 1000)],
            "Wrong grids in metrics.csv")
    result = []
    for r in rows:
        step = r["case_id"] == STEP
        rms, peak = float(r["rmse"]), float(r["max_abs"])
        require(0 < rms <= peak <= 50 if step else
                1e-7 <= rms <= peak <= 0.01 and float(r["t"]) == 0.05 and float(r["dt"]) == 0.005,
                "Unexpected scale or time in metrics.csv")
        result.append(dict(n=int(r["n"]), rms=rms, peak=peak))
    return result


def render(data, out):
    bundle = subprocess.check_output([
        WEB / "node_modules/.bin/esbuild", "refinement/renderer.tsx",
        "--bundle", "--minify", "--jsx=automatic", '--define:process.env.NODE_ENV="production"'
    ], cwd=WEB, text=True)
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(executable_path=shutil.which("chromium"),
                                             args=["--disable-background-networking"])
        context = browser.new_context(offline=True, service_workers="block")
        context.route("**/*", lambda route: route.abort())
        page = context.new_page()
        page.set_viewport_size({"width": 390, "height": 844})
        page.set_default_timeout(10000)
        page.set_content("""<!doctype html>
          <meta http-equiv="Content-Security-Policy"
                content="default-src 'none'; script-src 'unsafe-inline'; style-src 'unsafe-inline'; img-src blob:">
          <div id="root"></div>""")
        page.add_script_tag(content=bundle)
        payload = dict(charts=data, metrics=metrics(out / "metrics.csv"))
        page.evaluate("data => window.renderCharts(JSON.parse(data))", json.dumps(payload, allow_nan=False))
        for chart in [*data, "convergence"]:
            section = page.locator("article").filter(has=page.locator("#" + chart))
            for fmt in ("SVG", "PNG", "CSV"):
                with page.expect_download() as event:
                    section.get_by_role("button", name=fmt, exact=True).click()
                target = out / (chart + "." + fmt.lower())
                event.value.save_as(target)
                print(target)
        browser.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("slot", type=Path)
    parser.add_argument("profiles", type=Path)
    parser.add_argument("--samples-dir", type=Path)
    args = parser.parse_args()
    render(profile_data(args.slot, args.profiles, args.samples_dir), args.profiles.parent)
