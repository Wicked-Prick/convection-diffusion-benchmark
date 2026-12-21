"""Smoke test against a disposable mock stack, or a locally served static build."""
import json
import re
import sys

from playwright.sync_api import expect, sync_playwright


def save_and_open(page, n, offline):
    save = page.get_by_role("button", name="Рассчитать и сохранить", exact=True)
    page.locator("form select").first.select_option(str(n))
    if page.locator("form input").count():
        page.locator("form input").fill("0.05")
    save.click()
    expect(save).to_be_enabled()
    title = page.locator("h2[aria-live]")
    expect(title).to_contain_text("Расчёт №")
    expect(title).to_contain_text(f"{n} × {n}")
    expect(page.locator("svg.map").first.locator("rect")).to_have_count(n * n)
    saved = title.inner_text()
    page.get_by_role("button", name=re.compile("История ·")).click()
    page.locator("button.row").first.click()
    expect(title).to_have_text(saved)
    expect(page.get_by_test_id("solver")).to_contain_text("TypeScript" if offline else "C++")
    print(saved)


def check_mock(page):
    page.get_by_role("button", name="DeepSeek", exact=True).click()
    expect(page.locator("article h2").first).to_contain_text("Заглушка")
    slot = page.locator("button.row").filter(has_text="Слот 1 ·").first
    if "Запустить тест" in slot.inner_text():
        slot.click()
    expect(slot).to_contain_text("Открыть")
    slot.click()
    expect(page.locator("#transport-fields h3").nth(1)).to_have_text("Заглушка")
    for index in (0, 1):
        expect(page.locator("#transport-fields svg.map").nth(index).locator("rect")).to_have_count(64)
    with page.expect_download() as download:
        page.get_by_role("button", name="Скачать JSON ↓").click()
    data = json.loads(download.value.path().read_text())
    model = data["runs"][0]["solution"]
    native = data["result"]["solution"]
    assert model["source"] == "deepseek" and model["mode"] == "mock"
    assert model["values"] == [0] * 64
    assert native["source"] == "powerlaw-native" and len(native["values"]) == 64
    assert model["order"] == native["order"]
    assert not any("raw" in r or "request" in r for r in data["runs"])


def check_series(page):
    select = page.locator(".case-select select")
    select.select_option("pure_convection_step")
    page.get_by_role("button", name="Серия X–X").click()
    page.get_by_role("button", name="Рассчитать семь сеток").click()
    expect(page.get_by_test_id("step-runtime")).to_contain_text("C++", timeout=45000)
    select.select_option("paired-v1")
    page.get_by_role("button", name="Рассчитать шесть полей").click()
    expect(page.locator(".pair-table tbody tr")).to_have_count(6, timeout=65000)


def check(browser, offline):
    origin = "http://127.0.0.1:" + ("38489" if offline else "3000")
    page = browser.new_page(viewport={"width": 390, "height": 844})
    errors, urls = [], []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.on("request", lambda r: urls.append(r.url))
    page.route("**/*", lambda r: r.continue_() if r.request.url.startswith(origin + "/") else r.abort())
    page.on("dialog", lambda d: d.accept() if d.message.startswith("Тест заглушки") else d.dismiss())
    page.goto(origin)
    expect(page.locator("#step-profile polyline")).to_have_count(4)
    save_and_open(page, 20, offline)
    page.locator(".case-select select").select_option("convection_diffusion")
    page.locator("form input").wait_for()
    save_and_open(page, 16, offline)
    if offline:
        assert not any("/api" in url for url in urls)
    else:
        check_mock(page)
        check_series(page)
    assert not errors, errors


if __name__ == "__main__":
    with sync_playwright() as pw:
        chromium = pw.chromium.launch(executable_path="/usr/bin/chromium")
        check(chromium, sys.argv[1:] == ["static"])
        chromium.close()
        print("OK")
