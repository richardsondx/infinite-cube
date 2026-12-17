from pathlib import Path
from playwright.sync_api import sync_playwright
import json, sys

with sync_playwright() as p:
    browser = p.chromium.launch(
        executable_path=sys.argv[1] if len(sys.argv) > 1 else None
    )
    page = browser.new_page(viewport={"width": 1160, "height": 1120})
    errors = []
    page.on("pageerror", lambda e: errors.append(str(e)))
    page.goto(Path("EchoAtlas.html").resolve().as_uri())

    def val(key):
        return page.locator("#" + key).inner_text()

    assert val("tag") == "1.56%" and val("raw") == "100.00%"
    assert "+98.44 pp" in val("cross")
    page.screenshot(path="preview.png", full_page=True)
    page.locator("#fixed").click()
    assert val("tag") == val("raw") and val("guess") == "100.00%"
    page.locator("#partial").click()
    assert val("guess") == "95.08%"
    page.locator("#file").set_input_files("reading.json")
    assert val("tag") == "25.00%" and val("guess") == "25.00%"
    page.locator("#file").set_input_files("chain.json")
    assert "Invalid" in val("err")
    with page.expect_download() as out:
        page.locator("#save").click()
    reading = json.loads(out.value.path().read_text())
    assert (
        abs(reading["taggedBand"] - 0.25) < 1e-9
        and abs(reading["crossBand"] - 0.75) < 1e-9
    )
    page.set_viewport_size({"width": 375, "height": 800})
    page.locator("#fresh").click()
    assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
    assert not errors, errors
    browser.close()
    print("UI presets, import, rejection, export and mobile width passed")
