# /// script
# dependencies = ["playwright"]
# ///
"""Run with `uv run tests/test_dashboard_agreement.py` and an installed Chrome."""

import hashlib
import json
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Thread


def test_dashboard_agreement():
    from playwright.sync_api import expect, sync_playwright

    dashboard = Path(__file__).resolve().parents[1] / "dashboard"
    run_hash = "a" * 64
    tables = {
        "matrix_raw": "sample\t101\t102\t103\nexample\tNA\t10\t20\n",
        "sample_metadata": "sample\tsample_type\nexample\tsample\n",
        "annotation_horizontal": (
            "feature_id\tsources_number_IK2D\tsources_IK2D\tisdb_IK2D\n"
            "101\t1\tisdb\tAAAAAAAAAAAAAA\n"
            "101\t2\tisdb,gnps\tBBBBBBBBBBBBBB\n"
            "102\t3\tisdb,gnps,sirius\tCCCCCCCCCCCCCC\n"
            "103\t0\t\t\n"
        ),
    }
    with TemporaryDirectory() as directory, sync_playwright() as playwright:
        root = Path(directory)
        assets = root / "dashboard"
        assets.mkdir()
        for name in ("index.html", "dashboard.css", "dashboard.js"):
            (assets / name).symlink_to(dashboard / name)
        (root / run_hash / "tables").mkdir(parents=True)
        outputs = {}
        for name, contents in tables.items():
            path = f"tables/{name}.tsv"
            (root / run_hash / path).write_bytes(contents.encode())
            outputs[path] = hashlib.sha256(contents.encode()).hexdigest()
        run = {"hash": run_hash, "dataset_id": "agreement", "outputs": outputs}
        (assets / "runs.json").write_text(json.dumps({"schema_version": 1, "runs": [run]}))
        handler = partial(SimpleHTTPRequestHandler, directory=directory)
        with ThreadingHTTPServer(("127.0.0.1", 0), handler) as server:
            Thread(target=server.serve_forever, daemon=True).start()
            try:
                browser = playwright.chromium.launch(channel="chrome")
                page = browser.new_page()
                page.set_default_timeout(5000)
                page.goto(f"http://127.0.0.1:{server.server_port}/dashboard/")
                page.get_by_role("button", name="Feature explorer", exact=True).click()
                results = page.get_by_role("table").filter(has=page.get_by_role(
                    "columnheader", name="Saved InChIKey2D agreement"))
                rows = results.locator("tbody tr")
                expect(rows.nth(0).locator("td").nth(1)).to_have_text("1 · 2")
                page.get_by_role("button", name="Add feature filter").click()
                page.get_by_label("Filter operator 1").select_option("=")
                for score, feature in enumerate(("103", "101", "101", "102")):
                    page.get_by_label("Filter value 1").fill(str(score))
                    expect(rows).to_have_count(1)
                    expect(rows.first.locator("td").first).to_have_text(feature)
                page.get_by_label("Filter value 1").fill("1")
                page.get_by_role("button", name="Add feature filter").click()
                page.get_by_label("Filter field 2").select_option("horizontal:isdb_IK2D")
                page.get_by_label("Filter value 2").fill("BBBBBBBBBBBBBB")
                expect(page.get_by_text("0 features match the feature search and filters.")).to_be_visible()
                page.get_by_label("Filter value 2").fill("AAAAAAAAAAAAAA")
                expect(rows.first.locator("td").first).to_have_text("101")
                rows.get_by_role("button", name="101", exact=True).click()
                expect(page.get_by_text(
                    "Saved InChIKey2D agreement (count and sources): 1 [isdb] · 2 [isdb,gnps]",
                    exact=True)).to_be_visible()
                browser.close()
            finally:
                server.shutdown()


if __name__ == "__main__":
    test_dashboard_agreement()
