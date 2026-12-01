import sys
from playwright.sync_api import sync_playwright

with sync_playwright() as p:
    browser = p.chromium.launch(args=["--no-sandbox","--disable-dev-shm-usage"])
    page = browser.new_page(viewport={"width":1400,"height":1000})
    msgs = []
    page.on("console", lambda m: msgs.append(f"{m.type}: {m.text}"))
    page.on("pageerror", lambda e: msgs.append(f"pageerror: {e}"))
    page.goto("http://127.0.0.1:8205/", wait_until="networkidle", timeout=30000)
    page.click("#open-demo")
    page.wait_for_selector("#capture-list .capture-button", timeout=30000)
    page.wait_for_timeout(1500)
    # switch operation to line-flux
    page.select_option("#operation", "line-flux")
    page.wait_for_timeout(500)
    field_visible = page.is_visible("#saved-doublet-field")
    options = page.eval_on_selector_all("#saved-doublet option", "els => els.map(e => e.value + ' | ' + e.textContent)")
    # choose the anchor doublet and trigger measurement params injection via a preview
    page.select_option("#saved-doublet", "2e5fcc2ff93f45039fc04d0d67bb1b01")
    page.click("#preview")
    page.wait_for_timeout(2500)
    notice = page.text_content("#notice")
    stats = page.text_content("#analysis-stats")
    page.screenshot(path="/workspace/gsb155/frames/ui_lineflux_reslect.png", full_page=False)
    # go to saved findings tab and open anchor
    page.click("#results-tab")
    page.wait_for_timeout(800)
    page.click("text=Line doublet ledger")
    page.wait_for_timeout(1500)
    title = page.text_content("#saved-title")
    status = page.text_content("#status-history")
    verify_disabled = page.is_disabled("#verify-result")
    page.screenshot(path="/workspace/gsb155/frames/ui_saved_anchor.png")
    print("saved-doublet-field visible:", field_visible)
    print("selector options:", options)
    print("preview notice:", notice)
    print("analysis stats:", (stats or "")[:300])
    print("saved title:", title)
    print("status history:", (status or "")[:200])
    print("verify button disabled:", verify_disabled)
    print("console issues:", [m for m in msgs if "error" in m.lower() or "pageerror" in m.lower()][:10])
    browser.close()
