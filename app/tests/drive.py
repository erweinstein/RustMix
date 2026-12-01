"""Drive the RustMix web build in headless Chrome (Playwright) through SuperMix's workflow on its
example files and check the numbers. Serve the build first, e.g.
  target/release/RustMix --no-browser --port 8766 target/dx/rustmix-app/release/web/public
then: python3 app/tests/drive.py"""
import re, sys, os
from playwright.sync_api import sync_playwright

ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
SHOTS = os.path.join(ROOT, "app", "screenshots")
URL = "http://127.0.0.1:8766/"
fails = []

def check(cond, msg):
    print(("ok   " if cond else "FAIL ") + msg)
    if not cond:
        fails.append(msg)

with sync_playwright() as p:
    b = p.chromium.launch(executable_path="/usr/bin/google-chrome", args=["--no-sandbox"])
    pg = b.new_page(viewport={"width": 1440, "height": 900}, accept_downloads=True)
    pg.goto(URL); pg.wait_for_selector(".menubar")
    def menu(t, i):
        m = pg.locator(".menu", has_text=t).first; m.hover(); pg.wait_for_timeout(150)
        m.locator(".menu-items button", has_text=i).first.click(); pg.wait_for_timeout(300)
    def run(timeout=180000):
        pg.locator("button.run").click()
        pg.wait_for_function("() => /Done in|couldn't|Choose|needs/.test(document.querySelector('[role=status]').textContent)", timeout=timeout)
        return pg.locator("[role=status]").inner_text()
    def output():
        return pg.locator("pre.out").first.inner_text()
    def shot(n):
        pg.screenshot(path=os.path.join(SHOTS, n))

    shot("0-start.png")
    # 1. SuperMix's SCHIZX1 example (ordinal, random intercept)
    menu("Examples", "SCHIZX1.mum")
    check("SCHIZX1" in pg.locator(".main h2").first.inner_text(), "the SCHIZX1 setup opens")
    shot("1-setup-configuration.png")
    pg.locator(".tab", has_text="Variables").click(); pg.wait_for_timeout(200); shot("2-setup-variables.png")
    pg.locator(".tab", has_text="Patterns").click(); pg.wait_for_timeout(200); shot("3-setup-patterns.png")
    pg.locator(".tab", has_text="Advanced").click(); pg.wait_for_timeout(200); shot("4-setup-advanced.png")
    st = run(); print("  ", st)
    o = output()
    check("3402.75922" in o, "SCHIZX1: -2lnL 3402.75922 (SuperMix 3402.75922)")
    check("    Threshold1              -5.8592             0.3318   -17.6565      0.0000" in o, "SCHIZX1: Threshold1 row as SuperMix prints it")
    check("    WSQRTxDRUG              -1.2061             0.1527    -7.9005      0.0000" in o, "SCHIZX1: WSQRTxDRUG row as SuperMix prints it")
    check("intracluster correlation =     3.7737" in o, "SCHIZX1: ICC 3.7737 / (3.7737 + pi^2/3)")
    shot("5-output.png")
    pg.evaluate("() => { const m = document.querySelector('.pane.main'); const t = document.querySelector('pre.out').textContent; const i = t.indexOf('Optimization Method'); m.scrollTop = Math.max(0, t.slice(0, i).split('\\n').length * 16 - 40); }")
    pg.wait_for_timeout(200); shot("5b-output-estimates.png")
    pg.locator(".docs button", has_text="Results files").click(); pg.wait_for_timeout(200)
    t = pg.locator("pre.out").inner_text()
    check(" Threshold1                        -5.859223" in t, "SCHIZX1.est has the thresholds last, SuperMix's layout")
    shot("6-results-files.png")
    pg.locator(".act", has_text="SCHIZX1_params.acm").click(); pg.wait_for_timeout(200)
    check("Parameter Number    Standard Deviation" in pg.locator("pre.out").inner_text(), "the .acm file")
    pg.locator(".docs button", has_text="Data sheet").click(); pg.wait_for_timeout(300)
    check(pg.locator(".sheet tbody tr").count() == 100, "the data sheet shows 100 records a page")
    shot("7-data-sheet.png")

    # 2. other examples: -2lnL against SuperMix's output for the same setups (REISBY_AR2, the Manual's
    # non-stationary AR(1) setup, is aliased (WEEKC = WEEK - 2.5) and SuperMix stops with estimation
    # difficulties, so its value is the maximum with WEEKC dropped, from the R package)
    for mum, want in [("REISBY1.mum", "2219.0375"), ("TVSFP3.mum", "5491.03"), ("aspart2.mum", "404.86839"), ("sdhouse.mum", "2187.298"), ("TVBC.mum", "2138.149"), ("REISBY_AR2.mum", "2210.86993")]:
        menu("Examples", mum); st = run(); o = output()
        check(want in o, f"{mum}: -2lnL {want} ({st})")

    # 2b. non-adaptive quadrature for counts: the usual rule, then SuperMix's (Advanced tab check box)
    menu("Examples", "aspart2.mum")
    pg.locator(".docs button", has_text="Model setup").click(); pg.wait_for_timeout(200)
    pg.locator(".tab", has_text="Configuration").click(); pg.wait_for_timeout(200)
    pg.locator('select[aria-label="Optimization method"]').select_option("NADAP"); pg.wait_for_timeout(200)
    q = pg.locator('input[type=number][max="100"]').first; q.fill("20"); q.dispatch_event("input"); pg.wait_for_timeout(200)
    num = lambda st: float(re.search(r"-2lnL = ([0-9.]+)", st).group(1))
    st = run(); plain = num(st)
    check(abs(plain - 404.8304) > 0.01 and "another rule for count models" in output(), f"aspart2 NADAP, the usual rule: -2lnL {plain} and the note on SuperMix's rule")
    pg.locator(".docs button", has_text="Model setup").click(); pg.wait_for_timeout(200)
    pg.locator(".tab", has_text="Configuration").click(); pg.wait_for_timeout(200)
    pg.locator("label.chk", has_text="Reproduce SuperMix 2.1").locator("input").check(); pg.wait_for_timeout(200)
    st = run()
    check(abs(num(st) - 404.83040) < 2e-3, f"aspart2 NADAP with SuperMix's rule: -2lnL {num(st)} (SuperMix 404.83040)")

    # nominal population-average estimates: integrated over the full covariance matrix, or SuperMix's rule
    menu("Examples", "sdhouse.mum")
    st = run()
    pa = output().split("Population Average Estimates")[-1]
    m = re.search(r"intercept\s+(-?[0-9.]+)\s+([0-9.]+)", pa)
    check(m and abs(float(m.group(1)) + 0.501) < 0.005, f"sdhouse population-average intercept {m and m.group(1)} (about -0.501 over the full covariance matrix)")
    pg.locator(".docs button", has_text="Model setup").click(); pg.wait_for_timeout(200)
    pg.locator(".tab", has_text="Configuration").click(); pg.wait_for_timeout(200)
    pg.locator("label.chk", has_text="Reproduce SuperMix 2.1").locator("input").check(); pg.wait_for_timeout(200)
    st = run()
    pa = output().split("Population Average Estimates")[-1]
    m = re.search(r"intercept\s+(-?[0-9.]+)\s+([0-9.]+)", pa)
    check(m and m.group(1) == "-0.5393" and m.group(2) == "0.2174", f"sdhouse population-average intercept with SuperMix's rule: {m and m.groups()} (SuperMix -0.5393, 0.2174)")

    # a linear transform built on the Linear Transforms tab (SCHIZX1: SQRTWEEK - WSQRTxDRUG)
    menu("Examples", "SCHIZX1.mum")
    pg.locator(".docs button", has_text="Model setup").click(); pg.wait_for_timeout(200)
    pg.locator(".tab", has_text="Linear Transforms").click(); pg.wait_for_timeout(200)
    pg.locator("button", has_text="Add a transform").click(); pg.wait_for_timeout(200)
    for lab, v in [("SQRTWEEK, transform 1", "1"), ("WSQRTxDRUG, transform 1", "-1")]:
        c = pg.locator(f'input[aria-label="{lab}"]'); c.fill(v); c.dispatch_event("change"); pg.wait_for_timeout(150)
    st = run()
    out = output()
    est = {m.group(1): float(m.group(2)) for m in re.finditer(r"^\s+(SQRTWEEK|WSQRTxDRUG)\s+(-?[0-9.]+)", out.split("Estimated regression weights")[-1].split("Population Average")[0], re.M)}
    m = re.search(r"Transform Estimate\s+(-?[0-9.]+)", out)
    check("TESTING OF TRANSFORMS" in out and m and len(est) == 2 and abs(float(m.group(1)) - (est["SQRTWEEK"] - est["WSQRTxDRUG"])) < 2e-4, f"SCHIZX1 transform SQRTWEEK - WSQRTxDRUG = {m and m.group(1)} ({est})")

    # graphs: an exploratory plot of the data, a model-based plot after a run
    menu("Examples", "REISBY1.mum")
    menu("Graphs", "Exploratory")
    for lab, v in [("Y (vertical)", "HDRS"), ("X (horizontal)", "WEEK"), ("Filter (unit ID)", "PATIENT")]:
        pg.select_option(f'select[aria-label="{lab}"]', label=v); pg.wait_for_timeout(200)
    t = pg.locator(".graphbox svg .g-title").first.text_content() if pg.locator(".graphbox svg").count() else pg.locator(".pane.main").inner_text()[-300:]
    check("PATIENT 101 (1 of 66)" in t and pg.locator(".graphbox svg .g-mark").count() == 6, f"exploratory graph: {t}")
    st = run()
    menu("Graphs", "Confidence intervals")
    check(pg.locator(".graphbox svg .g-ci").count() == 66, "confidence intervals of the 66 patients' EB estimates")
    pg.locator(".tab", has_text="Configuration").count()

    # 3. files from disk: a syntax file with its .dat; a .mum with its spreadsheet
    ext = os.path.join(ROOT, "rustmix", "inst", "extdata")
    pg.set_input_files("#openfile", [os.path.join(ext, "aspart2.inp"), os.path.join(ext, "aspart2.dat")]); pg.wait_for_timeout(800)
    st = run(); check("404.86839" in output(), "aspart2.inp + aspart2.dat from disk: 404.86839")
    pg.set_input_files("#openfile", [os.path.join(ROOT, "examples/primer/Ordinal/schizx2.mum"), os.path.join(ROOT, "examples/primer/Ordinal/SCHIZX1.ss3")]); pg.wait_for_timeout(1500)
    st = run(); check("Optimization Method" in output(), f"schizx2.mum + SCHIZX1.ss3 from disk ({st})")

    # data files from other programs: Stata, SPSS and Excel (generated test files)
    fmt = os.path.join(ROOT, "core", "tests", "golden", "formats")
    for f, k in [("t_v15.dta", 5), ("t_zsav.zsav", 5), ("t.xlsx", 4)]:
        pg.set_input_files("#openfile", [os.path.join(fmt, f)]); pg.wait_for_timeout(800)
        st = pg.locator("[role=status]").inner_text()
        check(f"{f}: 5 records, {k} variables" in st, f"{f} opens ({st})")

    # 4. a model built in the setup window: REISBY random intercept and trend (= REISBY1.mum)
    pg.set_input_files("#openfile", [os.path.join(ROOT, "examples/manual/Continuous/REISBY.ss3")]); pg.wait_for_timeout(800)
    pg.locator(".docs button", has_text="Model setup").click(); pg.wait_for_timeout(200)
    pg.locator(".tab", has_text="Configuration").click(); pg.wait_for_timeout(200)
    pg.select_option("select[aria-label='Level-2 ID']", index=1)
    pg.select_option("select[aria-label='Dependent variable']", index=2)
    pg.locator(".tab", has_text="Variables").click(); pg.wait_for_timeout(200)
    pg.check("input[aria-label='WEEK: fixed']"); pg.check("input[aria-label='WEEK: random at level 2']")
    st = run(); o = output()
    check("2219.0375" in o, f"REISBY built by hand gives REISBY1's 2219.0375 ({st})")
    pg.locator(".docs button", has_text="Model setup").click(); pg.wait_for_timeout(200)
    with pg.expect_download() as dl:
        pg.locator(".runbar button", has_text="Save .mum").click()
    path = dl.value.path(); txt = open(path, encoding="latin-1").read()
    check("ModelType=continuous" in txt and "Random2=" in txt, f"the .mum download ({dl.value.suggested_filename})")
    # 5. a binary model with the probit link: TVBS, switched to probit
    menu("Examples", "TVBS.mum")
    pg.select_option("select[aria-label='Link function']", "probit")
    st = run(); o = output(); check("Probit" in o and "Done" in st, f"TVBS with the probit link runs ({st})")
    b.close()
print("FAILED:" if fails else "all checks passed", *fails, sep="\n  ")
sys.exit(1 if fails else 0)
