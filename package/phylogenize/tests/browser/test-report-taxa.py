"""Check the saved main_taxon_report_fixture HTML with Playwright, offline.

Render test-report-taxa.R with PHYLOGENIZE_TAXON_FILTER_OUTPUT set to a directory,
then run this script with its taxon-filter.html path. Requires Python Playwright
and Chromium; --browser-executable may point to an existing browser installation.
"""

import argparse
from pathlib import Path

from playwright.sync_api import sync_playwright


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("report", type=Path)
parser.add_argument("--browser-executable")
parser.add_argument("--screenshot", type=Path)
parser.add_argument("--plots-only-report", type=Path)
args = parser.parse_args()
family_a = "Lachnospiraceae"
family_b = "Lachnospiraceae_extra"
family_c = "Other & family (B)"

with sync_playwright() as playwright:
    browser = playwright.chromium.launch(
        executable_path=args.browser_executable, headless=True, args=["--no-sandbox"]
    )
    context = browser.new_context(viewport={"width": 1280, "height": 1000})
    context.set_offline(True)
    page = context.new_page()
    errors = []
    page.on("pageerror", lambda error: errors.append(str(error)))
    page.goto(args.report.resolve().as_uri(), wait_until="load")
    page.wait_for_function("document.querySelectorAll('.pz-tax-table').length === 2")
    controls = page.locator("#pz-taxon-filter")

    def choose(name):
        controls.get_by_role("button", name=name, exact=True).click()

    def card_taxa():
        return page.locator("[data-pz-taxon]:not([hidden])").evaluate_all(
            "cards => cards.map(card => card.dataset.pzTaxon)"
        )

    def table_taxa():
        return page.evaluate("""() => Array.from(jQuery.fn.dataTable.tables()).map(table => {
            const column = Number(table.closest('.pz-tax-table').dataset.pzTaxColumn);
            return jQuery(table).DataTable().rows({search: 'applied'}).data().toArray()
                .map(row => {
                    const decoder = document.createElement('textarea');
                    decoder.innerHTML = row[column];
                    return decoder.value;
                });
        })""")

    def assert_taxa(expected):
        assert set(card_taxa()) == set(expected), card_taxa()
        for rows in table_taxa():
            assert set(rows) == set(expected), rows

    assert page.locator("[data-pz-choice]").count() == 3
    assert len(card_taxa()) == 14, card_taxa()
    assert_taxa([family_a, family_b, family_c])
    choose(family_a)
    assert_taxa([family_a])
    assert len(card_taxa()) == 5
    choose(family_b)
    assert_taxa([family_a, family_b])
    choose(family_a)
    assert_taxa([family_b])
    choose("All taxa")
    assert_taxa([family_a, family_b, family_c])

    # Finding a name narrows the list without changing the report selection.
    controls.get_by_role("searchbox").fill("OTHER &")
    assert page.locator("[data-pz-choice]:visible").count() == 1
    assert len(card_taxa()) == 14
    choose(family_c)
    assert_taxa([family_c])
    page.get_by_role("tab", name="Only Mapped/Observed Taxa", exact=True).click()
    assert page.locator(".tab-pane.active .pz-tax-empty:visible").count() == 1
    assert page.locator(".tab-pane.active [data-pz-taxon]:visible").count() == 0
    choose("All taxa")
    assert controls.get_by_role("searchbox").input_value() == ""
    assert page.locator("[data-pz-choice]:visible").count() == 3

    # Browser-native keyboard activation and newly revealed Plotly widgets work.
    button = controls.get_by_role("button", name=family_a, exact=True)
    button.focus()
    button.press("Space")
    assert_taxa([family_a])
    page.wait_for_function("""() => {
        const plot = document.querySelector('.tab-pane.active [data-pz-taxon]:not([hidden]) .js-plotly-plot');
        return plot && plot.getBoundingClientRect().width > 200;
    }""")

    # A reader's column filter continues to work when the global selector resets.
    page.evaluate("""() => {
        const table = Array.from(jQuery.fn.dataTable.tables()).find(table =>
            table.closest('.pz-tax-table').dataset.pzTaxColumn === '1');
        jQuery(table).DataTable().column(3).search('^Transport$', true, false).draw();
    }""")
    choose("All taxa")
    rows = table_taxa()
    assert set(rows[0]) == {family_a, family_b, family_c}
    assert set(rows[1]) == {family_a, family_c}, rows
    choose(family_c)
    assert_taxa([family_c])
    choose("All taxa")
    controls.get_by_role("searchbox").fill("no such family")
    assert page.locator("#pz-taxon-search-empty").is_visible()
    assert len(card_taxa()) == 14
    choose("All taxa")
    assert not errors, errors
    if args.screenshot:
        controls.screenshot(path=str(args.screenshot))
    if args.plots_only_report:
        page.goto(args.plots_only_report.resolve().as_uri(), wait_until="load")
        page.wait_for_function("document.getElementById('pz-taxon-status').textContent.length > 0")
        assert len(card_taxa()) == 8
        assert page.locator(".pz-tax-table").count() == 0
        choose(family_a)
        assert set(card_taxa()) == {family_a}
        assert len(card_taxa()) == 3
        page.get_by_role("tab", name="Only Mapped/Observed Taxa", exact=True).click()
        page.wait_for_function("""() => {
            const plot = document.querySelector('.tab-pane.active [data-pz-taxon]:not([hidden]) .js-plotly-plot');
            return plot && plot.getBoundingClientRect().width > 200;
        }""")
        choose("All taxa")
        assert len(card_taxa()) == 8
        assert not errors, errors
    browser.close()
    print("Passed: exact and multiple taxa, reset, search, special characters, empty sections,")
    print("keyboard controls, Plotly resizing, synchronized tables, and independent column filters.")
