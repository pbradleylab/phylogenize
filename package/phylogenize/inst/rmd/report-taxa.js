(function () {
    "use strict";
    function initialize() {
        var control = document.getElementById("pz-taxon-filter");
        if (!control) return;
        var selected = new Set();
        var choices = Array.from(control.querySelectorAll("[data-pz-choice]"));
        var cards = Array.from(document.querySelectorAll("[data-pz-taxon]"));
        var groups = Array.from(document.querySelectorAll(".pz-tax-group"));
        var all = document.getElementById("pz-taxon-all");
        var search = document.getElementById("pz-taxon-search");
        var status = document.getElementById("pz-taxon-status");
        var decoder = document.createElement("textarea");
        var $ = window.jQuery;

        function setPressed(button, pressed) {
            button.setAttribute("aria-pressed", String(pressed));
            button.classList.toggle("btn-primary", pressed);
            button.classList.toggle("btn-default", !pressed);
        }

        function redrawTables() {
            if (!$ || !$.fn.dataTable) return;
            Array.from($.fn.dataTable.tables()).forEach(function (table) {
                if (table.closest(".pz-tax-table")) {
                    $(table).DataTable().draw();
                }
            });
        }

        function resizePlots() {
            window.requestAnimationFrame(function () {
                window.dispatchEvent(new Event("resize"));
            });
        }

        function apply() {
            setPressed(all, selected.size === 0);
            choices.forEach(function (button) {
                setPressed(button, selected.has(button.dataset.pzChoice));
            });
            cards.forEach(function (card) {
                card.hidden = selected.size > 0 && !selected.has(card.dataset.pzTaxon);
            });
            groups.forEach(function (group) {
                var hasPlots = Array.from(group.querySelectorAll("[data-pz-taxon]"))
                    .some(function (card) { return !card.hidden; });
                group.querySelector(".pz-tax-empty").hidden = hasPlots;
            });
            status.textContent = selected.size === 0
                ? "Showing all " + choices.length + " taxa"
                : "Showing " + selected.size + " of " + choices.length + " taxa: " +
                    Array.from(selected).join(", ");
            redrawTables();
            resizePlots();
        }

        // A separate predicate preserves any column filters entered by the reader.
        if ($ && $.fn.dataTable) {
            $.fn.dataTable.ext.search.push(function (settings, values) {
                var wrapper = settings.nTable.closest(".pz-tax-table");
                if (!wrapper || selected.size === 0) return true;
                var column = Number(wrapper.dataset.pzTaxColumn);
                decoder.innerHTML = String(values[column]);
                return selected.has(decoder.value);
            });
        }
        if ($) $(document).on("shown.bs.tab", resizePlots);
        document.addEventListener("pz:tax-table-ready", redrawTables);
        choices.forEach(function (button) {
            button.addEventListener("click", function () {
                var taxon = button.dataset.pzChoice;
                if (selected.has(taxon)) selected.delete(taxon);
                else selected.add(taxon);
                apply();
            });
        });
        all.addEventListener("click", function () {
            selected.clear();
            search.value = "";
            choices.forEach(function (button) { button.hidden = false; });
            document.getElementById("pz-taxon-search-empty").hidden = true;
            apply();
        });
        search.addEventListener("input", function () {
            var query = search.value.trim().toLowerCase();
            choices.forEach(function (button) {
                button.hidden = !button.dataset.pzChoice.toLowerCase().includes(query);
            });
            document.getElementById("pz-taxon-search-empty").hidden = choices.some(
                function (button) { return !button.hidden; });
        });
        apply();
    }
    if (document.readyState === "loading") {
        document.addEventListener("DOMContentLoaded", initialize);
    } else initialize();
}());
