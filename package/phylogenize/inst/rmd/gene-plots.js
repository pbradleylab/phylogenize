(function () {
    var gallery = document.getElementById("gene-plot-gallery");
    if (!gallery) return;
    var search = gallery.querySelector("input");
    var cards = Array.from(gallery.querySelectorAll(".gene-plot-card"));
    var tabs = gallery.querySelector(".gene-plot-pages");
    var count = gallery.querySelector(".gene-plot-count");
    var panel = gallery.querySelector(".gene-plot-list");
    var page = 0;
    var pageSize = 6;

    function render() {
        var query = search.value.trim().toLowerCase();
        var matches = cards.filter(function (card) {
            return (card.dataset.taxon + " " + card.dataset.gene)
                .toLowerCase().includes(query);
        });
        cards.forEach(function (card) { card.hidden = true; });
        matches.slice(page * pageSize, (page + 1) * pageSize)
            .forEach(function (card) { card.hidden = false; });
        cards.forEach(function (card) {
            var frame = card.querySelector("iframe");
            if (!frame) return;
            if (card.hidden) frame.removeAttribute("src");
            else if (!frame.hasAttribute("src")) frame.src = frame.dataset.src;
        });
        count.textContent = matches.length ? matches.length + " matching plots" : "No matching plots";
        tabs.textContent = "";
        var pageCount = Math.ceil(matches.length / pageSize);
        for (var i = 0; i < pageCount; i++) {
            if (i > 0 && i < pageCount - 1 && Math.abs(i - page) > 2) {
                if (i === 1 || i === page + 3) tabs.appendChild(document.createTextNode("…"));
                continue;
            }
            var button = document.createElement("button");
            button.type = "button";
            button.textContent = "Page " + (i + 1);
            button.className = "btn " + (i === page ? "btn-primary" : "btn-default");
            button.id = "gene-plot-page-" + i;
            button.setAttribute("role", "tab");
            button.setAttribute("aria-selected", i === page ? "true" : "false");
            button.setAttribute("aria-controls", panel.id);
            button.dataset.page = i;
            button.onclick = function () {
                page = Number(this.dataset.page);
                render();
                document.getElementById("gene-plot-page-" + page).focus();
            };
            tabs.appendChild(button);
        }
        panel.setAttribute("aria-labelledby", "gene-plot-page-" + page);
        window.dispatchEvent(new Event("resize"));
    }
    search.addEventListener("input", function () { page = 0; render(); });
    render();
}());
