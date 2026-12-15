# Documentation and report examples

Welcome! The [main guide](../README.md) walks through installation, database
setup, input tables, analyses, and reports. For the ALDEx3 integration, start
with [ALDEx3 and supplied sample scales](../README.md#aldex3-and-supplied-sample-scales).
It covers raw counts, measured loads, scale uncertainty, and interpretation.

In R, `?phylogenize` is the entry point for a complete run,
`?ashr.diff.abund` explains differential abundance, and `?pz.options` lists
all defaults. The [development checks](../README.md#development-checks) show
how to run the ALDEx3 integration tests from a source checkout.

Use `plot_gene_profile(core, gene="your_gene_id", taxon="your_taxon")` to
explore an individual double-ring profile as an editable ggplot. Set
`interactive=TRUE` for species tooltips and zoom, and `gene_min_frac=0` to
count any positive gene value as present in its ring and PD. See
`?plot_gene_profile` and the [main guide](../README.md) for saving and
customization examples.

## Explore the example reports

[Download the interactive gallery](report-examples.zip), extract the ZIP, and
open `report-examples.html` in a browser. From a local repository checkout, you
can open [the HTML file](report-examples.html) directly. The gallery embeds its
data, figures, and JavaScript; it needs neither R nor an internet connection.

GitHub renders the repository README as a static document and filters script
and iframe tags ([GitHub Flavored Markdown specification](https://github.github.com/gfm/#disallowed-raw-html-extension-)).
If viewing the HTML file on GitHub, use **Download raw file** and open the saved
file locally to use the controls.

| Example | Report | Controls in the HTML gallery |
| --- | --- | --- |
| Phenotype distributions | Global | Static density plots, as in the report. |
| Phenotype tree | Global | Hover labels, zoom, reset, and image export. |
| Gene association heatmap | Global | Static tree and tiles, as in the report. |
| Double-ring gene profiles | Focused | Species tooltips and plot zoom. |
| Matching-genes table | Focused | Column filters, sorting, and export buttons. |

The examples use 48 simulated species, two fictional families, and six
synthetic genes per family. Association statistics are computed from these
simulated values with the package's phylogenetic linear model and significance
filters. They are demonstrations of the report format, not biological results.
The gallery calls the same plotting and table functions used by
`render_core_report()` and `render_gene_report()`. It includes a small selection
of figures; the full focused report also has profile search, pagination, and
PNG/SVG/PDF download links.

To regenerate the gallery and README preview images from the repository root,
use an R environment with the package dependencies, `pkgload`, Pandoc, and the
`zip` command installed:

```bash
Rscript scripts/generate-report-examples.R
```

The script uses a fixed random seed, reads no biological input files, and
downloads no databases. It writes `docs/report-examples.html`,
`docs/report-examples.zip`, and the three PNG previews in `docs/figures/`.
The gallery text and layout are defined in
[report-examples.Rmd](report-examples.Rmd).
