#!/usr/bin/env Rscript

# Rebuild documentation figures with the package's report plotting functions.
# No biological input files, database downloads, or network access are needed.
script_arg <- grep("^--file=", commandArgs(), value=TRUE)
if (length(script_arg) != 1) stop("Run this script with Rscript")
repo_root <- normalizePath(file.path(dirname(sub("^--file=", "", script_arg)), ".."))
docs_dir <- file.path(repo_root, "docs")
figure_dir <- file.path(docs_dir, "figures")
dir.create(figure_dir, recursive=TRUE, showWarnings=FALSE)
suppressPackageStartupMessages(pkgload::load_all(
    file.path(repo_root, "package", "phylogenize"), quiet=TRUE))
if (!rmarkdown::pandoc_available()) stop("Pandoc is required to build the HTML gallery")
if (Sys.which("zip") == "") stop("The zip executable is required to package the gallery")

set.seed(20261202)
opts <- phylogenize:::pz.resolve.options(
    which_phenotype="prevalence", which_envir="simulated environment",
    taxon_level="family", core_method="phylolm", minimum=3, min_fx=0,
    gene_plot_ids=NULL, gene_plot_max=Inf, gene_plot_pd=c(0, 1),
    error_to_file=FALSE, verbosity=0, use_rmd_params=FALSE
)
families <- c("Demo_family_A", "Demo_family_B")
gene_ids <- c("demo_transport", "demo_kinase", "demo_stress",
              "demo_regulator", "demo_background", "demo_unannotated")
trees <- presence <- taxonomy <- phenotypes <- model_results <- list()
for (i in seq_along(families)) {
    family <- families[i]
    tips <- sprintf("%s%02d", LETTERS[i], 1:24)
    tr <- ape::ladderize(ape::rcoal(length(tips), tip.label=tips))
    ordered_tips <- tr$tip.label[tr$edge[tr$edge[, 2] <= length(tips), 2]]
    transport <- as.integer(tips %in% ordered_tips[1:12])
    kinase <- sample(rep(0:1, each=12))
    stress <- transport
    stress[c(3, 19)] <- 1 - stress[c(3, 19)]
    mtx <- rbind(transport, kinase, stress, 1 - transport,
                  sample(rep(0:1, each=12)), sample(rep(0:1, each=12)))
    dimnames(mtx) <- list(gene_ids, tips)
    phenotype <- setNames(-1.9 + 3.7 * transport + 0.7 * kinase +
                            stats::rnorm(length(tips), sd=0.45), tips)
    trees[[family]] <- tr
    presence[[family]] <- Matrix::Matrix(mtx, sparse=TRUE)
    taxonomy[[family]] <- tibble::tibble(
        cluster=tips, species=paste("Simulated species", tips), family=family)
    phenotypes[[family]] <- phenotype
    # Use the real phylogenetic model and significance filters on simulated data.
    model_results[[family]] <- vapply(gene_ids, function(g) {
        phylogenize::phylolm.fx.pv(mtx[g, ], phenotype, tr)
    }, c(Estimate=0, p.value=0, StdErr=0, df=0))
}
pz.db <- list(
    trees=trees, gene.presence=presence, taxonomy=dplyr::bind_rows(taxonomy),
    species=lapply(trees, function(tr) tr$tip.label), ntaxa=length(trees),
    gene.to.fxn=tibble::tibble(
        gene=gene_ids, accession=NA_character_,
        `function`=c("Example membrane transport protein", "Example protein kinase",
                      "Example stress-response protein", "Example transcription regulator",
                      "Example background gene", "Unannotated example gene")
    )
)
phenotype <- unlist(phenotypes, use.names=FALSE)
names(phenotype) <- unlist(lapply(phenotypes, names), use.names=FALSE)
core <- list(
    list_pheno=list(pz.db=pz.db, phenotype_results=list(
        phenotype=phenotype, phenoP=0, mapped.observed=names(phenotype))),
    list_signif=phylogenize::get_signif_associated_genes(pz.db, model_results, .opts=opts),
    options=opts
)
scale <- phylogenize::get.pheno.plotting.scales(phenotype, trees, .opts=opts)
plotted_trees <- phylogenize::plot.phenotype.trees(
    phenotype, trees, pz.db$taxonomy, scale, .opts=opts)
family <- families[1]
phenotype_plot <- phylogenize::non.interactive.plot(
    plotted_trees[[family]], name=family, plabel="prevalence")
# Leave room for the report's species and phenotype labels in the small preview.
phenotype_plot <- phenotype_plot +
    ggplot2::xlim(0, max(phenotype_plot$data$x) * 2)
phenotype_widget <- phylogenize::interactive.plot(
    plotted_trees[[family]], name=family, plabel="prevalence")
sig_genes <- union(core$list_signif$pos.sig.thresh[[family]],
                    core$list_signif$neg.sig.thresh[[family]])
if (!all(c("demo_transport", "demo_regulator") %in% sig_genes)) {
    stop("The simulated example no longer produces the intended significant genes")
}
heatmap_plot <- phylogenize::single.cluster.plot(
    presence[[family]], sig_genes, trees[[family]], plotted_trees[[family]],
    taxon=family, .opts=opts)
distributions <- phylogenize::plot.pheno.distributions(phenotype, pz.db, .opts=opts)
gene_data <- phylogenize:::gene.report.data(core, families=family, .opts=opts)
ring_plots <- lapply(c("demo_transport", "demo_regulator"), function(gene_id) {
    g <- gene_data[gene_data$gene == gene_id, ]
    subtitle <- paste(g$description, paste("Family:", family),
        sprintf("%s; q=%.2g; effect=%.2g; relative PD=%.3g; carriers=%d/%d",
                g$direction, g$q.value, g$effect.size, g$relative_pd,
                g$n_present, g$n_species), sep="\n")
    phylogenize:::double_ring(
        ggtree::ggtree(trees[[family]], layout="circular"), phenotype,
        presence[[family]][gene_id, ], scale, name=paste("Gene:", gene_id),
        desc=subtitle, taxonomy=pz.db$taxonomy, .opts=opts)
})
# The plots use sans-serif text; embed one font family instead of three.
ring_font <- gdtools::font_liberation("sans")
ring_fonts <- gdtools::font_set(sans=ring_font, serif=ring_font,
                               mono=ring_font, symbol=ring_font)
ring_widgets <- lapply(ring_plots, function(plot) {
    ggiraph::girafe(ggobj=plot, width_svg=8, height_svg=8,
        font_set=ring_fonts,
        options=list(ggiraph::opts_toolbar(saveaspng=FALSE, hidden="selection"),
                      ggiraph::opts_zoom(min=1, max=10)))
})
ggplot2::ggsave(file.path(figure_dir, "phenotype-tree.png"), phenotype_plot,
                width=11, height=8, dpi=130, bg="white")
ggplot2::ggsave(file.path(figure_dir, "gene-heatmap.png"), heatmap_plot,
                width=10, height=7, dpi=130, bg="white")
ggplot2::ggsave(file.path(figure_dir, "gene-profile.png"), ring_plots[[1]],
                width=8, height=8, dpi=150, bg="white")

# Widgets are inlined in the gallery so it remains interactive as a single file.
rmarkdown::render(
    file.path(docs_dir, "report-examples.Rmd"),
    output_file="report-examples.html", output_dir=docs_dir,
    intermediates_dir=tempdir(), knit_root_dir=docs_dir, envir=environment(), quiet=TRUE
)
local({
    old_dir <- setwd(docs_dir)
    on.exit(setwd(old_dir))
    utils::zip("report-examples.zip", "report-examples.html", flags="-9Xq",
                zip=Sys.which("zip"))
})
message("Built documentation previews and interactive gallery in ", docs_dir)
