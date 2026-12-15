#' Plot one gene's tree and phenotype rings from saved results
#'
#' Create an individual circular tree with an inner phenotype ring and an outer
#' gene presence/absence ring, using the same plot as \code{render_gene_report()}.
#' Association statistics and relative PD are shown in the subtitle.
#'
#' @details Gene and taxon names match exactly and are case sensitive. Taxon
#'   names refer to the modeled rank in \code{core}, such as a family or order.
#'   If a gene occurs in several modeled taxa, supply \code{taxon} to choose one.
#'   Nonsignificant and untested genes can be explored when they exist in the
#'   saved gene matrices. At least two species must have finite phenotypes and
#'   be shared by the selected tree and gene matrix. POMS-only results without
#'   species phenotypes are not supported.
#'
#'   Options saved in \code{core$options} are used with local overrides from
#'   \code{...}. Gene presence in both the outer ring and the displayed PD uses
#'   \code{gene_min_frac}; use \code{gene_min_frac=0} to count any positive value.
#'   Phenotype colors use the same overall scale as the gene report. Report
#'   selection options \code{gene_plot_ids}, \code{gene_plot_pd}, and
#'   \code{gene_plot_max} do not restrict an explicitly requested plot.
#'
#'   The default return value can be customized with ggplot2 layers and saved
#'   with \code{ggplot2::ggsave()}. With \code{interactive=TRUE}, hover over tips
#'   for species, phenotype, and gene-presence details, and use the zoom controls.
#'   Interactive widgets can be saved with \code{htmlwidgets::saveWidget()}.
#'   Plotting reuses saved results without rerunning association tests or
#'   creating report files. The input core object and session defaults are
#'   preserved.
#'
#' @param core Output from \code{phylogenize_core()} or \code{phylogenize()}.
#'   Read an RDS path with \code{readRDS()} first.
#' @param gene One exact gene ID from the saved gene matrices.
#' @param taxon One exact modeled taxon name. Can be omitted when the gene
#'   occurs in only one available taxon.
#' @param interactive Logical. Return a ggiraph widget with hover and zoom
#'   instead of an editable ggplot. Default: FALSE.
#' @param ... Local option overrides, such as \code{gene_min_frac},
#'   \code{prev_color_low}, or \code{spec_color_high}.
#' @return A ggplot/ggtree object, or a ggiraph HTML widget when
#'   \code{interactive=TRUE}.
#' @seealso \code{\link{render_gene_report}}
#' @examples
#' \dontrun{
#' core <- readRDS("core_output.rds")
#' p <- plot_gene_profile(core, gene="your_gene_id", taxon="Lachnospiraceae",
#'                        gene_min_frac=0)
#' p
#' p + ggplot2::labs(title="My gene profile")
#' ggplot2::ggsave("gene-profile.png", p, width=8, height=8)
#'
#' widget <- plot_gene_profile(core, gene="your_gene_id",
#'                             taxon="Lachnospiraceae", gene_min_frac=0,
#'                             interactive=TRUE)
#' widget
#' htmlwidgets::saveWidget(widget, "gene-profile.html")
#' }
#' @export
plot_gene_profile <- function(core, gene, taxon=NULL, interactive=FALSE, ...) {
    if (!is.list(core) || !is.list(core$list_pheno) ||
        !is.list(core$list_pheno$pz.db)) {
        stop("core must be the result of phylogenize_core() or phylogenize()",
             call.=FALSE)
    }
    opts <- pz.resolve.options(..., .opts=core$options)
    valid_id <- function(value) {
        is.character(value) && length(value) == 1 && !is.na(value) &&
            nzchar(trimws(value))
    }
    if (!valid_id(gene)) {
        pz.error("gene must be one nonempty gene ID", .opts=opts)
    }
    if (!is.null(taxon) && !valid_id(taxon)) {
        pz.error("taxon must be NULL or one nonempty taxon name", .opts=opts)
    }
    if (!is.logical(interactive) || length(interactive) != 1 || is.na(interactive)) {
        pz.error("interactive must be TRUE or FALSE", .opts=opts)
    }
    pz.db <- core$list_pheno$pz.db
    taxa <- intersect(names(pz.db$trees), names(pz.db$gene.presence))
    taxa <- taxa[vapply(taxa, function(tn) {
        gene %in% rownames(pz.db$gene.presence[[tn]])
    }, logical(1))]
    if (length(taxa) == 0) {
        pz.error(paste0("Gene '", gene, "' was not found in the saved gene matrices"),
                 .opts=opts)
    }
    if (is.null(taxon)) {
        if (length(taxa) > 1) {
            pz.error(paste0("Gene '", gene, "' occurs in multiple taxa; supply taxon. ",
                            "Available taxa: ", paste(taxa, collapse=", ")), .opts=opts)
        }
        taxon <- taxa[[1]]
    }
    if (!taxon %in% taxa) {
        pz.error(paste0("Gene '", gene, "' was not found in taxon '", taxon,
                        "'. Available taxa: ", paste(taxa, collapse=", ")), .opts=opts)
    }
    phenotype <- core$list_pheno$phenotype_results$phenotype
    if (is.null(phenotype) || is.null(names(phenotype)) ||
        !any(is.finite(phenotype))) {
        pz.error("Gene profiles require saved species phenotypes; POMS-only results are not supported",
                 .opts=opts)
    }
    # An exact request is independent of filters used to select report galleries.
    opts <- pz.resolve.options(gene_plot_ids=NULL, gene_plot_pd=c(0, 1),
                                gene_plot_max=Inf, .opts=opts)
    selected_core <- core
    selected_core$list_pheno$pz.db$trees <- pz.db$trees[taxon]
    selected_core$list_pheno$pz.db$gene.presence <- pz.db$gene.presence[taxon]
    data <- gene.report.data(selected_core, genes=gene, .opts=opts)
    if (is.null(data)) {
        pz.error(paste0("A gene profile requires at least two species shared by ",
                        "the tree, gene matrix, and finite phenotypes"), .opts=opts)
    }
    phenoP <- core$list_pheno$phenotype_results$phenoP
    if (is.null(phenoP)) phenoP <- 0
    scale <- get.pheno.plotting.scales(phenotype[is.finite(phenotype)],
                                       pz.db$trees, phenoP, .opts=opts)
    plot <- gene.ring.plot(pz.db, phenotype, data, scale, .opts=opts)
    if (!interactive) return(plot)
    ggiraph::girafe(ggobj=plot, width_svg=8, height_svg=8,
                    options=list(ggiraph::opts_zoom(min=1, max=10)))
}

#' Build one ring plot for both the public plotting function and HTML reports.
#' @noRd
gene.ring.plot <- function(pz.db, phenotype, result, scale, ..., .opts=NULL,
                            .tree=NULL) {
    opts <- pz.resolve.options(..., .opts=.opts)
    tn <- result$taxon[[1]]
    gene <- result$gene[[1]]
    if (is.null(.tree)) {
        tips <- Reduce(intersect, list(pz.db$trees[[tn]]$tip.label,
                                       colnames(pz.db$gene.presence[[tn]]),
                                       names(phenotype)[is.finite(phenotype)]))
        .tree <- ggtree::ggtree(ape::keep.tip(pz.db$trees[[tn]], tips), layout="circular")
    }
    subtitle <- paste(
        paste(strwrap(result$description, width=65), collapse="\n"),
        paste0(tools::toTitleCase(opts('taxon_level')), ": ", tn),
        if (result$significant) "Significant" else "Not significant / not tested",
        sprintf("%s; q=%.2g; effect=%.2g; relative PD=%.3g; carriers=%d/%d",
                if (is.na(result$direction)) "Untested" else as.character(result$direction),
                result$q.value, result$effect.size, result$relative_pd,
                result$n_present, result$n_species), sep="\n")
    double_ring(.tree, phenotype, pz.db$gene.presence[[tn]][gene, ], scale,
                 name=paste("Gene:", gene), desc=subtitle, taxonomy=pz.db$taxonomy,
                 .opts=opts)
}
