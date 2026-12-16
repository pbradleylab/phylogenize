#' @import Matrix
#' @importFrom ggtree %<+%
NULL

#--- Main ways to invoke phylogenize: ---#

ensure_output_dir <- function(out_dir, .opts=NULL) {
    if (!(dir.exists(out_dir)) &&
        !dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)) {
        pz.error(paste0("Could not create output directory: ", out_dir),
                 .opts=.opts)
    }
}

ensure_parent_dir <- function(path, .opts=NULL) {
    ensure_output_dir(dirname(path), .opts=.opts)
}

#' Run phylogenize and render a report
#'
#' Read community data, estimate species phenotypes, test gene associations,
#' and render an interactive HTML report. This is a convenient starting point
#' for a complete analysis.
#'
#' @details Pass options directly through \code{...} for this run, or set
#'   session defaults with \code{pz.options()}. Direct overrides do not change
#'   those defaults. Choose \code{which_phenotype="abundance"} and
#'   \code{diff_abund_method="ALDEx3"} to use ALDEx3; see
#'   \code{\link{ashr.diff.abund}} for its count and scale requirements.
#'
#'   The output directory is created if needed. Results are saved to
#'   \code{rds_output_file} inside \code{out_dir} unless that option is empty.
#'   The report uses the basename of \code{output_file} inside \code{out_dir}.
#'   The defaults are \code{"core_output.rds"}, \code{"results.html"}, and
#'   the current directory. Reference files must be available in \code{data_dir}.
#'
#' @param do_cache Turn on or off Rmarkdown's caching (default: TRUE).
#' @param reset_after Deprecated compatibility argument; options are resolved
#'   locally.
#' @param do_enr Generate enrichment tables? (default: TRUE)
#' @param ... Other parameters to override defaults (see ?pz.options for a full
#'   list).
#' @return A core result list containing \code{list_pheno}, \code{list_signif},
#'   optional \code{enr_tbls}, and the resolved \code{options} for this run.
#' @seealso \code{\link{phylogenize_core}}, \code{\link{render_core_report}},
#'   \code{\link{render_gene_report}}, \code{\link{pz.options}}
#' @export
phylogenize <- function(do_cache=TRUE,
                        reset_after=TRUE,
                        do_enr=TRUE,
                        ...) {
    
    opts <- pz.resolve.options(...)
    opts <- pz.resolve.options(
        .opts=opts,
        working_dir=normalizePath(getwd()),
        out_dir=normalizePath(opts("out_dir"), mustWork=FALSE)
    )
    poms_flag <- tolower(opts("core_method"))=="poms"
    ensure_output_dir(opts("out_dir"), .opts=opts)
    
    pz.message("Running the core of phylogenize...", .opts=opts)
    core <- phylogenize_core(do_POMS=poms_flag,
                             do_enr=do_enr,
                             ...,
                             .opts=opts)
    
    if (opts("rds_output_file") != "") {
        core_path <- file.path(opts("out_dir"),
                               opts("rds_output_file"))
        pz.message(paste0("Saving core results to ", core_path), .opts=opts)
        ensure_parent_dir(core_path, .opts=opts)
        saveRDS(object=core, file=core_path)
    }
    
    pz.message("Generating report...", .opts=opts)
    report_path <- file.path(
        opts("out_dir"),
        basename(opts("output_file"))
    )
    render_core_report(core,
                       output_file=opts("output_file"),
                       do_cache=do_cache,
                       reset_after=reset_after,
                       .opts=opts)
    pz.message(paste0("Report written to ", report_path), .opts=opts)
    return(core)
}


#' Run the core phylogenize pipeline
#'
#' Run the analysis without rendering an HTML report. You can save the returned
#' object and make reports later, which is useful for long analyses.
#'
#' @details This function resolves options from \code{pz.options()} defaults
#'   plus any overrides supplied through \code{...}, then passes that resolved
#'   option object through the pipeline.
#'   This function creates \code{out_dir}, but does not automatically save its
#'   return value as an RDS file. Use \code{saveRDS()} to keep it for later.
#'   Set \code{do_enr=FALSE} to skip enrichment, then use
#'   \code{augment_with_enrichments()} if you want to add it later.
#'
#' @param do_enr Run enrichment analysis. Can skip to save time (default: TRUE)
#' @param do_POMS Run the POMS method. Default: FALSE. It is also selected by
#'   \code{core_method="POMS"}.
#' @param force_return_data Request processed input data and metadata in the
#'   result. Data are also retained when needed by the workflow. Default: FALSE.
#' @param p.method Function returning an effect size and p-value per gene for
#'   classic regression methods. Default: \code{phylolm.fx.pv}. The
#'   \code{core_method} option selects the association method, including the
#'   resampling and POMS methods that use their own fitting routines.
#' @param ... Parameters to override defaults.
#' @param .opts Internal resolved options object.
#' @return A list containing \code{list_pheno} (including species phenotypes
#'   and the reference database), \code{list_signif} (gene-association results),
#'   optional \code{enr_tbls}, and \code{options}. Abundance phenotypes and
#'   their standard errors (posterior SDs with \code{use_ashr=TRUE}) are in
#'   \code{list_pheno$phenotype_results$phenotype}
#'   and \code{list_pheno$phenotype_results$pheno_sd}.
#' @seealso \code{\link{phylogenize}}, \code{\link{render_core_report}},
#'   \code{\link{render_gene_report}}
#' @export
phylogenize_core <- function(
        do_enr=TRUE,
	do_POMS = FALSE,
        force_return_data=FALSE,
        p.method=phylogenize:::phylolm.fx.pv,
        ...,
        .opts=NULL
) {
    dots <- list(...)
    opts <- pz.resolve.options(..., .opts=.opts)
    opts <- pz.resolve.options(
        .opts=opts,
        out_dir=normalizePath(opts("out_dir"), mustWork=FALSE)
    )
    ensure_output_dir(opts("out_dir"), .opts=opts)
    do_POMS <- do_POMS || (tolower(opts('core_method')) == "poms")
    if (do_POMS) {
        dots[["core_method"]] <- "poms"
        opts <- pz.resolve.options(.opts=opts, core_method="poms")
    }
    pz.message("I. Generating phenotypes...")
    list_pheno <- do.call(data_to_phenotypes,
                          c(list(save_data = (!do_POMS || force_return_data)),
                            list(.opts=opts),
                            dots))
    pz.message(paste0(
        "  .....Phenotypes generated for ",
        length(list_pheno[["phenotype_results"]][["phenotype"]]),
        " taxon/taxa across ",
        list_pheno[["pz.db"]][["ntaxa"]],
        " testable group(s)"
    ))
    pz.message("II. Performing association tests...")
    list_signif <- do.call(get_all_associated_genes,
                            c(list(list_pheno=list_pheno,
                                   p.method=p.method,
                                   .opts=opts),
                              dots))
    if (!is.null(list_signif)) {
        pz.message(paste0(
            "  .....Association testing returned ",
            nrow(list_signif[["results.matrix"]]),
            " gene-level result(s)"
        ))
    }
    if (!do_enr) {
        return(list(list_pheno=list_pheno,
                    list_signif=list_signif,
                    options=opts))
    }
    if (is.null(list_signif)) {
        pz.warning("Association testing returned no results; skipping enrichment.")
        return(list(list_pheno=list_pheno,
                    list_signif=list_signif,
                    enr_tbls=NULL,
                    options=opts))
    }
    #list_signif <- readRDS("list_signif.rds")
    pz.message("III. Performing enrichment tests...")
    enr_tbls <- get_enrichment_tbls(list_signif[["signif"]],
                                    list_signif[["signs"]],
                                    list_pheno[["pz.db"]],
                                    list_signif[["results.matrix"]],
                                    export=TRUE,
                                    print_out=TRUE,
                                    .opts=opts,
                                    ...)
    pz.message(paste0(
        "  .....Enrichment testing returned ",
        ifelse(is.null(enr_tbls), 0, nrow(enr_tbls)),
        " filtered enrichment row(s)"
    ))
    pz.message("Done!")
    return(list(list_pheno=list_pheno,
                list_signif=list_signif,
                enr_tbls=enr_tbls,
                options=opts))
}

#' Render a report from saved phylogenize results
#'
#' Create an interactive HTML report from a result object returned by
#' \code{phylogenize()} or \code{phylogenize_core()}. Read a saved RDS with
#' \code{readRDS()} before passing it here.
#'
#' @details This function renders from options stored in \code{core$options}
#'   plus any overrides supplied through \code{...}; it does not mutate
#'   \code{pz.options()} during rendering.
#'   The main HTML includes a taxon selector that filters plots and summary
#'   tables locally in the browser. Readers can select multiple taxa or restore
#'   all taxa without rerunning the analysis. Full output files retain all taxa.
#'   The \code{gene-pd.csv} export counts any positive gene value as presence
#'   by default (\code{gene_pd_min_frac=0}). Set
#'   \code{gene_pd_sort_by="relative_pd"} to sort all significant gene rows by
#'   descending PD across all taxa and effect directions, or choose another
#'   exported column such as \code{"n_present"}, \code{"fraction_present"}, or
#'   \code{"q.value"}. \code{gene_pd_decreasing=TRUE} is the default; set it to
#'   \code{FALSE} for ascending order. Missing values appear last in either
#'   direction. \code{gene_pd_sort_by=NULL} preserves the original taxon,
#'   effect direction, and q-value ordering. These options apply to the main
#'   report's PD CSV. The significance cutoff applies to q-values separately
#'   from the gene-matrix presence threshold.
#'
#' @param core Output from `phylogenize_core()` (a named list; see
#'   `?phylogenize_core`).
#' @param output_file HTML filename. Its basename is written inside
#'   \code{out_dir}; use \code{out_dir} to choose the destination directory.
#' @param report_input Optionally specify which notebook to knit (useful for
#'   testing).
#' @param do_cache Turn on or off R Markdown caching. Default: FALSE.
#' @param reset_after Deprecated compatibility argument; report options are
#'   resolved locally.
#' @param verbose Print resolved options before rendering.
#' @param ... Other options to override options in `core`.
#' @param .opts Internal resolved options object.
#' @return The path to the rendered HTML report.
#' @examples
#' \dontrun{
#' core <- readRDS("core_output.rds")
#' # Count any positive gene value and rank significant genes by decreasing PD.
#' render_core_report(core, out_dir="output/pd",
#'                    gene_pd_min_frac=0, gene_pd_sort_by="relative_pd",
#'                    gene_pd_decreasing=TRUE)
#' # Sort another CSV column in ascending order.
#' render_core_report(core, out_dir="output/qvalue",
#'                    gene_pd_sort_by="q.value", gene_pd_decreasing=FALSE)
#' }
#' @export
render_core_report <- function(core,
                               output_file="phylogenize-report.html",
                               report_input="phylogenize-report.Rmd",
                               do_cache=FALSE,
                               reset_after=TRUE,
                               verbose=FALSE,
                               ...,
                               .opts=NULL) {
    if (!("list_pheno" %in% names(core)) || !("list_signif" %in% names(core))) {
        pz.error(paste0(
	  "`core` does not look like Phylogenize2 output; did you pass ",
	  "a path to an RDS file instead of reading it with readRDS?"
	))
    }
    base_opts <- .opts
    if (is.null(base_opts) && "options" %in% names(core)) {
        base_opts <- core[["options"]]
    }
    opts <- pz.resolve.options(..., .opts=base_opts)
    opts <- pz.resolve.options(
        .opts=opts,
        working_dir=normalizePath(getwd()),
        out_dir=normalizePath(opts("out_dir"), mustWork=FALSE)
    )
    ensure_output_dir(opts("out_dir"), .opts=opts)
    p <- opts()
    if (verbose) {
        for (n in names(p)) {
            message(paste0(n, ": ", p[[n]]))
        }
    }
    report_template <- system.file("rmd",
                                   report_input,
                                   package="phylogenize")
    if (report_template == "" || !(file.exists(report_template))) {
        pz.error(paste0("Report template not found: ", report_input),
                 .opts=opts)
    }
    copied_template <- file.copy(report_template,
                                 opts("out_dir"),
                                 overwrite=TRUE)
    if (!isTRUE(copied_template)) {
        pz.error(paste0("Could not copy report template to output directory: ",
                        opts("out_dir")),
                 .opts=opts)
    }
    pz.message(paste0("Rendering report from ", report_input),
               level=1,
               .opts=opts)
    e <- environment()
    r <- rmarkdown::render(file.path(opts("out_dir"),
                                     report_input),
                           output_file=basename(output_file),
                           output_dir=opts("out_dir"),
                           output_options=list(
                               cache.path=opts("out_dir"),
                               cache=do_cache
                           ),
                           intermediates_dir=opts("out_dir"),
                           knit_root_dir=opts("out_dir"),
                           envir = e)
    r
}


#' Render selected gene profiles from saved phylogenize results
#'
#' Create a separate HTML report with circular trees, phenotype and gene-presence
#' rings, relative phylogenetic diversity, and PNG/SVG/PDF downloads. Association
#' tests are reused from \code{core}; they are not rerun.
#'
#' @details Supply at least one selection. Values within each selection are
#'   combined with OR; different selections are combined with AND. Gene IDs and
#'   family names match exactly and are case sensitive. Keywords match literal
#'   substrings in descriptions and annotation accessions, ignoring case.
#'
#'   Family-only and keyword searches include only the run's significant genes
#'   after its effect-size and presence filters, in either effect direction.
#'   Exact gene requests can include nonsignificant or untested genes present in
#'   the saved gene matrices; adding keywords always requires significance.
#'   Family selection requires an analysis run at \code{taxon_level="family"}.
#'   Species phenotypes must be available; POMS-only results are not supported.
#'
#'   Options stored in \code{core$options} are used with local overrides from
#'   \code{...}. The options \code{gene_plot_pd}, \code{gene_plot_max}, and
#'   \code{gene_plot_ids} apply only to this report. Plots with unavailable PD
#'   are included unless a narrower PD range is requested. Outputs go into
#'   \code{out_dir}; the HTML basename determines a separate asset directory and
#'   CSV name, so differently named reports can share an output directory. Keep
#'   the asset directory beside the HTML when sharing it.
#'
#' @seealso \code{\link{plot_gene_profile}} for one editable or interactive plot.
#' @param core Output from \code{phylogenize_core()} or \code{phylogenize()}.
#' @param genes Optional character vector of exact gene IDs.
#' @param families Optional character vector of exact modeled family names.
#' @param keywords Optional character vector of annotation search terms. A match
#'   to any term is sufficient; only significant genes are eligible.
#' @param output_file File name for the HTML report, written inside \code{out_dir}.
#' @param do_cache Turn R Markdown caching on or off.
#' @param verbose Print resolved report options before rendering.
#' @param ... Option overrides, including \code{out_dir} and plot filters.
#' @param .opts Internal resolved options object.
#' @return The path to the rendered HTML report.
#' @export
render_gene_report <- function(core, genes=NULL, families=NULL, keywords=NULL,
                                 output_file="phylogenize-gene-report.html",
                                 do_cache=FALSE, verbose=FALSE, ...,
                                 .opts=NULL) {
    if (!all(c("list_pheno", "list_signif") %in% names(core))) {
        pz.error("core must be the result of phylogenize_core() or phylogenize()")
    }
    base_opts <- .opts
    if (is.null(base_opts)) base_opts <- core$options
    opts <- pz.resolve.options(..., .opts=base_opts)
    data <- gene.report.data(core, genes, families, keywords, .opts=opts)
    stem <- gsub("[^[:alnum:]_.-]", "_",
                  tools::file_path_sans_ext(basename(output_file)))
    core$gene_report <- list(data=data, genes=genes, families=families,
                             keywords=keywords, asset_dir=paste0(stem, "-plots"),
                             csv_file=paste0(stem, "-genes.csv"))
    render_core_report(core, output_file=output_file,
                        report_input="phylogenize-gene-report.Rmd",
                        do_cache=do_cache, verbose=verbose, .opts=opts)
}


#' Add enrichments after the fact to a phylogenize core object.
#' 
#' @details Options stored in \code{core$options} are used with local overrides
#'   from \code{...}. If the object has no saved options, session defaults are
#'   used. Association tests are reused, and enrichment tables are exported to
#'   the resolved \code{out_dir}.
#'
#' @param core The named list obtained from running `phylogenize_core()`.
#' @param ... Option overrides.
#' @param .opts Internal resolved options object.
#' @return The core object with enrichment results in \code{enr_tbls}.
#' @export
augment_with_enrichments <- function(core, ..., .opts=NULL) {
    base_opts <- .opts
    if (is.null(base_opts) && "options" %in% names(core)) {
        base_opts <- core[["options"]]
    }
    opts <- pz.resolve.options(..., .opts=base_opts)
    core[["enr_tbls"]] <- get_enrichment_tbls(
        core[["list_signif"]][["signif"]],
        core[["list_signif"]][["signs"]],
        core[["list_pheno"]][["pz.db"]],
        core[["list_signif"]][["results.matrix"]],
        export=TRUE,
        print_out=TRUE,
        ...,
        .opts=opts)
    core
}


#' Perform either phylogenetic regression or POMS.
#'
#' @param list_pheno A list, the result of data_to_phenotypes
#' @param abd.meta A list consisting of a species abundance matrix and the
#'     metadata (from read.abd.metadata or data_to_phenotypes).
#' @param ... Parameters to override defaults.
#' @export
get_all_associated_genes <- function(list_pheno,
    p.method=phylolm.fx.pv,
    ...,
    .opts=NULL) {
        opts <- pz.resolve.options(..., .opts=.opts)
        do_POMS <- (tolower(opts('core_method')) == "poms")
        spec_taxa <- opts('only_specific_taxa')
        if (!do_POMS) {
            pz.message("  A) Getting all associated genes")
            phenotype <- list_pheno$phenotype_results$phenotype
            taxaN <- names(which(pheno_nonzero_var(phenotype, list_pheno$pz.db$species)))
            if (pz.should.message(level=1, .opts=opts)) {
                pz.message(paste0("  .....All valid taxa: ",
                                  paste(taxaN, collapse = ", ")),
                           level = 1,
                           .opts=opts)
            }
            if (!is.null(spec_taxa)) { taxaN <- intersect(taxaN, spec_taxa )}
            if (pz.should.message(level=1, .opts=opts)) {
                pz.message(paste0("  .....Valid taxa (after filtering): ",
                                  paste(taxaN, collapse=", ")),
                           level=1,
                           .opts=opts)
            }
            if (length(taxaN) == 0) pz.error("Error: no taxa found. If you provided any, check that they are spelled correctly")
	    pz.message("  .....Running plm on valid taxa")
            pz.message(paste0("  ..........Testing ", length(taxaN), " taxon/taxa"))
            if (opts('ncl') > 1) {
                pz.message(paste0(
                    "  ..........Using ",
                    opts('ncl'),
                    " parallel worker(s)"
                ))
            }
            assoc_opts <- opts
            if (opts('ncl') <= 1) {
                assoc_opts <- pz.resolve.options(.opts=opts,
                                                 separate_process=FALSE)
            }
            results <- result.wrapper.plm(taxa=taxaN,
                pheno=phenotype,
                tree=list_pheno$pz.db$trees[taxaN],
                clusters=list_pheno$pz.db$species[taxaN],
                proteins=list_pheno$pz.db$gene.presence[taxaN],
                method=p.method,
                .opts=assoc_opts)
        } else {
	    pz.message("  A) Getting all associated genes")
            taxaN <- names(list_pheno$pz.db$species)
            if (pz.should.message(level=2, .opts=opts)) {
                pz.message(paste0("  .....All valid taxa: ",
                                  paste(taxaN, collapse = ", ")),
                           level = 2,
                           .opts=opts)
            }
            if (!is.null(spec_taxa)) {
                taxaN <- intersect(taxaN, spec_taxa)
            }
            if (pz.should.message(level=1, .opts=opts)) {
                pz.message(paste0("  .....Valid taxa: ",
                                  paste(taxaN, collapse=", ")),
                           level=1,
                           .opts=opts)
            }
            if (length(taxaN) == 0) pz.error("Error: no taxa found. If you provided any, check that they are spelled correctly")
            pz.message(paste0("  ..........Running POMS for ", length(taxaN), " taxon/taxa"))
            results <- result.wrapper.plm(taxa=taxaN,
                pheno=NULL,
                tree=list_pheno$pz.db$trees[taxaN],
                clusters=list_pheno$pz.db$species[taxaN],
                proteins=list_pheno$pz.db$gene.presence[taxaN],
                method=p.method,
                poms=TRUE,
                abd.meta=list_pheno$abd.meta,
                .opts=opts,
                ...
            )
        }
    
    pz.message(paste0("  ..........Rows that remain: ", length(results)))
    pz.message("  ..........Trimming any results that didn't get dropped")
    # trim out any that didn't get dropped
    result_lens <- vapply(results, length, 1L)
    results <- results[names(which(na.omit(result_lens>0)))]

    pz.message(paste0("  ..........Rows that remain after trimming: ", length(results)))
    results <- results[!vapply(results, is.null, logical(1))]
    pz.message(paste0("  ..........Rows that remain after checking if not null: ", length(results)))
    pz.message("  B) Summarizing significant associations")
    return(get_signif_associated_genes(list_pheno$pz.db, results, ..., .opts=opts))
}

#' Process genes by significance threshold.
#'
#' @param pz.db A database (typically obtained with \code{import.pz.db}).
#' @param results Results object from \code{get_all_associated_genes}.
#' @param ... Parameters to override defaults.
#' @export
get_signif_associated_genes <- function(pz.db,
                                        results,
                                        ...,
                                        .opts=NULL) {
    pz.message("  ..........Processing genes by significance threshold")
    opts <- pz.resolve.options(..., .opts=.opts)
    if (length(results) == 0) {
        pz.message("  ..........No successful repermulize results to process.")
        return(NULL)
    }

    pz.message("  ..........Making sigs")
    signif <- make.sigs(results, ..., .opts=opts)
    pz.message("  ..........Making signs")
    signs <- make.signs(results)
    pz.message("  ..........Getting positive sigs")
    pos.sig <- nonequiv.pos.sig(results, min_fx=opts('min_fx'), .opts=opts)
    pz.message("  ..........Getting negative sigs")
    neg.sig <- nonequiv.pos.sig(results, min_fx=opts('min_fx'), dir=-1, .opts=opts)
    pz.message("  ..........Make results matrix")
    results.matrix <- make.results.matrix(results) %>%
        dplyr::filter(!is.na(p.value)) %>%
        dplyr::group_by(taxon) %>%
        dplyr::mutate(q.value = qvals(p.value, ..., .opts=opts)) %>%
        dplyr::arrange(taxon, q.value) %>%
        dplyr::ungroup()
    pz.message(paste0(
        "  ..........Results matrix contains ",
        nrow(results.matrix),
        " row(s)"
    ))
    phy.with.pos.sigs <- names(which(sapply(pos.sig, length) > 0))
    phy.with.neg.sigs <- names(which(sapply(neg.sig, length) > 0))
    pz.message("  ..........Add sig descriptions")
    pos.sig.descs <- add.sig.descs(phy.with.pos.sigs, pos.sig, pz.db$gene.to.fxn)
    pos.sig.thresh <- threshold.pos.sigs(
        pz.db,
        phy.with.pos.sigs,
        pos.sig,
        ...,
        .opts=opts
    )
    pos.sig.thresh.descs <- add.sig.descs(phy.with.pos.sigs,
                                          pos.sig.thresh,
                                          pz.db$gene.to.fxn)
    neg.sig.descs <- add.sig.descs(phy.with.neg.sigs, neg.sig, pz.db$gene.to.fxn)
    neg.sig.thresh <- threshold.pos.sigs(
        pz.db,
        phy.with.neg.sigs,
        neg.sig,
        ...,
        .opts=opts
    )
    neg.sig.thresh.descs <- add.sig.descs(
        phy.with.neg.sigs,
        neg.sig.thresh,
        pz.db$gene.to.fxn
    )
    pz.message("  ..........Recalculate sigs")
    # recalculate, since some of these may go away
    phy.with.pos.sigs <- names(which(sapply(pos.sig.thresh, length) > 0))
    phy.with.neg.sigs <- names(which(sapply(neg.sig.thresh, length) > 0))
    phy.with.sigs <- union(phy.with.pos.sigs, phy.with.neg.sigs)
    pz.message(paste0(
        "  ..........Taxa with positive significant genes: ",
        length(phy.with.pos.sigs)
    ))
    pz.message(paste0(
        "  ..........Taxa with negative significant genes: ",
        length(phy.with.neg.sigs)
    ))
    pz.message(paste0("  ..........Remaining results: ", length(results)))
    return(list(
        results = results, #1
        signif = signif, #2
        signs = signs, #3
        pos.sig = pos.sig, #4
        results.matrix = results.matrix, #5
        phy.with.sigs = phy.with.sigs, #6
        pos.sig.descs = pos.sig.descs, #7
        pos.sig.thresh = pos.sig.thresh, #8
        pos.sig.thresh.descs = pos.sig.thresh.descs, #9
        neg.sig = neg.sig, #10
        neg.sig.descs = neg.sig.descs, #11
        neg.sig.thresh = neg.sig.thresh, #12
        neg.sig.thresh.descs = neg.sig.thresh.descs, #13
        phy.with.pos.sigs = phy.with.pos.sigs, #14
        phy.with.neg.sigs = phy.with.neg.sigs #15
    ))
}


# Collapse one cell that may contain a scalar or nested vector.
collapse_enrichment_cell <- function(x, sep=";") {
    x <- unlist(x, recursive=TRUE, use.names=FALSE)
    if (length(x) == 0 || all(is.na(x))) {
        return(NA_character_)
    }
    paste(x, collapse=sep)
}

normalize_enrichment_gene_ids <- function(enrichment.tbl) {
    if ("geneID" %in% names(enrichment.tbl) && is.list(enrichment.tbl$geneID)) {
        enrichment.tbl$geneID <- vapply(enrichment.tbl$geneID,
                                        collapse_enrichment_cell,
                                        character(1),
                                        sep="/")
    }
    enrichment.tbl
}

flatten_csv_list_cols <- function(tbl, sep=";") {
    tbl[] <- lapply(tbl, function(col) {
        if (is.list(col)) {
            vapply(col,
                   collapse_enrichment_cell,
                   character(1),
                   sep=sep)
        } else {
            col
        }
    })
    tbl
}

#' Get enrichment tables.
#'
#' @param signif Significant genes.
#' @param signs Signs of effect sizes.
#' @param pz.db A database (typically obtained with \code{import.pz.db}).
#' @param results.matrix Matrix of full results.
#' @param export Write enrichment tables to disk? (Default: FALSE)
#' @param kegg_pw_data Optional downloaded KEGG pathway data from
#'   \code{clusterProfiler::download_KEGG("ko", keggType="KEGG")}.
#' @param kegg_mod_data Optional downloaded KEGG module data from
#'   \code{clusterProfiler::download_KEGG("ko", keggType="MKEGG")}.
#' @param use_kegg_cache Reuse downloaded KEGG data from disk when available?
#'   (Default: TRUE)
#' @param kegg_cache_file File name for the KEGG cache, relative to
#'   \code{pz.options("out_dir")} unless an absolute path is supplied.
#' @param ... Parameters to override defaults.
#' @export
get_enrichment_tbls <- function(signif,
                                signs,
                                pz.db,
                                results.matrix,
                                export=FALSE,
                                kegg_pw_data=NULL,
                                kegg_mod_data=NULL,
                                use_kegg_cache=TRUE,
                                kegg_cache_file="kegg-cache.rds",
                                ...,
                                .opts=NULL) {
    opts <- pz.resolve.options(..., .opts=.opts)
    pretty.enr.tbl <- NULL
    enr.overlap <- NULL
    completed_results_note <- paste0(
        "Other completed results are still available in the report, ",
        "including phenotype calculations and gene-association results."
    )
    kegg_cache_path <- kegg_cache_file
    if (!grepl("^(/|[A-Za-z]:[/\\\\])", kegg_cache_path)) {
        kegg_cache_path <- file.path(opts("out_dir"), kegg_cache_path)
    }
    if (use_kegg_cache && (is.null(kegg_pw_data) || is.null(kegg_mod_data)) &&
        file.exists(kegg_cache_path)) {
        pz.message(paste0("  .....Reading KEGG cache from ", kegg_cache_path))
        kegg_cache <- tryCatch(readRDS(kegg_cache_path),
                               error=function(e) {
                                   pz.warning(paste(
                                       "Could not read KEGG cache:",
                                       conditionMessage(e)
                                   ))
                                   NULL
                               })
        if (is.null(kegg_pw_data) && !is.null(kegg_cache[["KEGG"]])) {
            kegg_pw_data <- kegg_cache[["KEGG"]]
        }
        if (is.null(kegg_mod_data) && !is.null(kegg_cache[["MKEGG"]])) {
            kegg_mod_data <- kegg_cache[["MKEGG"]]
        }
    }
    if (is.null(kegg_pw_data)) {
        pz.message("  .....Downloading KEGG pathway annotations")
        kegg_pw_data <- clusterProfiler::download_KEGG("ko", keggType="KEGG")
    }
    if (is.null(kegg_mod_data)) {
        pz.message("  .....Downloading KEGG module annotations")
        kegg_mod_data <- clusterProfiler::download_KEGG("ko", keggType="MKEGG")
    }
    if (use_kegg_cache) {
        pz.message(paste0("  .....Writing KEGG cache to ", kegg_cache_path), level=2)
        tryCatch({
            cache_dir <- dirname(kegg_cache_path)
            ensure_output_dir(cache_dir, .opts=opts)
            saveRDS(list(KEGG=kegg_pw_data, MKEGG=kegg_mod_data),
                    kegg_cache_path)
        }, error=function(e) {
            pz.warning(paste("Could not write KEGG cache:",
                             conditionMessage(e)))
        })
    }
    enrichment_failed <- FALSE
    enrichment.tbl <- tryCatch(
        multi.kegg.enrich(signif,
                          signs,
                          pz.db$gene.to.fxn,
                          kegg_pw=kegg_pw_data,
                          kegg_mod=kegg_mod_data),
        error=function(e) {
            enrichment_failed <<- TRUE
            pz.warning(paste0(
                "KEGG enrichment could not be completed: ",
                conditionMessage(e), "\n", completed_results_note
            ), .opts=opts)
            NULL
        }
    )
    pz.message(paste0(
        "  .....Raw enrichment rows: ",
        ifelse(is.null(enrichment.tbl), 0, nrow(enrichment.tbl))
    ))
    if (enrichment_failed) {
        return(NULL)
    }
    if (is.null(enrichment.tbl) || nrow(enrichment.tbl) == 0) {
        pz.message(paste0(
            "No KEGG enrichment was found. This can occur when no significant ",
            "genes in the tested effect direction have KEGG annotations, or ",
            "when no pathways or modules can be tested. ",
            completed_results_note
        ), .opts=opts)
        return(NULL)
    }
    if (!is.null(enrichment.tbl)) {
        enrichment.tbl <- normalize_enrichment_gene_ids(enrichment.tbl)
        enrichment.tbl <- dplyr::filter(enrichment.tbl,
                                        qvalue <= 0.25, enr.estimate > 1)
        pz.message(paste0(
            "  .....Filtered enrichment rows: ",
            nrow(enrichment.tbl)
        ))
        if (nrow(enrichment.tbl) == 0) {
            pz.message(paste0(
                "No significant KEGG enrichment was found: no pathways or ",
                "modules passed the enrichment filters (q-value <= 0.25 and ",
                "enrichment estimate > 1). ", completed_results_note
            ), .opts=opts)
        }
        pretty.enr.tbl <- dplyr::select(enrichment.tbl,
                                        taxon,
                                        cutoff,
                                        ID,
                                        Description,
                                        qvalue,
                                        enr.estimate) %>%
            dplyr::rename(Gene_significance=cutoff,
                          Taxon=taxon,
                          Description=Description,
                          q_value=qvalue,
                          Enrichment_odds_ratio=enr.estimate) %>%
            dplyr::arrange(factor(Gene_significance, levels=names(signif[[1]])),
                           Taxon,
                           q_value)
        if (export) {
            pz.message("  .....Writing enrichment table")
            write.csv(file=file.path(opts('out_dir'),
                                     "enr-table.csv"),
                      flatten_csv_list_cols(pretty.enr.tbl))
        }
    }
    if (!is.null(pretty.enr.tbl)) {
        accession_to_fxn <- pz.db$gene.to.fxn %>%
            dplyr::select(accession, gene, `function`) %>%
            dplyr::distinct()
        if (nrow(enrichment.tbl) > 0) {
            effect_lookup <- results.matrix %>%
                dplyr::select(taxon, gene, effect.size) %>%
                dplyr::rename(mapped_gene=gene,
                              effectsize=effect.size)
            enr.overlap <- dplyr::select(enrichment.tbl,
                                         taxon,
                                         cutoff,
                                         ID,
                                         Description,
                                         geneID) %>%
                tidyr::separate_longer_delim(geneID, delim="/") %>%
                dplyr::left_join(.,
                                 accession_to_fxn,
                                 by=c("geneID"="accession")) %>%
                dplyr::rename(gene=geneID,
                              mapped_gene=gene,
                              description=`function`) %>%
                dplyr::left_join(effect_lookup,
                                 by=c("taxon", "mapped_gene"))
            if (export) {
                pz.message("  .....Writing enrichment overlap tables")
                enr.overlap <- flatten_csv_list_cols(enr.overlap)
                write.csv(file=file.path(opts('out_dir'),
                                         "enr-overlaps.csv"),
                          enr.overlap)
                write.csv(file=file.path(opts('out_dir'),
                                         "enr-overlaps-sorted.csv"),
                          dplyr::arrange(enr.overlap,
                                         taxon,
                                         factor(cutoff,
                                                levels=names(signif[[1]])),
                                         desc(effectsize)))
            }
        }
    }
    return(pretty.enr.tbl)
}  
