# Run during the build and through the final image entrypoint in CI.
# All test data are synthetic; this check needs neither databases nor a network.
suppressPackageStartupMessages(library(phylogenize))
description <- utils::packageDescription("phylogenize")
fields <- unlist(description[c("Depends", "Imports", "Suggests")], use.names=FALSE)
packages <- unique(trimws(gsub("\\s*\\([^)]*\\)", "",
                               unlist(strsplit(paste(fields, collapse=","), ",")))))
packages <- setdiff(packages[nzchar(packages)], "R")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) stop("Missing or unloadable R dependencies: ", paste(missing, collapse=", "))
stopifnot(utils::packageVersion("ALDEx3") >= "1.4.0")
stopifnot(utils::packageVersion("ANCOMBC") == "2.12.0")
stopifnot(utils::packageVersion("CVXR") == "1.0.15")
stopifnot("solve" %in% getNamespaceExports("CVXR"))
stopifnot("repermulize_wrapper" %in% getNamespaceExports("repermulize"))
stopifnot(rmarkdown::pandoc_available())
tools <- Sys.which(c("vsearch", "appspam", "zip"))
stopifnot(all(nzchar(tools)), all(file.access(tools, 1) == 0))
stopifnot(file.exists(pz.options("appspam_path")))
stopifnot(normalizePath(pz.options("appspam_path")) == normalizePath(tools[["appspam"]]))
stopifnot(system2(tools[["vsearch"]], "--version", stdout=FALSE, stderr=FALSE) == 0)
stopifnot(system2(tools[["appspam"]], "--help", stdout=FALSE, stderr=FALSE) == 0)

set.seed(42)
species <- paste0("species", 1:12)
samples <- paste0("sample", 1:12)
metadata <- data.frame(sample=samples,
    env=factor(rep(c("control", "case"), each=6), levels=c("control", "case")),
    dataset=factor("demo"), microbial_load=rep(c(1e8, 2e8), each=6))
counts <- matrix(stats::rpois(144, 80), nrow=12, dimnames=list(species, samples))
counts[1:3, 7:12] <- counts[1:3, 7:12] + 250
opts <- phylogenize:::pz.resolve.options(
    which_phenotype="abundance", diff_abund_method="ALDEx3", which_envir="case",
    aldex3_scale="microbial_load", aldex3_gamma=0, aldex3_nsample=16,
    ncl=1, taxon_level="family", gene_plot_ids=NULL, gene_plot_pd=c(0, 1),
    gene_plot_max=1, error_to_file=FALSE, verbosity=0, use_rmd_params=FALSE)
abundance <- ashr.diff.abund(list(mtx=Matrix::Matrix(counts, sparse=TRUE),
                                  metadata=metadata), .opts=opts)
stopifnot(setequal(names(abundance$pheno), species))
stopifnot(all(is.finite(abundance$pheno)), all(is.finite(abundance$sd)))

tree <- ape::rtree(length(species), tip.label=species)
gene_presence <- matrix(rep(c(rep(1, 6), rep(0, 6)), 2), nrow=2, byrow=TRUE,
                        dimnames=list(c("demo_gene1", "demo_gene2"), species))
gene_presence[2, ] <- 1 - gene_presence[2, ]
core <- list(
    list_pheno=list(pz.db=list(
        trees=list(Demo_family=tree),
        gene.presence=list(Demo_family=Matrix::Matrix(gene_presence, sparse=TRUE)),
        species=list(Demo_family=species), ntaxa=1,
        taxonomy=tibble::tibble(cluster=species, species=paste("Demo", species),
                                 family="Demo_family"),
        gene.to.fxn=tibble::tibble(gene=rownames(gene_presence),
            accession=NA_character_, `function`=c("Demo transport", "Demo regulation"))),
        phenotype_results=list(phenotype=abundance$pheno, phenoP=0,
                                 pheno_sd=abundance$sd, mapped.observed=species)),
    list_signif=list(
        pos.sig=list(Demo_family="demo_gene1"), neg.sig=list(Demo_family="demo_gene2"),
        pos.sig.thresh=list(Demo_family="demo_gene1"),
        neg.sig.thresh=list(Demo_family="demo_gene2"), phy.with.sigs="Demo_family",
        pos.sig.descs=tibble::tibble(taxon="Demo_family", gene="demo_gene1"),
        neg.sig.descs=tibble::tibble(taxon="Demo_family", gene="demo_gene2"),
        results.matrix=tibble::tibble(taxon="Demo_family", gene=rownames(gene_presence),
                                      effect.size=c(1, -1), p.value=0.01, q.value=0.02)),
    options=opts)
out_dir <- tempfile("phylogenize-image-check-")
dir.create(out_dir)
global <- render_core_report(core, out_dir=out_dir, output_file="global.html")
focused <- render_gene_report(core, families="Demo_family", out_dir=out_dir,
                               output_file="focused.html")
stopifnot(file.exists(global), file.exists(focused))
global_html <- paste(readLines(global, warn=FALSE), collapse="\n")
stopifnot(grepl('id="pz-taxon-filter"', global_html, fixed=TRUE))
for (format in c("html", "png", "svg", "pdf")) {
    stopifnot(length(list.files(file.path(out_dir, "focused-plots"),
                                pattern=paste0("\\.", format, "$"))) == 2)
}
message("Image checks passed: all R dependencies, native tools, ALDEx3 scales, and both HTML reports.")
