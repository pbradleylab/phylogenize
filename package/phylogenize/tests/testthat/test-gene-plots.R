test_that("individual gene profiles return editable plots without creating reports", {
    core <- gene_report_fixture()
    before <- pz.options()
    core_before <- core
    saved_options <- core$options()
    out <- tempfile("no-profile-report-")

    expect_true("plot_gene_profile" %in% getNamespaceExports("phylogenize"))
    p <- plot_gene_profile(core, gene="gene1", taxon="FamilyA", out_dir=out)
    expect_s3_class(p, "ggplot")
    expect_match(p$labels$title, "Gene: gene1", fixed=TRUE)
    expect_match(p$labels$subtitle, "second annotation", fixed=TRUE)
    expect_match(p$labels$subtitle, "Family: FamilyA", fixed=TRUE)
    expect_match(p$labels$subtitle, "relative PD=0.333; carriers=2/4", fixed=TRUE)
    tips <- p$layers[[length(p$layers)]]$data
    expect_setequal(tips$label, paste0("s", 1:4))
    expect_setequal(tips$species, paste("Species", 1:4))
    expect_equal(tips$pheno[match(paste0("s", 1:4), tips$label)], c(10, 20, 40, 70))
    path <- tempfile(fileext=".png")
    customized <- p + ggplot2::labs(title="Custom gene title")
    ggplot2::ggsave(path, customized, width=8, height=8)
    expect_gt(file.info(path)$size, 0)
    expect_false(dir.exists(out))
    expect_equal(pz.options(), before)
    expect_equal(core$options(), saved_options)
    expect_identical(core$list_pheno, core_before$list_pheno)
    expect_null(core$gene_report)
})

test_that("individual ring presence and PD share the requested threshold", {
    core <- gene_report_fixture()
    core$list_pheno$pz.db$gene.presence$FamilyA["gene1", ] <- c(0.001, 0.5, 0, 0)
    p <- plot_gene_profile(core, "gene1", "FamilyA", gene_min_frac=0)
    tips <- p$layers[[length(p$layers)]]$data
    expect_equal(as.character(tips$geno[match(paste0("s", 1:4), tips$label)]),
                 c("Present", "Present", "Absent", "Absent"))
    expect_match(p$labels$subtitle, "relative PD=0.333; carriers=2/4", fixed=TRUE)
    p <- plot_gene_profile(core, "gene1", "FamilyA", gene_min_frac=0.5)
    tips <- p$layers[[length(p$layers)]]$data
    expect_true(all(tips$geno == "Absent"))
    expect_match(p$labels$subtitle, "relative PD=0; carriers=0/4", fixed=TRUE)
    expect_equal(core$options("gene_min_frac"), 0.5)
})

test_that("exact gene plots include untested genes and ignore gallery filters", {
    core <- gene_report_fixture()
    core$options <- pz.resolve.options(.opts=core$options, skip_graphs=TRUE,
        gene_plot_ids="missing", gene_plot_pd=c(1, 1), gene_plot_max=0)
    p <- plot_gene_profile(core, "gene5", "FamilyA", taxon_level="order")
    expect_s3_class(p, "ggplot")
    expect_match(p$labels$subtitle, "Order: FamilyA", fixed=TRUE)
    expect_match(p$labels$subtitle, "Not significant / not tested", fixed=TRUE)
    expect_match(p$labels$subtitle, "Untested; q=NA; effect=NA", fixed=TRUE)
    core$list_signif <- NULL
    p <- plot_gene_profile(core, "gene1", "FamilyA")
    expect_match(p$labels$subtitle, "Untested; q=NA; effect=NA", fixed=TRUE)
    expect_equal(core$options("gene_plot_ids"), "missing")
})

test_that("individual plots infer unique taxa and explain ambiguous requests", {
    core <- gene_report_fixture()
    expect_error(plot_gene_profile(core, "gene1"), "multiple taxa; supply taxon")
    expect_error(plot_gene_profile(core, "gene1", "missing"), "Available taxa: FamilyA, FamilyB")
    expect_error(plot_gene_profile(core, "missing"), "not found in the saved gene matrices")
    core$list_pheno$pz.db$gene.presence$FamilyB <-
        core$list_pheno$pz.db$gene.presence$FamilyB[-1, , drop=FALSE]
    p <- plot_gene_profile(core, "gene1")
    expect_match(p$labels$subtitle, "Family: FamilyA", fixed=TRUE)
})

test_that("individual plots align retained tree tips with finite phenotypes", {
    core <- gene_report_fixture()
    core$list_pheno$phenotype_results$phenotype["s4"] <- NA_real_
    core$list_pheno$pz.db$gene.presence$FamilyA <-
        core$list_pheno$pz.db$gene.presence$FamilyA[, c("s1", "s2", "s4"), drop=FALSE]
    p <- plot_gene_profile(core, "gene1", "FamilyA")
    expect_setequal(p$data$label[p$data$isTip], c("s1", "s2"))
    expect_match(p$labels$subtitle, "carriers=2/2", fixed=TRUE)
    core$list_pheno$phenotype_results$phenotype["s2"] <- NA_real_
    expect_error(plot_gene_profile(core, "gene1", "FamilyA"), "at least two species")
    core$list_pheno$phenotype_results <- NULL
    expect_error(plot_gene_profile(core, "gene1", "FamilyA"), "require saved species phenotypes")
})

test_that("individual plots can return standalone interactive widgets", {
    core <- gene_report_fixture()
    widget <- plot_gene_profile(core, "gene1", "FamilyA", interactive=TRUE)
    expect_s3_class(widget, "girafe")
    expect_s3_class(widget, "htmlwidget")
    path <- tempfile(fileext=".html")
    htmlwidgets::saveWidget(widget, path, selfcontained=FALSE)
    html <- paste(readLines(path, warn=FALSE), collapse="\n")
    expect_match(html, "Species 1", fixed=TRUE)
    expect_match(html, "Gene: Present", fixed=TRUE)
})

test_that("individual plots handle absent taxonomy and unavailable PD", {
    core <- gene_report_fixture()
    core$list_pheno$pz.db$taxonomy <- NULL
    core$list_pheno$pz.db$trees$FamilyA$edge.length <- NULL
    p <- plot_gene_profile(core, "gene1", "FamilyA")
    expect_match(p$labels$subtitle, "relative PD=NA", fixed=TRUE)
    tips <- p$layers[[length(p$layers)]]$data
    expect_equal(tips$species, tips$label)
    expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
})

test_that("individual plots reject malformed arguments", {
    core <- gene_report_fixture()
    expect_error(plot_gene_profile("core_output.rds", "gene1"), "core must be the result")
    expect_error(plot_gene_profile(core, c("gene1", "gene2")), "one nonempty gene ID")
    expect_error(plot_gene_profile(core, " "), "one nonempty gene ID")
    expect_error(plot_gene_profile(core, NA_character_), "one nonempty gene ID")
    expect_error(plot_gene_profile(core, "gene1", taxon=c("FamilyA", "FamilyB")),
                  "one nonempty taxon name")
    expect_error(plot_gene_profile(core, "gene1", taxon=NA_character_), "one nonempty taxon name")
    expect_error(plot_gene_profile(core, "gene1", interactive=NA), "must be TRUE or FALSE")
})
