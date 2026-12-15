test_that("exact gene reports include nonsignificant and untested genes", {
    core <- gene_report_fixture()
    data <- gene.report.data(core, genes="gene1", .opts=core$options)
    expect_equal(data$gene, rep("gene1", 2))
    expect_equal(data$significant, c(TRUE, FALSE))
    expect_true(all(data$selected))
    expect_equal(data$n_present, c(2, 2))
    expect_equal(unname(data$relative_pd), c(1/3, 1/3))
    expect_match(data$description[1], "second annotation")

    data <- gene.report.data(core, genes="gene5", families="FamilyA", .opts=core$options)
    expect_equal(data$gene, "gene5")
    expect_false(data$significant)
    expect_true(is.na(data$q.value))
    expect_true(data$selected)
    expect_equal(data$description, "")
    expect_null(gene.report.data(core, genes="GENE1", .opts=core$options))
})

test_that("family and keyword selections use filtered significance in each family", {
    core <- gene_report_fixture()
    data <- gene.report.data(core, families="FamilyA", .opts=core$options)
    expect_setequal(data$gene, c("gene1", "gene2", "gene6"))
    expect_true(all(data$significant))
    expect_true(all(data$taxon == "FamilyA"))
    data <- gene.report.data(core, keywords=c("KINASE", "transport"), .opts=core$options)
    expect_equal(nrow(data), 4)
    expect_false(any(data$gene %in% c("gene3", "gene4")))
    expect_equal(data$taxon[data$gene == "gene1"], "FamilyA")
    expect_setequal(as.character(data$direction), c("Positive", "Negative"))
    expect_true(all(data$relative_pd[data$gene == "gene2"] == 0))
    expect_true(all(data$fraction_present[data$gene == "gene2"] == 0.25))

    data <- gene.report.data(core, keywords="C++ [iron]", .opts=core$options)
    expect_equal(data$gene, rep("gene2", 2))
    data <- gene.report.data(core, genes="gene1", families=c("FamilyA", "FamilyB"),
                              keywords="kinase", .opts=core$options)
    expect_equal(data$taxon, "FamilyA")
    data <- gene.report.data(core, keywords="K00006", .opts=core$options)
    expect_equal(data$gene, "gene6")
    expect_null(gene.report.data(core, keywords="no match", .opts=core$options))
    expect_null(gene.report.data(core, families="missing", .opts=core$options))
    core$list_pheno$pz.db$gene.to.fxn <- NULL
    expect_null(gene.report.data(core, keywords="NA", .opts=core$options))
    core$list_signif <- NULL
    data <- gene.report.data(core, genes="gene1", .opts=core$options)
    expect_equal(nrow(data), 2)
    expect_true(all(!data$significant & is.na(data$q.value)))
})

test_that("focused reports respect plot filters and handle missing data", {
    core <- gene_report_fixture()
    data <- gene.report.data(core, families="FamilyA", gene_plot_max=1, .opts=core$options)
    expect_setequal(data$gene[data$selected], c("gene1", "gene2"))
    data <- gene.report.data(core, families="FamilyA", gene_plot_pd=c(0, 0),
                              .opts=core$options)
    expect_equal(data$gene[data$selected], "gene2")
    data <- gene.report.data(core, families="FamilyA", gene_plot_ids="gene6",
                              .opts=core$options)
    expect_equal(data$gene, "gene6")
    expect_error(gene.report.data(core, .opts=core$options), "Supply at least one")
    expect_error(gene.report.data(core, genes=" ", .opts=core$options), "nonempty character")
    expect_error(gene.report.data(core, keywords=NA_character_, .opts=core$options),
                 "nonempty character")
    expect_error(gene.report.data(core, genes="gene1", gene_plot_pd=c(1, 0),
                                  .opts=core$options), "minimum and maximum")
    expect_error(gene.report.data(core, genes="gene1", gene_plot_max=-1,
                                  .opts=core$options), "nonnegative integer")
    expect_error(gene.report.data(core, families="FamilyA", taxon_level="class",
                                  .opts=core$options), "taxon_level='family'")
    core$list_pheno$phenotype_results <- NULL
    expect_error(gene.report.data(core, genes="gene1", .opts=core$options),
                 "require named species phenotypes")
})

test_that("PD exports count all positive values independently of analysis presence", {
    core <- gene_report_fixture()
    db <- core$list_pheno$pz.db
    db$gene.presence$FamilyA["gene1", ] <- c(0.001, 0.5, 0, 0)
    db$gene.presence$FamilyA["gene6", ] <- c(0, 0, 0, 0)
    phenotype <- core$list_pheno$phenotype_results$phenotype
    before <- core$options()

    pd <- gene.pd.export(db, phenotype, core$list_signif, .opts=core$options)
    gene1 <- pd[pd$taxon == "FamilyA" & pd$gene == "gene1", ]
    expect_equal(gene1$n_present, 2)
    expect_equal(gene1$fraction_present, 0.5)
    expect_equal(unname(gene1$relative_pd), 1/3)
    gene6 <- pd[pd$gene == "gene6", ]
    expect_equal(gene6$n_present, 0)
    expect_equal(unname(gene6$relative_pd), 0)
    expect_true(all(pd$q.value <= 0.05))
    expect_false(any(pd$gene %in% c("gene3", "gene4", "gene5")))

    pd <- gene.pd.export(db, phenotype, core$list_signif,
                          gene_pd_min_frac=0.5, .opts=core$options)
    expect_equal(pd$n_present[pd$taxon == "FamilyA" & pd$gene == "gene1"], 0)
    expect_equal(core$options(), before)
})

test_that("PD exports sort across taxa and directions by the selected column", {
    core <- gene_report_fixture()
    db <- core$list_pheno$pz.db
    db$gene.presence$FamilyB["gene2", ] <- c(1, 1, 1, 1)
    db$trees$FamilyA$edge.length[] <- NA_real_
    phenotype <- core$list_pheno$phenotype_results$phenotype

    pd <- gene.pd.export(db, phenotype, core$list_signif,
                          gene_pd_sort_by="relative_pd", .opts=core$options)
    expect_equal(pd$taxon[1], "FamilyB")
    expect_equal(pd$gene[1], "gene2")
    expect_equal(unname(pd$relative_pd[1]), 1)
    expect_true(all(is.na(pd$relative_pd[-1])))

    db$trees$FamilyA <- core$list_pheno$pz.db$trees$FamilyA
    pd <- gene.pd.export(db, phenotype, core$list_signif,
                          gene_pd_sort_by="relative_pd", .opts=core$options)
    expect_equal(pd$relative_pd, sort(pd$relative_pd, decreasing=TRUE))
    expect_equal(pd$taxon[1], "FamilyB")
    expect_equal(as.character(pd$direction[1]), "Negative")
    pd <- gene.pd.export(db, phenotype, core$list_signif,
                          gene_pd_sort_by="n_present", gene_pd_decreasing=FALSE,
                          .opts=core$options)
    expect_equal(pd$n_present, sort(pd$n_present))
    pd <- gene.pd.export(db, phenotype, core$list_signif, .opts=core$options)
    expect_equal(pd$taxon, c("FamilyA", "FamilyA", "FamilyA", "FamilyB"))
    expect_equal(pd$gene, c("gene1", "gene6", "gene2", "gene2"))
})

test_that("PD exports reject invalid settings", {
    core <- gene_report_fixture()
    export <- function(...) gene.pd.export(core$list_pheno$pz.db,
        core$list_pheno$phenotype_results$phenotype, core$list_signif,
        ..., .opts=core$options)
    expect_error(export(gene_pd_sort_by="missing"), "Unknown gene_pd_sort_by column")
    expect_error(export(gene_pd_sort_by=c("gene", "taxon")), "one column name")
    expect_error(export(gene_pd_sort_by=NA_character_), "one column name")
    expect_error(export(gene_pd_decreasing=NA), "must be TRUE or FALSE")
    expect_error(export(gene_pd_min_frac=-0.1), "between 0 and 1")
    expect_error(export(gene_pd_min_frac=NA_real_), "between 0 and 1")
    core$list_signif <- NULL
    expect_null(export(gene_pd_sort_by="relative_pd"))
})

test_that("global reports keep sorted PD exports without constructing gene profiles", {
    core <- gene_report_fixture()
    core$list_pheno$pz.db$gene.presence$FamilyB["gene2", ] <- c(0.001, 0.01, 0.5, 1)
    saved_options <- core$options()
    saved_options[c("gene_pd_min_frac", "gene_pd_sort_by", "gene_pd_decreasing")] <- NULL
    core$options <- settings::options_manager(.list=saved_options)
    out <- tempfile("global-report-")
    # Plot-selection settings cannot prevent a global report from rendering.
    output <- render_core_report(core, out_dir=out, skip_graphs=TRUE,
                                  gene_plot_pd="unused", gene_pd_sort_by="relative_pd")
    html <- paste(readLines(output, warn=FALSE), collapse="\n")
    expect_false(grepl('id="gene-plot-gallery"', html, fixed=TRUE))
    expect_false(dir.exists(file.path(out, "gene-plots")))
    pd <- read.csv(file.path(out, "gene-pd.csv"))
    expect_equal(nrow(pd), 4)
    expect_equal(pd$relative_pd, sort(pd$relative_pd, decreasing=TRUE))
    expect_equal(pd$taxon[1], "FamilyB")
    expect_equal(pd$n_present[1], 4)
    expect_equal(pd$relative_pd[1], 1)
    expect_equal(core$options(), saved_options)
    expect_false("selected" %in% names(pd))
    template <- readLines(system.file("rmd", "phylogenize-report.Rmd", package="phylogenize"))
    expect_false(any(grepl("double_ring|print.gene.ring|gene_pd_plots", template)))
})

test_that("focused reports render actual plots and keep report assets separate", {
    core <- gene_report_fixture()
    before <- pz.options()
    core_before <- core$options()
    out <- tempfile("focused-report-")
    output <- render_gene_report(core, genes="gene1", families="FamilyA",
                                   out_dir=out, output_file="one-gene.html")
    expect_true(file.exists(output))
    html <- paste(readLines(output, warn=FALSE), collapse="\n")
    expect_true(grepl('data-src="one-gene-plots/gene-0001-FamilyA-gene1.html"',
                      html, fixed=TRUE))
    expect_match(html, "Download matching genes")
    assets <- list.files(file.path(out, "one-gene-plots"))
    expect_true(all(paste0("gene-0001-FamilyA-gene1.", c("html", "png", "svg", "pdf")) %in% assets))
    csv <- read.csv(file.path(out, "one-gene-genes.csv"))
    expect_equal(csv$gene, "gene1")
    expect_true(csv$significant)

    # A differently named report must not change the first report's plot assets.
    first_assets <- tools::md5sum(list.files(file.path(out, "one-gene-plots"),
                                             full.names=TRUE, pattern="\\.(png|svg|pdf)$"))
    render_gene_report(core, genes="gene2", families="FamilyA", out_dir=out,
                        output_file="another-gene.html")
    expect_true(file.exists(file.path(out, "another-gene-plots",
                                      "gene-0001-FamilyA-gene2.html")))
    expect_equal(tools::md5sum(names(first_assets)), first_assets)

    render_gene_report(core, keywords="no match", out_dir=out,
                        output_file="empty.html")
    empty_html <- paste(readLines(file.path(out, "empty.html"), warn=FALSE), collapse="\n")
    expect_match(empty_html, "No genes matched the selection")
    expect_equal(nrow(read.csv(file.path(out, "empty-genes.csv"))), 0)
    expect_true(file.exists(file.path(out, "one-gene-plots", assets[1])))
    expect_equal(pz.options(), before)
    expect_equal(core$options(), core_before)
    expect_null(core$gene_report)
})
