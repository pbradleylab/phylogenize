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

test_that("global reports keep PD exports without constructing gene profiles", {
    core <- gene_report_fixture()
    out <- tempfile("global-report-")
    # Plot-selection settings cannot prevent a global report from rendering.
    output <- render_core_report(core, out_dir=out, skip_graphs=TRUE,
                                  gene_plot_pd="unused")
    html <- paste(readLines(output, warn=FALSE), collapse="\n")
    expect_false(grepl('id="gene-plot-gallery"', html, fixed=TRUE))
    expect_false(dir.exists(file.path(out, "gene-plots")))
    pd <- read.csv(file.path(out, "gene-pd.csv"))
    expect_equal(nrow(pd), 4)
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
