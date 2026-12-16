test_that("main report exposes each available taxon without duplicate or unsafe labels", {
    core <- main_taxon_report_fixture()
    expect_setequal(report.taxa(core), names(core$list_pheno$pz.db$trees))
    core$list_pheno$pz.db$trees$Singleton <- ape::read.tree(text="single;")
    expect_false("Singleton" %in% report.taxa(core))
    output <- paste(capture.output(report.taxon.selector(
        c('Family "quoted" & <tag>', "Other family"))), collapse="\n")
    expect_true(grepl('data-pz-choice="Family &quot;quoted&quot; &amp; &lt;tag&gt;"',
                      output, fixed=TRUE))
    expect_false(grepl('data-pz-choice="Family "quoted"', output, fixed=TRUE))
    expect_true(grepl("Browse families", output, fixed=TRUE))
})

test_that("density plots can be filtered individually while combined plotting stays compatible", {
    core <- main_taxon_report_fixture()
    db <- core$list_pheno$pz.db
    phenotype <- core$list_pheno$phenotype_results$phenotype
    combined <- plot.pheno.distributions(phenotype, db, .opts=core$options)
    individual <- plot.pheno.distributions(phenotype, db, combine=FALSE, .opts=core$options)
    expect_length(combined, 1)
    expect_setequal(names(individual), names(db$trees))
    expect_true(all(vapply(individual, inherits, logical(1), "ggplot")))
})

test_that("main report renders taxon-tagged plots and both filterable summary tables", {
    core <- main_taxon_report_fixture()
    out_dir <- Sys.getenv("PHYLOGENIZE_TAXON_FILTER_OUTPUT", tempfile("taxon-filter-"))
    output <- render_core_report(core, out_dir=out_dir, skip_graphs=FALSE,
                                  output_file="taxon-filter.html")
    html <- paste(readLines(output, warn=FALSE), collapse="\n")
    expect_true(grepl('id="pz-taxon-filter"', html, fixed=TRUE))
    expect_true(grepl('data-pz-choice="Other &amp; family (B)"', html, fixed=TRUE))
    expect_equal(lengths(regmatches(html, gregexpr('class="pz-tax-card"', html, fixed=TRUE))), 14L)
    expect_true(grepl("Lachnospiraceae — positive associations", html, fixed=TRUE))
    expect_true(grepl("Lachnospiraceae — negative associations", html, fixed=TRUE))
    expect_true(grepl("pz:tax-table-ready", html, fixed=TRUE))
    expect_equal(lengths(regmatches(html, gregexpr('class="datatables ', html, fixed=TRUE))), 2L)
    expect_equal(nrow(read.csv(file.path(out_dir, "all-results.csv"))), 15)
    expect_equal(nrow(read.csv(file.path(out_dir, "gene-pd.csv"))), 9)
})

test_that("plot browsing remains available when associations and enrichment are absent", {
    core <- main_taxon_report_fixture()
    # Keep the stable core shape while recording that association testing found no hits.
    core["list_signif"] <- list(NULL)
    core["enr_tbls"] <- list(NULL)
    out_dir <- Sys.getenv("PHYLOGENIZE_TAXON_FILTER_OUTPUT", tempfile("plots-only-"))
    output <- render_core_report(core, out_dir=out_dir, skip_graphs=FALSE,
                                  output_file="plots-only.html")
    html <- paste(readLines(output, warn=FALSE), collapse="\n")
    expect_true(grepl('id="pz-taxon-filter"', html, fixed=TRUE))
    expect_equal(lengths(regmatches(html, gregexpr('class="pz-tax-card"', html, fixed=TRUE))), 8L)
    expect_false(grepl('class="datatables ', html, fixed=TRUE))
})
