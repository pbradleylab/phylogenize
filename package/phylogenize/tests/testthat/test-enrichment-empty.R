enrichment_empty_test_args <- function() {
    list(
        signif=list(TaxonA=list(strong="gene_1")),
        signs=list(TaxonA=c(gene_1=1)),
        pz.db=list(gene.to.fxn=tibble::tibble(
            gene="gene_1",
            accession="K00001",
            `function`="Fixture gene"
        )),
        results.matrix=tibble::tibble(
            taxon="TaxonA", gene="gene_1", effect.size=1
        ),
        kegg_pw_data=list(),
        kegg_mod_data=list(),
        use_kegg_cache=FALSE,
        error_to_file=FALSE,
        verbosity=1
    )
}

test_that("empty enrichment explains the outcome and retained report results", {
    args <- enrichment_empty_test_args()
    args$signif$TaxonA$strong <- character()

    expect_message(
        out <- do.call(get_enrichment_tbls, args),
        paste0("No KEGG enrichment was found.*",
               "Other completed results are still available in the report")
    )
    expect_null(out)
})

test_that("empty enrichment diagnostics are logged when console output is quiet", {
    args <- enrichment_empty_test_args()
    args$signif$TaxonA$strong <- character()
    args$out_dir <- tempdir()
    args$error_file <- basename(tempfile("empty-enrichment-", fileext=".log"))
    args$error_to_file <- TRUE
    args$verbosity <- 0

    expect_message(out <- do.call(get_enrichment_tbls, args), NA)
    expect_null(out)
    log <- readLines(file.path(args$out_dir, args$error_file))
    expect_true(any(grepl("No KEGG enrichment was found", log, fixed=TRUE)))
    expect_true(any(grepl("Other completed results are still available in the report",
                         log, fixed=TRUE)))
})

test_that("enrichment with no retained terms explains its filters", {
    testthat::local_mocked_bindings(
        multi.kegg.enrich=function(...) {
            tibble::tibble(
                taxon="TaxonA",
                cutoff="strong",
                ID=c("ko00001", "ko00002"),
                Description=c("Nonsignificant pathway", "Unenriched pathway"),
                qvalue=c(0.5, 0.01),
                enr.estimate=c(2, 1),
                geneID="K00001"
            )
        },
        .package="phylogenize"
    )

    expect_message(
        out <- do.call(get_enrichment_tbls, enrichment_empty_test_args()),
        paste0("No significant KEGG enrichment was found.*",
               "q-value <= 0.25.*enrichment estimate > 1.*",
               "Other completed results are still available in the report")
    )
    expect_s3_class(out, "tbl_df")
    expect_equal(nrow(out), 0)
})

test_that("enrichment failures retain their diagnostics and allow reporting", {
    testthat::local_mocked_bindings(
        kegg.enrich.single=function(...) {
            # A malformed nonempty result must retain the missing-column error.
            tibble::tibble(ID="ko00001", taxon="TaxonA", cutoff="strong")
        },
        .package="phylogenize"
    )
    warnings <- character()
    messages <- character()

    out <- withCallingHandlers(
        do.call(get_enrichment_tbls, enrichment_empty_test_args()),
        warning=function(w) {
            warnings <<- c(warnings, conditionMessage(w))
            invokeRestart("muffleWarning")
        },
        message=function(m) {
            messages <<- c(messages, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )

    expect_null(out)
    expect_length(warnings, 1)
    expect_match(warnings, "KEGG enrichment could not be completed")
    expect_match(warnings, "GeneRatio")
    expect_match(warnings, "Other completed results are still available in the report")
    expect_false(any(grepl("No KEGG enrichment was found", messages, fixed=TRUE)))
})
