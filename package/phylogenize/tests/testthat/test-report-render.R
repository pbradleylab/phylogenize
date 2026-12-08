test_that("reports handle missing, empty, and populated enrichment results", {
    skip_if(system.file("rmd", "phylogenize-report.Rmd", package="phylogenize") == "",
            "report template is not available through system.file")

    out_dir <- file.path(tempdir(), "phylogenize-report-render-test")
    dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)

    tree <- ape::read.tree(text="((s1:1,s2:1):1,s3:1);")
    core <- list(
        list_pheno=list(
            pz.db=list(
                trees=list(TaxonA=tree),
                gene.presence=list(
                    TaxonA=Matrix::Matrix(
                        matrix(
                            c(1, 0, 1),
                            nrow=1,
                            dimnames=list("gene1", paste0("s", 1:3))
                        ),
                        sparse=TRUE
                    )
                ),
                taxonomy=tibble::tibble(
                    cluster=paste0("s", 1:3),
                    species=paste0("Species ", 1:3),
                    family="TaxonA"
                ),
                species=list(TaxonA=paste0("s", 1:3)),
                ntaxa=1
            ),
            phenotype_results=list(
                phenotype=c(s1=logit(0.10), s2=logit(0.20), s3=logit(0.30)),
                phenoP=NULL,
                mapped.observed=paste0("s", 1:3)
            )
        ),
        list_signif=NULL,
        enr_tbls=NULL
    )

    output <- render_core_report(
        core,
        output_file="minimal-report.html",
        out_dir=out_dir,
        skip_graphs=TRUE,
        error_to_file=FALSE,
        taxon_level="family",
        reset_after=TRUE
    )

    expect_true(file.exists(output))
    html <- paste(readLines(output, warn=FALSE), collapse="\n")
    expect_match(html, "No KEGG enrichment results are available")
    expect_match(html, "Other completed results are still available")
    expect_true(file.exists(file.path(out_dir, "phenotype.tab")))

    core$list_signif <- list(
        pos.sig=list(TaxonA=character()),
        neg.sig=list(TaxonA=character()),
        pos.sig.descs=tibble::tibble(taxon=character(), gene=character()),
        neg.sig.descs=tibble::tibble(taxon=character(), gene=character()),
        pos.sig.thresh=list(TaxonA=character()),
        phy.with.sigs=character(),
        results.matrix=tibble::tibble(
            taxon="TaxonA", gene="gene1", effect.size=0.01,
            p.value=0.9, q.value=0.9
        )
    )
    core$enr_tbls <- tibble::tibble()

    output <- render_core_report(
        core,
        output_file="no-enrichment-report.html",
        out_dir=out_dir,
        skip_graphs=TRUE,
        error_to_file=FALSE,
        taxon_level="family"
    )

    expect_true(file.exists(output))
    html <- paste(readLines(output, warn=FALSE), collapse="\n")
    expect_match(html, "No KEGG enrichment results are available")
    expect_match(html, "Other completed results are still available")
    results <- read.csv(file.path(out_dir, "all-results.csv"))
    expect_equal(results$gene, "gene1")
    expect_equal(results$q.value, 0.9)

    core$enr_tbls <- tibble::tibble(
        Gene_significance="strong",
        Taxon="TaxonA",
        ID="ko00001",
        Description="Fixture enriched pathway",
        q_value=0.01,
        Enrichment_odds_ratio=2
    )
    output <- render_core_report(
        core,
        output_file="enrichment-report.html",
        out_dir=out_dir,
        skip_graphs=TRUE,
        error_to_file=FALSE,
        taxon_level="family"
    )
    html <- paste(readLines(output, warn=FALSE), collapse="\n")
    expect_match(html, "Fixture enriched pathway")
    expect_false(grepl("No KEGG enrichment results are available", html, fixed=TRUE))
})

test_that("render_core_report rejects missing report templates", {
    core <- list(
        list_pheno=list(),
        list_signif=NULL
    )

    expect_error(
        render_core_report(
            core,
            report_input="missing-report-template.Rmd",
            out_dir=tempdir(),
            error_to_file=FALSE
        ),
        "Report template not found"
    )
})
