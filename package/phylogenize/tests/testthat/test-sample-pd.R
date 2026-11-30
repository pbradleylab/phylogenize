sample_pd_fixture <- function() {
    samples <- paste0("sample", 1:6)
    list(
        trees=list(P=ape::read.tree(
            text="(((s1:1,s2:2):3,s3:4):5,s4:6);"
        )),
        abd.meta=list(
            mtx=Matrix::Matrix(
                matrix(c(1, 1, 1, 1, 0, 0,
                         0, 8, 0, 1, 0, 0,
                         0, 0, 3, 1, 0, 0,
                         0, 0, 0, 1, 0, 0,
                         0, 0, 0, 0, 0, 5),
                       nrow=5, byrow=TRUE,
                       dimnames=list(c(paste0("s", 1:4), "unmapped"),
                                     samples)),
                sparse=TRUE
            ),
            metadata=data.frame(
                sample=rev(samples),
                env=factor(c("B", "B", "B", "A", "A", "A")),
                dataset="d1"
            )
        )
    )
}

write_sample_pd_db <- function(fixture, path) {
    dir.create(path)
    writeLines(c("database,genes,trees,taxonomy,functions",
                 "pd-test,genes.rds,trees.rds,taxonomy.csv,functions.csv"),
               file.path(path, "databases.csv"))
    saveRDS(fixture$trees, file.path(path, "trees.rds"))
    saveRDS(list(P=Matrix::Matrix(
        matrix(c(1, 0, 1, 0), nrow=1,
               dimnames=list("gene1", paste0("s", 1:4))), sparse=TRUE
    )), file.path(path, "genes.rds"))
    write.csv(data.frame(cluster=paste0("s", 1:4),
                         species=paste0("species", 1:4),
                         genus=rep(c("G1", "G2"), each=2),
                         family=rep(c("F1", "F2"), each=2),
                         order="O", class="C", phylum="P", domain="D"),
              file.path(path, "taxonomy.csv"), row.names=FALSE)
    write.csv(data.frame(node_head="gene1", accession="acc1", function.="fxn1",
                         check.names=FALSE) |>
                  stats::setNames(c("node_head", "accession", "function")),
              file.path(path, "functions.csv"), row.names=FALSE)
}

test_that("sample PD sums unique rooted branches and matches metadata by ID", {
    fixture <- sample_pd_fixture()
    observed <- calc.sample.pd(fixture$abd.meta, fixture$trees,
                               taxon_level="phylum", error_to_file=FALSE)

    expect_equal(observed$faith_pd, c(9, 11, 13, 21, 0, 0))
    expect_equal(observed$n_species, c(1, 2, 2, 4, 0, 0))
    expect_equal(as.character(observed$environment),
                 c("A", "A", "A", "B", "B", "B"))
    expect_equal(observed$sample, colnames(fixture$abd.meta$mtx))
    expect_true(all(observed$taxon == "P"))
    expect_true(all(observed$taxon_level == "phylum"))

    fixture$abd.meta$mtx <- fixture$abd.meta$mtx[c(5, 3, 1, 4, 2), ] > 0
    binary <- calc.sample.pd(fixture$abd.meta, fixture$trees,
                             taxon_level="phylum", error_to_file=FALSE)
    expect_equal(binary, observed)
})

test_that("sample PD skips invalid reference trees without inventing lengths", {
    fixture <- sample_pd_fixture()
    invalid <- fixture$trees$P
    invalid$edge.length[1] <- -1
    expect_warning(
        observed <- calc.sample.pd(fixture$abd.meta, list(bad=invalid),
                                   error_to_file=FALSE),
        "Skipping Faith's PD"
    )
    expect_equal(nrow(observed), 0)

    unrooted <- ape::read.tree(text="(s1:1,s2:2,s3:3);")
    expect_warning(
        calc.sample.pd(fixture$abd.meta, list(bad=unrooted),
                        error_to_file=FALSE),
        "rooted tree"
    )
})

test_that("imported sample PD follows the selected taxonomic level", {
    fixture <- sample_pd_fixture()
    tmp <- tempfile("sample-pd-db-")
    write_sample_pd_db(fixture, tmp)
    import_pd <- function(level) {
        import.pz.db(abd.meta=fixture$abd.meta, data_dir=tmp, db="pd-test",
                     taxon_level=level, minimum=1, error_to_file=FALSE,
                     verbosity=0)$sample_pd
    }

    phylum <- import_pd("phylum")
    family <- import_pd("family")
    expect_equal(phylum$faith_pd, c(9, 11, 13, 21, 0, 0))
    expect_setequal(unique(family$taxon), c("F1", "F2"))
    expect_true(all(family$taxon_level == "family"))
    expect_equal(family$faith_pd[family$taxon == "F1"], c(1, 3, 1, 3, 0, 0))
    expect_equal(family$faith_pd[family$taxon == "F2"], c(0, 0, 9, 15, 0, 0))
})

test_that("sample PD retains reference roots before observed-taxa pruning", {
    fixture <- sample_pd_fixture()
    tmp <- tempfile("sample-pd-root-")
    write_sample_pd_db(fixture, tmp)
    abd.meta <- fixture$abd.meta
    abd.meta$mtx <- abd.meta$mtx[c("s1", "s2"), , drop=FALSE]
    testthat::local_mocked_bindings(
        read.abd.metadata=function(...) abd.meta,
        .package="phylogenize"
    )

    observed <- data_to_phenotypes(
        save_data=FALSE, data_dir=tmp, db="pd-test", taxon_level="phylum",
        which_phenotype="prevalence", which_envir="A", minimum=1,
        treemin=2, pctmin=0, error_to_file=FALSE, verbosity=0
    )
    expect_equal(observed$pz.db$sample_pd$faith_pd, c(9, 11, 9, 11, 0, 0))
    expect_equal(sum(observed$pz.db$trees$P$edge.length), 3)
})

test_that("PD report renders plots and exports the same calculations", {
    skip_if_not(rmarkdown::pandoc_available())
    fixture <- sample_pd_fixture()
    pd <- calc.sample.pd(fixture$abd.meta, fixture$trees,
                         taxon_level="phylum", error_to_file=FALSE)
    report_path <- system.file("rmd", "phylogenize-report.Rmd",
                               package="phylogenize")
    report <- readLines(report_path)
    start <- match("# Sample Phylogenetic Diversity", report)
    end <- match("# Phenotypic Calculation", report)
    section <- report[start:(end - 1)]

    for (mode in c("categorical", "continuous", "skip", "legacy")) {
        tmp <- tempfile(paste0("sample-pd-report-", mode, "-"))
        dir.create(tmp)
        core <- list(list_pheno=list(pz.db=list(sample_pd=pd)))
        if (mode == "continuous") {
            core$list_pheno$pz.db$sample_pd$environment <- seq_len(nrow(pd))
        }
        if (mode == "legacy") core$list_pheno$pz.db$sample_pd <- NULL
        opts <- pz.resolve.options(out_dir=tmp, taxon_level="phylum",
                                   categorical=mode != "continuous",
                                   skip_graphs=mode == "skip",
                                   error_to_file=FALSE)
        input <- file.path(tmp, "pd.Rmd")
        writeLines(c("---", "output: html_document", "---", section), input)
        output <- rmarkdown::render(input, envir=environment(), quiet=TRUE)
        html <- paste(readLines(output), collapse="\n")
        expect_match(html, "PD versus Species Richness", fixed=TRUE)
        csv <- file.path(tmp, "sample-pd.csv")
        if (mode == "legacy") {
            expect_false(file.exists(csv))
            expect_match(html, "Sample PD is unavailable", fixed=TRUE)
        } else {
            exported <- read.csv(csv)
            expect_equal(exported$faith_pd, pd$faith_pd)
            expect_equal(exported$n_species, pd$n_species)
            expect_equal(exported$sample, pd$sample)
            if (mode != "skip") {
                expect_equal(grepl('"type":"box"', html, fixed=TRUE),
                              mode == "categorical")
                expect_true(grepl('class="plotly html-widget', html, fixed=TRUE))
            } else {
                expect_length(pd_plots, 0)
                expect_length(richness_plots, 0)
            }
        }
    }
})
