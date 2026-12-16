test_that("Monte Carlo pooling carries both within-fit and scale uncertainty into AshR", {
    shape <- list(c("(Intercept)", "envcase"), c("001", "X1"), NULL)
    estimates <- errors <- array(0, dim=c(2, 2, 4), dimnames=shape)
    estimates[2, 1, ] <- c(0, 2, 0, 2)
    estimates[2, 2, ] <- 4
    errors[2, 1, ] <- 2
    errors[2, 2, ] <- 1
    result <- list(estimate=estimates, std.error=errors)
    observed <- aldex3_pooled_effects(result, "envcase", error_to_file=FALSE)
    expect_equal(observed$feature, c("001", "X1"))
    expect_equal(unname(observed$coef), c(1, 4))
    expect_equal(unname(observed$stderr), c(sqrt(5), 1))
    expect_error(aldex3_pooled_effects(result, "missing", error_to_file=FALSE),
                 "requested model coefficient")
    result$std.error[2, 1, 1] <- NA_real_
    expect_error(aldex3_pooled_effects(result, "envcase", error_to_file=FALSE),
                 "nonfinite estimates or invalid standard errors")
})

test_that("measured scales align by retained sample ID and use log2 measurement uncertainty", {
    skip_if_not_installed("ALDEx3", minimum_version="1.4.0")
    data <- aldex3_fixture()
    metadata <- data$metadata[c("sample8", "sample2", "sample10"), ]
    args <- aldex3_scale_arguments(metadata, aldex3_scale="microbial_load",
                                    aldex3_gamma=0.25, error_to_file=FALSE)
    expect_identical(args$scale, ALDEx3::sample.sm)
    expect_equal(args$s.mu, log2(c(4e8, 1e8, 4e8)))
    expect_equal(args$s.sd, rep(0.25, 3))
    measured <- setNames(data$metadata$microbial_load, rownames(data$metadata))
    named_args <- aldex3_scale_arguments(metadata, aldex3_scale=measured,
                                          aldex3_gamma=0.25, error_to_file=FALSE)
    expect_equal(named_args, args)
    for (model in c("TSS", "clr")) {
        args <- aldex3_scale_arguments(metadata, aldex3_scale=model,
                                        aldex3_gamma=0.7, error_to_file=FALSE)
        expect_identical(args$scale, getExportedValue("ALDEx3", paste0(tolower(model), ".sm")))
        expect_equal(args$gamma, 0.7)
    }
})

test_that("invalid scale inputs are rejected without silently reordering unnamed values", {
    metadata <- aldex3_fixture()$metadata
    for (gamma in list(-1, NA_real_, Inf, c(0, 1), "0.5")) {
        expect_error(aldex3_scale_arguments(metadata, aldex3_gamma=gamma,
                                             error_to_file=FALSE), "aldex3_gamma")
    }
    expect_error(aldex3_scale_arguments(metadata, aldex3_scale="not_a_column",
                                         error_to_file=FALSE), "column not found")
    expect_error(aldex3_scale_arguments(metadata, aldex3_scale=rep(1, 12),
                                         error_to_file=FALSE), "unique, nonempty sample ID names")
    expect_error(aldex3_scale_arguments(metadata, aldex3_scale=c(sample1=1),
                                         error_to_file=FALSE), "missing values for retained sample")
    expect_error(aldex3_scale_arguments(metadata, aldex3_scale=c(sample1=1, sample1=2),
                                         error_to_file=FALSE), "unique, nonempty sample ID names")
    for (invalid in c(0, -1, NA_real_, Inf)) {
        metadata$microbial_load[1] <- invalid
        expect_error(aldex3_scale_arguments(metadata, aldex3_scale="microbial_load",
                                             error_to_file=FALSE), "finite, positive abundances")
    }
})

test_that("ALDEx3 runs through AshR and preserves numeric and X-prefixed taxon IDs", {
    skip_if_not_installed("ALDEx3", minimum_version="1.4.0")
    data <- aldex3_fixture()
    opts <- aldex3_test_options()
    before <- pz.options()
    set.seed(42)
    result <- ashr.diff.abund(data, use_ashr=TRUE, .opts=opts)
    expect_named(result, c("pheno", "sd", "tbl"))
    expect_setequal(names(result$pheno), rownames(data$mtx))
    expect_setequal(names(result$sd), rownames(data$mtx))
    expect_true(all(is.finite(result$pheno)))
    expect_true(all(is.finite(result$sd)))
    expect_gt(mean(result$pheno[c("001", "2", "X2")]), 0)
    expect_equal(pz.options(), before)
    expect_equal(opts("aldex3_scale"), "tss")
})

test_that("ALDEx3 defaults to pooled estimates and standard errors without shrinkage", {
    skip_if_not_installed("ALDEx3", minimum_version="1.4.0")
    data <- aldex3_fixture()
    opts <- aldex3_test_options()
    set.seed(42)
    raw <- fit_aldex3_abundance(data$mtx, data$metadata, .opts=opts)
    testthat::local_mocked_bindings(
        ash_wrapper=function(...) stop("ashr should be disabled"),
        .package="phylogenize")
    set.seed(42)
    observed <- ashr.diff.abund(data, .opts=opts)
    expect_equal(observed$pheno, setNames(raw$coef, raw$feature))
    expect_equal(observed$sd, setNames(raw$stderr, raw$feature))
})

test_that("large ALDEx3 fits reach streaming without integer overflow", {
    skip_if_not_installed("ALDEx3", minimum_version="1.4.0")
    data <- aldex3_fixture()
    opts <- aldex3_test_options()
    # Exceed the 32-bit product limit with a tiny matrix. Stop before sampling
    # so the regression exercises ALDEx3's real streaming decision cheaply.
    nsample <- 20000000L
    chunk_size <- NULL
    testthat::local_mocked_bindings(
        aldex.sampler=function(Y, X, nsample, ...) {
            chunk_size <<- nsample
            stop("Reached streamed sampler", call.=FALSE)
        },
        .package="ALDEx3")
    expect_warning(expect_error(
        fit_aldex3_abundance(data$mtx, data$metadata,
                             aldex3_nsample=nsample, .opts=opts),
        "Reached streamed sampler"), NA)
    expect_gt(chunk_size, 0)
    expect_lt(chunk_size, nsample)
})

test_that("measured metadata and named-vector scales produce the same real ALDEx3 fit", {
    skip_if_not_installed("ALDEx3", minimum_version="1.4.0")
    data <- aldex3_fixture()
    # Dropped samples need no scale; retained samples must still align correctly.
    data$metadata$dataset[1] <- NA
    data$metadata$microbial_load[1] <- NA_real_
    scales <- setNames(data$metadata$microbial_load[-1], rownames(data$metadata)[-1])
    opts <- aldex3_test_options()
    set.seed(10)
    metadata <- fit_aldex3_abundance(data$mtx, data$metadata,
                                     aldex3_scale="microbial_load", .opts=opts)
    set.seed(10)
    vector <- fit_aldex3_abundance(data$mtx, data$metadata,
                                   aldex3_scale=scales, .opts=opts)
    expect_equal(vector, metadata, tolerance=1e-10)
    expect_setequal(vector$feature, rownames(data$mtx))
})

test_that("ALDEx3 scale uncertainty changes the uncertainty used for species phenotypes", {
    skip_if_not_installed("ALDEx3", minimum_version="1.4.0")
    data <- aldex3_fixture()
    opts <- aldex3_test_options()
    set.seed(21)
    fixed <- fit_aldex3_abundance(data$mtx, data$metadata, .opts=opts)
    set.seed(21)
    uncertain <- fit_aldex3_abundance(data$mtx, data$metadata, aldex3_gamma=2, .opts=opts)
    expect_equal(uncertain$feature, fixed$feature)
    expect_true(all(uncertain$stderr > fixed$stderr))
    expect_gt(mean(uncertain$stderr), 1)
    set.seed(21)
    measured <- fit_aldex3_abundance(data$mtx, data$metadata,
                                     aldex3_scale="microbial_load", .opts=opts)
    # Fourfold higher measured case loads add log2(4) to every modeled contrast.
    expect_equal(measured$coef - fixed$coef, rep(2, nrow(fixed)), tolerance=1e-8)
})

test_that("ALDEx3 supports continuous phenotypes and non-syntactic metadata names", {
    skip_if_not_installed("ALDEx3", minimum_version="1.4.0")
    data <- aldex3_fixture()
    data$metadata[["treatment group"]] <- data$metadata$env
    opts <- aldex3_test_options()
    set.seed(12)
    result <- ashr.diff.abund(data, env_column="treatment group", .opts=opts)
    expect_setequal(names(result$pheno), rownames(data$mtx))
    data$metadata$env <- factor(rep(c("1", "10"), each=6))
    set.seed(12)
    result <- ashr.diff.abund(data, categorical=FALSE, .opts=opts)
    expect_true(all(is.finite(result$pheno)))
    expect_setequal(names(result$pheno), rownames(data$mtx))
})

test_that("ALDEx3 rejects invalid counts, design matrices, and Monte Carlo settings", {
    skip_if_not_installed("ALDEx3", minimum_version="1.4.0")
    data <- aldex3_fixture()
    opts <- aldex3_test_options()
    for (nsample in list(1, NA_real_, Inf, 2.5, -10)) {
        expect_error(fit_aldex3_abundance(data$mtx, data$metadata,
                                           aldex3_nsample=nsample, .opts=opts), "aldex3_nsample")
    }
    bad <- data$mtx
    bad[1, 1] <- 1.5
    expect_error(fit_aldex3_abundance(bad, data$metadata, .opts=opts), "raw integer counts")
    bad[1, 1] <- -1
    expect_error(fit_aldex3_abundance(bad, data$metadata, .opts=opts), "raw integer counts")
    bad[, 1] <- 0
    bad[1, 1] <- 0
    expect_error(fit_aldex3_abundance(bad, data$metadata, .opts=opts), "positive total count")
    data$metadata$dataset <- data$metadata$env
    expect_error(fit_aldex3_abundance(data$mtx, data$metadata, .opts=opts), "full-rank design")
})

test_that("ALDEx3 scales flow from tabular metadata through the phenotype pipeline", {
    skip_if_not_installed("ALDEx3", minimum_version="1.4.0")
    data <- aldex3_fixture()
    out_dir <- tempfile("aldex3-pipeline-")
    dir.create(out_dir)
    abundance_file <- file.path(out_dir, "counts.tsv")
    metadata_file <- file.path(out_dir, "metadata.tsv")
    readr::write_tsv(tibble::as_tibble(as.matrix(data$mtx), rownames="taxon"), abundance_file)
    readr::write_tsv(tibble::as_tibble(data$metadata), metadata_file)
    tips <- rownames(data$mtx)
    db <- list(trees=list(TestFamily=ape::read.tree(text=paste0("(",
        paste0(tips, ":1", collapse=","), ");"))),
        species=list(TestFamily=tips), ntaxa=1,
        gene.presence=list(TestFamily=Matrix::Matrix(matrix(1, nrow=1, ncol=length(tips),
            dimnames=list("gene1", tips)), sparse=TRUE)))
    testthat::local_mocked_bindings(
        import.pz.db=function(...) db,
        adjust.db=function(...) db,
        .package="phylogenize")
    opts <- aldex3_test_options()
    set.seed(50)
    result <- data_to_phenotypes(save_data=TRUE, abundance_file=abundance_file,
        metadata_file=metadata_file, input_format="tabular", treemin=3,
        aldex3_scale="microbial_load", out_dir=out_dir, .opts=opts)
    expect_setequal(names(result$phenotype_results$phenotype), tips)
    expect_setequal(names(result$phenotype_results$pheno_sd), tips)
    expect_true(all(is.finite(result$phenotype_results$phenotype)))
    aligned <- result$abd.meta$mtx[rownames(data$mtx), colnames(data$mtx), drop=FALSE]
    expect_equal(as.matrix(aligned), as.matrix(data$mtx), ignore_attr=TRUE)
    expect_true("microbial_load" %in% names(result$abd.meta$metadata))
})
