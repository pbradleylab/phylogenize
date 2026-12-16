test_that("ashr is disabled by default and resolved overrides stay local", {
    before <- pz.options()
    expect_false(phylogenize:::default_params$use_ashr)
    expect_false(pz.resolve.options()("use_ashr"))
    opts <- pz.resolve.options(use_ashr=TRUE, error_to_file=FALSE)
    expect_true(opts("use_ashr"))
    expect_false(pz.resolve.options(use_ashr=FALSE, .opts=opts)("use_ashr"))
    expect_equal(pz.options(), before)

    old_values <- before
    old_values$use_ashr <- NULL
    old_opts <- settings::options_manager(.list=old_values)
    expect_false(pz.resolve.options(.opts=old_opts)("use_ashr"))
})

test_that("abundance estimates bypass ashr by default and opt in to shrinkage", {
    species <- c("001", "X1", "taxon3")
    raw <- tibble::tibble(feature=species, coef=c(1.5, -0.5, 0.1),
                          stderr=c(0.4, 0.2, 0.3))
    data <- list(mtx=matrix(1, nrow=3, ncol=4,
                    dimnames=list(species, paste0("sample", 1:4))),
                 metadata=data.frame(sample=paste0("sample", 1:4),
                    env=factor(c("control", "control", "case", "case"))))
    opts <- pz.resolve.options(diff_abund_method="ALDEx3", which_envir="case",
                               error_to_file=FALSE, verbosity=0)
    testthat::local_mocked_bindings(
        fit_aldex3_abundance=function(...) raw,
        ash_wrapper=function(...) stop("ashr should be disabled"),
        .package="phylogenize")
    observed <- ashr.diff.abund(data, .opts=opts)
    expect_equal(observed$pheno, setNames(raw$coef, species))
    expect_equal(observed$sd, setNames(raw$stderr, species))
    expect_equal(observed$tbl$old_name, species)
    expect_equal(ashr.diff.abund(data, use_ashr=FALSE, .opts=opts), observed)

    testthat::local_mocked_bindings(
        ash_wrapper=function(m, s) {
            expect_equal(m, setNames(raw$coef, species))
            expect_equal(s, setNames(raw$stderr, species))
            list(result=data.frame(PosteriorMean=m/2, PosteriorSD=s/2,
                                    row.names=names(m)))
        }, .package="phylogenize")
    shrunken <- ashr.diff.abund(data, use_ashr=TRUE, .opts=opts)
    expect_equal(shrunken$pheno, observed$pheno/2)
    expect_equal(shrunken$sd, observed$sd/2)
    expect_false(opts("use_ashr"))
})

test_that("invalid ashr flags fail clearly", {
    for (invalid in list(NA, "TRUE", 1, c(TRUE, FALSE), logical(0), NULL)) {
        expect_error(phylogenize:::shrink.phenotype.estimates(
            c(s1=1), c(s1=0.2),
            .opts=pz.resolve.options(use_ashr=invalid, error_to_file=FALSE)),
            "use_ashr must be TRUE or FALSE")
    }
})

for (method in c("ANCOMBC2", "Maaslin2")) {
    test_that(paste(method, "uses raw estimates unless ashr is enabled"), {
        if (method == "ANCOMBC2") {
            skip_if_not_installed("ANCOMBC")
            skip_if_not_installed("TreeSummarizedExperiment")
        } else {
            skip_if_not_installed("Maaslin2")
        }
        species <- c("001", "taxon2", "taxon3", "taxon4")
        estimates <- setNames(c(0.8, -1.2, 0.1, 0.3), make.names(species))
        errors <- setNames(c(0.1, 0.2, 0.3, 0.2), make.names(species))
        data <- list(mtx=matrix(1, nrow=4, ncol=4,
                        dimnames=list(species, paste0("sample", 1:4))),
                     metadata=data.frame(sample=paste0("sample", 1:4),
                        env=factor(c("control", "control", "case", "case")),
                        dataset=factor(rep("study1", 4))))
        opts <- pz.resolve.options(diff_abund_method=method, which_envir="case",
                                   error_to_file=FALSE, verbosity=0)
        if (method == "ANCOMBC2") {
            testthat::local_mocked_bindings(
                ancombc2=function(...) list(res=tibble::tibble(
                    taxon=names(estimates), lfc_envcase=unname(estimates),
                    se_envcase=unname(errors))), .package="ANCOMBC")
        } else {
            testthat::local_mocked_bindings(
                Maaslin2=function(...) list(results=tibble::tibble(
                    feature=names(estimates), metadata="env", value="case",
                    coef=unname(estimates), stderr=unname(errors))),
                .package="Maaslin2")
        }
        testthat::local_mocked_bindings(
            ash_wrapper=function(...) stop("ashr should be disabled"),
            .package="phylogenize")
        observed <- ashr.diff.abund(data, .opts=opts)
        expect_equal(observed$pheno, setNames(unname(estimates), species))
        expect_equal(observed$sd, setNames(unname(errors), species))

        testthat::local_mocked_bindings(
            ash_wrapper=function(m, s) ashr::ash(m, s, mixcompdist="halfuniform",
                prior="nullbiased", nullweight=10, df=Inf),
            .package="phylogenize")
        expected <- phylogenize:::ash_wrapper(estimates, errors)$result
        shrunken <- ashr.diff.abund(data, use_ashr=TRUE, .opts=opts)
        expect_equal(shrunken$pheno, setNames(expected$PosteriorMean, species))
        expect_equal(shrunken$sd, setNames(expected$PosteriorSD, species))
    })
}
