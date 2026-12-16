abundance_filter_fixture <- function() {
    tips <- list(FamilyA=paste0("a", 1:7), FamilyB=paste0("b", 1:3),
                 FamilyC=paste0("c", 1:3))
    trees <- list(
        FamilyA=ape::read.tree(text=paste0(
            "(((a1:0.2,a2:0.4):0.3,(a3:0.5,a4:0.6):0.2):0.4,",
            "(a5:0.1,(a6:0.3,a7:0.8):0.2):0.5);")),
        FamilyB=ape::read.tree(text="((b1:1,b2:2):1,b3:3);"),
        FamilyC=ape::read.tree(text="((c1:1,c2:2):1,c3:3);"))
    genes <- list(
        FamilyA=Matrix::Matrix(matrix(c(
            1, 0, 1, 0, 1, 0, 0,
            0, 0, 0, 0, 1, 1, 1,
            1, 1, 1, 1, 0, 0, 0), nrow=3, byrow=TRUE,
            dimnames=list(c("keep", "lost_carriers", "lost_absences"), tips$FamilyA)),
            sparse=TRUE),
        FamilyB=Matrix::Matrix(matrix(c(1, 0, 1), nrow=1,
            dimnames=list("keep", tips$FamilyB)), sparse=TRUE),
        FamilyC=Matrix::Matrix(matrix(c(1, 0, 1), nrow=1,
            dimnames=list("keep", tips$FamilyC)), sparse=TRUE))
    species <- unlist(tips, use.names=FALSE)
    result_species <- setdiff(species, "a7")
    estimates <- setNames(seq_along(result_species) / 10, result_species)
    estimates[c("a6", "c1", "c2", "c3")] <- c(NA, NaN, Inf, -Inf)
    errors <- setNames(rep(0.2, length(estimates)), names(estimates))
    errors[c("a5", "b3")] <- c(Inf, NA)
    samples <- paste0("sample", 1:4)
    list(
        abd.meta=list(mtx=Matrix::Matrix(matrix(1, length(species), 4,
            dimnames=list(species, samples)), sparse=TRUE),
            metadata=data.frame(sample=samples,
                env=factor(c("control", "control", "case", "case")),
                dataset=factor(rep("study1", 4)))),
        db=list(trees=trees, gene.presence=genes, species=tips, ntaxa=3,
            taxonomy=tibble::tibble(cluster=species,
                species=paste("Species", species),
                family=rep(names(tips), lengths(tips)))),
        estimates=estimates, errors=errors)
}

test_that("non-finite estimate pairs are excluded before either ashr branch", {
    fixture <- abundance_filter_fixture()
    usable <- is.finite(fixture$estimates) & is.finite(fixture$errors)
    opts <- pz.resolve.options(error_to_file=FALSE, verbosity=2)
    testthat::local_mocked_bindings(
        ash_wrapper=function(m, s) {
            expect_true(all(is.finite(m)))
            expect_true(all(is.finite(s)))
            expect_equal(m, fixture$estimates[usable])
            expect_equal(s, fixture$errors[usable])
            list(result=data.frame(PosteriorMean=m / 2, PosteriorSD=s / 2,
                row.names=names(m)))
        }, .package="phylogenize")
    for (shrink in c(FALSE, TRUE)) {
        messages <- capture.output(result <- shrink.phenotype.estimates(
            fixture$estimates, fixture$errors, .opts=pz.resolve.options(
                use_ashr=shrink, .opts=opts)), type="message")
        expect_match(paste(messages, collapse="\n"), "Excluding 6 species")
        expect_match(paste(messages, collapse="\n"), "a5, a6, b3, c1, c2, c3")
        divisor <- if (shrink) 2 else 1
        expect_equal(result$pheno, fixture$estimates[usable] / divisor)
        expect_equal(result$sd, fixture$errors[usable] / divisor)
        expect_error(shrink.phenotype.estimates(c(s1=NA_real_), c(s1=0.2),
            .opts=pz.resolve.options(use_ashr=shrink, .opts=opts)),
            "No finite phenotype estimates and standard errors remain")
    }
})

test_that("abundance filtering returns aligned trees, phenotypes and gene matrices", {
    skip_if_not_installed("ANCOMBC")
    skip_if_not_installed("TreeSummarizedExperiment")
    fixture <- abundance_filter_fixture()
    testthat::local_mocked_bindings(
        read.abd.metadata=function(...) fixture$abd.meta,
        import.pz.db=function(...) fixture$db,
        ash_wrapper=function(m, s) {
            expect_true(all(is.finite(m)))
            expect_true(all(is.finite(s)))
            list(result=data.frame(PosteriorMean=m / 2, PosteriorSD=s / 2,
                row.names=names(m)))
        }, .package="phylogenize")
    testthat::local_mocked_bindings(
        ancombc2=function(...) list(res=tibble::tibble(
            taxon=names(fixture$estimates),
            lfc_envcase=unname(fixture$estimates),
            se_envcase=unname(fixture$errors))), .package="ANCOMBC")
    for (shrink in c(FALSE, TRUE)) {
        result <- data_to_phenotypes(save_data=TRUE, which_phenotype="abundance",
            which_envir="case", use_ashr=shrink, treemin=3, minimum=1,
            pctmin=0, error_to_file=FALSE, verbosity=0)
        db <- result$pz.db
        phenotype <- result$phenotype_results
        expect_equal(names(db$trees), "FamilyA")
        expect_equal(names(db$gene.presence), "FamilyA")
        expect_equal(db$ntaxa, 1L)
        expect_identical(db$species$FamilyA, db$trees$FamilyA$tip.label)
        expect_identical(colnames(db$gene.presence$FamilyA), db$trees$FamilyA$tip.label)
        expect_setequal(names(phenotype$phenotype), paste0("a", 1:4))
        expect_identical(names(phenotype$pheno_sd), names(phenotype$phenotype))
        expect_setequal(phenotype$mapped.observed, paste0("a", 1:4))
        expect_equal(rownames(db$gene.presence$FamilyA), "keep")
        expect_true(all(is.finite(phenotype$phenotype)))
        expect_true(all(is.finite(phenotype$pheno_sd)))
        expect_true(pheno_nonzero_var(phenotype$phenotype, db$species)[[1]])
        expect_equal(as.matrix(result$abd.meta$mtx), as.matrix(fixture$abd.meta$mtx))
        retained <- db$trees$FamilyA$tip.label
        expect_equal(ape::cophenetic.phylo(db$trees$FamilyA),
            ape::cophenetic.phylo(fixture$db$trees$FamilyA)[retained, retained])
    }
})

test_that("finite phenotypes produce safe variance and observed-tree filters", {
    phenotype <- c(a1=1, a2=2, a3=NA, a4=Inf)
    taxa <- list(variable=c("a1", "a2", "a3", "a4"),
                 one="a1", missing="a3", absent="unknown")
    expect_identical(pheno_nonzero_var(phenotype, taxa),
        c(variable=TRUE, one=FALSE, missing=FALSE, absent=FALSE))
    tree <- ape::read.tree(text="((a1:1,a2:2):1,(a3:1,a4:2):1);")
    pruned <- retain.observed.taxa(list(FamilyA=tree), phenotype, 0, names(phenotype))
    expect_setequal(pruned$FamilyA$tip.label, c("a1", "a2"))
    expect_length(retain.observed.taxa(list(FamilyA=tree),
        c(a1=NA_real_), 0, "a1"), 0)
})

test_that("phenotype tree plots retain labels and finite ancestry after pruning", {
    fixture <- abundance_filter_fixture()
    phenotype <- fixture$estimates
    phenotype[!is.finite(fixture$errors)] <- NA_real_
    trees <- retain.observed.taxa(fixture$db$trees, phenotype, 0,
        rownames(fixture$abd.meta$mtx))
    tree <- trees["FamilyA"]
    phenotype <- phenotype[tree$FamilyA$tip.label]
    opts <- pz.resolve.options(which_phenotype="abundance", error_to_file=FALSE,
        verbosity=0)
    scales <- get.pheno.plotting.scales(phenotype, tree, phenoP=0, .opts=opts)
    plotted <- plot.phenotype.trees(phenotype, tree, fixture$db$taxonomy,
        scales, .opts=opts)$FamilyA
    expect_true(all(is.finite(plotted$cAnc)))
    expect_setequal(plotted$rphy$tip.label, paste0("a", 1:4))
    tip_data <- plotted$tree$data[plotted$tree$data$isTip, ]
    expect_setequal(tip_data$cluster, paste0("a", 1:4))
    expect_setequal(tip_data$species, paste("Species", paste0("a", 1:4)))
    expect_equal(tip_data$phenotype, unname(phenotype[tip_data$cluster]))
    expect_s3_class(ggplot2::ggplot_build(plotted$tree), "ggplot_built")
    output <- tempfile(fileext=".png")
    ggplot2::ggsave(output, plotted$tree, width=7, height=5)
    expect_gt(file.info(output)$size, 0)
})
