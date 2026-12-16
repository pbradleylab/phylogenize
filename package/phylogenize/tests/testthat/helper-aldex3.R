aldex3_fixture <- function() {
    samples <- paste0("sample", 1:12)
    taxa <- c("001", "2", "X2", paste0("taxon", 4:12))
    counts <- matrix(rep(c(50, 60, 80, 40, 70, 90, 30, 55, 65, 75, 85, 45), 12),
                      nrow=12, dimnames=list(taxa, samples))
    counts[1:3, 7:12] <- counts[1:3, 7:12] + 180
    metadata <- data.frame(
        sample=samples, env=factor(rep(c("control", "case"), each=6),
                                   levels=c("case", "control")),
        dataset=factor(rep(c("study1", "study2"), 6)),
        microbial_load=rep(c(1e8, 4e8), each=6), row.names=samples)
    list(mtx=Matrix::Matrix(counts, sparse=TRUE), metadata=metadata[12:1, ])
}

aldex3_test_options <- function(...) {
    pz.resolve.options(which_phenotype="abundance", diff_abund_method="ALDEx3",
                        which_envir="case", aldex3_nsample=32, aldex3_gamma=0,
                        error_to_file=FALSE, verbosity=0, ncl=1, ...)
}
