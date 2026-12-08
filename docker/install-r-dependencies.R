options(repos=c(CRAN="https://cloud.r-project.org"), timeout=600)

# Keep the Conda-managed Bioconductor packages and CVXR pin intact. Install only
# the extra CRAN packages and any missing hard dependencies; do not update all.
install.packages(c("ALDEx3", "POMS"), dependencies=NA, Ncpus=2L)
for (package in c("ALDEx3", "POMS")) {
    if (!requireNamespace(package, quietly=TRUE)) {
        stop("Could not install or load ", package, " from CRAN")
    }
}
stopifnot(utils::packageVersion("ALDEx3") >= "1.4.0")
stopifnot(utils::packageVersion("CVXR") == "1.0.15")
