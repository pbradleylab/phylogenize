# ALDEx3 is optional; its namespace is only loaded for an ALDEx3 analysis.

aldex3_scale_arguments <- function(metadata, ..., .opts=NULL) {
    opts <- pz.resolve.options(..., .opts=.opts)
    scale <- opts("aldex3_scale")
    gamma <- opts("aldex3_gamma")
    if (!is.numeric(gamma) || length(gamma) != 1 || !is.finite(gamma) || gamma < 0) {
        pz.error("aldex3_gamma must be one finite, nonnegative number", .opts=opts)
    }
    if (is.character(scale) && length(scale) == 1 && !is.na(scale)) {
        model <- tolower(scale)
        if (model %in% c("tss", "clr")) {
            return(list(scale=getExportedValue("ALDEx3", paste0(model, ".sm")),
                         gamma=gamma))
        }
        if (!(scale %in% names(metadata))) {
            pz.error(paste0("aldex3_scale must be 'tss', 'clr', a metadata column name, ",
                            "or a numeric vector named by sample ID; column not found: ", scale),
                     .opts=opts)
        }
        values <- suppressWarnings(as.numeric(as.character(metadata[[scale]])))
    } else if (is.numeric(scale) && is.null(dim(scale)) && length(scale) > 0) {
        ids <- names(scale)
        if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
            pz.error("aldex3_scale numeric values must have unique, nonempty sample ID names",
                     .opts=opts)
        }
        missing <- setdiff(rownames(metadata), ids)
        if (length(missing) > 0) {
            pz.error(paste0("aldex3_scale is missing values for retained sample(s): ",
                            paste(missing, collapse=", ")), .opts=opts)
        }
        values <- unname(scale[rownames(metadata)])
    } else {
        pz.error(paste0("aldex3_scale must be 'tss', 'clr', a metadata column name, ",
                        "or a numeric vector named by sample ID"), .opts=opts)
    }
    if (any(!is.finite(values)) || any(values <= 0)) {
        pz.error("Supplied ALDEx3 scales must be finite, positive abundances for every retained sample",
                 .opts=opts)
    }
    list(scale=ALDEx3::sample.sm, s.mu=log2(values), s.sd=rep(gamma, length(values)))
}

# Match the first two moments of the Monte Carlo mixture for AshR's normal
# approximation: total variance = mean(within-fit SE^2) + variance of draw means.
# Averaging within-fit SEs alone would discard coefficient-scale uncertainty.
aldex3_pooled_effects <- function(result, parameter, ..., .opts=NULL) {
    opts <- pz.resolve.options(..., .opts=.opts)
    estimates <- result$estimate
    errors <- result$std.error
    if (length(dim(estimates)) != 3 || !identical(dim(estimates), dim(errors)) ||
        !identical(dimnames(estimates), dimnames(errors)) ||
        is.null(dimnames(estimates)[[1]]) || is.null(dimnames(estimates)[[2]])) {
        pz.error("ALDEx3 did not return matching, named estimate and standard-error draw arrays",
                 .opts=opts)
    }
    index <- match(parameter, dimnames(estimates)[[1]])
    if (is.na(index)) {
        pz.error(paste0("ALDEx3 did not return the requested model coefficient: ", parameter),
                 .opts=opts)
    }
    features <- dimnames(estimates)[[2]]
    shape <- dim(estimates)[2:3]
    means <- matrix(estimates[index, , , drop=FALSE], nrow=shape[1], ncol=shape[2])
    ses <- matrix(errors[index, , , drop=FALSE], nrow=shape[1], ncol=shape[2])
    if (any(!is.finite(means)) || any(!is.finite(ses)) || any(ses < 0)) {
        pz.error("ALDEx3 returned nonfinite estimates or invalid standard errors", .opts=opts)
    }
    coefficient <- rowMeans(means)
    stderr <- sqrt(rowMeans(ses^2) + rowMeans((means - coefficient)^2))
    if (any(!is.finite(stderr)) || any(stderr <= 0)) {
        pz.error("ALDEx3 pooled standard errors must be finite and positive", .opts=opts)
    }
    tibble::tibble(feature=features, coef=coefficient, stderr=stderr)
}

fit_aldex3_abundance <- function(mtx, metadata, ..., .opts=NULL) {
    opts <- pz.resolve.options(..., .opts=.opts)
    if (!requireNamespace("ALDEx3", quietly=TRUE)) {
        pz.error("ALDEx3 is required for diff_abund_method='ALDEx3'; install it with install.packages('ALDEx3')",
                 .opts=opts)
    }
    if (utils::packageVersion("ALDEx3") < "1.4.0") {
        pz.error("ALDEx3 1.4.0 or later is required; update it with install.packages('ALDEx3')",
                 .opts=opts)
    }
    nsample <- opts("aldex3_nsample")
    if (!is.numeric(nsample) || length(nsample) != 1 || !is.finite(nsample) ||
        nsample < 2 || nsample != trunc(nsample) || nsample > .Machine$integer.max) {
        pz.error("aldex3_nsample must be an integer of at least 2", .opts=opts)
    }
    E <- opts("env_column")
    D <- opts("dset_column")
    categorical <- opts("categorical")
    if (!(E %in% names(metadata))) {
        pz.error(paste0("ALDEx3 environment column not found: ", E), .opts=opts)
    }
    if (categorical) metadata[[E]] <- as.factor(metadata[[E]])
    if (D %in% names(metadata)) metadata[[D]] <- as.factor(metadata[[D]])
    required <- intersect(c(E, D), names(metadata))
    filtered <- filter.incomplete.metadata.samples(metadata, mtx, required)
    metadata <- filtered$metadata
    mtx <- as.matrix(filtered$mtx)
    if (nrow(metadata) == 0) pz.error("No complete samples remain for ALDEx3", .opts=opts)
    if (categorical) {
        if (nlevels(metadata[[E]]) < 2) {
            pz.error("For abundance there must be at least two different environments", .opts=opts)
        }
        target <- opts("which_envir")
        if (!(target %in% levels(metadata[[E]]))) {
            pz.error(paste0("Environment not found after filtering ALDEx3 samples: ", target),
                     .opts=opts)
        }
        metadata[[E]] <- forcats::fct_relevel(metadata[[E]], target, after=Inf)
        stats::contrasts(metadata[[E]]) <- stats::contr.treatment(levels(metadata[[E]]))
    }
    fields <- E
    if (D %in% names(metadata) && nlevels(metadata[[D]]) >= 2) fields <- c(fields, D)
    terms <- vapply(fields, function(name) deparse(as.name(name), backtick=TRUE), character(1))
    formula <- stats::as.formula(paste("~", paste(terms, collapse=" + ")))
    design <- stats::model.matrix(formula, metadata)
    if (qr(design)$rank < ncol(design) || nrow(design) <= ncol(design)) {
        pz.error("ALDEx3 needs a full-rank design with residual degrees of freedom; check sample counts and environment/dataset confounding",
                 .opts=opts)
    }
    if (!is.numeric(mtx) || nrow(mtx) == 0 || any(!is.finite(mtx)) ||
        any(mtx < 0) || any(mtx != round(mtx))) {
        pz.error("ALDEx3 requires finite, nonnegative raw integer counts", .opts=opts)
    }
    if (any(colSums(mtx) <= 0)) {
        pz.error("ALDEx3 requires a positive total count for every retained sample", .opts=opts)
    }
    mtx <- mtx[rowSums(mtx) > 0, , drop=FALSE]
    scale_args <- aldex3_scale_arguments(metadata, .opts=opts)
    pz.message("  ..........Running ALDEx3...", .opts=opts)
    # Keep the integer-valued draw count in double storage: ALDEx3 multiplies
    # it by matrix dimensions when deciding whether to stream large fits.
    result <- do.call(ALDEx3::aldex, c(list(
        Y=mtx, X=formula, data=metadata, nsample=as.double(nsample),
        n.cores=opts("ncl"), return.pars=c("estimate", "std.error")
    ), scale_args))
    # The focal term is first in the formula; its last treatment-coded column
    # contrasts the requested environment against the first remaining level.
    parameter <- utils::tail(colnames(design)[attr(design, "assign") == 1], 1)
    aldex3_pooled_effects(result, parameter, .opts=opts)
}
