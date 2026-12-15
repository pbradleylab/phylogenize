#--- Plotting ---#

#' Get phenotype plotting scales.
#'
#' Some particularly relevant options are:
#' \describe{
#'   \item{which_phenotype}{String. Which phenotype to calculate ("prevalence"
#'   or "specificity" or "correlation").}
#'   \item{prev_color_low}{String. When graphing prevalence on a tree, this
#'   color is the lowest value.} \item{prev_color_high}{String. When graphing
#'   prevalence on a tree, this color is the highest value.}
#'   \item{spec_color_high}{String. When graphing specificity on a tree, this
#'   color is the lowest value (most anti-specific).}
#'   \item{spec_color_med}{String. When graphing specificity on a tree, this
#'   color denotes the prior (no association).} \item{spec_color_high}{String.
#'   When graphing specificity on a tree, this color is the highest value (most
#'   specific).}
#' }
#' @param phenotype A named vector giving the phenotype for each taxon ID.
#' @param trees A list of tree objects.
#' @param phenoP An optional value giving the prior probability for the
#'     environment of interest.
#' @return A list of overall limits (\code{limits}), taxon-specific limits
#'     (\code{phy.limits}), a color scale (\code{colors}), and the zero point
#'     (\code{zero}).
#' @export
get.pheno.plotting.scales <- function(phenotype, trees, phenoP=0, ..., .opts=NULL) {
    opts <- pz.resolve.options(..., .opts=.opts)
    if (opts('which_phenotype') == 'prevalence') {
        get.pheno.plotting.scales.prevalence(phenotype,
                                             trees,
                                             phenoP,
                                             .opts=opts,
                                             ...)
    } else if (opts('which_phenotype') %in% c('specificity', 'abundance', 'provided')) {
        get.pheno.plotting.scales.specificity(phenotype,
                                              trees,
                                              phenoP,
                                              .opts=opts,
                                              ...)
    }
}


#' Get phenotype plotting scales (prevalence-specific).
#'
#' Some particularly relevant options are:
#' \describe{
#'   \item{prev_color_low}{String. When graphing prevalence on a tree, this
#'   color is the lowest value.}
#'   \item{prev_color_high}{String. When graphing prevalence on a tree, this
#'   color is the highest value.}
#' }
#' @param phenotype A named vector giving the phenotype for each taxon ID.
#' @param trees A list of tree objects.
#' @param phenoP An optional value giving the prior probability for the
#'     environment of interest.
#' @return A list of overall limits (\code{limits}), taxon-specific limits
#'     (\code{phy.limits}), a color scale (\code{colors}), and the zero point
#'     (\code{zero}).
#' @keywords internal
get.pheno.plotting.scales.prevalence <- function(phenotype,
                                                 trees,
                                                 phenoP=0,
                                                 ...,
                                                 .opts=NULL) {
    opts <- pz.resolve.options(..., .opts=.opts)
    phenoLimits <- quantile(unique(phenotype), c(0.2, 0.8))
    phenoLimitsTaxon <- lapply(trees, function(tr) {      
        phi <- shared.named.values(phenotype, tr$tip.label) %>%
            na.omit
	if (length(unique(phi)) > 1) {
		quantile(unique(phi), c(0.2, 0.8))
        } else {
                return(NULL)
        }
    })
    #phenoLimitsTaxon[!sapply(phenoLimitsTaxon, is.null)]
    phenoColors <- c(low.col=opts('prev_color_low'),
                     high.col=opts('prev_color_high'))
    return(list(limits=phenoLimits,
                phy.limits=phenoLimitsTaxon,
                colors=phenoColors,
                zero=0))
}


#' Get phenotype plotting scales (specificity or abundance).
#'
#' Some particularly relevant options are:
#' \describe{
#'   \item{spec_color_high}{String. When graphing specificity on a tree, this
#'   color is the lowest value (most anti-specific).}
#'   \item{spec_color_med}{String. When graphing specificity on a tree, this
#'   color denotes the prior (no association).} \item{spec_color_high}{String.
#'   When graphing specificity on a tree, this color is the highest value (most
#'   specific).}
#' }
#' @param phenotype A named vector giving the phenotype for each taxon ID.
#' @param trees A list of tree objects.
#' @param phenoP An optional value giving the prior probability for the
#'     environment of interest.
#' @return A list of overall limits (\code{limits}), taxon-specific limits
#'     (\code{phy.limits}), a color scale (\code{colors}), and the zero point
#'     (\code{zero}).
#' @keywords internal
get.pheno.plotting.scales.specificity <- function(phenotype,
                                                  trees,
                                                  phenoP=0,
                                                  ...,
                                                  .opts=NULL) {
    opts <- pz.resolve.options(..., .opts=.opts)
    # Include every phenotype while keeping the neutral value centered.
    phenoLimits <- phenoP + c(-1, 1) *
        max(abs(phenotype - phenoP), na.rm=TRUE)
    phenoLimitsTaxon <- lapply(trees, function(tr) {
        phi <- shared.named.values(phenotype, tr$tip.label) %>%
            na.omit %>%
            unique
        phenoP + c(-1, 1) * max(abs(phi - phenoP), na.rm=TRUE)
    })
    phenoColors <- c(low.col=opts('spec_color_low'),
                     mid.col=opts('spec_color_mid'),
                     high.col=opts('spec_color_high'))
    return(list(limits=phenoLimits,
                phy.limits=phenoLimitsTaxon,
                colors=phenoColors,
                zero=phenoP))
}

#' Plot a phenotype along a list of trees.
#'
#' Some particularly relevant options are:
#' \describe{
#'   \item{which_phenotype}{String. Which phenotype to calculate ("prevalence"
#'   or "specificity").}
#' }
#'
#' @param phenotype A named vector with the phenotype values for each taxon.
#' @param trees A list of trees.
#' @param taxonomy A dataframe with the taxonomix information.
#' @param scale A list returned from \code{get.pheno.plotting.scales}.
#' @return A list of ggtree objects in which the phenotype has been plotted
#'     across each tree in \code{trees}.
#' @export plot.phenotype.trees
plot.phenotype.trees <- function(phenotype,
                                 trees,
                                 taxonomy,
                                 scale,
                                 ...,
                                 .opts=NULL) {
    opts <- pz.resolve.options(..., .opts=.opts)
    if (any(!(names(trees) %in% names(scale$phy.limits)))) {
        pz.error("taxon-specific limits must be calculated for every tree",
                 .opts=opts)
    }
    
    plotted.pheno.trees <- lapply(names(trees), function(tn) {
        gg.cont.tree(trees[[tn]],
                     phenotype,
                     taxonomy,
                     cLimits=scale$phy.limits[[tn]],
                     colors=scale$colors,
                     cName=tn,
                     plot=FALSE)#,
    })
    if(!is.null(plotted.pheno.trees)) {
        names(plotted.pheno.trees) <- names(trees)
        plotted.pheno.trees <- plotted.pheno.trees[
            vapply(plotted.pheno.trees, is.list, TRUE)
        ]
        if (length(plotted.pheno.trees) == 0) {
            pz.warning("No trees were plotted: too few taxa for any taxon?")
        }
        return(plotted.pheno.trees)
    }
}
    

#' Plot distributions of a phenotype across taxa.
#'
#' Some particularly relevant options are:
#' \describe{
#'   \item{which_phenotype}{String. Which phenotype to calculate ("prevalence"
#'   or "specificity").}
#' }
#' @param phenotype A named vector with the phenotype values for each species.
#' @param pz.db A database containing a \code{taxonomy} and \code{trees}.
#' @param combine Combine up to six taxa per page. If FALSE, return one named
#'   plot per taxon for individually filterable report panels.
#' @return A list of phenotype distribution plots. With \code{combine=FALSE},
#'   plots are named by taxon; otherwise they are grouped into pages of up to six.
#' @export plot.pheno.distributions
plot.pheno.distributions <- function(phenotype,
                                     pz.db,
                                     ...,
                                     combine=TRUE,
                                     .opts=NULL) {
    opts <- pz.resolve.options(..., .opts=.opts)
    kept.species <- Reduce(c, lapply(pz.db$trees, function(x) x$tip.label))
    pheno.taxon <- pz.db$taxonomy[match(names(phenotype),
                                        pz.db$taxonomy$cluster),
                                   opts("taxon_level"),
                                   drop=TRUE]
    pheno.characteristics <- data.frame(pheno=phenotype,
                                        taxon=pheno.taxon,
                                        cluster=names(phenotype))
    sub.pheno <- subset(pheno.characteristics, cluster %in% kept.species)
    taxon_uniq <- unique(sub.pheno$taxon)
    # Get color pallet
    color_palette <- scales::hue_pal()(length(taxon_uniq))

    # Remove any rows with NA as they were unable to be found by by that
    # taxonomic classification in the codebase
    sub.pheno <- sub.pheno[!(sub.pheno$taxon == "" | is.na(sub.pheno$taxon)), ]

    distros <- sub.pheno %>%
	    dplyr::group_by(taxon) %>%
	    tidyr::nest() %>%
	    dplyr::mutate(n_datapoints = purrr::map_dbl(data, nrow)) %>%
	    dplyr::filter(n_datapoints >= 3) %>%
	    dplyr::arrange(-n_datapoints) %>%
        dplyr::mutate(plots = purrr::map2(data, taxon, ~ {
            p <- ggplot2::ggplot(.x, ggplot2::aes(pheno, fill=.y)) +
                ggplot2::geom_density() +  
                ggplot2::xlab(stringr::str_replace(opts('which_phenotype'), "^.", toupper)) +
                ggplot2::ggtitle(.y) +
                ggplot2::theme_minimal() + 
                ggplot2::scale_fill_manual(values = setNames(color_palette,
                                                             taxon_uniq)) + 
                ggplot2::guides(fill = "none")
            return(p)
        })) %>%
        dplyr::ungroup() %>%
        dplyr::select(taxon, plots) %>%
        tibble::deframe()
    
    if (!combine) return(distros)

    # Group the ggplots into sets of six with them already being ordered from the
    # groups with the most individuals to the least for node tips in the kept
    # taxon
    combine_plots <- function(plots, ncol = 2) {
	    patchwork::wrap_plots(plots, ncol = ncol)
    }
    # This number can be adjusted for how many plots per facet.
    # Anything above 6 starts to squish the axis however.
    grouped_plots <- split(distros, ceiling(seq_along(distros) / 6)) 
    distros <- lapply(grouped_plots, combine_plots)

    return(distros)
}


#' Edit a list of plotted trees to add fancy highlight labels.
#'
#' This function adds fancy SVG highlight labels to ggtree objects and then
#' plots them. If there's an error, it will fall back to a regular plot.
#'
#' Some particularly relevant options are:
#' \describe{
#'   \item{which_phenotype}{String. Which phenotype to calculate ("prevalence"
#'   or "specificity").}
#' }
#'
#' @param plotted.pheno.trees A named list of ggtree plots (per taxon).
#' @param phenotype Phenotype to plot/label.
#' @param label Label to give to the phenotype.
#' @param stroke.scale How thick to make the highlight.
#' @param units A string appended to each label, used to give units of
#'   phenotype.
#' @return list containing plot.labeled.phenotype.trees
#' @export
plot.labeled.phenotype.trees <- function(plotted.pheno.trees,
                                         phenotype,
                                         label='prevalence',
                                         stroke.scale=0.3,
                                         units='%') {
    if (is.null(plotted.pheno.trees)) {
        pz.warning("no trees found")
        return(NULL)
    }
    if (length(plotted.pheno.trees) == 0) {
        pz.warning("no trees found")
        return(NULL)
    }

    plots <- list()
    taxon_names <- names(plotted.pheno.trees)
    for (tree in 1:length(plotted.pheno.trees)) {
	    plotted_tree <- plotted.pheno.trees[[tree]]
	    fn <- knitr::fig_path('svg', number = tree)
	    name <- taxon_names[[tree]]
	    tryCatch(
		     plots[[name]] <- interactive.plot(plotted_tree, fn, name, label),
		     error = function(e) {
			    pz.warning(e)
			    plots[[name]] <- non.interactive.plot(plotted_tree, fn, name, label)
	    })
    }
    return(plots)
}

#' Make a hybrid tree-heatmap plot showing the taxon distribution of significant
#' hits.
#'
#' This function wraps single.cluster.plot, running it in a separate process.
#' This is because there can be problems with memory leaks. For relevant global
#' options, see the documentation for `pz.options`.
#'
#' @param gene.presence Gene presence/absence matrix.
#' @param sig.genes Character vector of the significant genes.
#' @param tree A tree object.
#' @param plotted.tree A ggtree plot of \code{tree}.
#' @param taxon Name of the taxon represented by \code{tree}
#' @param verbose Whether to report debugging information (boolean).
#' @export do.clust.plot
do.clust.plot <- function(gene.presence,
                          sig.genes,
                          tree,
                          plotted.tree,
                          taxon,
                          verbose=FALSE,
                          ...,
                          .opts=NULL) {
    opts <- pz.resolve.options(..., .opts=.opts)
    # Run these on a separate process to avoid memory leak
    cl <- parallel::makeCluster(1)
    on.exit(parallel::stopCluster(cl), add=TRUE)
    if (verbose) message("importing source...")
    # parallel::clusterCall(cl, library, phylogenize)
    cluster.load.pkg(cl, opts("devel"), opts("devel_pkgdir"))
    if (verbose) message("exporting data...")
    parallel::clusterExport(cl,
                  c("gene.presence",
                    "sig.genes",
                    "tree",
                    "plotted.tree",
                    "taxon",
                    "verbose",
                    "PZ_OPTIONS"),
                  envir=environment())
    if (verbose) message("performing call...")
    tmpL <- parallel::clusterCall(cl,
                        single.cluster.plot,
                        gene.presence,
                        sig.genes,
                        tree,
                        plotted.tree,
                        taxon,
                        verbose,
                        .opts=opts,
                        ...)
    print(tmpL[[1]])
    rm(tmpL)
    gc()
    return(NULL) # Avoid wasting memory since we never touch these
}

#' Make a hybrid tree-heatmap plot showing the taxon distribution of significant
#' hits.
#'
#' Some particularly relevant options are:
#' \describe{
#'   \item{which_phenotype}{String. Which phenotype to calculate ("prevalence"
#'   or "specificity").}
#'   \item{gene_color_absent}{String. When graphing gene presence/absence,
#'   this color indicates absence.}
#'   \item{gene_color_present}{String. When graphing gene presence/absence, this
#'   color indicates presence.}
#' }
#'
#' @param gene.presence Gene presence/absence matrix.
#' @param sig.genes Character vector of the significant genes.
#' @param tree A tree object.
#' @param plotted.tree A ggtree plot of \code{tree}.
#' @param taxon Name of the taxon represented by \code{tree}
#' @param verbose Whether to report debugging information (boolean).
#' @return A faceted ggplot object.
#' @export
single.cluster.plot <- function(gene.presence,
                                sig.genes,
                                tree,
                                plotted.tree,
                                taxon,
                                verbose=FALSE,
                                rel_pd_cut=c(-Inf,0.1,0.3,Inf),
                                ...,
                                .opts=NULL) {
    opts <- pz.resolve.options(..., .opts=.opts)
    if ((is.null(sig.genes)) || (length(sig.genes) == 0)) return(NULL)
    sig.bin <- gene.presence[intersect(rownames(gene.presence),
                                       sig.genes), , drop=FALSE]
    if (is.null(dim(sig.bin))) {
        sig.bin <- as.matrix(sig.bin) %>% t
        rownames(sig.bin) <- sig.genes
    }
    names(dimnames(sig.bin)) <- c("gene", "id")
    col.df <- data.frame(id=names(plotted.tree$disp),
                         disp=plotted.tree$disp)
    p <- ggtree::ggtree(tree, ladderize = TRUE) %<+%
        col.df +
        ggtree::geom_tippoint(ggplot2::aes(color=disp, shape='.', guide="none"))
    if (opts('which_phenotype') == "prevalence") {
        p <- p + ggplot2::scale_color_gradient(
            low=plotted.tree$cols["low.col"],
            high=plotted.tree$cols["high.col"],
            limits=plotted.tree$lims,
            breaks=seq(plotted.tree$lims[1], plotted.tree$lims[2], length.out=3))
    } else if (opts('which_phenotype') %in% c("specificity",
                                              "correlation",
                                              "abundance",
                                              "provided")) {
        p <- p + ggplot2::scale_color_gradient2(
            low=plotted.tree$cols["low.col"],
            mid=plotted.tree$cols["mid.col"],
            high=plotted.tree$cols["high.col"],
            midpoint=mean(plotted.tree$lims),
            limits=plotted.tree$lims,
            breaks=seq(plotted.tree$lims[1], plotted.tree$lims[2], length.out=3))
    }
    
    if (length(sig.genes) == 0) { return(p) }
    if (length(sig.genes) > 1) {
        if (length(sig.genes) >= 10) {
            # cluster within three relative PD groups
            rel_pds <- apply(sig.bin, 1, \(x) {
                get_rel_pd(x, tree, flip_sign = TRUE, .opts=opts)
            })
            #pd_groups <- cut(rank(rel_pds), 3)
            pd_groups <- cut(rel_pds, rel_pd_cut)
            names(pd_groups) <- names(rel_pds)
            within_group_orders <- lapply(levels(pd_groups), \(pd_g) {
                these_genes <- names(pd_groups)[(which(pd_groups==pd_g))]
                if (length(these_genes) < 2) {
                    return(these_genes)
                } else {
                    gene_bin <- 1 * (sig.bin[these_genes, ] > opts('gene_min_frac'))
                    this_clust <- hclust(dist(gene_bin, method='canberra'))
                    return(this_clust$labels[this_clust$order])
                }
            })
            overall_order <- Reduce(c, within_group_orders)
            sig.ord <- tibble::as_tibble(as.matrix(sig.bin), rownames="gene") |>
                tidyr::pivot_longer(!gene, names_to="id") |>
                relocate("id") |>
                mutate(gene = factor(gene, levels=overall_order))
        } else {
            pd_groups <- factor(rep(1, nrow(sig.bin)))
            clust <- hclust(dist(sig.bin, method = "canberra"))
            sig.ord <- tibble::as_tibble(as.matrix(sig.bin), rownames = "gene") |>
                tidyr::pivot_longer(!gene, names_to = "id") |>
                relocate("id") |>
                mutate(gene = factor(gene, levels = clust$labels[clust$order]))
        }
    } else {
        pd_groups <- factor(rep(1, nrow(sig.bin)))
        sig.ord <- tibble::as_tibble(as.matrix(sig.bin), rownames = "gene") |>
            tidyr::pivot_longer(!gene, names_to = "id") |>
            relocate("id") |>
            mutate(gene = factor(gene))
    }
    sig.ord <- arrange(sig.ord, gene)
    tmp <- ggtree::facet_plot(p,
                              panel=paste0('heatmap: ', taxon),
                              data=sig.ord,
                              geom=ggplot2::geom_tile,
                              mapping=ggplot2::aes(
                                  x = as.numeric(gene),
                                  fill = as.numeric((value)))) +
        ggplot2::scale_fill_gradient(low = opts('gene_color_absent'),
                                     high = opts('gene_color_present'),
                                     na.value = opts('gene_color_absent')) +
        ggplot2::labs(color=stringr::str_replace(opts("which_phenotype"), "^.", toupper),
                       fill="gene presence") +
        ggplot2::scale_shape(guide="none")
    tmp
}

#' Get relative PD for a gene given a tree.
#' Relative PD here means dividing by the total branch length of the original tree.
#' If flip_sign is TRUE, will return PD of the minor allele.
get_rel_pd <- function(gene, tree, flip_sign=TRUE, ..., .opts=NULL) {
    opts <- pz.resolve.options(..., .opts=.opts)
    gene_bin <- 1 * (gene > opts('gene_min_frac'))
    if (flip_sign) {
        if (mean(gene_bin) > 0.5) {
            gene_bin <- 1 - gene_bin
        }
    }
    taxa_present <- names(which(gene_bin > 0))
    taxa_in_common <- intersect(taxa_present, tree$tip.label)
    if (length(taxa_in_common) == 0) {
        pz.warning("no tips in common with tree")
        return(NA)
    }
    if (length(taxa_in_common) < 2) {
        return(0)
    }
    subt <- castor::get_subtree_with_tips(tree, taxa_in_common)$subtree
    total_pd <- sum(tree$edge.length)
    gene_pd <- sum(subt$edge.length)
    return(gene_pd/total_pd)
}


#' Get the run's significant taxon/gene pairs after presence filtering.
#' @noRd
gene.significant.pairs <- function(signif.genes) {
    dplyr::bind_rows(lapply(c("pos.sig.thresh", "neg.sig.thresh"), function(s) {
        genes <- signif.genes[[s]]
        tibble::tibble(taxon=rep(as.character(names(genes)), lengths(genes)),
                       gene=as.character(unlist(genes, use.names=FALSE)))
    })) |>
        dplyr::distinct()
}

#' Collapse annotations to one searchable description per gene.
#' @noRd
gene.report.annotations <- function(pz.db, signif.genes, genes=NULL) {
    sources <- list(pz.db$gene.to.fxn, signif.genes$pos.sig.descs,
                     signif.genes$neg.sig.descs)
    annotations <- dplyr::bind_rows(lapply(sources, function(tbl) {
        if (!is.null(genes) && "gene" %in% names(tbl)) {
            tbl <- tbl[tbl$gene %in% genes, , drop=FALSE]
        }
        tbl
    }))
    empty <- tibble::tibble(gene=character(), description=character(),
                            annotation=character())
    if (!"gene" %in% names(annotations) || nrow(annotations) == 0) return(empty)
    text <- function(columns) {
        columns <- intersect(columns, names(annotations))
        if (length(columns) == 0) return(rep("", nrow(annotations)))
        apply(as.data.frame(annotations[, columns, drop=FALSE]), 1, function(x) {
            paste(unique(x[!is.na(x) & nzchar(x)]), collapse="; ")
        })
    }
    tibble::tibble(
        gene=as.character(annotations$gene),
        description=text(c("function", "description")),
        annotation=text(c("function", "description", "accession"))
    ) |>
        dplyr::group_by(gene) |>
        dplyr::summarise(dplyr::across(c(description, annotation),
            ~ paste(unique(.x[nzchar(.x)]), collapse="; ")), .groups="drop")
}

#' Summarize relative PD of species carrying significant or requested genes.
#' @noRd
gene.pd.table <- function(pz.db, phenotype, signif.genes, ..., .opts=NULL,
                           .results=NULL) {
    opts <- pz.resolve.options(..., .opts=.opts)
    results <- .results
    if (is.null(results)) {
        if (is.null(signif.genes$results.matrix)) return(NULL)
        results <- dplyr::semi_join(signif.genes$results.matrix,
                                    gene.significant.pairs(signif.genes),
                                    by=c("taxon", "gene"))
    }
    if (nrow(results) == 0) return(NULL)
    pd <- lapply(unique(results$taxon), function(tn) {
        tr <- pz.db$trees[[tn]]
        mtx <- pz.db$gene.presence[[tn]]
        tips <- Reduce(intersect, list(tr$tip.label, colnames(mtx),
                                       names(phenotype)[is.finite(phenotype)]))
        genes <- intersect(results$gene[results$taxon == tn], rownames(mtx))
        if (length(tips) < 2 || length(genes) == 0) return(NULL)
        tr <- ape::keep.tip(tr, tips)
        mtx <- mtx[genes, tips, drop=FALSE]
        valid_lengths <- !is.null(tr$edge.length) &&
            all(is.finite(tr$edge.length)) && all(tr$edge.length >= 0) &&
            sum(tr$edge.length) > 0
        rel_pd <- vapply(genes, function(g) {
            gvec <- mtx[g, ]
            if (!valid_lengths || any(!is.finite(gvec))) return(NA_real_)
            if (!any(gvec > opts('gene_min_frac'))) return(0)
            get_rel_pd(gvec, tr, flip_sign=FALSE, .opts=opts)
        }, numeric(1))
        n_present <- as.numeric(Matrix::rowSums(mtx > opts('gene_min_frac')))
        tibble::tibble(taxon=tn, gene=genes, relative_pd=rel_pd,
                       n_present=n_present, n_species=length(tips),
                       fraction_present=n_present / length(tips))
    })
    pd <- dplyr::bind_rows(pd)
    if (nrow(pd) == 0) return(NULL)
    results <- dplyr::inner_join(results, pd, by=c("taxon", "gene"))
    if (!"description" %in% names(results)) {
        descs <- gene.report.annotations(pz.db, signif.genes, results$gene) |>
            dplyr::select(gene, description)
        results <- dplyr::left_join(results, descs, by="gene")
    }
    results$description[is.na(results$description)] <- ""
    results$direction <- factor(ifelse(results$effect.size > 0,
                                       "Positive", "Negative"),
                                  levels=c("Positive", "Negative"))
    dplyr::arrange(results, taxon, direction, q.value,
                   dplyr::desc(abs(effect.size)), gene)
}

#' Prepare the main report's PD export without changing gene-profile ordering.
#' @noRd
gene.pd.export <- function(pz.db, phenotype, signif.genes, ..., .opts=NULL) {
    opts <- pz.resolve.options(..., .opts=.opts)
    min_frac <- opts('gene_pd_min_frac')
    sort_by <- opts('gene_pd_sort_by')
    decreasing <- opts('gene_pd_decreasing')
    if (!is.numeric(min_frac) || length(min_frac) != 1 || !is.finite(min_frac) ||
        min_frac < 0 || min_frac > 1) {
        pz.error("gene_pd_min_frac must be a number between 0 and 1", .opts=opts)
    }
    if (!is.null(sort_by) && (!is.character(sort_by) || length(sort_by) != 1 ||
        is.na(sort_by) || !nzchar(sort_by))) {
        pz.error("gene_pd_sort_by must be NULL or one column name", .opts=opts)
    }
    if (!is.logical(decreasing) || length(decreasing) != 1 || is.na(decreasing)) {
        pz.error("gene_pd_decreasing must be TRUE or FALSE", .opts=opts)
    }
    pd <- gene.pd.table(pz.db, phenotype, signif.genes,
                         gene_min_frac=min_frac, .opts=opts)
    if (is.null(pd) || is.null(sort_by)) return(pd)
    if (!sort_by %in% names(pd)) {
        pz.error(paste0("Unknown gene_pd_sort_by column: ", sort_by,
                        ". Available columns: ", paste(names(pd), collapse=", ")),
                 .opts=opts)
    }
    pd[order(pd[[sort_by]], decreasing=decreasing, na.last=TRUE), , drop=FALSE]
}

#' Select genes before calculating PD or constructing any plots.
#' @noRd
gene.report.data <- function(core, genes=NULL, families=NULL, keywords=NULL,
                              ..., .opts=NULL) {
    opts <- pz.resolve.options(..., .opts=.opts)
    filters <- list(genes=genes, families=families, keywords=keywords)
    for (name in names(filters)) {
        value <- filters[[name]]
        if (!is.null(value) && (!is.character(value) || length(value) == 0 ||
            anyNA(value) || any(!nzchar(trimws(value))))) {
            pz.error(paste0(name, " must be a nonempty character vector"), .opts=opts)
        }
    }
    if (all(vapply(filters, is.null, logical(1)))) {
        pz.error("Supply at least one of genes, families, or keywords", .opts=opts)
    }
    if (!is.null(families) && opts('taxon_level') != "family") {
        pz.error("Family selection requires a core analysis at taxon_level='family'",
                 .opts=opts)
    }
    pd_range <- opts('gene_plot_pd')
    max_plots <- opts('gene_plot_max')
    if (!is.numeric(pd_range) || length(pd_range) != 2 ||
        any(!is.finite(pd_range)) || pd_range[1] < 0 || pd_range[2] > 1 ||
        pd_range[1] > pd_range[2]) {
        pz.error("gene_plot_pd must be a minimum and maximum between 0 and 1", .opts=opts)
    }
    if (!is.numeric(max_plots) || length(max_plots) != 1 || is.na(max_plots) ||
        max_plots < 0 || max_plots != trunc(max_plots)) {
        pz.error("gene_plot_max must be a nonnegative integer or Inf", .opts=opts)
    }
    pz.db <- core$list_pheno$pz.db
    phenotype <- core$list_pheno$phenotype_results$phenotype
    if (is.null(phenotype) || is.null(names(phenotype)) ||
        !any(is.finite(phenotype))) {
        pz.error("Gene reports require named species phenotypes in core$list_pheno$phenotype_results",
                 .opts=opts)
    }
    signif.genes <- core$list_signif
    sig <- gene.significant.pairs(signif.genes)
    results <- signif.genes$results.matrix
    if (is.null(results)) {
        results <- tibble::tibble(taxon=character(), gene=character(),
                                  effect.size=double(), p.value=double(), q.value=double())
    }
    # An exact ID may also be inspected when it was not significant or tested.
    if (!is.null(genes)) {
        taxa <- intersect(names(pz.db$trees), names(pz.db$gene.presence))
        if (!is.null(families)) taxa <- intersect(taxa, families)
        requested <- dplyr::bind_rows(lapply(taxa, function(tn) {
            ids <- intersect(genes, rownames(pz.db$gene.presence[[tn]]))
            tibble::tibble(taxon=rep(tn, length(ids)), gene=ids)
        }))
        if (nrow(requested) == 0) return(NULL)
        results <- dplyr::left_join(requested, results, by=c("taxon", "gene"))
    }
    if (!is.null(families)) results <- results[results$taxon %in% families, ]
    sig$significant <- TRUE
    results <- dplyr::left_join(results, sig, by=c("taxon", "gene"))
    results$significant[is.na(results$significant)] <- FALSE
    if (is.null(genes) || !is.null(keywords)) {
        results <- results[results$significant, ]
    }
    annotations <- gene.report.annotations(pz.db, signif.genes, results$gene)
    results <- dplyr::left_join(results, annotations, by="gene")
    results$annotation[is.na(results$annotation)] <- ""
    if (!is.null(keywords)) {
        matches <- vapply(keywords, function(word) {
            grepl(tolower(word), tolower(results$annotation), fixed=TRUE)
        }, logical(nrow(results)))
        results <- results[rowSums(matrix(matches, nrow=nrow(results),
                                           ncol=length(keywords))) > 0, ]
    }
    if (!is.null(opts('gene_plot_ids'))) {
        results <- results[results$gene %in% opts('gene_plot_ids'), ]
    }
    if (nrow(results) == 0) return(NULL)
    results$annotation <- NULL
    pd <- gene.pd.table(pz.db, phenotype, signif.genes, .opts=opts, .results=results)
    if (is.null(pd)) return(NULL)
    # Unavailable PD is still plottable without a requested PD restriction.
    pd$selected <- if (identical(as.numeric(pd_range), c(0, 1))) {
        rep(TRUE, nrow(pd))
    } else {
        is.finite(pd$relative_pd) & pd$relative_pd >= pd_range[1] &
            pd$relative_pd <= pd_range[2]
    }
    pd |>
        dplyr::group_by(taxon, direction) |>
        dplyr::mutate(selected=selected & cumsum(selected) <= max_plots) |>
        dplyr::ungroup()
}

#' Add phenotype and gene-presence rings to a circular ggtree plot.
#' @noRd
double_ring <- function(tree, phenotype, gene, scale, name="", desc="", taxonomy=NULL,
                         ..., .opts=NULL) {
    opts <- pz.resolve.options(..., .opts=.opts)
    tips <- tree$data[tree$data$isTip, c("label", "x", "y")]
    tips$species <- tips$label
    if (!is.null(taxonomy)) {
        tips$species <- taxonomy$species[match(tips$label, taxonomy$cluster)]
    }
    missing_species <- is.na(tips$species) | tips$species == ""
    tips$species[missing_species] <- tips$label[missing_species]
    tips$pheno <- unname(phenotype[tips$label])
    tips$geno <- factor(ifelse(gene[tips$label] > opts('gene_min_frac'),
                               "Present", "Absent"),
                          levels=c("Absent", "Present"))
    limits <- scale$limits
    if (opts('which_phenotype') == "prevalence") {
        tips$pheno <- 100 * logistic(tips$pheno)
        limits <- 100 * logistic(limits)
        pheno_scale <- ggplot2::scale_fill_gradient(
            name="Frequency (%)", low=scale$colors['low.col'],
            high=scale$colors['high.col'], limits=limits, oob=scales::squish)
    } else {
        pheno_scale <- ggplot2::scale_fill_gradient2(
            name=stringr::str_replace(opts('which_phenotype'), "^.", toupper),
            low=scale$colors['low.col'],
            mid=scale$colors['mid.col'], high=scale$colors['high.col'],
            midpoint=scale$zero, limits=limits, oob=scales::squish,
            breaks=c(limits[1], scale$zero, limits[2]))
    }
    tips$tooltip <- paste0(report.html.escape(tips$species), "<br>",
                           report.html.escape(tips$label), "<br>Gene: ",
                           tips$geno, "<br>Phenotype: ", signif(tips$pheno, 4))
    radius <- max(tree$data$x)
    width <- if (radius > 0) radius * 0.04 else 0.04
    tree +
        ggiraph::geom_point_interactive(
            data=tips, inherit.aes=FALSE, show.legend=FALSE,
            mapping=ggplot2::aes(x=x, y=y, tooltip=tooltip, data_id=label),
            shape=21, size=1.5, fill="white", colour="grey35") +
        ggplot2::geom_tile(data=tips, inherit.aes=FALSE,
                           mapping=ggplot2::aes(x=radius + 2 * width,
                                                y=y, fill=pheno),
                           width=width, height=1) +
        ggplot2::geom_tile(data=tips, inherit.aes=FALSE,
                           mapping=ggplot2::aes(x=radius + 4 * width, y=y),
                           fill="white", width=width, height=1) +
        ggplot2::geom_tile(data=tips, inherit.aes=FALSE,
                           mapping=ggplot2::aes(x=radius + 4 * width,
                                                y=y, alpha=geno),
                           fill="black", width=width, height=1) +
        pheno_scale +
        ggplot2::scale_alpha_manual(name="Gene presence",
                                    values=c(Absent=0, Present=1), drop=FALSE) +
        ggplot2::ggtitle(name, subtitle=desc) +
        ggplot2::theme(plot.title=ggplot2::element_text(size=18, face="bold"),
                        plot.subtitle=ggplot2::element_text(size=11))
}

#' Escape report labels used in HTML text and attributes.
#' @noRd
report.html.escape <- function(x) {
    x <- gsub("&", "&amp;", x, fixed=TRUE)
    x <- gsub("<", "&lt;", x, fixed=TRUE)
    x <- gsub(">", "&gt;", x, fixed=TRUE)
    gsub('"', "&quot;", x, fixed=TRUE)
}

#' Available taxa with plots or association/enrichment rows in the main report.
#' @noRd
report.taxa <- function(core) {
    trees <- core$list_pheno$pz.db$trees
    tree_taxa <- names(trees)[vapply(trees, function(tr) length(tr$tip.label) > 1,
                                     logical(1))]
    taxa <- c(tree_taxa, names(core$list_signif$pos.sig),
               names(core$list_signif$neg.sig), core$list_signif$results.matrix$taxon,
               core$enr_tbls$Taxon)
    sort(unique(as.character(taxa[!is.na(taxa) & nzchar(taxa)])))
}

#' Print the standalone report's taxon selector and embedded assets.
#' @noRd
report.taxon.selector <- function(taxa, taxon_level="family") {
    plural <- unname(c(family="families", genus="genera", order="orders",
                        class="classes", phylum="phyla")[taxon_level])
    if (length(plural) != 1 || is.na(plural)) plural <- "taxa"
    cat('<section id="pz-taxon-filter" aria-label="Filter report by taxon">\n',
        '<h2>Browse ', report.html.escape(plural), '</h2>\n',
        '<p>Click a name to focus this report. Select more names to compare taxa, ',
        'or choose All taxa to reset. Plots and table rows follow your selection.</p>\n',
        '<label for="pz-taxon-search">Find an available taxon</label>\n',
        '<input id="pz-taxon-search" type="search" class="form-control" ',
        'placeholder="Search taxon names" aria-controls="pz-taxon-choices">\n',
        '<button id="pz-taxon-all" type="button" class="btn btn-primary" ',
        'aria-pressed="true">All taxa</button>\n',
        '<div id="pz-taxon-choices" role="group" aria-label="Available taxa">\n', sep="")
    for (taxon in taxa) {
        label <- report.html.escape(taxon)
        cat('<button type="button" class="btn btn-default pz-taxon-choice" ',
            'data-pz-choice="', label, '" aria-pressed="false">', label,
            '</button>\n', sep="")
    }
    cat('</div>\n<p id="pz-taxon-search-empty" hidden>No taxon names match your search.</p>\n',
        '<p id="pz-taxon-status" role="status" aria-live="polite"></p>\n',
        '<p class="pz-taxon-note">Full output files contain all analyzed taxa.</p>\n',
        '</section>\n<style>\n',
        paste(readLines(system.file("rmd", "report-taxa.css", package="phylogenize")),
              collapse="\n"), '\n</style>\n<script>\n',
        paste(readLines(system.file("rmd", "report-taxa.js", package="phylogenize")),
              collapse="\n"), '\n</script>\n', sep="")
}

#' Print named plots in individually tagged taxon panels, retaining widgets.
#' @noRd
report.taxon.plots <- function(plots, label, grid=FALSE, captions=names(plots)) {
    keep <- !vapply(plots, is.null, logical(1))
    plots <- plots[keep]
    captions <- captions[keep]
    cat('<div class="pz-tax-group', if (grid) ' pz-tax-grid' else '', '">\n\n',
        '<p class="pz-tax-empty" hidden>No plots are available for the selected ',
        'taxa in this section.</p>\n\n', sep="")
    if (length(plots) > 0) {
        chunks <- lapply(seq_along(plots), function(i) {
            paste0('<div class="pz-tax-card" data-pz-taxon="',
                report.html.escape(names(plots)[i]), '">\n\n',
                '<p class="pz-tax-caption"><strong>', report.html.escape(captions[i]),
                '</strong></p>\n\n',
                '```{r ', label, '-', i, ', echo=FALSE, warning=FALSE, message=FALSE}\n',
                'plots[[', i, ']]\n```\n\n</div>\n\n')
        })
        cat(knitr::knit_child(text=unlist(chunks), envir=environment(), quiet=TRUE))
    }
    cat('\n</div>\n')
}

#' Mark a DataTable for the global selector without replacing its own filters.
#' @noRd
report.taxon.table <- function(widget, column) {
    htmlwidgets::onRender(widget, "function(el, x, data) {
        el.classList.add('pz-tax-table');
        el.setAttribute('data-pz-tax-column', Number(data.column));
        document.dispatchEvent(new Event('pz:tax-table-ready'));
    }", data=list(column=as.integer(column - 1)))
}

#' Print an interactive gene plot with image downloads.
#' @noRd
print.gene.ring <- function(plot, taxon, gene, number, ..., .opts=NULL,
                             asset_dir="gene-plots") {
    opts <- pz.resolve.options(..., .opts=.opts)
    label <- report.html.escape(paste(taxon, gene, sep=": "))
    stem <- paste0(sprintf("gene-%04d-", number),
                    substr(gsub("[^[:alnum:]_.-]", "_", paste(taxon, gene, sep="-")),
                           1, 120))
    plot_dir <- file.path(opts('out_dir'), asset_dir)
    dir.create(plot_dir, recursive=TRUE, showWarnings=FALSE)
    cat('<div class="gene-plot-card" data-taxon="', report.html.escape(taxon),
        '" data-gene="', report.html.escape(gene), '">\n',
        '<p><strong>', label, '</strong></p>\n', sep="")
    widget <- ggiraph::girafe(
        ggobj=plot, width_svg=8, height_svg=8,
        options=list(ggiraph::opts_toolbar(saveaspng=FALSE, hidden="selection"),
                      ggiraph::opts_zoom(min=1, max=10)))
    html <- file.path(plot_dir, paste0(stem, ".html"))
    htmlwidgets::saveWidget(widget, html, selfcontained=FALSE, libdir="lib",
                            title=gene)
    cat('<iframe class="gene-plot-widget" data-external="1" title="', label,
        '" data-src="', report.html.escape(asset_dir), '/', basename(html),
        '" loading="lazy"></iframe>\n', sep="")
    cat('<p class="gene-plot-downloads">Save: ')
    for (format in c("png", "svg", "pdf")) {
        path <- file.path(plot_dir, paste0(stem, ".", format))
        ggplot2::ggsave(path, plot, width=8, height=8, dpi=300, bg="white")
        cat('<a download="', basename(path), '" href="', report.html.escape(asset_dir),
            '/', basename(path),
            '">', toupper(format), '</a> ', sep="")
    }
    cat("</p></div>\n")
}

#' Make a pretty enrichment table.
#'
#' @param enr.table Input enrichment table.
#' @return Mutated enrichment table with better-labeled columns and significance
#'   coloring.
#' @export
output.enr.table <- function(enr.table) {
    enr.table %>%
        dplyr::mutate(
            Gene_significance=capwords(Gene_significance),
            Taxon=capwords(Taxon)
        ) %>%
        dplyr::mutate(
            q_value=kableExtra::cell_spec(
                prettyNum(q_value, digits=2),
                "html",
                background=kable.recolor(
                    -log10(q_value),
                    colors=c("#FFFFFF", "#FF8888"),
                    limits=c(0, 10)))) %>%
        dplyr::mutate(
            Enrichment_odds_ratio=kableExtra::cell_spec(
                prettyNum(Enrichment_odds_ratio, digits=3),
                "html",
                background=kable.recolor(
                    Enrichment_odds_ratio,
                    colors=c("#FFFFFF", "#FFFF44"),
                    limits=c(1, 10)))) %>%
        knitr::kable("html", escape=FALSE, align="l") %>%
        kableExtra::kable_styling(c("striped", "condensed"))
}

                                     
#' Helper function for gg.cont.tree
#'
#' \code{gg.cont.tree} generates the right internals for later use in plotting
#' interactive trees.
#'
#' @param taxonomy A dataframe with the taxonomic information.
#' @param reduced.phy A reduced phylogenetic tree (phylo)
#' @param ctree a graphed phylogenetic tree object
#' @param phenotype Original named tip phenotypes for labels, before color clipping.
#' @return a graphed phylogenetic tree object with edited labels and color
#'   column
change_tree_plot_internals <- function(taxonomy, reduced.phy, ctree, phenotype=NULL) {
    # Map the colors to the tree object directly to use ggplotly later for
    # interactive trees
    tax_filt <- taxonomy[taxonomy$cluster %in% ctree$data$label,
                         c("species", "cluster")]
    tax_filt <- dplyr::mutate(tax_filt, cluster = as.character(cluster))
    tax_colors <- data.frame(
        cluster = as.character(names(ctree$mapping$colour)),
        color = ctree$mapping$colour,
        stringsAsFactors = FALSE
    )
    ctree_data <- ctree$data %>%
        dplyr::mutate(cluster = as.character(label)) %>%
        dplyr::left_join(tax_filt, by = "cluster") %>%
        dplyr::left_join(tax_colors, by = "cluster")
    ctree_data$color <- ifelse(is.na(ctree_data$color), 0, ctree_data$color)
    ctree_data$phenotype <- if (is.null(phenotype)) {
        ctree_data$color
    } else {
        unname(phenotype[ctree_data$cluster])
    }
    ctree_data$label <- ifelse(is.na(ctree_data$species),
                               ctree_data$label,
                               ctree_data$species)
    ctree$data <- ctree_data
    
    ctree$data$rounded <- signif(ctree$data$phenotype, digits = 6)
    ctree$data$label <- ifelse(
        is.na(ctree$data$label),
        ctree$data$label,
        paste0(ctree$data$label, " (phenotype: ", ctree$data$rounded, ")")
    )
    
    color_head <- data.frame(cluster = names(ctree$mapping$colour),
                             stringsAsFactors = FALSE)
    color_head <- color_head %>%
        dplyr::left_join(tax_filt, by = "cluster")
    
    color_head$final_name <- ifelse(is.na(color_head$species),
                                    color_head$cluster,
                                    color_head$species)
    
    # Only assign names when lengths match
    names(ctree$mapping$colour) <- color_head$final_name
    
    return(ctree)
}


#' Plot continuous trait on a tree.
#'
#' \code{gg.cont.tree} paints a continuous trait along a tree.
#'
#' @param phy A \code{phylo} object.
#' @param ctrait A named numeric vector assigning trait values to tree tips.
#' @param taxonomy A dataframe with the taxonomic information.
#' @param cAnc Calculated ancestry for continuous trait; if this is NULL, it is
#'   calculated using castor::get_ancestral_nodes.
#' @param cLimits Scale bar limits for plotting continuous trait.
#' @param n Character vector giving which nodes to display; if NULL, defaults to
#'   intersection of \code{phy$tip.label} and \code{names(ctrait)}.
#' @param reduced.phy Dichotomous tree with only the nodes in \code{n}
#'   represented; if NULL, this is calculated.
#' @param colors Named character vector with at least "low.col" and "high.col"
#'   and optionally "mid.col" defined, giving colors to use for plotting.
#' @param plot Whether to plot the tree object or just return it.
#' @param restrict Character vector giving which continuous trait values to
#'   plot; if NULL, all are used.
#' @param cName String giving the title of the plot.
#' @param reverse Mirror the resulting plotted tree.
#' @param ladderize Ladderize the plotted tree.
#' @param ... Additional arguments passed to ggplot2.
#' @return A ggtree plot of a continuous trait plotted along a tree.
#' @export
gg.cont.tree <- function(phy,
                         ctrait,
                         taxonomy,
                         cAnc = NULL,
                         cLimits = logit(c(0.025, 0.1)),
                         n = NULL,
                         reduced.phy = NULL,
                         colors = c(
                             low.col = "slateblue",
                             mid.col = "black",
                             high.col = "orange2"),
                         plot = T,
                         restrict = NULL,
                         cName = "prevalence",
                         reverse = F,
                         ladderize = T,
                         ...) {
    if (!is.null(restrict)) {
        ctrait <- ctrait[intersect(names(ctrait), restrict)]
    }
    
    if (is.null(n)) { n <- intersect(phy$tip.label, names(ctrait)) }
    
    kept_tips <- keep.tips(phy, n)
    
    if(!is.null(kept_tips)) {
        if(is.null(reduced.phy)) {reduced.phy <- fix.tree(kept_tips)}
        pz.message("getting continuous trait ancestry", level=2)
        if (is.null(reduced.phy)) {
            pz.warning(paste0("all tips were dropped from ", cName))
            return(NA)
        }
        if (length(reduced.phy$tip.label) < 2) {
            pz.warning(paste0(
                "need at least two tips for a tree; skipping ", cName))
            return(NA)
        }
        if (is.null(cAnc)) {
            #cAnc <- phytools::fastAnc(reduced.phy, ctrait[n])
            cAnc <- castor::asr_independent_contrasts(
                reduced.phy,
                ctrait[n][reduced.phy[["tip.label"]]]
            )[["ancestral_states"]]
        }
        cDisplay <- truncated(c(unlist(ctrait[n]),
                                unlist(cAnc)),
                              unlist(cLimits))
        
        if ("mid.col" %in% names(colors)) {
            cColors <- ggplot2::scale_color_gradient2(low = colors["low.col"],
                                                      high = colors["high.col"],
                                                      mid = colors["mid.col"],
                                                      midpoint = mean(cLimits),
                                                      limits = cLimits,
                                                      breaks = seq(cLimits[1], cLimits[2], length.out=3),
                                                      guide = "colorbar",
                                                      name = stringr::str_replace(cName, "^.", toupper))
        } else {
            cColors <- ggplot2::scale_color_gradient(low = colors["low.col"],
                                                     high = colors["high.col"],
                                                     limits = cLimits,
                                                     breaks = seq(cLimits[1], cLimits[2], length.out=3),
                                                     guide = "colorbar",
                                                     name = stringr::str_replace(cName, "^.", toupper))
        }
        
        # plot trees
        if (reverse) {
            ctree <- ggtree::ggtree(reduced.phy,
                                    ladderize = ladderize,
                                    ggplot2::aes_string(color = cDisplay),
                                    ...) +
                cColors + ggplot2::scale_x_reverse() +
                ggplot2::theme(legend.position = "bottom")
        } else {
            ctree <- ggtree::ggtree(reduced.phy,
                                    ladderize = ladderize,
                                    ggplot2::aes_string(color = cDisplay),
                                    ...) +
                cColors + ggplot2::theme(legend.position = "bottom")
        }
        
        # Make the plots so that they can be graphed interactively or non-interactively later on
        ctree <- change_tree_plot_internals(taxonomy, reduced.phy, ctree,
                                            phenotype=ctrait)
        
        if (plot) {ctree}
        
        return(list(tree = ctree,
                    cAnc = cAnc,
                    rphy = reduced.phy,
                    n = n,
                    cols = colors,
                    lims = cLimits,
                    disp = cDisplay))
    } else {
        pz.message(paste0(cName, " has been removed from the phylogenetic ",
                          "trees: No phenotype found associated"), level=2)
        return(NA)
    }
}


#' Create interactive tree diagrams.
#'
#' This function replaces a very old and brittle SVG hack with ggplotly!
#'
#' @param tree.obj A ggtree representation of a tree.
#' @param file A filename where the final SVG output will be written.
#' @param name String. the name of the taxon being added. Used for title.
#' @param plabel String. Name of the phenotype that was calculated. Used for legend.
#' @export
interactive.plot <- function(tree.obj, file=NULL, name="taxon", plabel="phenotype") {
    tree <- non.interactive.plot(tree.obj, file, name, plabel)
    interactive_tree <- plotly::ggplotly(tree, tooltip = "text")
    interactive_tree <- add.plotly.tree.branches(interactive_tree, tree)
    return(interactive_tree)
}


tree.branch.segments <- function(tree) {
    tree_data <- as.data.frame(tree$data)
    required_cols <- c("node", "parent", "x", "y")
    if (!all(required_cols %in% names(tree_data))) {
        return(data.frame())
    }

    tree_data <- tree_data[stats::complete.cases(tree_data[required_cols]), ]
    parent_data <- tree_data[c("node", "x", "y")]
    names(parent_data) <- c("parent", "parent_x", "parent_y")

    edges <- merge(tree_data, parent_data, by = "parent", all = FALSE)
    edges <- edges[edges$node != edges$parent, ]
    if (nrow(edges) == 0) {
        return(data.frame())
    }

    horizontal <- data.frame(
        x = edges$parent_x,
        xend = edges$x,
        y = edges$y,
        yend = edges$y
    )

    vertical_edges <- edges[edges$parent %in% edges$parent[duplicated(edges$parent)], ]
    vertical <- do.call(rbind, lapply(split(vertical_edges, vertical_edges$parent), function(edge) {
        data.frame(
            x = edge$parent_x[1],
            xend = edge$parent_x[1],
            y = min(edge$y),
            yend = max(edge$y)
        )
    }))

    rbind(horizontal, vertical)
}


add.plotly.tree.branches <- function(interactive_tree,
                                     tree,
                                     branch_color = "rgba(77,77,77,1)",
                                     branch_width = 1.25) {
    segments <- tree.branch.segments(tree)
    if (nrow(segments) == 0) {
        return(interactive_tree)
    }

    plotly::add_segments(
        interactive_tree,
        data = segments,
        x = ~x,
        xend = ~xend,
        y = ~y,
        yend = ~yend,
        inherit = FALSE,
        line = list(color = branch_color, width = branch_width),
        hoverinfo = "none",
        showlegend = FALSE
    )
}


#' A fall-back plotting option for when \code{hack.tree.labels} fails, designed
#' to produce the same kind of output.
#'
#' @param tree.obj A ggtree object.
#' @param file File to which an SVG representation of this tree object will be
#'   written.
#' @param name String. Name of the taxon being added. Used for title.
#' @param plabel String. Name of the phenotype that was calculated. Used for legend.
#' @export
non.interactive.plot <- function(tree.obj, file=NULL, name="taxon", plabel="phenotype") {
    plabel <- stringr::str_replace(plabel, "^.", toupper)
    
    valid_labels <- subset(tree.obj$tree$data, !is.na(label))

    if ("mid.col" %in% names(tree.obj$cols)) {
        cColors <- ggplot2::scale_color_gradient2(low = tree.obj$cols["low.col"],
                          high = tree.obj$cols["high.col"],
                          mid = tree.obj$cols["mid.col"],
                          midpoint=mean(tree.obj$lims),
                          limits=tree.obj$lims,
                          breaks=seq(tree.obj$lims[1], tree.obj$lims[2], length.out=3),
                          guide = "colorbar",
                          name = plabel)
    } else {
        cColors <- ggplot2::scale_color_gradient(low = tree.obj$cols["low.col"],
                             high = tree.obj$cols["high.col"],
                             limits=tree.obj$lims,
                             breaks=seq(tree.obj$lims[1], tree.obj$lims[2], length.out=3),
                             guide = "colorbar",
                             name = plabel)
    }

    low_color <- tree.obj$cols["low.col"]
    high_color <- tree.obj$cols["high.col"]
    
    tree <- ggtree::ggtree(ape::as.phylo(tree.obj$rphy),
                           ladderize=TRUE) +
        ggtree::geom_tree(color = "grey35", size = 0.4) +
        ggtree::geom_point(data = valid_labels,
                           ggplot2::aes(text = label, color = color)) +
        ggtree::geom_tiplab(data = valid_labels,
                    ggplot2::aes(color = color)) +
        ggplot2::ggtitle(name) +
	cColors +
        ggplot2::labs(color=plabel)
    
    if (!is.null(file)) {
    # Write to an svg
        svg <- svglite::xmlSVG(print(tree), standalone = TRUE)
        writeLines(as.character(svg), file)
    }
    return(tree)
}


#' Wrapper to make interactive cluster plots to explore the data.
#'
#' @param dir Direction of effect sizes to keep (0: both, 1: positive, -1: negative)
#' @export
generate_interactive_cluster_plot <- function(results,
					      which_taxon,
					      q_thresh=0.05,
					      fx_thresh=1,
					      dir=0,
					      metric='canberra',
					      ...,
                          .opts=NULL) {
    opts <- pz.resolve.options(..., .opts=.opts)
	rm <- results$list_signif$results.matrix %>%
		dplyr::filter(taxon==which_taxon) %>%
		dplyr::filter(q.value <= q_thresh) %>%
		dplyr::filter(abs(effect.size) >= fx_thresh)
	if (dir > 0) { rm <- dplyr::filter(rm, effect.size > 0) }
	if (dir < 0) { rm <- dplyr::filter(rm, effect.size < 0) }
	g <- dplyr::pull(rm, gene)
	pl <- get.pheno.plotting.scales.specificity(
		results$list_pheno$phenotype_results$phenotype,
		results$list_pheno$pz.db$trees,
        .opts=opts
	)
	tr <- gg.cont.tree(results$list_pheno$pz.db$trees[[which_taxon]],
			   results$list_pheno$phenotype_results$phenotype,
			   results$list_pheno$pz.db$taxonomy,
			   cLimits=pl$phy.limits[[which_taxon]],
			   colors=pl$colors,
			   cName=which_taxon,
			   plot=FALSE)
				  
	int.cluster.plot(
			 results$list_pheno$pz.db$gene.presence[[which_taxon]],
			 g,
			 tr,
			 which_taxon,
			 results$list_pheno$pz.db$gene.to.fxn,
			 results$list_signif$results.matrix,
			 metric,
             .opts=opts,
			 ...)


}


#' Make an interactive hybrid tree-heatmap plot showing the taxon distribution of 
#' significant hits.
#'
#' Some particularly relevant options are:
#' \describe{
#'   \item{which_phenotype}{String. Which phenotype to calculate ("prevalence"
#'   or "specificity").}
#'   \item{gene_color_absent}{String. When graphing gene presence/absence,
#'   this color indicates absence.}
#'   \item{gene_color_present}{String. When graphing gene presence/absence, this
#'   color indicates presence.}
#' }
#'
#' @param gene.presence Gene presence/absence matrix.
#' @param sig.genes Character vector of the significant genes.
#' @param tree A tree object.
#' @param plotted.tree A ggtree plot of \code{tree}.
#' @param taxon Name of the taxon represented by \code{tree}
#' @param verbose Whether to report debugging information (boolean).
#' @return A faceted ggplot object.
#' @export
int.cluster.plot <- function(gene.presence,
                             sig.genes,
                             plotted.tree,
                             taxon,
			     annotations,
			     results.matrix,
			     metric='canberra',
                             verbose=FALSE,
                             ...,
                             .opts=NULL) {
    opts <- pz.resolve.options(..., .opts=.opts)
    sig.bin <- gene.presence[intersect(rownames(gene.presence),
                                       sig.genes), , drop=FALSE]
    if (is.null(dim(sig.bin))) {
        sig.bin <- as.matrix(sig.bin) %>% t
        rownames(sig.bin) <- sig.genes
    }
    names(dimnames(sig.bin)) <- c("gene", "id")
    p <- non.interactive.plot(plotted.tree)
    
    if (length(sig.genes) == 0) { return(p) }
    if (length(sig.genes) > 1) {
        clust <- hclust(dist(sig.bin, method = metric))
        sig.ord <- sparseMelt(t(sig.bin)[, clust$order, drop=FALSE])
    } else {
        sig.ord <- sparseMelt(t(sig.bin))
        sig.ord <- sig.ord[order(sig.ord[, 4]), , drop=FALSE]
    }
    this_taxon <- taxon
    # note, geom_facet will crash if one of your data columns is named "df"...
    results.matrix <- dplyr::filter(results.matrix, taxon==this_taxon) %>% rename(degrees_of_freedom=df) %>%dplyr::distinct()
    annotations <- dplyr::select(annotations, gene, accession, fxn=`function`) %>% dplyr::distinct()
    sig.ord <- sig.ord %>%
	    dplyr::left_join(., results.matrix, by="gene") %>%
	    dplyr::left_join(., annotations, by="gene") %>%
	    dplyr::mutate(value = as.numeric(value)) %>%
	    dplyr::mutate(gene = factor(gene, levels=clust$labels[clust$order])) %>%
	    dplyr::mutate(xpos = as.numeric(gene))
    tmp <- ggtree::facet_plot(p,
                              panel=paste0('heatmap: ', taxon),
                              data=sig.ord,
                              geom=ggplot2::geom_tile,
                              mapping=ggplot2::aes(
                                  x = xpos,
                                  fill = value,
				  text = paste0(gene, "\n", accession, "\n", fxn, "\n", "q = ", q.value))) +
        ggplot2::scale_fill_gradient(low = opts('gene_color_absent'),
                                     high = opts('gene_color_present'),
                                     na.value = opts('gene_color_absent')) +
        ggplot2::labs(color=stringr::str_replace(opts("which_phenotype"), "^.", toupper),
                       fill="gene presence") +
        ggplot2::scale_shape(guide="none")
    plotly::ggplotly(tmp)
}
