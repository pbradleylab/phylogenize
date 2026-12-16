main_taxon_report_fixture <- function() {
    core <- gene_report_fixture()
    db <- core$list_pheno$pz.db
    taxa <- c("Lachnospiraceae", "Lachnospiraceae_extra", "Other & family (B)")
    tips <- lapply(letters[1:3], function(prefix) paste0(prefix, 1:4))
    names(tips) <- taxa
    db$trees <- lapply(tips, function(ids) {
        tree <- db$trees$FamilyA
        tree$tip.label <- ids
        tree
    })
    db$gene.presence <- lapply(tips, function(ids) {
        mtx <- db$gene.presence$FamilyA
        colnames(mtx) <- ids
        mtx
    })
    db$taxonomy <- dplyr::bind_rows(lapply(taxa, function(taxon) {
        tibble::tibble(cluster=tips[[taxon]], species=paste("Species", tips[[taxon]]),
                        family=taxon)
    }))
    db$species <- tips
    db$ntaxa <- length(taxa)
    core$list_pheno$pz.db <- db
    phenotype <- rep(logit(c(0.1, 0.2, 0.4, 0.7)), length(taxa))
    names(phenotype) <- unlist(tips, use.names=FALSE)
    core$list_pheno$phenotype_results$phenotype <- phenotype
    # The third family has too few observed species for an observed-only tree.
    core$list_pheno$phenotype_results$mapped.observed <- names(phenotype)[1:9]
    for (field in c("pos.sig", "neg.sig", "pos.sig.thresh", "neg.sig.thresh")) {
        core$list_signif[[field]] <- stats::setNames(
            rep(list(core$list_signif[[field]]$FamilyA), length(taxa)), taxa)
    }
    results <- core$list_signif$results.matrix
    core$list_signif$results.matrix <- dplyr::bind_rows(lapply(taxa, function(taxon) {
        rows <- results[results$taxon == "FamilyA", ]
        rows$taxon <- taxon
        rows
    }))
    core$list_signif$phy.with.sigs <- taxa
    core$enr_tbls <- tibble::tibble(
        Gene_significance="strong", Taxon=taxa, ID=paste0("demo", 1:3),
        Description=c("Transport", "Kinase", "Transport"),
        q_value=c(0.01, 0.02, 0.03), Enrichment_odds_ratio=c(2, 3, 4))
    core
}
