gene_report_fixture <- function() {
    tree <- ape::read.tree(text="((s1:1,s2:1):1,(s3:1,s4:1):1);")
    ids <- paste0("gene", 1:6)
    presence <- Matrix::Matrix(matrix(c(
        1, 1, 0, 0,
        0, 0, 1, 0,
        0, 1, 0, 1,
        1, 0, 1, 0,
        1, 1, 1, 0,
        0, 1, 1, 0
    ), nrow=6, byrow=TRUE, dimnames=list(ids, paste0("s", 1:4))), sparse=TRUE)
    list(
        list_pheno=list(
            pz.db=list(
                trees=list(FamilyA=tree, FamilyB=tree),
                gene.presence=list(FamilyA=presence, FamilyB=presence),
                taxonomy=tibble::tibble(cluster=paste0("s", 1:4),
                                         species=paste("Species", 1:4), family="FamilyA"),
                species=list(FamilyA=paste0("s", 1:4), FamilyB=paste0("s", 1:4)),
                ntaxa=2,
                gene.to.fxn=tibble::tibble(
                    gene=c(ids, "gene1"),
                    accession=c(paste0("K0000", 1:6), "extra"),
                    `function`=c("ATP kinase", "C++ [iron] transporter",
                                  "ATP kinase transporter", "ATP kinase",
                                  NA, "Kinase beta", "second annotation")
                )
            ),
            phenotype_results=list(
                phenotype=setNames(logit(c(0.1, 0.2, 0.4, 0.7)), paste0("s", 1:4)),
                phenoP=0, mapped.observed=paste0("s", 1:4)
            )
        ),
        list_signif=list(
            results.matrix=tibble::tibble(
                taxon=rep(c("FamilyA", "FamilyB"), each=5),
                gene=rep(c("gene1", "gene2", "gene3", "gene4", "gene6"), 2),
                effect.size=rep(c(1, -1, 0.2, 1, 0.5), 2),
                p.value=c(0.001, 0.002, 0.8, 0.001, 0.01, 0.8, 0.003, 0.8, 0.8, 0.8),
                q.value=c(0.01, 0.02, 0.8, 0.01, 0.03, 0.8, 0.03, 0.8, 0.8, 0.8)
            ),
            pos.sig=list(FamilyA=c("gene1", "gene4", "gene6"), FamilyB=character()),
            neg.sig=list(FamilyA="gene2", FamilyB="gene2"),
            pos.sig.thresh=list(FamilyA=c("gene1", "gene6"), FamilyB=character()),
            neg.sig.thresh=list(FamilyA="gene2", FamilyB="gene2"),
            phy.with.sigs=c("FamilyA", "FamilyB"),
            pos.sig.descs=tibble::tibble(taxon=character(), gene=character()),
            neg.sig.descs=tibble::tibble(taxon=character(), gene=character())
        ),
        options=pz.resolve.options(taxon_level="family", gene_plot_max=Inf,
                                   gene_plot_pd=c(0, 1), gene_plot_ids=NULL,
                                   error_to_file=FALSE, verbosity=0,
                                   use_rmd_params=FALSE, which_phenotype="prevalence")
    )
}
