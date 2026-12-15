# Set the default parameters
default_params <- list(
    dset_column = "dataset",
    env_column = "env",
    diff_abund_method = "ANCOMBC2",
    use_ashr = FALSE,
    aldex3_scale = "tss",
    aldex3_gamma = 0.5,
    aldex3_nsample = 2000,
    core_method = "permutrate-rlm",
    verbosity = 1,
    error_to_file = TRUE,
    error_file = "errmsg.txt",
    abundance_file = "",
    assume_below_LOD = FALSE,
    biom_file = "",
    db = "human-gut",
    working_dir = '.',
    data_dir = "",
    devel = FALSE,
    devel_pkgdir = 'package/phylogenize',
    gene_color_absent = 'white',
    gene_color_present = 'coral',
    gene_pd_min_frac = 0,
    gene_pd_sort_by = NULL,
    gene_pd_decreasing = TRUE,
    gene_plot_pd = c(0, 1),
    gene_plot_max = Inf,
    gene_plot_ids = NULL,
    input_format = "tabular",
    metadata_file = "",
    meas_err = TRUE,
    minimum = 3,
    gene_min_frac = 0.5,
    min_fx = 0,
    ncl = 1,
    output_file="results.html",
    out_dir="./",
    pctmin = 0.025,
    prior_type = "uninformative",
    prior_file = "",
    prev_color_high = 'orange2',
    prev_color_low = 'black',
    relative_out_dir = NULL,
    sample_column = "sample",
    separate_metadata = FALSE,
    separate_process = TRUE,
    single_dset = FALSE,
    skip_graphs = FALSE,
    spec_color_high = 'tomato',
    spec_color_low = 'slateblue',
    spec_color_mid = 'gray80',
    treemin = 10,
    type_16S = FALSE,
    taxon_level = "family",
    use_rmd_params = FALSE,
    which_envir = "stool",
    which_phenotype = "prevalence",
    phenotype_file = "phenotype.tsv",
    categorical = TRUE,
    rds_output_file = "core_output.rds",
    fdr_method = "BH",
    quantile_normalize = FALSE,
    only_specific_taxa = NULL,
    # 16S mapping options
    aln_path_16s="",
    tree_path_16s="",
    jplace_file="",
    min_frac_16s=0.8,		       
    appspam_path="/usr/local/bin/appspam",
    which_16s_method="",
    vsearch_16sfile = "16s_gtdb.frn",
    vsearch_cutoff = 0.985,
    vsearch_dir = "",
    named_asv_file = "",
    vsearch_outfile = "",
    audit_16s_file = ""
)


# Options given by user
PZ_OPTIONS <- settings::options_manager(.list=default_params)

#' Set and get options for phylogenize.
#'
#' View and change session defaults for the \emph{phylogenize} package.
#'
#' These package-level defaults are used when a phylogenize call does not
#' provide an explicit override. Core workflows resolve the defaults and any
#' overrides once, then pass that resolved option object through the call chain.
#' Direct overrides are local to that call; they do not change session defaults.
#' Descriptions of these options follow.
#'
#' @section File input/output and paths:
#' \describe{
#'   \item{out_dir}{String. Directory for results, logs, and generated mapping files. Created by the main workflows if needed. Default: "./".}
#'   \item{gene_pd_min_frac}{Numeric. Gene values strictly above this threshold count as present in gene-pd.csv, independently of gene_min_frac. Default: 0 (any positive value).}
#'   \item{gene_pd_sort_by}{String or NULL. Column used to sort all rows of gene-pd.csv, for example "relative_pd" or "n_present". Default: NULL (taxon, direction, then q-value).}
#'   \item{gene_pd_decreasing}{Boolean. Sort gene-pd.csv in descending order when gene_pd_sort_by is supplied. Missing values appear last. Default: TRUE.}
#'   \item{working_dir}{String. Working directory option; main analysis and report calls resolve it to the current R working directory. Default: ".".}
#'   \item{abundance_file}{String. Path to a taxon-by-sample table with a header and taxon IDs in its first column. Default: "" (supply your file).}
#'   \item{biom_file}{String. Path to a BIOM abundance file. Default: "" (supply your file for BIOM input).}
#'   \item{data_dir}{String. Directory containing databases.csv and its referenced database files. Default: ""; set to the installed extdata directory on package load when that directory contains databases.csv. Supply your own path for separately downloaded references.}
#'   \item{error_to_file}{Boolean. Should pz.error, pz.warning, and pz.message output to an error message file? Default: TRUE}
#'   \item{error_file}{String. What should the filename of the error message file be? Default: "errmsg.txt"}
#'   \item{verbosity}{Number. What level of pz.message (out of 3) should be reported? Default: 1}
#'   \item{input_format}{String. Whether to look for tabular or BIOM-formatted data ("tabular" or "biom"). Default: "tabular"}
#'   \item{metadata_file}{String. Path to a sample metadata table. Default: "" (supply your file for tabular or separate BIOM metadata).}
#'   \item{rds_output_file}{String. Name of output RDS file containing the full results of applying `phylogenize_core()`. Set to empty string to disable. Default: "core_output.rds"}
#'   \item{output_file}{String. HTML report filename for phylogenize(). Default: "results.html". render_core_report() has its own default, "phylogenize-report.html".}
#'   \item{prior_file}{String. File name of optional pre-computed prior. Default: ""}
#'   \item{separate_metadata}{Boolean. For BIOM data, is there a separate tabular metadata table? Default: FALSE}
#'   \item{which_16s_method}{String. Choose "vsearch", "appspam", or "jplace" explicitly when type_16S=TRUE. Default: "" (no mapping method selected).}
#'   \item{vsearch_16sfile}{String. Reference 16S FASTA whose headers have the form >gene;;reference_label;;species_ID. Species IDs must match the selected database. Default: "16s_gtdb.frn".}
#'   \item{vsearch_dir}{String. Directory containing the vsearch executable. Default: "", which searches PATH.}
#'   \item{named_asv_file}{String. FASTA path for ASVs renamed Row1, Row2, and so on. Default: "", resolved to phylogenize-16s-asvs.fna inside out_dir.}
#'   \item{vsearch_outfile}{String. VSEARCH assignment output path. Default: "", resolved to phylogenize-16s-vsearch.tsv inside out_dir.}
#'   \item{audit_16s_file}{String. ASV-to-species assignment audit path. Default: "", resolved to phylogenize-16s-assignments.tsv inside out_dir.}
#'   \item{jplace_file}{String. Output placement path for appspam, or existing placement input for jplace. Default: ""; appspam resolves it to phylogenize-16s.jplace inside out_dir, while jplace requires an explicit file.}
#'   \item{appspam_path}{String. Path to the App-SpaM executable. Default: "/usr/local/bin/appspam"; set this to your installation when needed.}
#'   \item{aln_path_16s}{String. Path to the multiple alignment of 16S sequences used for phylogenetic placement. Default: ""}
#'   \item{tree_path_16s}{String. Reference tree for App-SpaM placement. Its tip labels must use gene____genus____species_ID, with species IDs matching the database. Default: "".}
#'   \item{min_frac_16s}{Numeric. Should be between 0.5 and 1. Only keep ASVs where at least this fraction of assignments are to the same species. Allows some tolerance for mislabeled or phylogenetically-inconsistent 16S sequences in the database. Default: 0.8}
#' }
#'
#' @section Computing phenotypes and results:
#' \describe{
#'   \item{assume_below_LOD}{Boolean. For prevalence, retain unobserved database species as below the detection limit instead of dropping them. This can increase the number of genes tested and the runtime. Default: FALSE.}
#'   \item{quantile_normalize}{Boolean. If TRUE, all phenotypes will be quantile-normalized to the normal distribution. Default: FALSE}
#'   \item{db}{String. Which database to use. Default: "human-gut"}
#'   \item{sample_column}{String. Metadata column containing unique sample IDs that match abundance column names. Default: "sample".}
#'   \item{dset_column}{String. Name of column in metadata file containing the dataset annotations. Default: "dataset"}
#'   \item{env_column}{String. Name of column in metadata file containing the environment annotations. Default: "env"}
#'   \item{taxon_level}{String. Can either be set to 'phylum', 'class', 'order', 'family', or 'genus'. Default: "family"}
#'   \item{meas_err}{Boolean. Separately estimate measurement error from phenotype variation in the phylogenetic linear model. Default: TRUE}
#'   \item{gene_min_frac}{Numeric. For fractional gene matrices, values above this threshold count as gene presence. Default: 0.5.}
#'   \item{min_fx}{Positive double. Effects that are significantly equivalent to this effect size will be excluded from significant positive hits. If zero, the equivalence test will be skipped. Default: 0}
#'   \item{minimum}{Integer. A particular gene must be observed, and also absent, at least this many times to be reported as a significant positive association with the phenotype. Default: 3}
#'   \item{only_specific_taxa}{Character vector. Restrict association tests to these modeled taxon names, at the selected taxonomic rank. Default: NULL (all eligible taxa).}
#'   \item{ncl}{Integer. Number of cores to use for parallel computation. Default: 1}
#'   \item{pctmin}{Numeric fraction. Minimum fraction of a reference tree's tips that must be retained to test that taxon. Default: 0.025 (2.5 percent).}
#'   \item{prior_type}{String. What type of prior to use ("uninformative" or "file"). Default: "uninformative"}
#'   \item{single_dset}{Boolean. If true, will assume that all samples come from a single dataset called \code{dset1} no matter what, if anything, is in \code{dset_column}. Default: FALSE}
#'   \item{treemin}{Integer. A taxon must have at least this many representatives in order to be processed. Default: 10}
#'   \item{type_16S}{Boolean. If 16S data, TRUE, otherwise shotgun data is assumed. Default: FALSE}
#'   \item{vsearch_cutoff}{Float. Value between 0.95 and 1.00 giving the percent ID cutoff to use when assigning denoised sequence variants to MIDAS species using vsearch. Default: 0.985}
#'   \item{which_envir}{String. Environment for which prevalence, specificity, or differential abundance scores will be the phenotype of interest. Must match annotations in metadata. Default: "stool"}
#'   \item{which_phenotype}{String. Which phenotype to calculate ("prevalence", "specificity", "abundance", "provided"). Default: "prevalence"}
#'   \item{phenotype_file}{String. For which_phenotype="provided", a TSV with species IDs in the first column. Two columns supply IDs and phenotype values directly; three or more columns require estimate and stderr, used directly unless use_ashr=TRUE. Default: "phenotype.tsv".}
#'   \item{categorical}{Boolean. For abundance estimates, is the environment in env_column a categorical variable (TRUE) or continuous (FALSE)? Default: TRUE}
#'   \item{diff_abund_method}{String. Which method to use to calculate differential abundance. Either "ANCOMBC2", "Maaslin2", or "ALDEx3" (case insensitive). Default: "ANCOMBC2"}
#'   \item{use_ashr}{Boolean. Apply adaptive shrinkage with ashr to differential abundance estimates or provided phenotypes with estimate and stderr columns. When FALSE, retain the original estimates and standard errors. Two-column provided phenotypes, prevalence, and specificity are unaffected. Default: FALSE.}
#'   \item{aldex3_scale}{ALDEx3 scale input: "tss" (default), "clr", a metadata column containing positive measured sample abundances, or a positive numeric vector named by sample ID. Supply consistent original units; values are aligned to retained samples and converted to log2 internally. Only used with diff_abund_method="ALDEx3".}
#'   \item{aldex3_gamma}{Finite nonnegative number. Scale uncertainty SD in log2 units. For TSS/CLR this applies to scale-model coefficients; for supplied abundances it describes independent measurement uncertainty for each sample. Zero fixes the scale assumption or measurements; read-sampling uncertainty remains. Default: 0.5.}
#'   \item{aldex3_nsample}{Integer of at least 2. Number of ALDEx3 Monte Carlo draws. Default: 2000.}
#'   \item{core_method}{String. Which method to use to associate genes with phenotypes. Either "permutrate-rlm", "permutrate-lm", "permulate-lm", "permulate-rlm", "phylolm", "lm", or "POMS" (case insensitive). Default: "permutrate-rlm"}
#'   \item{fdr_method}{String. Which method to correct FDR for significant results? Either "BH", "BY", or "qvalue". Default: "BH"}
#' }
#'
#' @section Graphing:
#' \describe{
#'   \item{gene_color_absent}{String. When graphing gene presence/absence, this color indicates absence. Default: "white"}
#'   \item{gene_color_present}{String. When graphing gene presence/absence, this color indicates presence. Default: "coral"}
#'   \item{gene_plot_pd}{Numeric pair. Minimum and maximum relative PD of gene-bearing species for selecting double-ring plots in \code{render_gene_report()}. Default: \code{c(0, 1)} (no PD restriction).}
#'   \item{gene_plot_max}{Nonnegative integer. Maximum double-ring plots in \code{render_gene_report()} per taxon and effect direction, ranked by q-value. Use 0 to disable or Inf for all. Default: Inf (all eligible genes).}
#'   \item{gene_plot_ids}{Character vector. Optional additional gene ID filter for \code{render_gene_report()}. Default: NULL (no additional restriction).}
#'   \item{prev_color_high}{String. When graphing prevalence on a tree, this color is the highest value. Default: "orange2"}
#'   \item{prev_color_low}{String. When graphing prevalence on a tree, this color is the lowest value. Default: "black"}
#'   \item{skip_graphs}{Boolean. If TRUE, skip making graphs in the report, which can be time- and memory-consuming. Default: FALSE}
#'   \item{spec_color_high}{String. When graphing specificity or abundance on a tree, this color is the highest value (most specific). Default: "tomato"}
#'   \item{spec_color_mid}{String. Midpoint color for specificity and abundance trees. Default: "gray80".}
#'   \item{spec_color_low}{String. When graphing specificity or abundance on a tree, this color is the lowest value (most anti-specific). Default: "slateblue"}
#' }
#'
#' @section Memory management:
#' \describe{
#'   \item{devel}{Boolean. Load source code in worker processes during development. Default: FALSE.}
#'   \item{devel_pkgdir}{String. Source package directory used by development workers. Default: "package/phylogenize".}
#'   \item{relative_out_dir}{String or NULL. Internal report path override. Default: NULL.}
#'   \item{use_rmd_params}{Boolean. Use options embedded in report R Markdown. Leave FALSE when passing options through the R interface. Default: FALSE.}
#'   \item{separate_process}{Boolean. When displaying clustered top gene associations alongside a tree colored by phenotype, this flag indicates whether to use a separate subprocess. This allows memory used by clustering to be released back to the operating system immediately. Default: TRUE}
#' }
#'
#' @param ... Names of options (to retrieve) or \code{[key]=[value]} pairs (to set).
#'
#' @export
pz.options <- function(...) {
    settings::stop_if_reserved(...)
    PZ_OPTIONS(...)
}

#' Resolve options for one phylogenize call.
#'
#' Internal helper used to pass a single resolved option object through a call
#' chain instead of repeatedly reading package-level defaults.
#'
#' @param ... Option overrides.
#' @param .opts Existing resolved options object. When supplied, overrides in
#'   \code{...} are merged into this object.
#' @noRd
pz.resolve.options <- function(..., .opts=NULL) {
    dots <- list(...)
    if (is.null(.opts)) {
        return(do.call(settings::clone_and_merge, c(list(PZ_OPTIONS), dots)))
    }
    # Saved core results may predate options added in newer package versions.
    defaults <- PZ_OPTIONS()
    missing_defaults <- defaults[setdiff(names(defaults), names(.opts()))]
    if (length(missing_defaults) > 0) {
        .opts <- settings::options_manager(.list=c(.opts(), missing_defaults))
    }
    if (length(dots) == 0) {
        return(.opts)
    }
    do.call(settings::clone_and_merge, c(list(.opts), dots))
}

read.internal.database.index <- function(db_csv) {
    db <- utils::read.csv(
        db_csv,
        check.names=FALSE,
        stringsAsFactors=FALSE,
        na.strings=c("", "NA"),
        fill=TRUE
    )
    required <- "database"
    if (!(required %in% colnames(db))) {
        pz.error(sprintf(
            "databases.csv is missing required column: %s",
            required
        ))
    }
    if (any(is.na(db$database) | trimws(db$database) == "")) {
        pz.error("databases.csv contains blank database names")
    }
    db
}

#' Use the installed package's reference database directory
#'
#' Read the installed databases.csv index and set data_dir to its directory
#' when no data directory has already been selected. Reference files are
#' downloaded separately; this helper does not download or install them.
#'
#' @param fail Compatibility argument; currently unused.
#' @param startup Boolean. Is this function being called by .onLoad?
#' @export
set_data_internal <- function(fail=FALSE, startup=FALSE) {
    if (startup) {
        M <- packageStartupMessage
    } else {
        M <- message
    }
    dd <- system.file("extdata/databases.csv", package="phylogenize")
    phd <- system.file("", package="phylogenize")
    success <- FALSE
    #if (grepl("00LOCK-", instdir)) {
    #    success <- TRUE
    #    M("Skipping check for data during staged install")
    #} else {
        if (dd == "") {
            M(sprintf("Note: databases.csv was not found under directory '%s'. You will need to manually set the directory later with the option 'data_dir=<PATH>'.", phd))
        } else {
            success <- TRUE
            db <- read.internal.database.index(dd)
            M(sprintf("Databases listed:\n\t - %s", paste0(db[["database"]], collapse="\n\t - ")))
        }
    #}
    if (success && pz.options('data_dir') == "") {
        pz.options(data_dir = dirname(dd))
    }
}

#' Test whether data is installed and warn user if not.
#'
#' @param startup Boolean. Is this function being called by .onLoad?
#' @export
check_data_found <- function(fail=FALSE, startup=FALSE) {
    if (startup) {
        M <- packageStartupMessage
    } else {
        M <- message
    }
    dd <- system.file("extdata/databases.csv", package = "phylogenize")
    phd <- system.file("", package = "phylogenize")
    success <- FALSE
    #if (grepl("00LOCK-", instdir)) {
    #    success <- TRUE
    #    M("Skipping check for data during staged install")
    #} else {
        if (dd == "") {
            M(sprintf(
                "Note: databases.csv was not found under directory '%s'. You will need to manually set the directory later with the option 'data_dir=<PATH>'.",
                phd
            ))
        } else {
            success <- TRUE
            db <- read.internal.database.index(dd)
            M(sprintf(
                "Databases listed:\n\t - %s",
                paste0(db[["database"]], collapse = "\n\t - ")
            ))
        }
    #}
    if (success && pz.options('data_dir') == "") {
        pz.options(data_dir = dirname(dd))
    }
}

.onLoad <- function(libname, pkgname) {
    check_data_found(startup=TRUE)
}
