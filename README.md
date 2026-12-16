# Phylogenize2 (v2.1.4)

Welcome! Phylogenize2 helps you connect microbial genes to environments while
accounting for the evolutionary relationships between microbes. Starting with
a community composition table, you can ask which genes are associated with
microbial prevalence, environmental specificity, or differential abundance.
For differential abundance, you can choose
[ANCOM-BC2](https://www.nature.com/articles/s41467-020-17041-7),
[MaAsLin2](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1009442),
or [ALDEx3](https://CRAN.R-project.org/package=ALDEx3).

The default gene-association method is `core_method="permutrate-rlm"`, which
uses robust regression and resampling through `repermulize`. Phylogenetic
linear models and [POMS](https://academic.oup.com/bioinformatics/article/38/22/5055/6731923)
are also available. The method is described in our
[bioRxiv preprint](https://www.biorxiv.org/content/10.64898/2026.07.15.738685)
(Kananen et al., 2026).

This guide describes the current source checkout, version 2.1.4. If you are
upgrading an older installation, check its version and follow the source
installation instructions below to use the implementation in this repository.

New here? Start with [installation](#installing-phylogenize2),
[database setup](#selecting-a-database), and the
[first tabular run](#minimal-tabular-run). You can also jump to
[ALDEx3](#aldex3-and-supplied-sample-scales), [16S input](#16s-asv-input),
[reports](#re-rendering-a-report), or [troubleshooting](#troubleshooting-first-runs).

## Installing Phylogenize2

The examples below assume Linux. The Docker image targets Linux AMD64;
native macOS installations depend on package availability, and native Windows
runs have not been tested. If you are new to Conda, the
[Miniforge installation guide](https://github.com/conda-forge/miniforge#install)
will help you choose an installer for your operating system and processor.

### Install a packaged release with Conda or Mamba

Create an environment with the [Bioconda package](https://bioconda.github.io/recipes/phylogenize/README.html):

```bash
conda create -n phylogenize -c conda-forge -c bioconda \
  --strict-channel-priority 'phylogenize>=2.1.4'
conda activate phylogenize
Rscript -e 'library(phylogenize); packageVersion("phylogenize")'
```

You can replace `conda` with `mamba` in the create command. For later sessions,
run `conda activate phylogenize` before starting R or running an R script.
If 2.1.4 is not yet available through Bioconda, create the environment with the
latest available package, then install the source checkout as described below.

### Install the current source checkout

Packaged releases can lag behind changes in this repository, even when the
version number is the same. To use the current ALDEx3 integration and report
features, install the checkout into your active R environment:

```bash
git clone --branch dev https://github.com/pbradleylab/phylogenize.git
cd phylogenize
conda activate phylogenize
R CMD INSTALL package/phylogenize
```

The `dev` branch contains the source implementation described here. If you
already have a `dev` checkout, update it with `git pull --ff-only`, then run
the last two commands from its repository root. This uses dependencies in your
active environment; the package's
[DESCRIPTION](package/phylogenize/DESCRIPTION) lists them. Restart R after an
upgrade so that your session loads the updated package. You can check which
installation R is using with `find.package("phylogenize")`.

### Optional analysis methods

Install the differential abundance method you plan to use in the **same R
environment** as Phylogenize2. The Bioconda package includes ANCOMBC; ALDEx3
and MaAsLin2 may need separate installation. In an R session started from your
activated environment, install ALDEx3 from CRAN:

```r
install.packages("ALDEx3", repos = "https://cloud.r-project.org")
stopifnot(packageVersion("ALDEx3") >= "1.4.0")
```

On Linux, building ALDEx3 from source requires a C++17 compiler and build
tools. If those are missing, install them in the active Conda environment
with `conda install -c conda-forge c-compiler cxx-compiler make`, then try
again. The [Docker image](#using-docker) includes ALDEx3 and its build dependencies.

To add MaAsLin2 from a terminal:

```bash
conda install -n phylogenize -c conda-forge -c bioconda bioconductor-maaslin2
```

For `core_method="POMS"`, install `POMS` in R with `install.packages("POMS")`.
You only need these optional methods when you choose them for an analysis.

### ANCOMBC and CVXR compatibility

ANCOMBC 2.12.0 requires an older CVXR API. If an abundance run fails with
`object ‘solve’ is not exported by 'namespace:CVXR'`, install CVXR 1.0-15 in
the environment used to run the script (Conda spells this version `1.0_15`):

```bash
conda install -n phylogenize -c conda-forge 'r-cvxr=1.0_15'
conda run -n phylogenize Rscript -e 'library(ANCOMBC); packageVersion("CVXR")'
```

Replace `phylogenize` with your environment name. Include the same CVXR pin
when creating environments that use ANCOMBC 2.12.0.

### Using RStudio

Make sure RStudio uses the R installation from your Phylogenize2 environment.
In its R console, check `R.home()`, `.libPaths()`, and
`find.package("phylogenize")`. If an optional package works in a terminal but
is missing in RStudio, these checks often reveal that the two sessions are
using different R libraries.

### Using Docker

Build the image from the repository root to include the current checkout:

```bash
docker build --platform linux/amd64 -t phylogenize:latest .
```

The image includes ALDEx3, MaAsLin2, ANCOM-BC2, POMS, enrichment dependencies,
Pandoc, plotting fonts, and the VSEARCH/AppSpam tools for 16S input. ALDEx3
supports the same scale and uncertainty options described below. The
[container environment](docker/environment.yml) pins compatible R, GGTREE,
ANCOMBC, and CVXR versions.

Start an R session, or run a script from the current directory:

```bash
docker run --rm -it phylogenize:latest R
docker run --rm --user "$(id -u):$(id -g)" \
  -v "$PWD:/work" phylogenize:latest Rscript analysis.R
```

The working directory inside the image is `/work`. Mounting your analysis
directory there makes its inputs available and keeps outputs on your host.

Reference databases are downloaded separately. Mount a directory containing
the database files and `databases.csv`, as described under
[Making Your Own Database](#making-your-own-database):

```bash
docker run --rm --user "$(id -u):$(id -g)" \
  -v "$PWD:/work" -v /absolute/path/to/databases:/databases:ro \
  phylogenize:latest Rscript analysis.R
```

In `analysis.R`, set `data_dir="/databases"` when calling `phylogenize()`,
or set `pz.options(data_dir="/databases")` before running your analysis.
Supply any 16S reference sequence or placement files required by your chosen
method through the corresponding options.

Each build checks that all R dependencies load, runs an ALDEx3 analysis with
measured scales, and renders both the global and focused gene reports using
synthetic data. You can rerun those checks with:

```bash
docker run --rm phylogenize:latest Rscript /opt/phylogenize/check-image.R
```

The Docker CI workflow builds and checks the Linux AMD64 image on relevant
pull requests and pushes. The build context excludes local datasets and
analysis results.

### Servers and cluster jobs

Use the same environment for interactive work and batch jobs. If plots fail
because fonts or Pandoc are unavailable, check `rmarkdown::pandoc_available()`
and install `pandoc`, `fontconfig`, and `fonts-conda-forge` from conda-forge.
Set `ncl` to the number of CPU cores allocated to your job; it defaults to 1.

## Selecting a database

Choose a reference database that matches the **species IDs in your abundance
table**. A habitat-specific database is useful when it covers your community;
GlobDB is another option for data profiled against GlobDB. The names passed to
`db` come from the `database` column of your local `databases.csv`. The default
is `db="human-gut"`, so please set it explicitly when using another reference.

| Environment        | Version | Database | Number of families | Number of species | Archaea Included? | Zenodo                                    |
|--------------------|---------|----------|--------------------|-------------------|-------------------|-------------------------------------------|
| barley rhizosphere | v2.0    | MGnify   | 34                 | 66                |                   |[here](https://zenodo.org/records/19094275)|
| chicken gut        | v1.0.1  | MGnify   | 142                | 1007              |                   |[here](https://zenodo.org/records/18706394)|
| cow rumen          | v1.0.1  | MGnify   | 121                | 1914              |                   |[here](https://zenodo.org/records/19075302)|
| multiple           | v226    | GlobDB   | 10906              | 306261            | True              |[here](https://zenodo.org/records/19607691)|
| honeybee gut       | v1.0.1  | MGnify   | 31                 | 131               |                   |[here](https://zenodo.org/records/18706413)|
| human gut          | v2.0.2  | MGnify   | 215                | 3445              |                   |[here](https://zenodo.org/records/18706603)|
| human oral         | v1.0.1  | MGnify   | 52                 | 260               |                   |[here](https://zenodo.org/records/18706578)|
| human skin         | v1.0    | MGnify   | 86                 | 552               |                   |[here](https://zenodo.org/records/18706597)|
| human vaginal      | v1.0    | MGnify   | 52                 | 189               |                   |[here](https://zenodo.org/records/18706478)|
| maize rhizosphere  | v1.0    | MGnify   | 153                | 268               |                   |[here](https://zenodo.org/records/18706584)|
| marine             | v2.0    | MGnify   | 1192               | 7408              | True              |[here](https://zenodo.org/records/18706676)|
| marine sediment    | v1.0    | MGnify   | 1571               | 4362              | True              |[here](https://zenodo.org/records/19154534)|
| mouse gut          | v1.0    | MGnify   | 136                | 1639              |                   |[here](https://zenodo.org/records/18706664)|
| non model fish gut | v2.0    | MGnify   | 60                 | 87                |                   |[here](https://zenodo.org/records/18706644)|
| pig gut            | v1.0    | MGnify   | 138                | 800               | True              |[here](https://zenodo.org/records/18706629)|
| sheep rumen        | v1.0    | MGnify   | 117                | 2122              |                   |[here](https://zenodo.org/records/18706500)|
| soil               | v1.0    | MGnify   | 1353               | 9122              | True              |[here](https://zenodo.org/records/18707064)|
| tomato rhizosphere | v1.0    | MGnify   | 153                | 268               | True              |[here](https://zenodo.org/records/18706452)|
| zebrafish fecal    | v1.0    | MGnify   | 41                 | 24                |                   |[here](https://zenodo.org/records/18706621)|

### GlobDB v226 Special Note
[GlobDB](https://globdb.org/) is a dereplicated database from multiple sources that are processed by Speth et al, 2025 (1). The project includes 14 genome consolidated resources: GTDB, mOTU, SPIRE, BCRBG, GEM, 13 MGnify Biome Mag catalogs, GOMC, SMAG, TPMC, cFMD, MRGM, HRGM2, sheep and goat gut microbiome compendium, genome catalog of anammox microbiotas, and GFS.

For Phylogenize2, all databases have been matched against the UniRef50, FesNov, and UHGP databases, and any remaining protein sequences have been clustered *de novo*. Functional annotations have been obtained using [anvi'o](https://peerj.com/articles/1319/) and [KEGG](https://www.genome.jp/kegg/pathway.html) KOfams as described in Kananen et al., 2026.

For protein annotation, our database-preparation workflow uses the
[`allow_amino_acids` branch of our anvi'o fork](https://github.com/Kekananen/anvio/tree/allow_amino_acids).
This branch adds `--allow-amino-acid-contig-db` to `anvi-gen-contigs-database`
to accept amino-acid FASTA input by bypassing the nucleotide-alphabet check
and suppressing codon-position warnings. We supply external gene calls with
an `aa_sequence` column through `--external-gene-calls`, avoiding gene
prediction and translation, then annotate the resulting database with the
existing `anvi-run-kegg-kofams` program. The
[fork README](https://github.com/Kekananen/anvio/blob/allow_amino_acids/README.md#changes-for-phylogenize2-protein-annotation)
describes the code changes and required inputs.

Download and extract a database from the Zenodo links above into a directory
you can write to, such as `data/phylogenize-db`. Keep its `databases.csv` index
and the files listed in that index together. Then pass
`data_dir="data/phylogenize-db"` to your analysis. You can inspect the available
names with:

```r
read.csv("data/phylogenize-db/databases.csv")$database
```

Reference data are separate from the R package and the Docker image. You can
also store them in the installed package's `system.file("extdata",
package="phylogenize")` directory, but a separate directory is easier to keep
across package upgrades. Older database versions are available through the
Phylogenize community on Zenodo.

### Making Your Own Database
We recommend using MGnify's v3.0.0 pipeline [here](https://github.com/EBI-Metagenomics/genomes-catalogue-pipeline/releases/tag/v3.0.0) for processing raw files into workable databases. If the files follow standard MGnify format, then they will work in our custom workflow. After you have run their pipeline - a custom database can be generated using our snakemake workflow [here](https://github.com/pbradleylab/phylogenize-db-prep). 

If you generate your own database files, Phylogenize2 needs a `databases.csv` file in the same directory as those files. This file is an index: each row describes one available database, and each column points Phylogenize2 to one file needed for that database. The `database` value is the name users pass to `db`, and the file path values are interpreted relative to `data_dir`.

For the current database format, provide these columns:

| Column | Contents |
|--------|----------|
| `database` | Short database name, for example `human-gut` or `my-custom-db`. This must match the `db` option. |
| `genes` | RDS file containing the gene presence/absence database. |
| `trees` | RDS file containing the phylogenetic trees. |
| `taxonomy` | CSV file containing taxonomy annotations. It must include `cluster`, `species`, `genus`, `family`, `order`, `class`, and `phylum` columns. |
| `functions` | RDS file containing gene-to-function annotations. The file may have a `.functions` extension. |

A minimal `databases.csv` for one custom database would look like:

```csv
database,genes,trees,taxonomy,functions
my-custom-db,my-custom-genes.rds,my-custom-trees.rds,my-custom-taxonomy.csv,my-custom-functions.rds
```

## Preparing your data

If you are using shotgun metagenomes, you will need to first quantify species abundances. The species definitions and names must match the database you plan to use. We recommend using Kraken2 with Bracken, as there are Kraken2 databases for every MGnify database. (Make sure that the version numbers match!) For example:

 - Human gut v2.0.2 Kraken2 database: https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v2.0.2/kraken2_db_uhgg_v2.0.2/
 - Mouse gut Kraken2 database: https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/mouse-gut/v1.0/kraken2_db_mouse-gut_v1.0/
 - Marine Kraken2 database: https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/marine/v2.0/kraken2_db_marine_v2.0/

To use GlobDB, you will need to run taxonomic assignment using Sylph using GlobDB's pregenerated Sylph database found [here](https://fileshare.lisc.univie.ac.at/globdb/globdb_r226/taxonomic_profiling/)

Make sure the **taxon IDs in the first column of the abundance table** match
the `cluster` column in your selected database's taxonomy file, such as
`mouse-gut-taxonomy.csv`. Sample IDs identify samples and should match your
metadata instead. Merge technical replicates for the same biological sample
before analysis. The helper in `shotgun_kraken2_example` can merge runs and
rename Bracken taxa:

```
Rscript shotgun_kraken2_example/parse_bracken.R \
  -t path/to/taxonomy.csv -i path/to/bracken_files \
  -o data/abundance.tsv -m data/run_metadata.tsv
```

Run this from the repository root. The command-line parser uses base R;
`Rscript shotgun_kraken2_example/parse_bracken.R --help` lists all options.

The last option (`-m`) is optional, but allows you to provide a tab-separated file with "sample" and "run" columns that will merge any runs belonging to the same sample. The taxonomy file provided should be the one in the Phylogenize2 database that you are using (e.g. `mouse-gut-taxonomy.csv`). (If you are having trouble finding the path where a database was installed, try looking under the directory where Phylogenize2 was installed, which you should be able to see by running `system.file(package="phylogenize")` in R.)

## Running Phylogenize2

Once your package, reference database, and input tables are ready, you can
start an analysis from R. The examples below use placeholder paths and labels;
please replace them with yours.

### Running Phylogenize2 using the R interface

Most users should start with the `phylogenize()` function. It runs the full workflow: reading the abundance and metadata files, calculating microbial phenotypes, testing genes for association with those phenotypes, running enrichment tests, saving an RDS object with the complete results, and rendering an HTML report.

Before running, decide:

1. Which database matches your taxa, for example `human-gut`, `mouse-gut`, `marine`, or `globdb`. Check the name in your local `databases.csv`.
2. Which phenotype you want to test:
   - `prevalence`: whether taxa are present in `which_envir`.
   - `specificity`: whether taxa are specific to `which_envir` compared with other environments.
   - `abundance`: differential abundance across groups or along a continuous variable.
   - `provided`: a phenotype table you calculated elsewhere.
3. Which taxonomic level to run, usually `family` for a first pass.
4. Which metadata columns contain sample IDs, environment/group labels, and dataset labels.

The abundance table should have taxa as rows and samples as columns, with a
header row and taxon IDs in the first column. The metadata table should have
one row per sample and columns named by `sample_column`, `env_column`, and
`dset_column`. Sample IDs must be unique and match the abundance column names.
If all samples come from one study or batch, set `single_dset=TRUE` and you
can omit the dataset column. Keep environment labels complete and use raw
counts for ALDEx3; percentages and normalized abundances are not suitable
inputs for that method.

For example, an abundance TSV might begin with:

```text
taxon	sample1	sample2	sample3	sample4
species_A	12	18	35	29
species_B	41	33	10	14
```

And its metadata TSV:

```text
sample	status	study	microbial_load
sample1	control	study1	100000000
sample2	control	study1	120000000
sample3	case	study1	200000000
sample4	case	study1	240000000
```

The species names are illustrative; replace them with IDs from your database. A full run also needs enough
matched species to meet `treemin` (10 by default).

For a one-off run, pass options directly to `phylogenize()`, as below. These
overrides apply to that call and do not change defaults for later runs.
Use `pz.options()` to view defaults or set shared defaults for your R session;
`?pz.options` explains each option.

#### Minimal tabular run

This is a good first run for shotgun data that has already been mapped to species IDs in the selected Phylogenize2 database:

```r
library(phylogenize)

results <- phylogenize(
  abundance_file = "data/abundance.tsv",
  metadata_file = "data/metadata.tsv",
  input_format = "tabular",
  db = "human-gut",
  data_dir = "data/phylogenize-db",
  taxon_level = "family",
  which_phenotype = "prevalence",
  which_envir = "case",
  sample_column = "sample",
  env_column = "status",
  single_dset = TRUE,
  out_dir = "output/human_gut_prevalence",
  output_file = "phylogenize-report.html",
  rds_output_file = "core_output.rds",
  ncl = 4
)
```

This writes:

- `output/human_gut_prevalence/phylogenize-report.html`: the interactive report.
- `output/human_gut_prevalence/core_output.rds`: the full result object, which can be reused later.
- `output/human_gut_prevalence/errmsg.txt`: progress messages and warnings, when file logging is enabled.
- Enrichment CSV files such as `enr-table.csv` and `enr-overlaps.csv`, when enrichment results are available.

#### Differential abundance run

Use `which_phenotype="abundance"` when you want gene associations with differential abundance estimates rather than simple presence/prevalence. The `which_envir` value should match the case, treatment, or focal group in your metadata:

```r
results <- phylogenize(
  abundance_file = "data/cirrhosis-abundance.tsv",
  metadata_file = "data/cirrhosis-metadata.tsv",
  input_format = "tabular",
  db = "human-gut",
  data_dir = "data/phylogenize-db",
  taxon_level = "family",
  which_phenotype = "abundance",
  diff_abund_method = "ANCOMBC2",
  which_envir = "case",
  sample_column = "sampleid",
  env_column = "disease_status",
  dset_column = "study",
  out_dir = "output/cirrhosis_abundance_family",
  output_file = "cirrhosis-fam-abd.html",
  rds_output_file = "cirrhosis-fam-abd.rds",
  ncl = 4
)
```

Use `diff_abund_method="Maaslin2"` or `diff_abund_method="ALDEx3"` instead if one of those methods is better suited to your analysis.

#### ALDEx3 and supplied sample scales

ALDEx3 models differential abundance from raw counts while allowing you to
describe uncertainty about sample scale, such as total microbial load. First,
install [ALDEx3 1.4.0 or later](https://CRAN.R-project.org/package=ALDEx3) in
the R environment you use for Phylogenize2:

```r
install.packages("ALDEx3", repos = "https://cloud.r-project.org")
packageVersion("ALDEx3")
```

You can choose a scale model to match the information available for your study:

| `aldex3_scale` | What it uses |
| --- | --- |
| `"tss"` (default) | A starting assumption of no systematic total-abundance difference between groups, with uncertainty controlled by `aldex3_gamma`. |
| `"clr"` | A centered log-ratio scale model, with uncertainty controlled by `aldex3_gamma`. |
| `"microbial_load"` | Positive sample abundances from a metadata column of that name, for example qPCR or flow cytometry measurements. |
| A named numeric vector | Positive sample abundances matched by sample ID. |

Use **finite, nonnegative raw integer counts**. Each retained sample needs a
positive total count. Please do not round percentages or normalized values
to make them look like counts; return to the original count table instead.

Here is a complete configuration for measured sample loads:

```r
set.seed(42)
results <- phylogenize(
  abundance_file = "data/counts.tsv",
  metadata_file = "data/metadata.tsv",  # includes a microbial_load column
  input_format = "tabular",
  db = "human-gut",
  data_dir = "data/phylogenize-db",
  taxon_level = "family",
  which_phenotype = "abundance",
  diff_abund_method = "ALDEx3",
  aldex3_scale = "microbial_load",
  aldex3_gamma = 0.5,
  aldex3_nsample = 2000,
  which_envir = "case",
  sample_column = "sample",
  env_column = "status",
  single_dset = TRUE,
  out_dir = "output/aldex3_abundance",
  ncl = 1
)
```

If you do not have measured loads, use `aldex3_scale="tss"` or `"clr"` and
omit the `microbial_load` column. Choosing a scale model is part of the analysis
assumptions; sequencing depth alone does not measure total microbial load.

Supply measured scales as **positive, finite values in consistent original
units**, such as cells per gram. Phylogenize2 converts them to log2 internally,
so please do not log-transform them first. To use a named vector instead:

```r
metadata <- read.delim("data/metadata.tsv", check.names = FALSE)
sample_loads <- setNames(metadata$microbial_load, metadata$sample)
# In the phylogenize() call above, replace the scale argument with:
# aldex3_scale = sample_loads
```

Scales align by retained sample ID, so vector order does not matter. Vector
names must be unique and nonempty; every retained sample needs a valid scale.
Extra sample IDs in the vector are ignored. Metadata columns unrelated to the
model can be kept in the same table.

`aldex3_gamma` controls scale uncertainty in log2 SD units. For TSS/CLR it
applies to scale-model coefficients; for supplied measurements it sets each
sample's independent measurement uncertainty. Set it to `0` to fix the scale
assumption or supplied measurements; read-sampling uncertainty remains.
`aldex3_nsample` controls the Monte Carlo draws (default 2000; an integer of at
least 2). More draws take more time and memory. For reproducible runs, call
`set.seed(42)` immediately before your analysis. These controls follow the
[ALDEx3 scale models](https://cran.r-project.org/web/packages/ALDEx3/refman/ALDEx3.html).

For categorical analyses, the focal `which_envir` is compared with the first
remaining factor level. With `case` and `control`, `which_envir="case"`
means **case minus control**: a positive species phenotype indicates higher
modeled abundance in cases. With more than two groups, the tabular workflow
uses the first alphabetically ordered nonfocal label as the reference; subset
your input tables to two groups when you want a specific pairwise comparison.
The dataset column is included as a categorical adjustment when it has
multiple retained levels. The design needs residual degrees of freedom and
cannot have a dataset that perfectly predicts the environment.

For a continuous variable, set `categorical=FALSE` and point `env_column` at
a numeric metadata column. The phenotype then describes the modeled log2
abundance change per unit increase in that variable.
`which_envir` is not used to choose a contrast in this mode. The integration
fits `~ environment` or `~ environment + dataset`; arbitrary formulas and
random effects are not exposed through these options.

Ashr adaptive shrinkage is disabled by default (`use_ashr = FALSE`) for all
abundance methods (ANCOMBC2, MaAsLin2, and ALDEx3). The original effect estimates
and standard errors are used as species phenotypes and their uncertainties.
To enable shrinkage for one run, add `use_ashr = TRUE` to `phylogenize()` or
`phylogenize_core()`:

```r
# Add this option to your analysis call:
# use_ashr = TRUE

# Or enable shrinkage as the default for this R session:
pz.options(use_ashr = TRUE)
```

`use_ashr = TRUE` uses posterior means and posterior standard deviations from
ashr, restoring the previous behavior. For ALDEx3, uncertainty combines
within-fit variance and variation across Monte Carlo draws using a normal
approximation with matching mean and total variance, whether or not shrinkage
is enabled. The resulting species phenotypes and uncertainties are saved under
`results$list_pheno$phenotype_results$phenotype` and
`results$list_pheno$phenotype_results$pheno_sd`. The gene-association results
describe associations with those phenotypes; they are not ALDEx3 taxon p-values.

To check the integration on synthetic data from a source checkout, see
[development checks](#development-checks).

#### BIOM input

If your abundance and sample metadata are in one BIOM file, switch `input_format` and provide `biom_file`:

```r
results <- phylogenize(
  biom_file = "data/table-with-metadata.biom",
  input_format = "biom",
  db = "human-gut",
  data_dir = "data/phylogenize-db",
  taxon_level = "family",
  which_phenotype = "prevalence",
  which_envir = "case",
  sample_column = "sample",
  env_column = "status",
  single_dset = TRUE,
  out_dir = "output/biom_run"
)
```

If the BIOM file contains only the abundance matrix and your metadata are in a separate TSV file, also set `separate_metadata=TRUE` and `metadata_file="data/metadata.tsv"`.

#### 16S ASV input

For 16S input, set `type_16S=TRUE` and choose `which_16s_method` explicitly.
The abundance table's row identifiers must be the actual ASV DNA sequences;
labels such as `ASV1` are not enough for mapping. The mapped species IDs must
match the database you selected.

For example, add these options to a tabular or BIOM run to use VSEARCH:

```r
# Additional arguments inside phylogenize():
# type_16S = TRUE,
# which_16s_method = "vsearch",
# vsearch_16sfile = "references/species-16s.fna",
# vsearch_cutoff = 0.985
```

VSEARCH must be on your `PATH`, or its directory can be supplied through
`vsearch_dir`. Reference FASTA headers must have the form
`>gene;;reference_label;;species_ID`; the third field supplies the database
species ID. For App-SpaM placement, use `which_16s_method="appspam"` with
`appspam_path`, `aln_path_16s`, and `tree_path_16s`. For existing placements,
use `which_16s_method="jplace"` with `jplace_file`. Its query names must
follow the `Row1`, `Row2`, … order of your ASV rows; reference tip labels use
`gene____genus____species_ID`.

Mapping preserves summed counts and writes an assignment audit to
`phylogenize-16s-assignments.tsv` in `out_dir`. Inspect that table and the
retained-ASV messages if mapping coverage is lower than expected. By default,
at least 80% of an ASV's assignments must agree on one species to retain it.

#### Using your own species phenotypes

Use `which_phenotype="provided"` with `phenotype_file="data/phenotypes.tsv"`.
The first column contains unique database species IDs. A two-column TSV
contains IDs and finite numeric phenotype values, which are used directly.
To supply estimates with uncertainty, provide an ID column plus columns named
`estimate` and `stderr`; standard errors must be finite and positive. These
estimates and standard errors are used directly by default. Add
`use_ashr = TRUE` to apply adaptive shrinkage and use posterior means and SDs.
The flag does not affect two-column provided phenotypes, prevalence, or
specificity scores.
You still need abundance and sample metadata inputs to establish the observed
species and validate the analysis.

#### Re-rendering a report

For long analyses, it can be useful to separate computation from report rendering. `phylogenize_core()` runs the analysis and returns the full result object. `render_core_report()` creates a report from an existing result object.

The main HTML report starts with a **Browse families** selector listing the
available taxa. Click a family such as **Lachnospiraceae** to show its phenotype
distributions, trees, gene association heatmaps, and summary/enrichment table
rows throughout the report. Click additional families to compare them, or
**All taxa** to restore the full view. The search box helps find names in long
lists. Runs at other taxonomic ranks list the modeled taxa at that rank.
Filtering works in the saved HTML without R or an internet connection; full
CSV downloads retain all analyzed taxa. To add the selector to an older report,
reload the updated package and re-render the saved core object as below; no
association tests need to be rerun.

```r
core <- phylogenize_core(
  abundance_file = "data/abundance.tsv",
  metadata_file = "data/metadata.tsv",
  input_format = "tabular",
  db = "human-gut",
  taxon_level = "family",
  which_phenotype = "prevalence",
  which_envir = "case",
  sample_column = "sample",
  env_column = "status",
  single_dset = TRUE,
  data_dir = "data/phylogenize-db",
  out_dir = "output/human_gut_prevalence",
  ncl = 4
)

saveRDS(core, "output/human_gut_prevalence/core_output.rds")

core <- readRDS("output/human_gut_prevalence/core_output.rds")
render_core_report(
  core,
  output_file = "phylogenize-report.html",
  out_dir = "output/human_gut_prevalence"
)
```

`phylogenize_core()` creates the output directory and returns results in
memory; save them with `saveRDS()` as above. `phylogenize()` also saves the
RDS automatically unless `rds_output_file=""`. Set `do_enr=FALSE` on either
function to skip enrichment. You can add it later with
`core <- augment_with_enrichments(core, out_dir="output/human_gut_prevalence")`.

The main report contains global summaries, heat maps, enrichment results, and
the `gene-pd.csv` export. The PD CSV counts any gene value strictly above zero
as present, using `gene_pd_min_frac = 0`, independently of the analysis's
`gene_min_frac`. It includes the run's significant positive and negative genes
after effect-size and presence filtering (the default significance cutoff is
q-value ≤ 0.05). To rank all exported rows by descending PD across taxa and
effect directions, use:

```r
render_core_report(core, out_dir = "output/human_gut_prevalence",
                   gene_pd_min_frac = 0,
                   gene_pd_sort_by = "relative_pd",
                   gene_pd_decreasing = TRUE)
```

Choose another CSV column with `gene_pd_sort_by`, such as `"n_present"` or
`"fraction_present"`. Sorting applies across all exported taxa and effect
directions. To sort by increasing q-value instead:

```r
render_core_report(core, out_dir = "output/human_gut_prevalence",
                   gene_pd_sort_by = "q.value",
                   gene_pd_decreasing = FALSE)
```

`gene_pd_decreasing` defaults to `TRUE`; missing values appear last in either
direction. Set `gene_pd_sort_by = NULL` (the default) to keep the original
taxon, effect direction, and q-value ordering. These options control
`gene-pd.csv`; the PD presence threshold and ordering for focused gene-profile
reports continue to use their existing settings. Rendering a saved core reuses
its association results. The 0.05 significance cutoff applies to q-values;
`gene_pd_min_frac` applies to values in the gene matrix.

Explore one double-ring gene profile directly from the saved core object:

```r
p <- plot_gene_profile(core, gene = "your_gene_id", taxon = "Lachnospiraceae",
                       gene_min_frac = 0)
p

# Customize and save the editable ggplot.
p + ggplot2::labs(title = "My gene profile")
ggplot2::ggsave("gene-profile.png", p, width = 8, height = 8)

# Get hover details and zoom in an interactive viewer.
widget <- plot_gene_profile(core, gene = "your_gene_id", taxon = "Lachnospiraceae",
                            gene_min_frac = 0, interactive = TRUE)
widget
htmlwidgets::saveWidget(widget, "gene-profile.html")
```

`plot_gene_profile()` returns a plot without generating a report. Supply one
exact gene ID and modeled taxon name; `taxon` can be omitted when the gene occurs
in only one available taxon. Taxa can be families, orders, or another modeled
rank. Nonsignificant and untested genes can also be explored. The function uses
saved species phenotypes, annotations, and association statistics, and requires
at least two species shared by the tree, gene matrix, and finite phenotypes.
Its ring and displayed PD use `gene_min_frac` from the saved analysis; the
example sets it to zero so any positive gene value counts as present. Report
gallery filters (`gene_plot_pd`, `gene_plot_max`, and `gene_plot_ids`) do not
suppress an explicitly requested plot. Option overrides apply to that call.

Generate HTML collections of double-ring profiles from the same saved core
object, without rerunning association tests:

```r
# Inspect an exact gene ID, including a nonsignificant or untested gene.
render_gene_report(core, genes = "your_gene_id",
                   output_file = "gene.html", out_dir = "output/profiles")

# Plot significant genes in a modeled taxonomic family.
render_gene_report(core, families = "Lachnospiraceae",
                   output_file = "family.html", out_dir = "output/profiles")

# Find significant genes whose annotation contains either search term.
render_gene_report(core, keywords = c("transport", "kinase"),
                   output_file = "annotation.html", out_dir = "output/profiles")

# Combine selections and optionally limit the plots per family and direction.
render_gene_report(core, families = "Lachnospiraceae", keywords = "transport",
                   gene_plot_max = 20, output_file = "family-transport.html",
                   out_dir = "output/profiles")
```

`genes` and `families` accept vectors of exact, case-sensitive names. `keywords`
matches any supplied term as a literal, case-insensitive substring of gene
descriptions or annotation accessions. Different selections are intersected;
keyword searches always require significance in that family. Family selection
requires a core analysis at `taxon_level="family"`; gene and keyword searches
also work at other modeled ranks. Gene reports require species phenotypes.

Each report includes a matching-genes CSV, interactive plots, and PNG/SVG/PDF
downloads. Plot filters `gene_plot_pd`, `gene_plot_max`, and `gene_plot_ids`
apply to these focused reports. Keep each report's `<report-name>-plots` folder
beside its HTML file when sharing; reports with different file names can use the
same output directory.

#### Example report figures

The previews below show the global report and the separate gene-profile report.
They use simulated species, fictional families, and synthetic genes to illustrate
the output; they do not represent biological findings.

**Interactive examples:** [download the gallery ZIP](docs/report-examples.zip),
extract it, and open `report-examples.html` in your browser. Hover, zoom, and table
filtering work without R or an internet connection. You can also open
[the HTML gallery](docs/report-examples.html) from a local checkout. GitHub's
README view shows static previews; on GitHub, download the HTML with **Download
raw file** to use its interactive controls. See the
[gallery notes](docs/README.md) for details and instructions to regenerate it.

**Phenotype tree — global report.** Tips are colored by the modeled phenotype.
The interactive version supports hover labels and zoom.

![Example phenotype tree with simulated species colored from low to high prevalence](docs/figures/phenotype-tree.png)

**Gene association heatmap — global report.** Gene-presence patterns are aligned
with the phenotype tree. Colored tiles show presence and white tiles show
absence. This figure is static in the report.

![Example gene association heatmap aligned with a simulated family tree](docs/figures/gene-heatmap.png)

**Double-ring gene profile — focused report.** The inner ring shows phenotype;
the outer ring shows gene presence in black and absence in white. The interactive
gallery includes both positive and negative associations and a filterable table
of matching genes.

![Example double-ring profile showing prevalence and gene presence across simulated species](docs/figures/gene-profile.png)

#### Common options

These are package defaults, before any overrides in the examples. Check
`pz.options()` for the values in your current R session. File paths left empty
need to be supplied for the input format you choose.

| Option | Default | Description |
|----|----|----|
| `abundance_file` | `""` | Taxon-by-sample abundance table for tabular input. |
| `metadata_file` | `""` | Sample metadata table. |
| `biom_file` | `""` | BIOM file, if using `input_format="biom"`. |
| `input_format` | `"tabular"` | Either `"tabular"` or `"biom"`. |
| `separate_metadata` | `FALSE` | For BIOM input, set to `TRUE` when metadata are in a separate tabular file. |
| `db` | `"human-gut"` | Database to use. Choose one matching your taxon IDs. |
| `data_dir` | `""` | Set to package extdata on load if its index exists; otherwise supply the directory containing `databases.csv` and reference files. |
| `taxon_level` | `"family"` | Taxonomic level to test: `"phylum"`, `"class"`, `"order"`, `"family"`, or `"genus"`. |
| `which_phenotype` | `"prevalence"` | Phenotype to calculate: `"prevalence"`, `"specificity"`, `"abundance"`, or `"provided"`. |
| `which_envir` | `"stool"` | Focal group for categorical analyses; must match a value in `env_column`. |
| `sample_column` | `"sample"` | Metadata column containing sample IDs. |
| `env_column` | `"env"` | Metadata column containing environment, group, or numeric phenotype values. |
| `dset_column` | `"dataset"` | Metadata column containing study/batch labels. |
| `single_dset` | `FALSE` | Use when all samples are from one dataset and no dataset column is needed. |
| `assume_below_LOD` | `FALSE` | For prevalence, set to `TRUE` to treat taxa absent from the abundance table as zero-prevalence instead of dropping them. This can retain more taxa/genes and make association testing much slower; keep `FALSE` when nondetection should be treated as unknown. |
| `quantile_normalize` | `FALSE` | Quantile-normalize the calculated phenotype before association testing. |
| `phenotype_file` | `"phenotype.tsv"` | Input phenotype table when `which_phenotype="provided"`. |
| `prior_type` | `"uninformative"` | Prior source for specificity. Use `"file"` with `prior_file` for a supplied prior table. |
| `prior_file` | `""` | Prior file used when `prior_type="file"`. |
| `categorical` | `TRUE` | For abundance/correlation-style analyses, whether `env_column` should be treated as categorical rather than numeric. |
| `diff_abund_method` | `"ANCOMBC2"` | Differential abundance method for `which_phenotype="abundance"`: `"ANCOMBC2"`, `"Maaslin2"`, or `"ALDEx3"`. |
| `use_ashr` | `FALSE` | Apply ashr adaptive shrinkage to abundance estimates or provided `estimate`/`stderr` phenotypes. Set to `TRUE` to use posterior means and SDs. |
| `aldex3_scale` | `"tss"` | ALDEx3 scale input: `"tss"`, `"clr"`, a metadata column of positive measured sample abundances, or a positive numeric vector named by sample ID. |
| `aldex3_gamma` | `0.5` | ALDEx3 scale uncertainty SD in log2 units; use `0` for fixed scales. |
| `aldex3_nsample` | `2000` | Number of ALDEx3 Monte Carlo draws (at least 2). |
| `core_method` | `"permutrate-rlm"` | Association method. Options include `"permutrate-rlm"`, `"permutrate-lm"`, `"permulate-rlm"`, `"permulate-lm"`, `"phylolm"`, `"lm"`, and `"POMS"`. |
| `fdr_method` | `"BH"` | Multiple-testing correction method: `"BH"`, `"BY"`, or `"qvalue"`. |
| `meas_err` | `TRUE` | Estimate measurement error in phylogenetic linear models when applicable. |
| `minimum` | `3` | Minimum number of present and absent observations required for a gene to be tested or retained. |
| `gene_min_frac` | `0.5` | For fractional gene matrices, value above which a gene is treated as present. |
| `gene_pd_min_frac` | `0` | Gene presence threshold for `gene-pd.csv` only; any positive value counts by default. |
| `gene_pd_sort_by` | `NULL` | CSV column to sort all PD rows by, such as `"relative_pd"`. Default preserves taxon, direction, and q-value order. |
| `gene_pd_decreasing` | `TRUE` | Sort the selected PD CSV column in descending order; missing values appear last. |
| `min_fx` | `0` | Minimum effect size used by the non-equivalence filter for significant hits. |
| `pctmin` | `0.025` | Minimum fraction of a tree's tips that must be observed or retained for that taxon to be tested. |
| `treemin` | `10` | Minimum number of retained tips required for a taxon/tree to be tested. |
| `only_specific_taxa` | `NULL` | Optional character vector limiting association tests to named taxa. |
| `ncl` | `1` | Number of worker processes. Increase when running on a machine or cluster node with more cores. |
| `out_dir` | `"./"` | Output directory. |
| `output_file` | `"results.html"` | Report name for `phylogenize()`; `render_core_report()` defaults to `"phylogenize-report.html"`. |
| `rds_output_file` | `"core_output.rds"` | Saved RDS result file name. Set to `""` to disable. |
| `verbosity` | `1` | Progress-message detail. Increase to `2` or `3` for more diagnostics. |
| `error_to_file` | `TRUE` | Write progress messages, warnings, and errors to `error_file` in `out_dir`. |
| `error_file` | `"errmsg.txt"` | File name for logged messages when `error_to_file=TRUE`. |
| `skip_graphs` | `FALSE` | Skip graph-heavy report sections. Useful for faster report rendering or lower memory use. |
| `separate_process` | `TRUE` | Run memory-heavy report plotting in a separate process when possible. |
| `relative_out_dir` | `NULL` | Optional output path used by report rendering internals. Most users can leave this unset. |
| `use_rmd_params` | `FALSE` | Use parameters embedded in the report R Markdown. Most command-line/R-interface runs should leave this `FALSE`. |
| `working_dir` | `"."` | Working directory used to resolve relative paths. |
| `devel` | `FALSE` | Developer option for loading the package from source in worker processes. |
| `devel_pkgdir` | `"package/phylogenize"` | Source package directory used when `devel=TRUE`. |
| `type_16S` | `FALSE` | Set to `TRUE` for 16S/ASV input that must be mapped to database taxa. |
| `which_16s_method` | `""` | Choose `"vsearch"`, `"appspam"`, or `"jplace"` explicitly for 16S input. |
| `vsearch_16sfile` | `"16s_gtdb.frn"` | Reference 16S FASTA file used by `vsearch`. |
| `vsearch_cutoff` | `0.985` | Percent-identity cutoff for assigning denoised sequences with `vsearch`. |
| `vsearch_dir` | `""` | Directory containing the `vsearch` binary; empty uses `PATH`. |
| `named_asv_file` | `""` | ASV FASTA path; empty resolves to `phylogenize-16s-asvs.fna` in `out_dir`. |
| `vsearch_outfile` | `""` | VSEARCH output path; empty resolves to `phylogenize-16s-vsearch.tsv` in `out_dir`. |
| `appspam_path` | `"/usr/local/bin/appspam"` | Path to the App-SpaM executable. |
| `aln_path_16s` | `""` | Multiple alignment used for 16S phylogenetic placement. |
| `tree_path_16s` | `""` | App-SpaM reference tree with tips labeled `gene____genus____species_ID`. |
| `jplace_file` | `""` | Placement input for `"jplace"`; generated as `phylogenize-16s.jplace` in `out_dir` for `"appspam"` when empty. |
| `min_frac_16s` | `0.8` | Minimum fraction of 16S assignments that must agree to keep an ASV assignment. |
| `prev_color_high` | `"orange2"` | High-prevalence color in report plots. |
| `prev_color_low` | `"black"` | Low-prevalence color in report plots. |
| `spec_color_high` | `"tomato"` | High-specificity color in report plots. |
| `spec_color_mid` | `"gray80"` | Midpoint color for specificity plots. |
| `spec_color_low` | `"slateblue"` | Low-specificity color in report plots. |
| `gene_color_present` | `"coral"` | Color for present genes in report gene plots. |
| `gene_color_absent` | `"white"` | Color for absent genes in report gene plots. |
| `gene_plot_pd` | `c(0, 1)` | Relative phylogenetic-diversity range for focused gene-profile plots. |
| `gene_plot_max` | `Inf` | Maximum focused plots per taxon and effect direction; `0` disables plots. |
| `gene_plot_ids` | `NULL` | Optional exact gene IDs to keep in focused report plots. |
| `audit_16s_file` | `""` | Mapping audit path; empty resolves to `phylogenize-16s-assignments.tsv` in `out_dir`. |

#### Troubleshooting first runs

If a run gets stuck, these are good places to start:

- **A method is missing:** check `find.package("phylogenize")` and
  `.libPaths()`, then install ALDEx3, MaAsLin2, or POMS in that same R
  environment. Restart R if you have just upgraded the package.
- **No samples match:** compare `sample_column` with the abundance table's
  column names. Check for spaces, duplicate sample IDs, and mismatched labels.
- **No taxa or trees remain:** confirm the species IDs match the selected
  database's `cluster` column, and review `treemin` and `pctmin`. A table with
  species names from a different reference will need mapping first.
- **An environment is missing:** check the exact spelling and capitalization
  of `which_envir` and the values in `env_column`. For a numeric ALDEx3
  predictor, use `categorical=FALSE`.
- **There is only one study:** set `single_dset=TRUE`; this supplies a dataset
  label for you.
- **ALDEx3 rejects counts:** use the original nonnegative integer counts and
  check that every retained sample has a positive count total.
- **ALDEx3 rejects a scale:** supply positive finite loads in original units
  for all retained samples. Named vectors need unique sample ID names.
- **ALDEx3 reports a rank-deficient design:** check that each environment has
  replication, and that environment and dataset are not perfectly confounded.
  The number of retained samples must exceed the number of model coefficients.
- **ANCOMBC mentions `CVXR::solve`:** see the
  [compatibility note](#ancombc-and-cvxr-compatibility).
- **16S mapping retains few ASVs:** inspect the assignment audit and check
  reference coverage, header IDs, and `min_frac_16s`.
- **A report takes too long:** use `phylogenize_core()` to save the analysis
  first, then render it separately. `skip_graphs=TRUE` makes a lighter report.

Progress messages normally go to `errmsg.txt` in `out_dir`. Set
`error_to_file=FALSE` to see messages in the console while troubleshooting.
When asking for help, please include the error, relevant options, and
`sessionInfo()`; those details make it much easier to reproduce a problem.

## Development checks

From the repository root, use an R environment with the package dependencies,
`pkgload`, and `testthat` installed. To exercise the ALDEx3 integration with
real model fits on synthetic data:

```bash
Rscript -e 'stopifnot(packageVersion("ALDEx3") >= "1.4.0"); testthat::test_local("package/phylogenize", filter="aldex3")'
```

This checks sample and scale alignment, uncertainty propagation with optional ashr shrinkage,
categorical and continuous predictors, input validation, and the tabular
phenotype pipeline. The database-loading part of that pipeline test uses a
synthetic fixture, so you do not need to download a reference database.

To run the complete package test suite:

```bash
Rscript -e 'testthat::test_local("package/phylogenize")'
```

Some tests use optional dependencies or external tools and skip when those
are unavailable. The Docker build also runs its dependency, ALDEx3, and report
checks described [above](#using-docker). See the
[gallery notes](docs/README.md) to regenerate the report examples.

## Acknowledgements

-   Principal investigator: [Patrick H. Bradley](https://bradleylab.science)
-   Development: Kathryn Kananen, Nia Tran, [Patrick H. Bradley](https://bradleylab.science)
-   Funding:
    -   Startup funds from The Ohio State University
    -   National Institutes of Health, NIGMS R35GM151155

## Contact

If you have questions or comments, please contact [support\@phylogenize.org](mailto:support@phylogenize.org). If Phylogenize2 is giving you an error, please also feel free to file a bug using our [issue tracker](https://github.com/pbradleylab/phylogenize/issues). Thanks for your feedback!

## Citations
1. Daan R Speth, Nick Pullen, Samuel T N Aroney, Benjamin L Coltman, Jay Osvatic, Ben J Woodcroft, Thomas Rattei, Michael Wagner, GlobDB: a comprehensive species-dereplicated microbial genome resource, Bioinformatics Advances, Volume 5, Issue 1, 2025, vbaf280, https://doi.org/10.1093/bioadv/vbaf280
