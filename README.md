# Phylogenize2 (v2.0.4)

Phylogenize2 allows users to link microbial genes to environments, accounting for phylogeny. More specifically, given community composition data Phylogenize2 links patterns of microbes in a given environment to genes in those microbes' pangenomes, while taking into account an important potential confounder: the phylogenetic relationships between microbes. We allow several different patterns to be calculated, including prevalence, specificity, and differential abundance (using [MaAsLin2](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1009442), [ANCOM-BC2](https://www.nature.com/articles/s41467-020-17041-7), or [ALDEx3](https://github.com/jsilve24/ALDEx3)). By default, we use phylogenetic regression, but we also allow users to apply the alternative method [POMS](https://academic.oup.com/bioinformatics/article/38/22/5055/6731923). The method is described in our [bioRxiv preprint](https://www.biorxiv.org/content/10.64898/2026.07.15.738685) (Kananen et al., 2026), posted July 16, 2026.

In addition, we highly recommend using v2.0.3 or later. We no longer support the use of earlier versions, as there are significant improvements since v0.91.

## Installing Phylogenize2

The easiest way to install all the dependencies needed is by using mamba or conda. We recommend using [miniforge3](https://github.com/conda-forge/miniforge). Please make sure you are using miniforge v3-23.3.1-0 or later. Miniforge3 is available for MacOS, Linux, and Windows OS. Phylogenize is not tested on Windows (proceed with caution); for all future examples, unless otherwise stated, we are assuming you are using Linux.

To install miniforge, run `wget -c https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh` and then in a terminal type `bash Miniforge3-Linux-x86_64.sh`. You'll need to run through the prompts and then give it a download location if the default is not to your liking. Finally, you can let miniforge initialize itself if you want conda to always be in your "base" when you open the terminal. Otherwise, if you say `no` then you will have to manually source the executable for conda which can be done similarly as `source /your/path/to/miniforge3/bin/activate`.

### Now you are ready to start installing the dependencies.

Create a new environment by typing `conda create -n phylogenize` and `conda activate phylogenize`. Then you can install phylogenize by running `conda install bioconda::phylogenize`. For any future analysis, all you have to do is activate this environment to have the dependencies run.

#### Locally - Command line and Rstudio (MacOS/Linux)

Please note, we assume in these instructions you are working off of base-r and NOT Rstudio. We describe at the bottom of this section how to use Rstudio while still installing the dependencies with mamba.

#### Install with mamba/conda - no configuration file

1.  Make sure you have R installed. You can verify if you type `R --version`. If you don't you can get the latest version [here](https://www.r-project.org/) or install it using conda [here](https://anaconda.org/r/r).
2.  Create a new environment in mamba/conda by running `conda create -n phylogenize`
3.  Activate your new environment with `conda activate phylogenize`
4.  Install the dependencies with the bioconda and conda-forge channels as shown below

```         
mamba install -y bioconda::phylogenize
```
If you are running phylogenize2 and plan to use abundance phenotype calculations. The conda version comes with ancombc2 preinstalled. To use maaslin2, you will have to install that separately. 

Additionally, you should install these packages to ensure a smooth workflow for abundance runs:
```
mamba install -c bioconda \
  bioconductor-mia \
  bioconductor-phyloseq \
  bioconductor-microbiome
```

4.  Open R and then run `library("phylogenize")`. You should be all set to run phylogenize!

#### Locally - Rstudio

After creating a `phylogenize` environment with conda using `conda create -n phylogenize` and installing phylogenize `conda install bioconda::phylogenize`, to use Rstudio run `conda install r::rstudio`. Then you can activate it by typing `rstudio` in your terminal. This will launch an Rstudio IDE. There, if you haven't already, you can run followed by `library("phylogenize")`.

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

### Installing Phylogenize2 package for use on AWS

We recommend you install Phylogenize2 in a conda environment as above. However, because the default Amazon images are meant for headless operation they are missing some tools to deal with fonts that Phylogenize2 uses to generate its plots. You can install those as follows:

```         
conda install -c conda-forge xorg-libxt
sudo apt install zlib
sudo apt show zlib1g
sudo apt install fontconfig
```

## Selecting a database

We have several premade databases that you can select from depending on what is expected to match your host's system. If you are unsure what database to use, then we recommend using GTDB as the default.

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

Databases can be downloaded manually and decompressed from our Zenodo pages in the table above. All the database files must be placed into a directory called `package/inst/extdata/`. Older database versions can also be located on the Zenodo in the phylogenize community. 

### Making Your Own Database
We recommend using MGnify's v3.0.0 pipeline [here](https://github.com/EBI-Metagenomics/genomes-catalogue-pipeline/releases/tag/v3.0.0) for processing raw files into workable databases. If the files follow standard MGnify format, then they will work in our custom workflow. After you have run their pipeline - a custom database can be generated using our snakemake workflow [here](https://github.com/pbradleylab/phylogenize-db-prep). 

If you generate your own database files, Phylogenize2 needs a `databases.csv` file in the same directory as those files. This file is an index: each row describes one available database, and each column points Phylogenize2 to one file needed for that database. The `database` value is the name users pass to `db`, and the file path values are interpreted relative to `data_dir`.

The required columns are:

| Column | Contents |
|--------|----------|
| `database` | Short database name, for example `human-gut` or `my-custom-db`. This must match the `db` option. |
| `genes` | RDS file containing the gene presence/absence database. |
| `trees` | RDS file containing the phylogenetic trees. |
| `taxonomy` | CSV file containing taxonomy annotations. It must include `cluster`, `species`, `genus`, `family`, `order`, `class`, and `phylum` columns. |
| `functions` | RDS file containing gene-to-function annotations. |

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

Finally, you will want to make the taxon names from Bracken match the IDs in Phylogenize2. You can check this by seeing if the sampleid column's values match the values in the selected databases `cluster` column in the taxonomy file (i.e mouse-gut-taxonomy.csv). Additionally, you may wish to merge any technical replicates for the same biological sample (as these will lead to overconfident predictions). There is a script to perform this under `shotgun_kraken2_example` called `parse_bracken.R`. You can run this script as follows:

```
Rscript parse_bracken.R -t [path to taxonomy file] -i [path to bracken output files] -o [path to output tab-separated file] -m [path to metadata file]
```

The command-line parser uses base R. Run `Rscript parse_bracken.R --help` for all options.

The last option (`-m`) is optional, but allows you to provide a tab-separated file with "sample" and "run" columns that will merge any runs belonging to the same sample. The taxonomy file provided should be the one in the Phylogenize2 database that you are using (e.g. `mouse-gut-taxonomy.csv`). (If you are having trouble finding the path where a database was installed, try looking under the directory where Phylogenize2 was installed, which you should be able to see by running `system.file(package="phylogenize")` in R.)

## Running Phylogenize2

Congratulations! Phylogenize2 should now be installed.

### Running Phylogenize2 using the R interface

Most users should start with the `phylogenize()` function. It runs the full workflow: reading the abundance and metadata files, calculating microbial phenotypes, testing genes for association with those phenotypes, running enrichment tests, saving an RDS object with the complete results, and rendering an HTML report.

Before running, decide:

1. Which database matches your taxa, for example `human-gut`, `mouse-gut`, `marine`, or `gtdb`.
2. Which phenotype you want to test:
   - `prevalence`: whether taxa are present in `which_envir`.
   - `specificity`: whether taxa are specific to `which_envir` compared with other environments.
   - `abundance`: differential abundance across groups or along a continuous variable.
   - `provided`: a phenotype table you calculated elsewhere.
3. Which taxonomic level to run, usually `family` for a first pass.
4. Which metadata columns contain sample IDs, environment/group labels, and dataset labels.

The abundance table should have taxa as rows and samples as columns. The first column should contain taxon IDs matching the selected database. The metadata table should have one row per sample and must include the columns named by `sample_column`, `env_column`, and `dset_column`. If all samples come from one study or batch, set `single_dset=TRUE` and you do not need a real dataset column.

Compared to some R packages, passing options to Phylogenize2 works a little differently under the hood. `phylogenize()` and related functions read global options that can be set with `pz.options()` or overridden directly as extra arguments. For a one-off run, passing options directly to `phylogenize()` is usually clearest. To see every available option, run `?pz.options` in R.

#### Minimal tabular run

This is a good first run for shotgun data that has already been mapped to species IDs in the selected Phylogenize2 database:

```r
library(phylogenize)

results <- phylogenize(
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

Install the optional ALDEx3 dependency in the R environment you use for
Phylogenize:

```r
install.packages("ALDEx3")  # version 1.4.0 or later
```

Use raw integer counts for ALDEx3. Set `aldex3_scale` to `"tss"` (the default),
`"clr"`, or the name of a numeric metadata column containing measured sample
abundances, such as microbial loads from qPCR or flow cytometry:

```r
results <- phylogenize(
  abundance_file = "data/counts.tsv",
  metadata_file = "data/metadata.tsv",  # includes a microbial_load column
  input_format = "tabular",
  db = "human-gut",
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
  out_dir = "output/aldex3_abundance"
)
```

Supply measured scales as **positive values in their original units**, not
log-transformed values. They are converted to log2 internally and aligned to
the samples retained in the analysis. Alternatively, pass a numeric vector
named by sample ID, for example
`aldex3_scale = setNames(metadata$microbial_load, metadata$sample)`. Unnamed
vectors, missing retained-sample scales, and nonpositive values are rejected.

`aldex3_gamma` controls scale uncertainty in log2 SD units. For TSS/CLR it
applies to scale-model coefficients; for supplied measurements it sets each
sample's independent measurement uncertainty. Set it to `0` to fix the scale
assumption or supplied measurements; read-sampling uncertainty remains.
`aldex3_nsample` controls the Monte Carlo draws (default 2000). These controls
follow the [ALDEx3 scale models](https://cran.r-project.org/web/packages/ALDEx3/ALDEx3.pdf).

ALDEx3 estimates pass through the same adaptive shrinkage and gene-association
workflow as the other abundance methods. Phylogenize carries both within-fit
variance and variation across Monte Carlo draws into the shrinkage step using
a normal approximation with matching mean and total variance.

#### BIOM input

If your abundance and sample metadata are in one BIOM file, switch `input_format` and provide `biom_file`:

```r
results <- phylogenize(
  biom_file = "data/table-with-metadata.biom",
  input_format = "biom",
  db = "gtdb",
  taxon_level = "family",
  which_phenotype = "prevalence",
  which_envir = "soil",
  sample_column = "sample",
  env_column = "habitat",
  single_dset = TRUE,
  out_dir = "output/biom_run"
)
```

If the BIOM file contains only the abundance matrix and your metadata are in a separate TSV file, also set `separate_metadata=TRUE` and `metadata_file="data/metadata.tsv"`.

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

The main report contains global summaries, heat maps, enrichment results, and
the `gene-pd.csv` export. Double-ring gene profiles are generated separately from
the same saved core object, without rerunning association tests:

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

| Option | Typical value | Description |
|----|----|----|
| `abundance_file` | `"data/abundance.tsv"` | Taxon-by-sample abundance table for tabular input. |
| `metadata_file` | `"data/metadata.tsv"` | Sample metadata table. |
| `biom_file` | `"data/table.biom"` | BIOM file, if using `input_format="biom"`. |
| `input_format` | `"tabular"` | Either `"tabular"` or `"biom"`. |
| `separate_metadata` | `FALSE` | For BIOM input, set to `TRUE` when metadata are in a separate tabular file. |
| `db` | `"human-gut"` | Database to use. Choose one matching your taxon IDs. |
| `data_dir` | package extdata directory | Directory containing `databases.csv` and database files. Set this for custom database locations. |
| `taxon_level` | `"family"` | Taxonomic level to test: `"phylum"`, `"class"`, `"order"`, `"family"`, or `"genus"`. |
| `which_phenotype` | `"prevalence"` | Phenotype to calculate: `"prevalence"`, `"specificity"`, `"abundance"`, or `"provided"`. |
| `which_envir` | `"case"` | Focal environment/group. Must match a value in `env_column`. |
| `sample_column` | `"sample"` | Metadata column containing sample IDs. |
| `env_column` | `"status"` | Metadata column containing environment, group, or numeric phenotype values. |
| `dset_column` | `"study"` | Metadata column containing study/batch labels. |
| `single_dset` | `TRUE` | Use when all samples are from one dataset and no dataset column is needed. |
| `assume_below_LOD` | `FALSE` | For prevalence, set to `TRUE` to treat taxa absent from the abundance table as zero-prevalence instead of dropping them. This can retain more taxa/genes and make association testing much slower; keep `FALSE` when nondetection should be treated as unknown. |
| `quantile_normalize` | `FALSE` | Quantile-normalize the calculated phenotype before association testing. |
| `phenotype_file` | `"phenotype.tsv"` | Input phenotype table when `which_phenotype="provided"`. |
| `prior_type` | `"uninformative"` | Prior source for specificity. Use `"file"` with `prior_file` for a supplied prior table. |
| `prior_file` | `"priors.tsv"` | Prior file used when `prior_type="file"`. |
| `categorical` | `TRUE` | For abundance/correlation-style analyses, whether `env_column` should be treated as categorical rather than numeric. |
| `diff_abund_method` | `"ANCOMBC2"` | Differential abundance method for `which_phenotype="abundance"`: `"ANCOMBC2"`, `"Maaslin2"`, or `"ALDEx3"`. |
| `aldex3_scale` | `"tss"` | ALDEx3 scale input: `"tss"`, `"clr"`, a metadata column of positive measured sample abundances, or a positive numeric vector named by sample ID. |
| `aldex3_gamma` | `0.5` | ALDEx3 scale uncertainty SD in log2 units; use `0` for fixed scales. |
| `aldex3_nsample` | `2000` | Number of ALDEx3 Monte Carlo draws (at least 2). |
| `core_method` | `"permutrate-rlm"` | Association method. Options include `"permutrate-rlm"`, `"permutrate-lm"`, `"permulate-rlm"`, `"permulate-lm"`, `"phylolm"`, `"lm"`, and `"POMS"`. |
| `fdr_method` | `"BH"` | Multiple-testing correction method: `"BH"`, `"BY"`, or `"qvalue"`. |
| `meas_err` | `TRUE` | Estimate measurement error in phylogenetic linear models when applicable. |
| `minimum` | `3` | Minimum number of present and absent observations required for a gene to be tested or retained. |
| `gene_min_frac` | `0.5` | For fractional gene matrices, value above which a gene is treated as present. |
| `min_fx` | `0` | Minimum effect size used by the non-equivalence filter for significant hits. |
| `pctmin` | `0.025` | Minimum fraction of a tree's tips that must be observed or retained for that taxon to be tested. |
| `treemin` | `10` | Minimum number of retained tips required for a taxon/tree to be tested. |
| `only_specific_taxa` | `NULL` | Optional character vector limiting association tests to named taxa. |
| `ncl` | `4` | Number of worker processes. Increase when running on a machine or cluster node with more cores. |
| `out_dir` | `"output/my_run"` | Output directory. |
| `output_file` | `"phylogenize-report.html"` | Report file name. |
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
| `which_16s_method` | `"appspam"` | 16S mapping method: `"vsearch"`, `"appspam"`, or `"jplace"`. |
| `vsearch_16sfile` | `"16s_gtdb.frn"` | Reference 16S FASTA file used by `vsearch`. |
| `vsearch_cutoff` | `0.985` | Percent-identity cutoff for assigning denoised sequences with `vsearch`. |
| `vsearch_dir` | `""` | Directory containing the `vsearch` binary. |
| `named_asv_file` | `"input_seqs.txt"` | Temporary/input sequence file name for 16S mapping. |
| `vsearch_outfile` | `"output_assignments.txt"` | Output assignment file name from `vsearch`. |
| `appspam_path` | `"/usr/local/bin/appspam"` | Path to the App-SpaM executable. |
| `aln_path_16s` | `""` | Multiple alignment used for 16S phylogenetic placement. |
| `tree_path_16s` | `""` | Tree used for 16S phylogenetic placement. |
| `jplace_file` | `""` | Existing `.jplace` file when `which_16s_method="jplace"`. |
| `min_frac_16s` | `0.8` | Minimum fraction of 16S assignments that must agree to keep an ASV assignment. |
| `prev_color_high` | `"orange2"` | High-prevalence color in report plots. |
| `prev_color_low` | `"black"` | Low-prevalence color in report plots. |
| `spec_color_high` | `"tomato"` | High-specificity color in report plots. |
| `spec_color_mid` | `"gray80"` | Midpoint color for specificity plots. |
| `spec_color_low` | `"slateblue"` | Low-specificity color in report plots. |
| `gene_color_present` | `"coral"` | Color for present genes in report gene plots. |
| `gene_color_absent` | `"white"` | Color for absent genes in report gene plots. |

#### Troubleshooting first runs

- If no samples match between metadata and the abundance matrix, check `sample_column`, abundance table column names, and whitespace in sample IDs.
- If no taxa are retained, confirm that `db` matches the taxon IDs in your abundance table.
- If an environment is not found, check that `which_envir` exactly matches a value in `env_column`.
- If you have only one dataset, set `single_dset=TRUE`.
- If report rendering is slow or memory-intensive, set `skip_graphs=TRUE` for a lighter report.
- We recommend family level (taxon_level="family") as an initial analysis scope because it offers a practical balance between informative variation and biological comparability. Genus-level analyses may contain too few observed species, or too little variation in gene content, to support association testing. Expanding to a family may provide additional comparisons, while keeping the analysis focused on relatively closely related organisms. At broader levels, such as class or phylum, the analysis includes more distant lineages that may occupy different ecological niches or use different genetic mechanisms to respond to the same environment. Divergent homologs may also fall into separate clusters under our 50% amino acid identity clustering scheme; thus, adding more species does not necessarily add informative comparisons for a particular gene–environment relationship. The family level, therefore, can be a practical starting point rather than an established optimum for every dataset. Please consider if the selected group contains sufficient observed species and gene-content variation distributed across the phylogenetic tree. For key findings, compare neighboring ranks—such as genus and order—where the data permit, keeping the database, gene representation, and analysis settings consistent. Consider effect direction and magnitude alongside significance. An association that remains significant in a broader group may still obtain most of its support from one constituent lineage.

## Acknowledgements

-   Principal investigator: [Patrick H. Bradley](https://bradleylab.science)
-   Development: Kathryn Kananen, Nia Tran, [Patrick H. Bradley](https://bradleylab.science)
-   Funding:
    -   Startup funds from The Ohio State University
    -   National Institutes of Health, NIGMS R35GM151155

## Contact

If you have questions or comments, please contact [support\@phylogenize.org](mailto:support@phylogenize.org). If Phylogenize2 is giving you an error, please also feel free to file a bug using our [issue tracker](https://bitbucket.org/pbradz/phylogenize/issues?status=new&status=open). Thanks for your feedback!

## Citations
1. Daan R Speth, Nick Pullen, Samuel T N Aroney, Benjamin L Coltman, Jay Osvatic, Ben J Woodcroft, Thomas Rattei, Michael Wagner, GlobDB: a comprehensive species-dereplicated microbial genome resource, Bioinformatics Advances, Volume 5, Issue 1, 2025, vbaf280, https://doi.org/10.1093/bioadv/vbaf280
