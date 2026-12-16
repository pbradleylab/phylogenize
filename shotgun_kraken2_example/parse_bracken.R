#!/usr/bin/env Rscript

### utilities

wide_to_mtx <- function(tbl) {
  mtx <- data.matrix(tbl[,-1])
  rownames(mtx) <- tbl[[1]]
  mtx
}

min_nonzero <- function(x) min(x[x>0])

### parse arguments

usage <- function() {
  cat(
    "Usage: Rscript parse_bracken.R -i DIR -t FILE -o FILE [options]\n\n",
    "Options:\n",
    "  -i, --input DIR          Directory containing .bracken output files (required).\n",
    "  -t, --taxonomy FILE      Phylogenize2 taxonomy CSV file (required).\n",
    "  -o, --output FILE        Output TSV count table (required).\n",
    "  -m, --metadata FILE      Optional TSV with 'run' and 'sample' columns;\n",
    "                           merge runs belonging to the same sample.\n",
    "  -u, --underscores BOOL   Replace underscores with spaces when matching\n",
    "                           species names (TRUE or FALSE; default: TRUE).\n",
    "  -h, --help               Show this help message.\n\n",
    "Options also accept --option=value.\n",
    sep=""
  )
}

parse_args <- function(args) {
  if (any(args %in% c("-h", "--help"))) {
    usage()
    quit(save="no", status=0)
  }
  aliases <- c(
    "-i"="input", "--input"="input",
    "-t"="taxonomy", "--taxonomy"="taxonomy",
    "-m"="metadata", "--metadata"="metadata",
    "-o"="output", "--output"="output",
    "-u"="underscores", "--underscores"="underscores"
  )
  opts <- list(underscores=TRUE)
  fail <- function(...) stop(..., "\nUse --help for usage.", call.=FALSE)
  i <- 1L
  while (i <= length(args)) {
    arg <- args[[i]]
    equals <- regexpr("=", arg, fixed=TRUE)[[1]]
    option <- if (equals > 0L) substr(arg, 1L, equals - 1L) else arg
    if (!(option %in% names(aliases))) {
      fail("Unknown option: ", option)
    }
    if (equals > 0L) {
      value <- substring(arg, equals + 1L)
    } else {
      if (i == length(args) || startsWith(args[[i + 1L]], "-")) {
        fail("Missing value for ", option)
      }
      i <- i + 1L
      value <- args[[i]]
    }
    key <- aliases[[option]]
    if (key == "underscores") {
      value <- as.logical(value)
      if (is.na(value)) fail(option, " must be TRUE or FALSE")
    } else if (key != "metadata" && !nzchar(value)) {
      fail("Missing value for ", option)
    }
    opts[[key]] <- value
    i <- i + 1L
  }
  required <- c("input", "taxonomy", "output")
  missing <- setdiff(required, names(opts))
  if (length(missing) > 0L) {
    fail("Missing required option(s): ", paste0("--", missing, collapse=", "))
  }
  opts
}

p <- parse_args(commandArgs(trailingOnly=TRUE))

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(purrr)
})

### script

# Read in and process raw data
message("Reading raw data...")

#me    taxonomy_id     taxonomy_lvl    kraken_assigned_reads   added_reads     new_est_reads   fraction_total_reads
#phocaeicola dorei       3484    S       1077476 187677  1265153 0.03612

bracken_files <- list.files(path = p$input, pattern = ".*bracken$")
if (length(bracken_files) <= 0) { stop("Error: bracken files not found") }

bracken_data <- map(bracken_files, ~ {
  read_tsv(file.path(p$input, .), col_types="cccdddd")
}, .progress=TRUE)

bracken_run_names <- gsub("\\.bracken", "", bracken_files)
bracken_data_newcol <- map2(bracken_data, bracken_run_names, ~ {
  mutate(.x, run = .y)
}, .progress=TRUE)
bracken_data_tidy <- bind_rows(bracken_data_newcol) %>% ungroup()

if (p$underscores) {
  bracken_data_tidy <- bracken_data_tidy %>%
    mutate(name = gsub("_", " ", name))
}

# Import species taxonomy from taxonomy.csv file
# Note that in the Kraken2 databases, species are named by the representative genome (the cluster ID in Phylogenize2) if they have no name of their own
message("Reading taxonomy data...")

taxonomy <- read_csv(p$taxonomy, col_types="c") %>%
  mutate(species_name = map2_chr(species, cluster, ~ {
    if (is.na(.x) || (.x == "")) {
      .y
    } else {
      if (p$underscores) gsub("_", " ", .x) else .x
    }  
  }))

# Show which names, if any, do not match

# message("Names found only in taxonomy file but not Bracken data: ")
# message(paste(setdiff(taxonomy$species_name, bracken_data_tidy$name %>% unique), sep=", ", collapse=", "))
warning("Names found only in Bracken data but not taxonomy file: ")
warning(paste(setdiff(bracken_data_tidy$name %>% unique, taxonomy$species_name), sep=", ", collapse=", "))

# Load in metadata, if provided

if (("metadata" %in% names(p)) && (!(is.na(p$metadata) || (p$metadata == "")))) {
  message("Reading metadata...")
  metadata <- read_tsv(p$metadata, col_types="c")
  bracken_data_tidy <- bracken_data_tidy %>% 
    inner_join(metadata, by = "run") %>%
    select(name, run, sample, new_est_reads) %>%
    group_by(name, sample) %>%
    summarize(total_reads = sum(new_est_reads), .groups="keep") %>% 
    ungroup() %>%
    rename(individual = sample)
} else {
  bracken_data_tidy <- bracken_data_tidy %>% rename(individual = run, total_reads = new_est_reads)
}

# Now pivot wider
message("Correcting species IDs and pivoting data to table...")

bracken_count_table <- bracken_data_tidy %>% 
  pivot_wider(
    names_from = individual,
    values_from = total_reads,
    id_cols = name,
    values_fill = 0
  ) %>%
  inner_join(., select(taxonomy, name=species_name, species_id=cluster), by="name") %>%
  select(-name) %>%
  relocate(species_id)

write_tsv(bracken_count_table, p$output)

