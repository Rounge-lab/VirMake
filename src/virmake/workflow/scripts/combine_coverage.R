#!/usr/bin/env Rscript

# env ---------------------------------------------------------------------
# Inputs are expanded in declared sample order by mapping.smk.
sample_ids <- unlist(
  snakemake@params[["sample_ids"]],
  use.names = FALSE
)
coverage_files <- unlist(
  snakemake@input[["covstats"]],
  use.names = FALSE
)
binned_files <- unlist(
  snakemake@input[["binned_coverage"]],
  use.names = FALSE
)

cohort_state_file <- snakemake@input[["cohort_state"]]
cohort_state <- jsonlite::read_json(
  cohort_state_file,
  simplifyVector = FALSE
)

genome_count <- cohort_state[["genome_count"]]
state <- cohort_state[["state"]]

if (
  !identical(cohort_state[["schema_version"]], "1.0") ||
  length(genome_count) != 1L ||
  !is.numeric(genome_count) ||
  is.na(genome_count) ||
  !is.finite(genome_count) ||
  genome_count < 0 ||
  genome_count != floor(genome_count) ||
  !identical(
    state,
    if (genome_count == 0) "empty" else "nonempty"
  )
) {
  stop("Invalid selected-vOTU cohort state")
}

empty_reference <- identical(state, "empty")

if (
  length(sample_ids) == 0L ||
  anyNA(sample_ids) ||
  any(!nzchar(trimws(sample_ids))) ||
  anyDuplicated(sample_ids) > 0L ||
  "vOTU" %in% sample_ids
) {
  stop("Coverage aggregation requires unique declared mapping samples")
}

expected_input_count <- if (empty_reference) 0L else length(sample_ids)

if (
  length(coverage_files) != expected_input_count ||
  length(binned_files) != expected_input_count
) {
  stop(
    "Coverage input counts disagree with selected-vOTU cohort state"
  )
}

# Load only packages used by aggregation, after cheap input validation.
# jsonlite is loaded through its namespace when reading cohort state.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
})

# Check subprocess failures explicitly. system2 arguments must be quoted.
run_publisher <- function(arguments) {
  python <- Sys.which("python")
  if (!nzchar(python)) {
    stop("Mapping publication requires Python in the execution environment")
  }

  messages <- system2(
    python,
    args = vapply(
      c(snakemake@input[["publisher"]], arguments),
      shQuote,
      character(1)
    ),
    stdout = TRUE,
    stderr = TRUE
  )

  cat(
    paste(messages, collapse = "\n"),
    "\n",
    file = snakemake@log[[1]],
    append = TRUE,
    sep = ""
  )

  status <- attr(messages, "status")
  if (!is.null(status) && status != 0L) {
    stop("Mapping publisher failed; see ", snakemake@log[[1]])
  }
}

require_columns <- function(table, required, source) {
  missing <- setdiff(required, names(table))
  if (length(missing) > 0L) {
    stop(
      source, ": missing required columns: ",
      paste(missing, collapse = ", ")
    )
  }
}

validate_features <- function(table, source) {
  if (anyNA(table$vOTU) || any(!nzchar(trimws(table$vOTU)))) {
    stop(source, ": empty feature identifier")
  }
}

workdir <- snakemake@params[["workdir"]]
destinations <- c(
  snakemake@output[["covstats"]],
  snakemake@output[["mapped_reads"]],
  snakemake@output[["rel_abundance"]],
  snakemake@output[["evidence"]]
)

dir.create(
  dirname(snakemake@log[[1]]),
  recursive = TRUE,
  showWarnings = FALSE
)
cat("", file = snakemake@log[[1]])

run_publisher(c(
  "prepare",
  "--workdir", workdir,
  as.vector(rbind(
    rep("--destination", length(destinations)),
    destinations
  )),
  "--protected-input",
  cohort_state_file,
  coverage_files,
  binned_files
))

# No failure cleanup: owned scratch remains available for diagnosis.
if (empty_reference) {
  # Workflow-owned empty contract tables.
  # No index, mapping, pileup, or coverage measurements are fabricated.
  cov_stats <- tibble(
    sample_id = character(),
    vOTU = character(),
    Avg_fold = double(),
    Length = double(),
    Ref_GC = double(),
    Covered_percent = double(),
    Covered_bases = double(),
    Plus_reads = double(),
    Minus_reads = double(),
    Read_GC = double(),
    Median_fold = double(),
    Std_Dev = double(),
    median_binned = double()
  )

  empty_matrix <- function(sample_ids) {
    columns <- c(
      list(vOTU = character()),
      setNames(
        lapply(sample_ids, function(sample_id) double()),
        sample_ids
      )
    )
    tibble::as_tibble(columns, .name_repair = "check_unique")
  }

  mapped_reads <- empty_matrix(sample_ids)
  rel_abundance <- empty_matrix(sample_ids)
} else {

cov_stats <-
  Map(function(covstats, sample_id) {
    table <- read_tsv(covstats, show_col_types = FALSE) %>%
      rename(vOTU = 1)

    require_columns(
      table,
      c("vOTU", "Covered_percent", "Plus_reads", "Minus_reads"),
      covstats
    )
    validate_features(table, covstats)

    table %>%
      mutate(sample_id = .env$sample_id)
  }, coverage_files, sample_ids) %>%
  bind_rows() %>%
  select(sample_id, everything())

if (
  anyDuplicated(
    as.data.frame(cov_stats[c("sample_id", "vOTU")])
  ) > 0L
) {
  stop("Duplicate sample_id/vOTU coverage records")
}

binned_rows <-
  Map(function(covstats, sample_id) {
    table <- read_tsv(
      covstats,
      show_col_types = FALSE,
      skip = 2
    ) %>%
      rename(vOTU = 1)

    require_columns(table, c("vOTU", "Cov"), covstats)
    validate_features(table, covstats)

    table %>%
      mutate(sample_id = .env$sample_id)
  }, binned_files, sample_ids) %>%
  bind_rows()

unknown_features <- anti_join(
  distinct(binned_rows, sample_id, vOTU),
  distinct(cov_stats, sample_id, vOTU),
  by = c("sample_id", "vOTU")
)

if (nrow(unknown_features) > 0L) {
  stop("Binned coverage contains an unknown sample_id/vOTU feature")
}

# Missing bins remain allowed; the left join preserves unavailable medians.
binned_stats <-
  binned_rows %>%
  group_by(sample_id, vOTU) %>%
  summarize(median_binned = median(Cov)) %>%
  ungroup()

cov_stats <-
  cov_stats %>%
  left_join(binned_stats, by = c("sample_id", "vOTU"))

mapped_reads <-
  cov_stats %>%
  mutate(filtered_reads = case_when(
    Covered_percent < as.double(snakemake@params[["min_coverage"]]) ~ 0,
    Covered_percent >= as.double(snakemake@params[["min_coverage"]]) ~
      Plus_reads + Minus_reads
  )) %>%
  select(sample_id, vOTU, filtered_reads) %>%
  pivot_wider(names_from = sample_id, values_from = filtered_reads)

rel_abundance <-
  cov_stats %>%
  mutate(filtered_median_binned = case_when(
    Covered_percent < as.double(snakemake@params[["min_coverage"]]) ~ 0,
    Covered_percent >= as.double(snakemake@params[["min_coverage"]]) ~
      median_binned
  )) %>%
  group_by(sample_id) %>%
  mutate(
    rel_median = round(
      filtered_median_binned / sum(filtered_median_binned),
      5
    )
  ) %>%
  ungroup() %>%
  select(sample_id, vOTU, rel_median) %>%
  pivot_wider(names_from = sample_id, values_from = rel_median)
}

sources <- file.path(
  workdir,
  c(
    "covstats.tsv",
    "mapped_reads_table.tsv",
    "rel_abundance_table.tsv",
    "combine_coverage.json"
  )
)

# Construct all tables before writing any publication sources.
write_tsv(cov_stats, sources[[1]])
write_tsv(mapped_reads, sources[[2]])
write_tsv(rel_abundance, sources[[3]])

packages <- c(
  "dplyr",
  "readr",
  "tidyr",
  "tibble",
  "jsonlite"
)
package_versions <- setNames(
  lapply(packages, function(package) {
    as.character(packageVersion(package))
  }),
  packages
)

evidence <- list(
  schema_version = "1.0",
  status = if (empty_reference) "skipped_empty" else "completed",
  reason = if (empty_reference) "empty_votu_reference" else NULL,
  tools = list(
    R = list(
      name = "R",
      version = as.character(getRversion()),
      version_output = R.version.string
    ),
    packages = package_versions
  ),
  inputs = list(
    sample_ids = unname(as.list(sample_ids)),
    covstats = unname(as.list(coverage_files)),
    binned_coverage = unname(as.list(binned_files)),
    cohort_state = cohort_state_file,
    genome_count = genome_count
  ),
  parameters = list(
    min_coverage = as.double(snakemake@params[["min_coverage"]])
  ),
  calculation = list(
    breadth_filter = "Covered_percent >= min_coverage",
    mapped_reads = "Plus_reads + Minus_reads after breadth filtering",
    binned_statistic = "median(Cov) per sample_id/vOTU",
    denominator =
      "sum_of_breadth_filtered_median_binned_coverage_over_votu_reference",
    denominator_na_rm = FALSE,
    rounding_digits = 5L,
    missing_bins = "preserved as unavailable by left join",
    zero_denominator = "unavailable; not replaced with zero"
  ),
  empty_reference_policy = list(
    tables = "header-only; declared sample columns preserved",
    measurements = "none fabricated",
    coverage_calculation = "not executed"
  )
)

jsonlite::write_json(
  evidence,
  sources[[4]],
  auto_unbox = TRUE,
  pretty = TRUE,
  na = "null"
)

# Stage every source before replacing any final destination.
# Successful publication removes scratch; failures retain it.
run_publisher(c(
  "publish",
  "--workdir", workdir,
  as.vector(rbind(
    rep("--pair", length(sources)),
    sources,
    destinations
  ))
))
