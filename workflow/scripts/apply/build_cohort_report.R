#!/usr/bin/env Rscript

# Snakemake adapter for cohort-level candidate/control reporting.

suppressPackageStartupMessages(library(data.table))
if (exists("snakemake", inherits = FALSE)) {
  source(file.path(snakemake@scriptdir, "..", "..", "shared", "bootstrap.R"))
}
options(scipen = 999)


workflow_config <- function() {
  list(
    candidates = as.character(snakemake@input[["candidates"]]),
    evidence = as.character(snakemake@input[["evidence"]]),
    controls = snakemake@input[["controls"]],
    partition_statuses = snakemake@input[["partition_statuses"]],
    output_candidates = snakemake@output[["candidates"]],
    output_summary = snakemake@output[["summary"]],
    output_report_metadata = snakemake@output[["report_metadata"]],
    output_aggregation_diagnostics = snakemake@output[["aggregation_diagnostics"]],
    output_partition_summaries = as.character(snakemake@output[["partition_summaries"]]),
    partition_ids = as.character(snakemake@params[["partition_ids"]]),
    affected_pids = as.character(snakemake@params[["affected_pids"]]),
    affected_sexes = as.character(snakemake@params[["affected_sexes"]]),
    partition_weights = snakemake@params[["partition_weights"]],
    input_cap = snakemake@params[["acat_input_cap"]],
    threads = snakemake@threads
  )
}


if (exists("snakemake", inherits = FALSE)) {
  config <- workflow_config()
  candidates <- data.table::rbindlist(lapply(config$candidates, read_tsv), use.names = TRUE, fill = TRUE)
  triaged <- validate_candidates(candidates, read_controls(config$controls))$detail
  reports <- partitioned_cohort_reports(
    triaged, config$partition_ids,
    available_evidence = config$evidence,
    affected_pids = config$affected_pids,
    affected_sexes = config$affected_sexes,
    partition_statuses = config$partition_statuses,
    partition_weights = config$partition_weights,
    input_cap = config$input_cap
  )
  write_tsv(triaged, config$output_candidates, threads = config$threads)
  write_tsv(reports$main, config$output_summary, threads = config$threads)
  write_tsv(
    reports$aggregation_diagnostics, config$output_aggregation_diagnostics,
    threads = config$threads
  )
  for (i in seq_along(config$partition_ids)) {
    write_tsv(
      reports$partitions[[i]], config$output_partition_summaries[[i]],
      threads = config$threads
    )
  }
  metadata <- list(
    schema_version = 1L,
    score_direction = "smaller_PSAP_is_stronger",
    partition_ids = as.list(config$partition_ids),
    aggregation_method = "ACAT",
    aggregation_weights = "equal_among_contributing_partitions",
    availability_policy = "compatible_evidence_universe_v1",
    aggregation_input_policy = "raw_survival_v1",
    aggregation_policy_status = "pending_real_bundle_endpoint_calibration",
    aggregation_policy_note = paste(
      "Raw and mid-p ACAT diagnostics are emitted; production upper-tail policy",
      "remains unselected until real-bundle calibration is recorded."
    ),
    json_numeric_serialization = "jsonlite_digits_17_fallback_for_interior_probability_round_trip",
    endpoint_diagnostics = "endpoint_diagnostics.tsv.gz",
    aggregation_diagnostics = "aggregation_diagnostics.tsv.gz",
    zero_precedence = "validated_raw_zero_returns_zero_before_endpoint_handling",
    upper_tail_policy = "diagnostic_upper_endpoint_unresolved",
    endpoint_statuses = list(
      zero = c("zero_partition_psap", "zero_and_one_partition_psap"),
      one = c("single_partition_one", "upper_endpoint_unresolved")
    ),
    near_one_thresholds = c(0.99, 0.999999, 0.999999999),
    output_counts = list(
      main_rows = nrow(reports$main),
      partition_rows = vapply(reports$partitions, nrow, integer(1))
    )
  )
  if (!is.null(config$partition_weights)) {
    metadata <- utils::modifyList(metadata, list(
      aggregation_method = "weighted_ACAT",
      aggregation_weights = "fixed_among_eligible_partitions",
      aggregation_partition_weights = stats::setNames(
        as.list(config$partition_weights), config$partition_ids
      ),
      aggregation_input_policy = "raw_survival_capped_v1",
      aggregation_input_cap = config$input_cap,
      aggregation_policy_status = "configured",
      aggregation_policy_note = paste(
        "Weights and input cap come from report.partition_aggregation. A partition",
        "without a compatible variant keeps its weight if the unit has a null for it.",
        "aggregation_diagnostics holds the equal-weight ACAT values for comparison."
      ),
      upper_tail_policy = "inputs_capped",
      endpoint_statuses = list(
        zero = c("zero_partition_psap", "zero_and_one_partition_psap"),
        one = "single_partition_one"
      )
    ))
  }
  jsonlite::write_json(
    metadata, config$output_report_metadata,
    auto_unbox = TRUE, digits = I(17), na = "null", pretty = TRUE
  )
}
