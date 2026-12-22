#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", args[grepl("^--file=", args)])))
repo_dir <- normalizePath(file.path(test_dir, ".."))
source(file.path(repo_dir, "workflow", "lib", "r", "common.R"))
source(file.path(repo_dir, "workflow", "lib", "r", "model_catalog.R"))
PSAP_MODEL_CATALOG <- read_model_catalog(file.path(repo_dir, "workflow", "model_catalog.json"))
source(file.path(repo_dir, "workflow", "lib", "r", "acat.R"))
source(file.path(repo_dir, "workflow", "lib", "r", "table_contracts.R"))
source(file.path(repo_dir, "workflow", "lib", "r", "disease_models.R"))
source(file.path(repo_dir, "workflow", "lib", "r", "cohort_reporting.R"))
source(file.path(repo_dir, "workflow", "lib", "r", "partition_reporting.R"))

scored <- data.table::data.table(
  pid = c("P1", "P1", "P1"), unit = "G", model = "DOM-het",
  partition_id = c("cds", "cds", "intronic"), PSAP = c(0.1, 0.02, 0.3)
)
partitions <- partition_best_psaps(scored)
stopifnot(partitions[partition_id == "cds", PSAP] == 0.02)
omnibus <- omnibus_partition_psaps(partitions, c("cds", "intronic"))
stopifnot(omnibus$contributing_partition_count == 2L)
stopifnot(identical(omnibus$aggregation_status, "ok"))
stopifnot(grepl('^\\["cds","intronic"\\]$', omnibus$contributing_partitions_json))

candidates <- data.table::data.table(
  candidate_id = c("P1:DOM:001", "P1:DOM:002"), pid = "P1", phenotype = "affected", sex = 2,
  unit = "G", partition_id = c("cds", "intronic"), model = "DOM-het",
  variant_key = c("1:10_A>T", "1:20_A>G"), PSAP = c(0.02, 0.3),
  selected_score_bin = c(400L, 600L), next_PSAP = c(0.01, 0.2),
  validation = "no_controls", control_count = 0L, control_pids = NA_character_
)
reports <- partitioned_cohort_reports(candidates, c("cds", "intronic"))
stopifnot(nrow(reports$main) == 1L, reports$main$contributing_partition_count == 2L)
stopifnot(identical(reports$main$aggregation_status, "ok"))
stopifnot(all(reports$detail$status == "scored"))
partition_values <- jsonlite::fromJSON(reports$main$partition_psaps_json[[1L]], simplifyVector = FALSE)
stopifnot(identical(partition_values[[1L]]$partition_id, "cds"))
stopifnot(isTRUE(all.equal(partition_values[[1L]]$psap, 0.02, tolerance = 0)))
stopifnot(identical(reports$main$aggregation_method, "ACAT"))
stopifnot(identical(reports$main$aggregation_input_policy, "raw_survival_v1"))

# An exact zero decides the omnibus value and combines no inputs.
zero <- data.table::copy(candidates)[partition_id == "cds", PSAP := 0]
zero_report <- partitioned_cohort_reports(zero, c("cds", "intronic"))$main
stopifnot(zero_report$PSAP == 0, zero_report$aggregation_status == "zero_partition_psap")
stopifnot(zero_report$aggregation_inputs_json == "[]")

# Weighted ACAT: a gene pays for each partition with a null, used or not.
statuses <- tempfile(fileext = ".tsv")
write_statuses <- function(regulatory) {
  writeLines(c(
    "testing_unit_id\tpartition_id\tstatus\tfailed_roles_json",
    paste("G", c("cds", "intronic"), "eligible", "[]", sep = "\t"),
    if (regulatory) "G\tregulatory\teligible\t[]"
  ), statuses)
}
ids <- c("cds", "intronic", "regulatory")
report <- function(rows, ...) {
  partitioned_cohort_reports(rows, ids, partition_statuses = statuses, ...)
}
weighted <- function(rows) report(rows, partition_weights = c(0.8, 0.1, 0.1), input_cap = 0.99)
cauchy <- function(p, w, total) 0.5 - atan(sum(w / tan(pi * p)) / total) / pi
close <- function(a, b) isTRUE(all.equal(a, b, tolerance = 1e-12))
write_statuses(TRUE)
result <- weighted(candidates)
stopifnot(close(result$main$PSAP, cauchy(c(0.02, 0.3), c(0.8, 0.1), 1)))
stopifnot(identical(result$main$aggregation_method, "weighted_ACAT"))
stopifnot(identical(result$main$aggregation_input_policy, "raw_survival_capped_v1"))
stopifnot(result$main$eligible_partition_count == 3L, result$main$contributing_partition_count == 2L)
stopifnot(close(weighted(candidates[partition_id == "intronic"])$main$PSAP, cauchy(0.3, 0.1, 1)))
# The diagnostics keep the equal-weight value, and equal weights are the default.
plain <- report(candidates)
stopifnot(identical(result$aggregation_diagnostics, plain$aggregation_diagnostics))
stopifnot(identical(plain$main$PSAP, reports$main$PSAP))
write_statuses(FALSE)
stopifnot(close(weighted(candidates)$main$PSAP, cauchy(c(0.02, 0.3), c(0.8, 0.1), 0.9)))
stopifnot(inherits(try(report(candidates, partition_weights = c(1, 1), input_cap = 0.99), silent = TRUE), "try-error"))

# Variants tied for a partition's best PSAP are all listed. The highest score bin
# gives the next PSAP, and the controls of every tied variant count once.
tied <- data.table::data.table(
  candidate_id = paste0("P1:DOM:", 1:5), pid = "P1", phenotype = "affected", sex = 2, unit = "G",
  partition_id = c("cds", "cds", "cds", "intronic", "intronic"), model = "DOM-het",
  variant_key = c("1:30_A>T", "1:10_A>T", "1:20_A>T", "1:40_A>T", "1:50_A>T"),
  PSAP = c(0.02, 0.02, 0.5, 0.3, 0.4), selected_score_bin = c(400L, 401L, 90L, 60L, NA),
  next_PSAP = c(0.015, 0.01, 0.4, 0.2, 0.3), validation = c("ok", "control_match", "ok", "ok", "control_match"),
  control_count = c(0L, 2L, 0L, 0L, 1L), control_pids = c(NA, "C2,C1", NA, NA, "C9")
)
tied[1L, `:=`(validation = "control_match", control_count = 2L, control_pids = "C2,C3")]
write_statuses(TRUE)
tied_report <- report(tied)
cds <- tied_report$partitions[[1L]]
stopifnot(cds$selected_score_bin == 401L, cds$PSAP_next_bin == 0.01)
stopifnot(cds$compatible_variant_count == 3L, cds$top_variant_count == 2L)
stopifnot(cds$top_variant_keys_json == '["1:10_A>T","1:30_A>T"]')
stopifnot(cds$validation == "control_match", cds$control_count == 3L, cds$control_pids == '["C1","C2","C3"]')
# Only the best variants count, so the weaker intronic one neither matches a
# control nor needs a score bin. Nothing found gives empty arrays.
intronic <- tied_report$partitions[[2L]]
stopifnot(intronic$validation == "ok", intronic$control_count == 0L, intronic$control_pids == "[]")
regulatory <- tied_report$partitions[[3L]]
stopifnot(regulatory$status == "no_compatible_variant", regulatory$validation == "not_evaluated")
stopifnot(regulatory$top_variant_keys_json == "[]", regulatory$control_pids == "[]", is.na(regulatory$PSAP))
stopifnot(tied_report$main$validation == "control_match", tied_report$main$control_pids == '["C1","C2","C3"]')
unbinned <- data.table::copy(tied)[4L, selected_score_bin := NA]
stopifnot(inherits(try(report(unbinned), silent = TRUE), "try-error"))

# Names that need escaping stay valid JSON.
odd_names <- c("plain-1", 'quo"te', "back\\slash", "a/b", NA)
stopifnot(identical(
  jsonlite::fromJSON(paste0("[", paste(json_strings(odd_names), collapse = ","), "]")), odd_names
))

near_one <- 1 - .Machine$double.eps
round_trip <- jsonlite::fromJSON(json_partition_psaps("cds", matrix(near_one)), simplifyVector = FALSE)
stopifnot(identical(round_trip[[1L]]$psap, near_one))
message("Partition reporting tests passed")
