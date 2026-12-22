#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = FALSE)
script_arg <- args[grepl("^--file=", args)]
test_dir <- dirname(normalizePath(sub("^--file=", "", script_arg)))
repo_dir <- normalizePath(file.path(test_dir, ".."))

source(file.path(repo_dir, "workflow", "lib", "r", "common.R"))
source(file.path(repo_dir, "workflow", "lib", "r", "acat.R"))

expect_equal <- function(actual, expected, tolerance = 1e-12) {
  stopifnot(isTRUE(all.equal(actual, expected, tolerance = tolerance)))
}

expect_equal(acat_interior(c(0.5, 0.5)), 0.5)
expect_equal(acat_interior(c(0.25, 0.75)), 0.5)
expect_equal(acat_interior(rep(0.2, 3)), 0.2)
expect_equal(acat_interior(c(1e-6, 0.995)), 2.00040004708387e-6, tolerance = 1e-12)
stopifnot(acat_interior(c(1e-20, 0.5)) > 0, acat_interior(c(1e-20, 0.5)) < 1e-15)

combined <- combine_partition_psaps(c(0, 1, 1e-6))
expect_equal(combined$PSAP, 0)
stopifnot(identical(combined$aggregation_status, "zero_and_one_partition_psap"))
combined <- combine_partition_psaps(1)
expect_equal(combined$PSAP, 1)
stopifnot(identical(combined$aggregation_status, "single_partition_one"))
combined <- combine_partition_psaps(numeric())
stopifnot(is.na(combined$PSAP))
stopifnot(identical(combined$aggregation_status, "no_contributing_partitions"))
combined <- combine_partition_psaps(c(1e-6, 1 - 1e-9))
expect_equal(combined$PSAP, 0.999999997997998, tolerance = 1e-12)
combined <- combine_partition_psaps(c(1e-6, 1))
stopifnot(is.na(combined$PSAP))
stopifnot(identical(combined$aggregation_status, "upper_endpoint_unresolved"))
combined <- combine_partition_psaps(c(1, 1), c(0.995, 0.995), "mid_p")
stopifnot(identical(combined$aggregation_status, "mid_p_exact_one_adjusted"))

# Weighted ACAT ----------------------------------------------------------------------
cauchy <- function(p, w, total = sum(w)) 0.5 - atan(sum(w / tan(pi * p)) / total) / pi
weighted <- function(raw, w, unused = 0, cap = 0.99) combine_weighted_partition_psaps(raw, w, unused, cap)
p <- c(1e-3, 0.3, 0.8)
w <- c(0.8, 0.1, 0.1)
expect_equal(weighted(p, w)$PSAP, cauchy(p, w))
# Only ratios matter, and equal weights without unused partitions are plain ACAT.
expect_equal(weighted(p, 10 * w)$PSAP, weighted(p, w)$PSAP)
expect_equal(weighted(p, rep(1, 3))$PSAP, combine_partition_psaps(p)$PSAP)
# A lone partition pays for the unused weight: a tenth of the total costs tenfold.
expect_equal(weighted(1e-5, 0.1, 0.9)$PSAP, 1e-4, tolerance = 1e-6)
expect_equal(weighted(1e-5, 0.8, 0.2)$PSAP, 1.25e-5, tolerance = 1e-6)
# If it is the only one with a null, it keeps its value.
combined <- weighted(0.2, 0.1)
expect_equal(combined$PSAP, 0.2)
stopifnot(identical(combined$aggregation_status, "single_partition"))
expect_equal(weighted(1, 0.1)$PSAP, 1)
# The cap resolves a partition PSAP of one, and stops it cancelling a signal.
combined <- weighted(c(1e-6, 1), c(0.9, 0.1))
expect_equal(combined$PSAP, cauchy(c(1e-6, 0.99), c(0.9, 0.1)), tolerance = 1e-9)
stopifnot(identical(combined$aggregation_status, "ok"), identical(combined$aggregation_inputs, c(1e-6, 0.99)))
combined <- weighted(c(0, 1), c(0.9, 0.1))
expect_equal(combined$PSAP, 0)
stopifnot(identical(combined$aggregation_status, "zero_and_one_partition_psap"))
stopifnot(is.na(weighted(numeric(), numeric(), 1)$PSAP))
for (bad in list(
  quote(weighted(p, c(1, 1))), quote(weighted(p, c(1, 0, 1))), quote(weighted(p, w, -1)),
  quote(weighted(p, w, 0, 1)), quote(weighted(p, w, 0, 0.5))
)) stopifnot(inherits(try(eval(bad), silent = TRUE), "try-error"))

message("ACAT tests passed")
