# Aggregated Cauchy Association Test helpers for partition-level PSAP values.

validate_acat_inputs <- function(values, label = "ACAT inputs") {
  if (!is.numeric(values) || anyNA(values) || any(!is.finite(values)) ||
      any(values < 0 | values > 1)) {
    abort(paste0(label, " must be finite numeric values in [0, 1]"))
  }
  invisible(values)
}


acat_rows <- function(values, weights, total) {
  # One combination per row; NA marks a partition that does not take part.
  transforms <- matrix(0, nrow(values), ncol(values))
  # tanpi(0.5) is NaN in base R, though its cotangent limit is exactly zero.
  used <- !is.na(values) & values != 0.5
  transforms[used] <- 1 / tanpi(values[used])
  statistic <- rowSums(sweep(transforms, 2L, weights, `*`)) / total
  result <- stats::pcauchy(statistic, lower.tail = FALSE)
  if (any(!is.finite(result) | result < 0 | result > 1)) abort("ACAT numerical failure")
  result
}


acat_interior <- function(values, weights = rep(1, length(values)), total_weight = sum(weights)) {
  # This is deliberately only the continuous, open-interval combiner. Endpoint
  # policy belongs in combine_psap_rows(), where it remains auditable.
  validate_acat_inputs(values)
  if (!length(values) || any(values <= 0 | values >= 1)) {
    abort("acat_interior requires one or more values strictly between 0 and 1")
  }
  acat_rows(matrix(values, nrow = 1L), weights, total_weight)
}


combine_psap_rows <- function(raw_psap, aggregation_inputs = raw_psap, input_policy = c("raw", "mid_p"),
                              weights = NULL, eligible = NULL, input_cap = NULL) {
  # Both matrices have one row per combination and one column per partition, NA
  # where the partition has no PSAP. raw_psap is reported as-is in partition
  # summaries. aggregation_inputs is separately supplied for the measured mid-p
  # policy experiment.
  #
  # With weights (one per column), inputs are capped and `eligible` marks the
  # partitions that have a null for the unit. An eligible partition without a
  # PSAP keeps its weight in the denominator, so a unit pays for every partition
  # it could be scored in.
  input_policy <- match.arg(input_policy)
  present <- !is.na(raw_psap)
  validate_acat_inputs(as.numeric(raw_psap[present]), "Raw partition PSAPs")
  validate_acat_inputs(as.numeric(aggregation_inputs[present]), "ACAT inputs")
  if (!identical(present, !is.na(aggregation_inputs))) {
    abort("Raw partition PSAPs and ACAT inputs must cover the same partitions")
  }
  k <- rowSums(present)
  any_zero <- rowSums(present & raw_psap == 0) > 0
  any_one <- rowSums(present & raw_psap == 1) > 0
  if (is.null(weights)) {
    weights <- rep(1, ncol(raw_psap))
    unused <- numeric(nrow(raw_psap))
  } else {
    if (length(weights) != ncol(raw_psap) || any(!is.finite(weights) | weights <= 0)) {
      abort("ACAT weights must be positive and match the partitions")
    }
    if (length(input_cap) != 1L || !is.finite(input_cap) || input_cap <= 0.5 || input_cap >= 1) {
      abort("The ACAT input cap must lie between 0.5 and 1")
    }
    if (any(present & !eligible)) abort("A partition without a null distribution has a PSAP")
    unused <- rowSums(sweep(eligible & !present, 2L, weights, `*`))
    # The cap keeps a partition PSAP near one from cancelling a strong one.
    aggregation_inputs <- pmin(aggregation_inputs, input_cap)
  }

  # An exact zero decides the result, and a lone partition has nothing to combine.
  alone <- !any_zero & k == 1 & unused == 0
  combined <- !any_zero & k > 0 & !alone
  unresolved <- combined & rowSums(present & aggregation_inputs == 1) > 0
  solved <- combined & !unresolved
  inputs <- aggregation_inputs
  inputs[alone, ] <- raw_psap[alone, ]
  inputs[any_zero, ] <- NA_real_
  # A zero aggregation input that did not originate as an exact raw PSAP is
  # invalid under the current policies and must not be silently transformed.
  if (any(inputs[solved, ] == 0, na.rm = TRUE)) abort("ACAT inputs contain an unexplained zero")

  psap <- rep(NA_real_, nrow(raw_psap))
  psap[any_zero] <- 0
  psap[alone] <- rowSums(raw_psap[alone, , drop = FALSE], na.rm = TRUE)
  if (any(solved)) {
    held <- rowSums(sweep(present[solved, , drop = FALSE], 2L, weights, `*`))
    psap[solved] <- acat_rows(inputs[solved, , drop = FALSE], weights, held + unused[solved])
  }
  status <- rep("no_contributing_partitions", nrow(raw_psap))
  status[any_zero] <- ifelse(any_one[any_zero], "zero_and_one_partition_psap", "zero_partition_psap")
  status[alone] <- ifelse(any_one[alone], "single_partition_one", "single_partition")
  status[unresolved] <- "upper_endpoint_unresolved"
  status[solved] <- if (input_policy == "raw") "ok" else {
    ifelse(any_one[solved], "mid_p_exact_one_adjusted", "ok_mid_p")
  }
  list(PSAP = psap, aggregation_status = status, aggregation_inputs = inputs)
}


one_combination <- function(result) {
  inputs <- as.numeric(result$aggregation_inputs)
  result$aggregation_inputs <- inputs[!is.na(inputs)]
  result
}


combine_partition_psaps <- function(raw_psap, aggregation_inputs = raw_psap,
                                    input_policy = c("raw", "mid_p")) {
  # One unit's contributing partitions, with equal weights.
  validate_acat_inputs(raw_psap, "Raw partition PSAPs")
  validate_acat_inputs(aggregation_inputs, "ACAT inputs")
  if (length(raw_psap) != length(aggregation_inputs)) {
    abort("Raw partition PSAPs and ACAT inputs must have the same length")
  }
  one_combination(combine_psap_rows(
    matrix(raw_psap, nrow = 1L), matrix(aggregation_inputs, nrow = 1L), match.arg(input_policy)
  ))
}


combine_weighted_partition_psaps <- function(raw_psap, weights, unused_weight, input_cap) {
  # One unit's contributing partitions and their weights. unused_weight is the
  # weight of its eligible partitions without a PSAP.
  validate_acat_inputs(raw_psap, "Raw partition PSAPs")
  if (length(weights) != length(raw_psap) || length(unused_weight) != 1L ||
      !is.finite(unused_weight) || unused_weight < 0) {
    abort("ACAT weights must be positive and match the contributing partitions")
  }
  unused <- if (unused_weight > 0) unused_weight
  raw <- matrix(c(raw_psap, if (length(unused)) NA_real_), nrow = 1L)
  one_combination(combine_psap_rows(
    raw, weights = c(weights, unused), eligible = matrix(TRUE, 1L, ncol(raw)), input_cap = input_cap
  ))
}
