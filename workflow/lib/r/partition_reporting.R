# Partition-level PSAP selection and per-person/model ACAT aggregation.

json_scalar <- function(value) {
  if (length(value) != 1L) abort("JSON scalar values must have length one")
  if (is.na(value)) return(NULL)
  jsonlite::unbox(value)
}


json_array <- function(values) {
  # jsonlite 2.0.0 rounds values immediately below one to an endpoint with
  # digits = NA. Keep the requested null/array semantics and use its tested
  # 17-digit exception so aggregation inputs retain their classification.
  jsonlite::toJSON(
    lapply(values, json_scalar), dataframe = "rows", digits = I(17),
    na = "null", null = "null", auto_unbox = FALSE, pretty = FALSE
  )
}


json_strings <- function(values) {
  # The JSON text of each string. Plain identifiers need no escaping.
  values <- as.character(values)
  if (!length(values)) return(character())
  text <- paste0('"', values, '"')
  special <- which(is.na(values) | grepl("[^A-Za-z0-9 _.:;,>*+=|()-]", values))
  if (length(special)) {
    distinct <- unique(values[special])
    escaped <- vapply(distinct, function(value) {
      if (is.na(value)) "null" else as.character(jsonlite::toJSON(jsonlite::unbox(value)))
    }, character(1), USE.NAMES = FALSE)
    text[special] <- escaped[match(values[special], distinct)]
  }
  text
}


json_numbers <- function(values) {
  # The JSON text of each number, with the digits policy of json_array().
  text <- rep("null", length(values))
  known <- !is.na(values)
  distinct <- unique(values[known])
  if (length(distinct)) {
    array <- as.character(jsonlite::toJSON(distinct, digits = I(17), na = "null"))
    formatted <- strsplit(substr(array, 2L, nchar(array) - 1L), ",", fixed = TRUE)[[1L]]
    text[known] <- formatted[match(values[known], distinct)]
  }
  text
}


json_row_arrays <- function(cells, keep) {
  # One JSON array per row of a character matrix, from the cells to keep.
  text <- character(nrow(cells))
  for (column in seq_len(ncol(cells))) {
    rows <- which(keep[, column])
    separator <- ifelse(nzchar(text[rows]), ",", "")
    text[rows] <- paste0(text[rows], separator, cells[rows, column])
  }
  paste0("[", text, "]")
}


json_partition_psaps <- function(partition_ids, psaps, keep = matrix(TRUE, nrow(psaps), ncol(psaps))) {
  # One array of {partition_id, psap} records per row; one column per partition.
  if (length(partition_ids) != ncol(psaps)) abort("Partition IDs and values must have equal lengths")
  names <- rep(json_strings(partition_ids), each = nrow(psaps))
  cells <- paste0('{"partition_id":', names, ',"psap":', json_numbers(as.numeric(psaps)), "}")
  json_row_arrays(matrix(cells, nrow(psaps)), keep)
}


json_partition_status <- function(partition_ids, statuses, failed_roles_json) {
  # One {partition_id, status, failed_roles} record per element.
  key <- paste(partition_ids, statuses, failed_roles_json, sep = "\t")
  first <- which(!duplicated(key))
  records <- vapply(first, function(index) {
    as.character(jsonlite::toJSON(list(
      partition_id = jsonlite::unbox(as.character(partition_ids[[index]])),
      status = jsonlite::unbox(as.character(statuses[[index]])),
      failed_roles = lapply(decode_failed_roles(failed_roles_json[[index]]), jsonlite::unbox)
    ), auto_unbox = FALSE, pretty = FALSE))
  }, character(1))
  records[match(key, key[first])]
}


decode_failed_roles <- function(value) {
  parsed <- jsonlite::fromJSON(value, simplifyVector = FALSE)
  if (is.null(parsed) || (is.list(parsed) && !length(parsed))) return(character())
  if (is.list(parsed)) parsed <- unlist(parsed, use.names = FALSE)
  if (!is.character(parsed)) abort("Certified failed_roles_json must be an array of strings")
  parsed
}


normalize_json_cell <- function(value) {
  value <- trimws(as.character(value))
  quoted <- !is.na(value) & nchar(value) >= 2L &
    substr(value, 1L, 1L) == '"' &
    substr(value, nchar(value), nchar(value)) == '"'
  value[quoted] <- gsub(
    '""', '"', substr(value[quoted], 2L, nchar(value[quoted]) - 1L), fixed = TRUE
  )
  value
}

partition_best_psaps <- function(scored) {
  required <- c("pid", "unit", "model", "partition_id", "PSAP")
  require_columns(scored, required, "Partition scoring results")
  results <- data.table::copy(data.table::as.data.table(scored))
  results[, PSAP := suppressWarnings(as.numeric(PSAP))]
  if (any(!is.finite(results$PSAP) | results$PSAP < 0 | results$PSAP > 1)) {
    abort("Partition scoring results contain an invalid PSAP")
  }
  results[, .(
    PSAP = min(PSAP),
    status = "scored",
    supporting_variant_count = .N
  ), by = .(pid, unit, model, partition_id)]
}


omnibus_partition_psaps <- function(partition_results, configured_partition_ids) {
  required <- c("pid", "unit", "model", "partition_id", "PSAP", "status")
  require_columns(partition_results, required, "Partition summary results")
  if (!is.character(configured_partition_ids) || !length(configured_partition_ids) ||
      anyNA(configured_partition_ids) || anyDuplicated(configured_partition_ids)) {
    abort("Configured partition IDs must be a nonempty unique character vector")
  }
  results <- data.table::copy(data.table::as.data.table(partition_results))
  if (any(!results$partition_id %in% configured_partition_ids)) {
    abort("Partition results contain an undeclared partition ID")
  }
  groups <- unique(results[, .(pid, unit, model)])
  if (!nrow(groups)) return(data.table::data.table(
    pid = character(), unit = character(), model = character(), PSAP = numeric(),
    aggregation_method = character(), aggregation_status = character(),
    configured_partition_count = integer(), contributing_partition_count = integer(),
    contributing_partitions_json = character()
  ))
  groups <- results[groups, on = .(pid, unit, model), {
      available <- x.status == "scored"
      combined <- combine_partition_psaps(x.PSAP[available])
      list(
        combined$PSAP,
        combined$aggregation_status,
        sum(available),
        json_array(x.partition_id[available])
      )
    }, by = .EACHI]
  data.table::setnames(groups, c("V1", "V2", "V3", "V4"),
    c("PSAP", "aggregation_status", "contributing_partition_count", "contributing_partitions_json"))
  groups[, `:=`(
    aggregation_method = "ACAT",
    configured_partition_count = length(configured_partition_ids)
  )]
  data.table::setcolorder(groups, c("pid", "unit", "model", "PSAP", "aggregation_method",
    "aggregation_status", "configured_partition_count", "contributing_partition_count",
    "contributing_partitions_json"))
  groups
}


empty_partition_report <- function() {
  data.table::data.table(
    pid = character(), phenotype = character(), sex = numeric(), testing_unit_id = character(),
    partition_id = character(), model = character(), PSAP = numeric(), selected_score_bin = integer(),
    PSAP_next_bin = numeric(), mid_PSAP_candidate = numeric(), status = character(),
    failed_roles_json = character(), compatible_variant_count = integer(), top_variant_count = integer(),
    top_variant_keys_json = character(), validation = character(), control_count = integer(),
    control_pids = character(), affected_count = integer(), affected_pids = character(), scope_status = character()
  )
}


empty_main_report <- function() {
  data.table::data.table(
    pid = character(), phenotype = character(), sex = numeric(), testing_unit_id = character(),
    model = character(), PSAP = numeric(), aggregation_method = character(), aggregation_status = character(),
    aggregation_input_policy = character(), configured_partition_count = integer(),
    eligible_partition_count = integer(), contributing_partition_count = integer(),
    contributing_partition_ids_json = character(), partition_psaps_json = character(),
    aggregation_inputs_json = character(), partition_statuses_json = character(), raw_zero_count = integer(),
    raw_one_count = integer(), raw_near_one_counts_json = character(), validation = character(),
    control_count = integer(), control_pids = character(), affected_count = integer(), affected_pids = character()
  )
}


empty_aggregation_diagnostics <- function() {
  data.table::data.table(
    pid = character(), phenotype = character(), sex = numeric(), testing_unit_id = character(),
    model = character(), contributing_partition_count = integer(), partition_psaps_json = character(),
    mid_p_inputs_json = character(), raw_ACAT_PSAP = numeric(), raw_aggregation_status = character(),
    mid_p_ACAT_PSAP = numeric(), mid_p_aggregation_status = character(),
    rank_comparison_status = character()
  )
}


control_id_sets <- function(lists) {
  # Count and JSON array of the distinct IDs in each comma-separated list.
  distinct <- unique(lists)
  ids <- lapply(strsplit(distinct, ",", fixed = TRUE), function(value) sort(unique(value)))
  at <- match(lists, distinct)
  list(
    count = lengths(ids)[at],
    json = vapply(ids, function(value) {
      paste0("[", paste(json_strings(value), collapse = ","), "]")
    }, character(1))[at]
  )
}


validate_partition_statuses <- function(rows, domain) {
  distinct <- unique(rows[, .(status, failed_roles_json)])
  for (index in seq_len(nrow(distinct))) {
    failed_roles <- decode_failed_roles(distinct$failed_roles_json[[index]])
    validate_status(distinct$status[[index]], domain, failed_roles = failed_roles)
  }
}


read_partition_statuses <- function(path) {
  statuses <- data.table::as.data.table(read_tsv(path))
  require_columns(
    statuses, c("testing_unit_id", "partition_id", "status", "failed_roles_json"),
    "Certified unit/partition statuses"
  )
  statuses[, `:=`(
    testing_unit_id = clean_identifier(testing_unit_id),
    partition_id = clean_identifier(partition_id),
    failed_roles_json = normalize_json_cell(failed_roles_json)
  )]
  if (anyNA(statuses$testing_unit_id) | anyNA(statuses$partition_id) ||
      anyDuplicated(statuses, by = c("testing_unit_id", "partition_id"))) {
    abort("Certified unit/partition statuses must have unique nonmissing unit/partition keys")
  }
  validate_partition_statuses(statuses, "scope")
  statuses
}


compatible_evidence_universe <- function(paths, pids, sexes) {
  # Every (person, unit, model) for which a carried variant is compatible.
  if (length(paths) != length(pids) || length(paths) != length(sexes)) {
    abort("Affected evidence paths, PIDs, and sexes must have equal lengths")
  }
  required <- c("unit", "partition_id", "CHROM", "gt_class", "partition_status")
  definitions <- data.table::as.data.table(DISEASE_MODELS)[, .(model, gt_class = genotype_class, chromosome_scope)]
  universe <- data.table::rbindlist(lapply(seq_along(paths), function(index) {
    # Evidence holds every variant of a genome. Keep only its distinct units, so
    # memory follows the number of genes, not variants.
    header <- unlist(strsplit(readLines(paths[[index]], n = 1L), "\t", fixed = TRUE))
    require_columns(stats::setNames(header, header), required, "Affected membership evidence")
    rows <- unique(read_tsv(paths[[index]], select = c("unit", "CHROM", "gt_class")))
    rows[, `:=`(
      unit = clean_identifier(unit), gt_class = tolower(trimws(as.character(gt_class))),
      scope = ifelse(canonical_chromosome(CHROM) == "X", "non_PAR_chrX", "autosomal")
    )]
    rows <- merge(rows[!is.na(scope)], definitions, by = "gt_class", allow.cartesian = TRUE)
    rows <- unique(rows[scope == chromosome_scope, .(unit, model)])
    data.table::data.table(
      pid = rep(as.character(pids[[index]]), nrow(rows)), phenotype = rep("affected", nrow(rows)),
      sex = rep(as.numeric(sexes[[index]]), nrow(rows)), unit = as.character(rows$unit), model = rows$model
    )
  }))
  if (!nrow(universe)) {
    return(data.table::data.table(
      pid = character(), phenotype = character(), sex = numeric(), unit = character(), model = character()
    ))
  }
  unique(universe, by = c("pid", "unit", "model"))
}


collapse_sorted <- function(cell, value, text = value) {
  # Per cell, the comma-joined text of its distinct values in sort() order.
  rows <- unique(data.table::data.table(cell = cell, value = value, text = text))
  repeated <- rows$cell %in% rows$cell[duplicated(rows$cell)]
  many <- rows[repeated]
  if (nrow(many)) {
    many <- many[order(cell, match(value, sort(unique(value))))]
    many <- many[, .(text = paste(text, collapse = ",")), by = cell]
  }
  data.table::rbindlist(list(rows[!repeated, .(cell, text)], many[, .(cell, text)]))
}


best_partition_evidence <- function(scored, cells) {
  # Per cell (one person, unit, model and partition): the strongest PSAP, and the
  # variants and controls behind it. Vectors run over seq_len(cells).
  scored <- scored[order(cell, PSAP, -selected_score_bin)]
  first <- !duplicated(scored$cell)
  chosen <- scored[first]
  top <- scored[PSAP == chosen$PSAP[cumsum(first)]]
  if (anyNA(top$selected_score_bin)) abort("Partitioned affected candidates lack a score bin")
  for (status in unique(top$validation)) validate_status(status, "triage")
  fill <- function(rows, values, default) {
    result <- rep(default, cells)
    result[rows] <- values
    result
  }
  count_variants <- function(rows) tabulate(unique(rows[, .(cell, variant_key)])$cell, cells)
  validation <- fill(chosen$cell, "no_controls", "not_evaluated")
  validation[top[validation != "no_controls", cell]] <- "ok"
  validation[top[validation == "control_match", cell]] <- "control_match"
  keys <- collapse_sorted(top$cell, top$variant_key, json_strings(top$variant_key))
  listed <- top[!is.na(control_pids) & nzchar(control_pids)]
  controls <- collapse_sorted(listed$cell, listed$control_pids)
  list(
    psap = fill(chosen$cell, chosen$PSAP, NA_real_),
    bin = fill(chosen$cell, chosen$selected_score_bin, NA_integer_),
    following = fill(chosen$cell, chosen$next_PSAP, NA_real_),
    validation = validation,
    compatible_count = count_variants(scored),
    top_count = count_variants(top),
    top_keys = fill(keys$cell, paste0("[", keys$text, "]"), "[]"),
    controls = fill(controls$cell, controls$text, "")
  )
}


partitioned_cohort_reports <- function(candidates, configured_partition_ids,
                                       available_evidence = NULL, affected_pids = NULL,
                                       affected_sexes = NULL, partition_statuses = NULL,
                                       partition_weights = NULL, input_cap = NULL) {
  # partition_weights: one weight per configured partition, or NULL for equal
  # weights among the contributing partitions.
  if (!is.null(partition_weights) && length(partition_weights) != length(configured_partition_ids)) {
    abort("Partition weights must match the configured partitions")
  }
  required <- c(
    "pid", "phenotype", "sex", "unit", "partition_id", "model", "variant_key",
    "PSAP", "selected_score_bin", "next_PSAP", "validation", "control_count", "control_pids"
  )
  require_columns(candidates, required, "Partitioned affected candidates")
  scored <- data.table::as.data.table(candidates)[, required, with = FALSE]
  scored[, `:=`(
    PSAP = as.numeric(PSAP), selected_score_bin = as.integer(selected_score_bin),
    next_PSAP = as.numeric(next_PSAP), pid = as.character(pid), unit = as.character(unit),
    control_pids = as.character(control_pids)
  )]
  if (any(!is.finite(scored$PSAP) | scored$PSAP < 0 | scored$PSAP > 1)) {
    abort("Partitioned affected candidates contain an invalid PSAP")
  }
  if (is.null(available_evidence)) {
    universe <- unique(scored[, .(pid, phenotype, sex, unit, model)])
  } else {
    universe <- compatible_evidence_universe(available_evidence, affected_pids, affected_sexes)
  }
  if (is.null(partition_statuses)) {
    statuses <- unique(scored[, .(testing_unit_id = unit, partition_id, status = "eligible", failed_roles_json = "[]")])
  } else {
    statuses <- read_partition_statuses(partition_statuses)
  }
  if (!nrow(universe)) {
    return(list(
      main = empty_main_report(),
      partitions = replicate(
        length(configured_partition_ids), empty_partition_report(), simplify = FALSE
      ),
      detail = empty_partition_report(),
      aggregation_diagnostics = empty_aggregation_diagnostics()
    ))
  }

  # Detail has one row per cell: the groups of the universe in order, and within
  # each group the configured partitions in order.
  width <- length(configured_partition_ids)
  groups <- nrow(universe)
  universe[, group := .I]
  scored[universe, on = .(pid, unit, model), group := i.group]
  scored[, cell := (group - 1L) * width + match(partition_id, configured_partition_ids)]
  evidence <- best_partition_evidence(scored[!is.na(cell)], groups * width)
  people <- rep(seq_len(groups), each = width)
  detail <- universe[people, .(pid, phenotype, sex, testing_unit_id = unit, model)]
  detail[, partition_id := rep(configured_partition_ids, groups)]
  detail[, `:=`(scope_status = "unit_absent", scope_roles = "[]")]
  detail[statuses, on = .(testing_unit_id, partition_id), `:=`(
    scope_status = i.status, scope_roles = i.failed_roles_json
  )]
  available <- !is.na(evidence$psap)
  person_json <- json_strings(universe$pid)[people]
  controls <- control_id_sets(evidence$controls)
  detail <- detail[, .(
    pid, phenotype, sex, testing_unit_id, partition_id, model, PSAP = evidence$psap,
    selected_score_bin = evidence$bin, PSAP_next_bin = evidence$following,
    mid_PSAP_candidate = (evidence$psap + evidence$following) / 2,
    status = data.table::fcase(
      available, "scored", scope_status == "eligible", "no_compatible_variant", rep(TRUE, .N), scope_status
    ),
    failed_roles_json = ifelse(available, "[]", scope_roles),
    compatible_variant_count = evidence$compatible_count, top_variant_count = evidence$top_count,
    top_variant_keys_json = evidence$top_keys, validation = evidence$validation,
    control_count = controls$count, control_pids = controls$json,
    affected_count = 1L, affected_pids = paste0("[", person_json, "]"), scope_status
  )]
  validate_partition_statuses(detail, "partition")

  by_partition <- function(values) matrix(values, ncol = width, byrow = TRUE)
  first <- (seq_len(groups) - 1L) * width + 1L
  has <- by_partition(available)
  raw <- by_partition(detail$PSAP)
  mid <- by_partition(detail$mid_PSAP_candidate)
  eligible <- by_partition(detail$scope_status == "eligible")
  equal <- combine_psap_rows(raw)
  mid_p <- combine_psap_rows(raw, mid, "mid_p")
  combined <- if (is.null(partition_weights)) equal else {
    combine_psap_rows(raw, weights = partition_weights, eligible = eligible, input_cap = input_cap)
  }
  for (status in unique(combined$aggregation_status)) validate_status(status, "aggregation", production = FALSE)
  near_one <- vapply(c(0.99, 0.999999, 0.999999999), function(threshold) {
    rowSums(has & raw >= threshold)
  }, numeric(groups))
  near_one <- matrix(near_one, nrow = groups)
  statuses_json <- by_partition(json_partition_status(detail$partition_id, detail$status, detail$failed_roles_json))
  validation <- by_partition(detail$validation)
  # A comma-joined list of the partitions' own lists holds the same distinct IDs.
  lists <- by_partition(evidence$controls)
  group_lists <- character(groups)
  for (column in seq_len(width)) {
    both <- nzchar(group_lists) & nzchar(lists[, column])
    group_lists <- paste0(group_lists, ifelse(both, ",", ""), lists[, column])
  }
  group_controls <- control_id_sets(group_lists)
  id_cells <- matrix(rep(json_strings(configured_partition_ids), each = groups), groups)
  main <- detail[first, .(pid, phenotype, sex, testing_unit_id, model)]
  main <- main[, .(
    pid, phenotype, sex, testing_unit_id, model,
    PSAP = combined$PSAP,
    aggregation_method = if (is.null(partition_weights)) "ACAT" else "weighted_ACAT",
    aggregation_status = combined$aggregation_status,
    aggregation_input_policy = if (is.null(partition_weights)) "raw_survival_v1" else "raw_survival_capped_v1",
    configured_partition_count = width,
    eligible_partition_count = as.integer(rowSums(eligible)),
    contributing_partition_count = as.integer(rowSums(has)),
    contributing_partition_ids_json = json_row_arrays(id_cells, has),
    partition_psaps_json = json_partition_psaps(configured_partition_ids, raw),
    aggregation_inputs_json = json_partition_psaps(
      configured_partition_ids, combined$aggregation_inputs, !is.na(combined$aggregation_inputs)
    ),
    partition_statuses_json = json_row_arrays(statuses_json, matrix(TRUE, groups, width)),
    raw_zero_count = as.integer(rowSums(has & raw == 0)), raw_one_count = as.integer(rowSums(has & raw == 1)),
    raw_near_one_counts_json = paste0(
      '{"0.99":', near_one[, 1L], ',"0.999999":', near_one[, 2L], ',"0.999999999":', near_one[, 3L], "}"
    ),
    validation = data.table::fcase(
      rowSums(has) == 0, "not_evaluated",
      rowSums(has & validation == "control_match") > 0, "control_match",
      rowSums(has & validation != "no_controls") == 0, "no_controls",
      default = "ok"
    ),
    control_count = group_controls$count, control_pids = group_controls$json,
    affected_count = 1L, affected_pids = detail$affected_pids[first]
  )]
  aggregation_diagnostics <- main[, .(
    pid, phenotype, sex, testing_unit_id, model, contributing_partition_count,
    partition_psaps_json = json_partition_psaps(configured_partition_ids, raw, has),
    mid_p_inputs_json = json_partition_psaps(configured_partition_ids, mid, has),
    raw_ACAT_PSAP = equal$PSAP, raw_aggregation_status = equal$aggregation_status,
    mid_p_ACAT_PSAP = mid_p$PSAP, mid_p_aggregation_status = mid_p$aggregation_status,
    rank_comparison_status = data.table::fcase(
      contributing_partition_count == 0L, "no_contributing_partitions",
      equal$PSAP == mid_p$PSAP | (is.na(equal$PSAP) & is.na(mid_p$PSAP)), "unchanged",
      default = "raw_mid_p_comparison"
    )
  )]
  data.table::setorderv(detail, c("PSAP", "testing_unit_id", "model", "pid", "partition_id"), na.last = TRUE)
  data.table::setorderv(main, c("PSAP", "testing_unit_id", "model", "pid"), na.last = TRUE)
  data.table::setorderv(aggregation_diagnostics, c("raw_ACAT_PSAP", "testing_unit_id", "model", "pid"), na.last = TRUE)
  partitions <- lapply(configured_partition_ids, function(id) detail[partition_id == id])
  list(main = main, partitions = partitions, detail = detail, aggregation_diagnostics = aggregation_diagnostics)
}
