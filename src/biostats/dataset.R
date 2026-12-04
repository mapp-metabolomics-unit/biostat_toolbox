read_mzmine_dataset <- function(dataset_config, sample_plan = NULL) {
  if ("sample_plan" %in% names(dataset_config))
    stop("dataset.sample_plan is obsolete; pass recipe.sample_plan to read_mzmine_dataset.", call. = FALSE)
  verify_input_sha256(dataset_config)
  roles_config <- dataset_roles(dataset_config)
  if (!is.null(sample_plan)) validate_sample_plan(sample_plan)
  required_metadata <- c("filename", "sample_id", "sample_type")
  mapping <- dataset_config$metadata_columns %||% list()
  source_columns <- vapply(required_metadata, function(field) mapping[[field]] %||% field, character(1))
  metadata_columns <- names(utils::read.delim(dataset_config$metadata, check.names = FALSE, nrows = 0))
  feature_column <- dataset_config$feature_id_column %||% "row ID"
  quant_columns <- names(utils::read.csv(dataset_config$quantification, check.names = FALSE, nrows = 0))
  missing_metadata <- setdiff(source_columns, metadata_columns)
  if (length(missing_metadata)) stop("Metadata lacks required column(s): ", paste(missing_metadata, collapse = ", "), call. = FALSE)
  if (anyDuplicated(source_columns) || any(required_metadata %in% metadata_columns & source_columns != required_metadata))
    stop("Metadata column mapping conflicts with canonical columns.", call. = FALSE)
  if (!feature_column %in% quant_columns) stop("Feature ID column not found: ", feature_column, call. = FALSE)
  if (anyDuplicated(metadata_columns) || anyDuplicated(quant_columns)) stop("Input column names must be unique.", call. = FALSE)
  metadata <- utils::read.delim(dataset_config$metadata, check.names = FALSE, stringsAsFactors = FALSE,
                                na.strings = c("", "NA"), colClasses = "character")
  for (field in required_metadata) if (source_columns[[field]] != field) metadata[[field]] <- metadata[[source_columns[[field]]]]
  quant <- utils::read.csv(dataset_config$quantification, check.names = FALSE, stringsAsFactors = FALSE,
                           na.strings = c("", "NA"), colClasses = setNames("character", feature_column))
  for (field in required_metadata) {
    values <- metadata[[field]]
    if (anyNA(values) || any(!nzchar(trimws(as.character(values)))))
      stop("Metadata ", field, " values must be non-empty.", call. = FALSE)
  }
  if (anyDuplicated(metadata$filename) || anyDuplicated(metadata$sample_id))
    stop("Metadata filename and sample_id values must each be unique.", call. = FALSE)

  intensity_pattern <- " Peak (height|area)$"
  all_intensity_columns <- grep(intensity_pattern, names(quant), value = TRUE)
  if (!length(all_intensity_columns)) stop("No MZmine 'Peak height' or 'Peak area' columns were found.", call. = FALSE)
  available_measures <- unique(sub("^.* Peak (height|area)$", "\\1", all_intensity_columns))
  measure <- dataset_config$intensity_measure
  if (is.null(measure)) {
    if (length(available_measures) != 1L)
      stop("Both MZmine Peak height and Peak area are present; set dataset intensity_measure to 'height' or 'area'.", call. = FALSE)
    measure <- available_measures
  }
  if (!is.character(measure) || length(measure) != 1L || is.na(measure) || !measure %in% c("height", "area"))
    stop("intensity_measure must be 'height' or 'area'.", call. = FALSE)
  if (!measure %in% available_measures) stop("No MZmine Peak ", measure, " columns were found.", call. = FALSE)
  intensity_columns <- grep(paste0(" Peak ", measure, "$"), names(quant), value = TRUE)
  sample_names <- sub(paste0(" Peak ", measure, "$"), "", intensity_columns)
  if (any(!nzchar(trimws(sample_names))) || anyDuplicated(sample_names))
    stop("Quantification sample names must be non-empty and unique.", call. = FALSE)

  feature_ids <- as.character(quant[[feature_column]])
  if (anyNA(feature_ids) || any(!nzchar(trimws(feature_ids))) || anyDuplicated(feature_ids))
    stop("Feature IDs must be non-empty and unique.", call. = FALSE)
  if (!length(feature_ids)) stop("Quantification contains no features.", call. = FALSE)

  missing_metadata_rows <- setdiff(sample_names, metadata$filename)
  metadata_only_rows <- setdiff(metadata$filename, sample_names)
  if (length(missing_metadata_rows) || length(metadata_only_rows)) {
    stop("Quantification and metadata filenames must match exactly. Quantification only: ",
         paste(missing_metadata_rows, collapse = ", "), "; metadata only: ",
         paste(metadata_only_rows, collapse = ", "), call. = FALSE)
  }
  metadata <- metadata[match(sample_names, metadata$filename), , drop = FALSE]
  rownames(metadata) <- metadata$filename
  intensities <- lapply(intensity_columns, function(column) {
    values <- quant[[column]]
    if (!is.numeric(values) && !is.character(values))
      stop("Non-numeric intensity in column: ", column, call. = FALSE)
    parsed <- suppressWarnings(as.numeric(values))
    if (any(!is.na(values) & (is.na(parsed) | !is.finite(parsed))))
      stop("Non-numeric or non-finite intensity in column: ", column, call. = FALSE)
    parsed
  })
  x <- t(do.call(cbind, intensities))
  rownames(x) <- sample_names
  colnames(x) <- feature_ids
  storage.mode(x) <- "double"
  if (any(x < 0, na.rm = TRUE)) stop("Negative raw intensities are not supported.", call. = FALSE)

  variable_metadata <- quant[!names(quant) %in% all_intensity_columns]
  variable_metadata$feature_id <- feature_ids
  rownames(variable_metadata) <- feature_ids

  annotation_tables <- list(horizontal = read_horizontal_annotations(dataset_config$annotations[["horizontal"]], feature_ids))
  for (annotation_name in setdiff(names(dataset_config$annotations), "horizontal")) {
    annotation_path <- dataset_config$annotations[[annotation_name]]
    if (is.null(annotation_path)) next
    # SIRIUS structure names contain literal, unescaped quotation marks. Its
    # export is tab-delimited, not quoted TSV; quote parsing can swallow rows.
    annotation_tables[[annotation_name]] <- utils::read.delim(
      annotation_path, check.names = FALSE, stringsAsFactors = FALSE,
      quote = if (identical(annotation_name, "structures")) "" else "\"")
  }

  dataset <- list(
    raw = x,
    sample_metadata = metadata,
    variable_metadata = variable_metadata,
    annotations = annotation_tables,
    source = dataset_config
  )
  if (is.null(sample_plan)) dataset else subset_biostats_dataset(dataset, sample_plan)
}
filter_study_dataset <- function(dataset, filters) {
  validate_study_filters(filters)
  metadata <- dataset$sample_metadata
  roles <- dataset_roles(dataset$source)
  if (!roles$column %in% names(metadata))
    stop("Sample-role column not found: ", roles$column, call. = FALSE)
  biological <- !is.na(metadata[[roles$column]]) &
    metadata[[roles$column]] == roles$levels$sample
  keep <- rep(TRUE, nrow(metadata))
  for (filter in filters) {
    column <- filter$column
    if (!column %in% names(metadata))
      stop("Study filter metadata column not found: ", column, call. = FALSE)
    values <- unlist(filter$values, use.names = FALSE)
    available <- unique(as.character(metadata[[column]][biological]))
    unknown <- setdiff(values, available)
    if (length(unknown))
      stop("Study filter column ", column, " has unknown biological value(s): ",
           paste(unknown, collapse = ", "), call. = FALSE)
    keep <- keep & (!biological | (!is.na(metadata[[column]]) & metadata[[column]] %in% values))
  }
  if (!any(keep & biological))
    stop("Study filters match no biological samples.", call. = FALSE)
  dataset$sample_metadata <- metadata[keep, , drop = FALSE]
  dataset$raw <- dataset$raw[rownames(dataset$sample_metadata), , drop = FALSE]
  dataset
}

subset_biostats_dataset <- function(dataset, sample_plan) {
  validate_sample_plan(sample_plan)
  metadata <- dataset$sample_metadata
  roles_config <- dataset_roles(dataset$source)
  if (!sample_plan$group_column %in% names(metadata) ||
      (!is.null(sample_plan$second_column) && !sample_plan$second_column %in% names(metadata)) ||
      !roles_config$column %in% names(metadata) || "analysis_group" %in% names(metadata))
    stop("Missing or conflicting sample-plan metadata columns.", call. = FALSE)
  roles <- metadata[[roles_config$column]]
  biological <- !is.na(roles) & roles == roles_config$levels$sample
  other <- !is.na(roles) & roles %in% c(roles_config$levels$qc, roles_config$levels$blank)
  if (any(!biological & !other)) stop("Unknown source sample roles.", call. = FALSE)
  sources <- vapply(sample_plan$groups, `[[`, character(1), "source")
  targets <- vapply(sample_plan$groups, `[[`, character(1), "target")
  groups <- as.character(metadata[[sample_plan$group_column]])
  secondary <- if (!is.null(sample_plan$second_column))
    as.character(metadata[[sample_plan$second_column]]) else NULL
  if (anyNA(groups[biological]) || any(!nzchar(trimws(groups[biological]))) ||
      (!is.null(secondary) && (anyNA(secondary[biological]) ||
                               any(!nzchar(trimws(secondary[biological]))))))
    stop("Missing biological source groups.", call. = FALSE)
  if (!is.null(secondary)) {
    sources <- vapply(sources, function(source) {
      pair <- jsonlite::fromJSON(source)
      plan_source_key(pair[[1L]], pair[[2L]])
    }, character(1))
    groups <- vapply(seq_along(groups), function(index)
      if (is.na(groups[[index]]) || is.na(secondary[[index]])) NA_character_ else
        plan_source_key(groups[[index]], secondary[[index]]), character(1))
  }
  if (any(!sources %in% groups[biological]))
    stop("Sample plan contains unknown biological group source.", call. = FALSE)
  selected <- match(groups, sources)
  keep <- other | (biological & !is.na(selected))
  dataset$sample_metadata <- metadata[keep, , drop = FALSE]
  dataset$sample_metadata$analysis_group <- ifelse(other[keep], NA_character_, targets[selected[keep]])
  dataset$raw <- dataset$raw[rownames(dataset$sample_metadata), , drop = FALSE]
  dataset
}

validate_dataset <- function(dataset, recipe = list()) {
  sm <- dataset$sample_metadata
  x <- dataset$raw
  roles <- recipe$roles %||% dataset_roles(dataset$source %||% list())
  role_column <- roles$column
  if (!role_column %in% names(sm)) stop("Sample-role column not found: ", role_column, call. = FALSE)
  counts <- vapply(roles$levels, function(level) sum(sm[[role_column]] == level, na.rm = TRUE), integer(1))
  issues <- character()
  if (!counts[["sample"]]) issues <- c(issues, "No biological samples were found.")
  if (identical(recipe$kind, "study") &&
      (isTRUE(recipe$analyses$pca$enabled) || isTRUE(recipe$analyses$pcoa$enabled)) &&
      counts[["sample"]] < 2L)
    issues <- c(issues, "Ordination requires at least two biological samples.")
  if (isTRUE(recipe$preprocessing$blank_filter$enabled) && !counts[["blank"]]) issues <- c(issues, "Blank filtering is enabled but no blanks were found.")
  if (isTRUE(recipe$preprocessing$qc_rsd_filter$enabled) && counts[["qc"]] < 3) issues <- c(issues, "QC RSD filtering needs at least three QCs.")
  for (analysis in c("pca", "pcoa")) {
    if (!isTRUE(recipe$analyses[[analysis]]$enabled)) next
    if (isTRUE(recipe$analyses[[analysis]]$include_qc) && !counts[["qc"]])
      issues <- c(issues, paste0("analyses.", analysis, ".include_qc requires QC injections."))
    if (isTRUE(recipe$analyses[[analysis]]$include_blanks) && !counts[["blank"]])
      issues <- c(issues, paste0("analyses.", analysis, ".include_blanks requires blank injections."))
  }

  group_column <- recipe$design$group
  group_counts <- integer()
  if (!group_column %in% names(sm)) {
    issues <- c(issues, paste("Design group column not found:", group_column))
  } else if (counts[["sample"]]) {
    sample_rows <- sm[[role_column]] == roles$levels$sample
    groups <- as.character(sm[[group_column]][sample_rows])
    if (anyNA(groups) || any(!nzchar(trimws(groups)))) {
      issues <- c(issues, "Biological sample group levels must be non-empty and non-missing.")
    } else {
      group_counts <- table(groups)
      if (!identical(recipe$kind, "study")) {
      if (length(group_counts) < 2L) issues <- c(issues, "At least two biological sample group levels are required.")
      if (any(group_counts < 3L)) issues <- c(issues, "At least one group has fewer than three samples.")
      if (isTRUE(recipe$analyses$plsda$enabled)) {
        if (any(group_counts < 4L)) issues <- c(issues, "PLS-DA needs at least four samples per group.")
        if (any(group_counts < (recipe$analyses$plsda$folds %||% 3L)))
          issues <- c(issues, "PLS-DA folds exceed the sample count in at least one group.")
      }
      expand_biostats_contrasts(recipe$design, names(group_counts))
      block_column <- recipe$design$block
      if (!is.null(block_column)) {
        if (!block_column %in% names(sm)) {
          issues <- c(issues, paste("Design block column not found:", block_column))
        } else {
          blocks <- as.character(sm[[block_column]][sample_rows])
          if (anyNA(blocks) || any(!nzchar(trimws(blocks)))) {
            issues <- c(issues, "Biological sample block levels must be non-empty and non-missing.")
          } else {
            cross <- table(blocks, groups)
            if (nrow(cross) < 2L || any(rowSums(cross > 0L) < 2L))
              issues <- c(issues, "Verified blocks require at least two blocks, each spanning at least two groups.")
            if (length(group_counts) == 2L && any(cross != 1L))
              issues <- c(issues, "Paired two-group comparisons require exactly one sample from each group in every verified block.")
            full <- stats::model.matrix(~ 0 + group + block, data.frame(group = factor(groups), block = factor(blocks)))
            if (qr(full)$rank < ncol(full) || nrow(full) <= ncol(full))
              issues <- c(issues, "The group-plus-block design must have full rank and positive residual degrees of freedom.")
          }
        }
      }
      }
    }
  }

  report <- list(
    valid = !length(issues),
    dimensions = list(samples = nrow(x), features = ncol(x)),
    role_counts = as.list(counts),
    group_counts = as.list(group_counts),
    zero_fraction = mean(x == 0, na.rm = TRUE),
    missing_fraction = mean(is.na(x)),
    issues = unname(issues)
  )
  if (!report$valid) stop("Dataset validation failed: ", paste(issues, collapse = " "), call. = FALSE)
  report
}
