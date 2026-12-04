repo_root <- Sys.getenv("MAPP_STATS_REPO_ROOT", unset = "")
if (!nzchar(repo_root)) repo_root <- if (file.exists("src/biostats/runner.R")) "." else ".."
repo_root <- normalizePath(repo_root, mustWork = TRUE)
source(file.path(repo_root, "src", "biostats", "utils.R"))
source(file.path(repo_root, "src", "biostats", "runner.R"))
source_biostats_modules(repo_root)

expect_error <- function(expression, pattern) {
  error <- tryCatch({ force(expression); NULL }, error = identity)
  stopifnot(inherits(error, "error"), grepl(pattern, conditionMessage(error)))
}

local({
  design <- list(group = "group")
  expected <- c("B_vs_A", "C_vs_A", "D_vs_A", "E_vs_A", "F_vs_A",
                "C_vs_B", "D_vs_B", "E_vs_B", "F_vs_B",
                "D_vs_C", "E_vs_C", "F_vs_C", "E_vs_D", "F_vs_D", "F_vs_E")
  for (selection in list(NULL, "all")) {
    design$contrasts <- selection
    expanded <- expand_biostats_contrasts(design, c("F", "C", "A", "E", "B", "D"))
    stopifnot(identical(vapply(expanded, `[[`, character(1), "name"), expected),
              identical(vapply(expanded, `[[`, character(1), "numerator"),
                        sub("_vs_.*", "", expected)),
              identical(vapply(expanded, `[[`, character(1), "denominator"),
                        sub(".*_vs_", "", expected)),
              length(unique(vapply(expanded, function(item)
                paste(sort(c(item$numerator, item$denominator)), collapse = "/"), character(1)))) == 15L)
  }
  stopifnot(identical(expand_biostats_contrasts(list(contrasts = "all"), c("WT_O", "WT_N"))[[1]]$name,
                      "WT_O_vs_WT_N"))
  design$contrasts <- list(list(numerator = "F", denominator = "A"))
  stopifnot(identical(expand_biostats_contrasts(design, LETTERS[1:6])[[1]]$name, "F_vs_A"))
  design$contrasts <- list(list(name = "custom_label", numerator = "F", denominator = "A"))
  stopifnot(identical(expand_biostats_contrasts(design, LETTERS[1:6])[[1]]$name, "custom_label"))
  expect_error(expand_biostats_contrasts(design, LETTERS[1:5]), "Contrast levels")
  for (invalid in list("ALL", "none", TRUE, list(all = TRUE), list("all"))) {
    design$contrasts <- invalid
    expect_error(expand_biostats_contrasts(design, LETTERS[1:6]), "design.contrasts|contrast")
  }
})


local({
  work <- tempfile("mapp-study-")
  batch <- file.path(work, "research-group", "docs", "mapp_project_00085", "mapp_batch_00270")
  dir.create(batch, recursive = TRUE)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  # Tests can be launched from a developer's dirty worktree. Execute the
  # behavioral runs against the exact tested sources in a disposable commit.
  source_root <- repo_root
  toolbox <- file.path(work, "toolbox")
  dir.create(toolbox)
  for (directory in c("src/biostats", "src", "biostats", "scripts", "dashboard"))
    dir.create(file.path(toolbox, directory), recursive = TRUE, showWarnings = FALSE)
  for (directory in c("src/biostats", "dashboard")) {
    files <- list.files(file.path(source_root, directory), full.names = TRUE)
    stopifnot(all(file.copy(files, file.path(toolbox, directory))))
  }
  for (path in c("src/mapp_stats.R", "biostats/renv.lock",
                 "scripts/publish_stats_dashboard.R", ".gitignore"))
    stopifnot(file.copy(file.path(source_root, path), file.path(toolbox, path)))
  repo_root <- normalizePath(toolbox, mustWork = TRUE)
  git <- function(...) {
    result <- suppressWarnings(system2(Sys.which("git"),
      c("-C", shQuote(repo_root), ...), stdout = TRUE, stderr = TRUE))
    if (!is.null(attr(result, "status")))
      stop("Fixture Git operation failed: ", paste(result, collapse = "\n"), call. = FALSE)
    result
  }
  git("init", "-q")
  git("add", ".")
  git("-c", "user.name=BiostatsTest", "-c", "user.email=biostats@example.invalid",
      "commit", "-qm", shQuote("Committed toolbox fixture"))
  expected_commit <- git("rev-parse", "HEAD")
  stopifnot(identical(committed_biostats_code(repo_root), expected_commit))
  tracked <- file.path(repo_root, "src", "mapp_stats.R")
  pristine <- readBin(tracked, "raw", n = file.info(tracked)$size)
  writeLines("changed", tracked)
  expect_error(committed_biostats_code(repo_root), "clean committed toolbox")
  git("add", "src/mapp_stats.R")
  expect_error(committed_biostats_code(repo_root), "clean committed toolbox")
  writeBin(pristine, tracked)
  git("add", "src/mapp_stats.R")
  untracked <- file.path(repo_root, "uncommitted.txt")
  file.create(untracked)
  expect_error(committed_biostats_code(repo_root), "clean committed toolbox")
  unlink(untracked)
  dir.create(file.path(repo_root, "__pycache__"))
  file.create(file.path(repo_root, "__pycache__", "ignored.pyc"))
  stopifnot(identical(committed_biostats_code(repo_root), expected_commit))
  changed_hashes <- biostats_code_checksums(repo_root)
  changed_hashes[["src/mapp_stats.R"]] <- paste0(
    if (startsWith(changed_hashes[["src/mapp_stats.R"]], "0")) "1" else "0",
    substring(changed_hashes[["src/mapp_stats.R"]], 2))
  expect_error(committed_biostats_code(repo_root, changed_hashes, expected_commit),
               "differs from committed HEAD")
  expect_error(committed_biostats_code(repo_root, commit = strrep("0", nchar(expected_commit))),
               "HEAD changed")
  no_git <- file.path(work, "not-a-checkout")
  dir.create(no_git)
  expect_error(committed_biostats_code(no_git), "Git checkout|toolbox")
  no_head <- file.path(work, "unborn-checkout")
  dir.create(no_head)
  git_unborn <- suppressWarnings(system2(Sys.which("git"),
    c("-C", shQuote(no_head), "init", "-q"), stdout = TRUE, stderr = TRUE))
  stopifnot(is.null(attr(git_unborn, "status")))
  expect_error(committed_biostats_code(no_head), "HEAD unavailable|HEAD")
  samples <- paste0("sample", seq_len(18))
  groups <- rep(c("WT", "mutant", "other"), each = 6)
  parts <- rep(c("leaf", "root"), times = 9)
  metadata <- data.frame(
    filename = c(samples, "qc1", "qc2", "qc3", "blank1", "blank2"),
    sample_id = c(samples, "qc1", "qc2", "qc3", "blank1", "blank2"),
    sample_type = c(rep("sample", 18), rep("QC", 3), rep("blank", 2)),
    group = c(groups, rep(NA_character_, 5)),
    part = c(parts, rep(NA_character_, 5))
  )
  quant <- data.frame(`row ID` = paste0("f", seq_len(6)), check.names = FALSE)
  for (index in seq_along(samples)) {
    group <- match(groups[[index]], c("WT", "mutant", "other"))
    replicate <- (index - 1L) %% 6L
    quant[[paste0(samples[[index]], " Peak height")]] <-
      c(10 + 14 * (group == 2L) + replicate, 8 + 9 * (group == 3L) + replicate,
        14 + group + replicate %% 3L, 5 + 2 * group + replicate,
        17 + group * replicate, 8 + 2 * group + (replicate + group) %% 4L)
  }
  for (index in seq_len(3))
    quant[[paste0("qc", index, " Peak height")]] <- c(20, 13, 16, 10, 19, 12) + index
  for (index in seq_len(2))
    quant[[paste0("blank", index, " Peak height")]] <- rep(0, nrow(quant))
  utils::write.table(metadata, file.path(batch, "metadata.tsv"), sep = "\t",
                     row.names = FALSE, quote = TRUE, na = "")
  utils::write.csv(quant, file.path(batch, "quant.csv"), row.names = FALSE, na = "")
  dataset_path <- file.path(batch, "dataset.yaml")
  study_path <- file.path(batch, "study.yaml")
  comparison_path <- file.path(batch, "comparison.yaml")
  horizontal_path <- file.path(batch, "horizontal.tsv")
  horizontal <- data.frame(feature_id = c("f1", "f1", "f2", "f3", "f4", "f5", "f6"),
    sources_number_IK2D = c(1L, 2L, 0L, 3L, 1L, 0L, 2L),
    isdb_IK2D = c("KEY-A", "KEY-B", "", "KEY-C", "KEY-D", "", "KEY-E"))
  write_tsv(horizontal, horizontal_path)
  write_yaml_file(list(id = "mapp_project_00085/mapp_batch_00270", batch_dir = ".",
                       metadata = "metadata.tsv", quantification = "quant.csv",
                       annotations = list(horizontal = "horizontal.tsv"),
                       feature_id_column = "row ID", intensity_measure = "height"),
                  dataset_path)
  study_recipe <- list(kind = "study", seed = 1L, display_group = "sample_type",
    preprocessing = list(blank_filter = list(enabled = TRUE,
                           minimum_sample_to_blank_ratio = 5, minimum_blank_prevalence = 0.5),
                         qc_rsd_filter = list(enabled = FALSE),
                         missing_values = list(method = "half_minimum"),
                         normalization = list(method = "none"),
                         transformation = list(method = "log2"),
                         scaling = list(method = "pareto")),
    analyses = list(pca = list(enabled = TRUE, components = 3L, include_qc = FALSE,
                              include_blanks = FALSE),
                    pcoa = list(enabled = TRUE, components = 3L, stage = "normalized",
                                distance = "bray", include_qc = FALSE, include_blanks = FALSE)))
  write_yaml_file(study_recipe, study_path)
  study_config <- resolve_biostats_config(dataset_path, study_path, repo_root)
  invalid_horizontal <- function(check, reason) {
    failure <- tryCatch({ check; NULL }, error = identity)
    stopifnot(inherits(failure, "error"), grepl(reason, conditionMessage(failure), fixed = TRUE),
              grepl("launch met annot unifier", conditionMessage(failure), fixed = TRUE))
  }
  missing <- read_yaml_file(dataset_path)
  missing$annotations <- NULL
  missing_path <- file.path(batch, "missing.yaml")
  write_yaml_file(missing, missing_path)
  invalid_horizontal(validate_biostats_run(resolve_biostats_config(missing_path, study_path, repo_root)),
                     "annotations.horizontal")
  missing$annotations <- list(horizontal = "absent.tsv")
  write_yaml_file(missing, missing_path)
  invalid_horizontal(validate_biostats_run(resolve_biostats_config(missing_path, study_path, repo_root)),
                     "absent.tsv")
  for (column in c("feature_id", "sources_number_IK2D")) {
    write_tsv(horizontal[setdiff(names(horizontal), column)], horizontal_path)
    invalid_horizontal(execute_biostats_run(study_config), column)
  }
  write_tsv(horizontal[-7L, ], horizontal_path)
  invalid_horizontal(execute_biostats_run(study_config), "missing quantified feature IDs: f6")
  reject_command <- function(command, arguments, reason = "missing quantified feature IDs: f6") {
    output <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
      c(shQuote(file.path(repo_root, "src", "mapp_stats.R")), command,
        "--dataset", shQuote(dataset_path), arguments), stdout = TRUE, stderr = TRUE))
    stopifnot(identical(attr(output, "status"), 1L),
              any(grepl("launch met annot unifier", output, fixed = TRUE)),
              any(grepl(reason, output, fixed = TRUE)))
    output
  }
  for (command in c("validate", "plan", "run"))
    reject_command(command, c("--recipe", shQuote(study_path)))
  extra <- horizontal[rep(1L, 2000L), ]
  extra$feature_id <- sprintf("candidate-%04d", seq_len(nrow(extra)))
  extra$sources_number_IK2D <- NA_integer_
  write_tsv(rbind(horizontal, extra), horizontal_path)
  diagnostic <- reject_command("validate", c("--recipe", shQuote(study_path)), "missing score")
  stopifnot(identical(diagnostic[[1L]], "Error: launch met annot unifier"),
            any(grepl("candidate-0001", diagnostic, fixed = TRUE)),
            any(grepl("1995 more", diagnostic, fixed = TRUE)),
            !any(grepl("candidate-0006", diagnostic, fixed = TRUE)))
  broken <- horizontal
  broken$feature_id[2] <- ""
  write_tsv(broken, horizontal_path)
  invalid_horizontal(execute_biostats_run(study_config), "missing feature ID")
  for (score in c("", "4", "-1", "1.5", "Inf", "NaN", "bad")) {
    broken <- horizontal
    broken$sources_number_IK2D[2] <- score
    write_tsv(broken, horizontal_path)
    reason <- if (score == "") "missing score" else "invalid score"
    invalid_horizontal(execute_biostats_run(study_config), reason)
  }
  stopifnot(!dir.exists(study_config$paths$output_root))
  write_tsv(horizontal, horizontal_path)
  stopifnot(validate_biostats_run(study_config)$validation$valid)
  study_dir <- execute_biostats_run(study_config)
  study_hash <- basename(study_dir)
  study_manifest <- read_yaml_file(file.path(study_dir, "manifest.yaml"))
  study_scores <- sha256_file(file.path(study_dir, "tables", "pca_scores.tsv"))
  saved_horizontal <- utils::read.delim(file.path(study_dir, "tables", "annotation_horizontal.tsv"))
  stopifnot(identical(saved_horizontal, horizontal),
            identical(study_manifest$inputs$annotations$horizontal, sha256_file(horizontal_path)))
  stopifnot(identical(study_manifest$kind, "study"),
            identical(study_manifest$environment$git_commit, expected_commit),
            identical(study_manifest$environment$code_sha256, biostats_code_checksums(repo_root)),
            identical(study_manifest$validation$role_counts$sample, 18L),
            completed_run(study_dir, study_hash),
            identical(execute_biostats_run(study_config), study_dir),
            !file.exists(file.path(study_dir, "tables", "differential.tsv")),
            nrow(utils::read.delim(file.path(study_dir, "tables", "pca_scores.tsv"))) == 18L)
  file.create(file.path(repo_root, "before-republish.txt"))
  expect_error(execute_biostats_run(study_config), "clean committed toolbox")
  unlink(file.path(repo_root, "before-republish.txt"))
  writeLines("Non-scientific fixture history", file.path(repo_root, "fixture-history.txt"))
  git("add", "fixture-history.txt")
  git("-c", "user.name=BiostatsTest", "-c", "user.email=biostats@example.invalid",
      "commit", "-qm", shQuote("Record non-code fixture change"))
  comparison_commit <- git("rev-parse", "HEAD")
  stopifnot(!identical(comparison_commit, expected_commit),
            identical(execute_biostats_run(study_config), study_dir))

  comparison <- list(kind = "comparison", study_hash = study_hash, seed = 1L,
    sample_plan = list(group_column = "group", groups = list(
      list(source = "WT", target = "WT"),
      list(source = "mutant", target = "mutant"))),
    design = list(group = "analysis_group", contrasts = list(
      list(name = "mutant_vs_WT", numerator = "mutant", denominator = "WT"))),
    analyses = list(omnibus = list(enabled = TRUE), differential = list(enabled = TRUE),
                    plsda = list(enabled = FALSE)))
  write_yaml_file(comparison, comparison_path)
  config <- resolve_biostats_config(dataset_path, comparison_path, repo_root)
  checked <- validate_biostats_run(config)
  stopifnot(checked$validation$valid,
            identical(checked$identity$preprocess_hash, study_manifest$hashes$preprocess_hash),
            identical(as.integer(unlist(checked$validation$group_counts)), c(6L, 6L)))
  child_dir <- execute_biostats_run(config)
  first_child <- basename(child_dir)
  first_manifest <- read_yaml_file(file.path(child_dir, "manifest.yaml"))
  selected <- utils::read.delim(file.path(child_dir, "tables", "comparison_sample_metadata.tsv"))
  effects <- utils::read.delim(file.path(child_dir, "tables", "differential.tsv"))
  stopifnot(identical(first_manifest$kind, "comparison"),
            identical(first_manifest$environment$git_commit, comparison_commit),
            identical(first_manifest$study_hash, study_hash),
            identical(first_manifest$effective_recipe$preprocessing,
                      study_manifest$effective_recipe$preprocessing),
            identical(nrow(selected), 12L), setequal(unique(selected$analysis_group), c("WT", "mutant")),
            identical(unique(effects$contrast), "mutant_vs_WT"),
            all(is.finite(effects$effect)),
            effects$effect[effects$feature_id == "f1"] > 0,
            !file.exists(file.path(child_dir, "tables", "pca_scores.tsv")),
            identical(sha256_file(file.path(study_dir, "tables", "pca_scores.tsv")), study_scores),
            completed_run(child_dir, first_child),
            identical(execute_biostats_run(config), child_dir))
  write_tsv(horizontal[-7L, ], horizontal_path)
  reject_command("run-recipes", c("--recipe-dir", shQuote(batch)))
  stopifnot(!file.exists(file.path(study_config$paths$output_root, "dashboard")))
  for (existing in list(study_config, config))
    invalid_horizontal(execute_biostats_run(existing), "missing quantified feature IDs: f6")
  stopifnot(completed_run(study_dir, study_hash), completed_run(child_dir, first_child))
  write_tsv(horizontal, horizontal_path)
  label_only <- config
  label_only$recipe$presentation <- list(description = "Same comparison with a new display label")
  stopifnot(identical(build_run_identity(label_only)$run_hash, first_child))
  comparison$sample_plan <- list(
    group_column = "group", second_column = "part", groups = list(
      list(source = '["WT","leaf"]', target = "WT"),
      list(source = '["mutant","leaf"]', target = "mutant")))
  write_yaml_file(comparison, comparison_path)
  leaf_config <- resolve_biostats_config(dataset_path, comparison_path, repo_root)
  leaf <- validate_biostats_run(leaf_config)
  stopifnot(leaf$validation$valid,
            identical(leaf$identity$preprocess_hash, checked$identity$preprocess_hash),
            !identical(leaf$identity$run_hash, first_child),
            identical(as.integer(unlist(leaf$validation$group_counts)), c(3L, 3L)))
  leaf_dir <- execute_biostats_run(leaf_config)
  leaf_metadata <- utils::read.delim(file.path(leaf_dir, "tables", "comparison_sample_metadata.tsv"))
  stopifnot(nrow(leaf_metadata) == 6L, all(leaf_metadata$part == "leaf"),
            identical(sha256_file(file.path(study_dir, "tables", "pca_scores.tsv")), study_scores),
            completed_run(study_dir, study_hash))
  invalid <- comparison
  invalid$sample_plan$groups[[2L]]$source <- '["WT","leaf"]'
  expect_error(validate_sample_plan(invalid$sample_plan), "unique")
  bad_dataset <- read_yaml_file(dataset_path)
  bad_dataset$intensity_measure <- "area"
  bad_dataset_path <- file.path(batch, "bad_dataset.yaml")
  write_yaml_file(bad_dataset, bad_dataset_path)
  expect_error(validate_biostats_run(resolve_biostats_config(bad_dataset_path, comparison_path, repo_root)),
               "differs from its sealed study")
  filtered_recipe <- study_recipe
  filtered_recipe$study_filters <- list(
    list(column = "group", values = list("WT", "mutant", "other")),
    list(column = "part", values = list("leaf")))
  filtered_recipe$analyses$pca$include_qc <- TRUE
  filtered_recipe$analyses$pca$include_blanks <- TRUE
  filtered_recipe$analyses$pcoa$include_qc <- TRUE
  filtered_recipe$analyses$pcoa$include_blanks <- TRUE
  filtered_study_path <- file.path(batch, "filtered_study.yaml")
  write_yaml_file(filtered_recipe, filtered_study_path)
  filtered_config <- resolve_biostats_config(dataset_path, filtered_study_path, repo_root)
  unfiltered_variant <- filtered_config
  unfiltered_variant$recipe$study_filters <- NULL
  filtered_validation <- validate_biostats_run(filtered_config)
  biological <- filtered_validation$dataset$sample_metadata$sample_type == "sample"
  stopifnot(identical(filtered_validation$validation$role_counts$sample, 9L),
            nrow(filtered_validation$dataset$sample_metadata) == 14L,
            all(filtered_validation$dataset$sample_metadata$part[biological] == "leaf"),
            setequal(filtered_validation$dataset$sample_metadata$group[biological],
                     c("WT", "mutant", "other")),
            setequal(rownames(filtered_validation$dataset$raw),
                     rownames(filtered_validation$dataset$sample_metadata)),
            !identical(filtered_validation$identity$preprocess_hash,
                       build_run_identity(unfiltered_variant)$preprocess_hash),
            !identical(filtered_validation$identity$preprocess_hash,
                       study_manifest$hashes$preprocess_hash))
  two_groups <- filtered_config
  two_groups$recipe$study_filters[[1L]]$values <- list("WT", "mutant")
  two_group_validation <- validate_biostats_run(two_groups)
  stopifnot(identical(two_group_validation$validation$role_counts$sample, 6L),
            setequal(two_group_validation$dataset$sample_metadata$group[
              two_group_validation$dataset$sample_metadata$sample_type == "sample"],
              c("WT", "mutant")),
            !identical(two_group_validation$identity$preprocess_hash,
                       filtered_validation$identity$preprocess_hash))
  filtered_dir <- execute_biostats_run(filtered_config)
  filtered_hash <- basename(filtered_dir)
  filtered_manifest <- read_yaml_file(file.path(filtered_dir, "manifest.yaml"))
  filtered_metadata <- utils::read.delim(file.path(filtered_dir, "tables", "sample_metadata.tsv"))
  filtered_scores <- utils::read.delim(file.path(filtered_dir, "tables", "pca_scores.tsv"))
  filtered_pcoa <- utils::read.delim(file.path(filtered_dir, "tables", "pcoa_scores.tsv"))
  stopifnot(!identical(filtered_hash, study_hash),
            identical(filtered_manifest$hashes$preprocess_hash,
                      filtered_validation$identity$preprocess_hash),
            identical(filtered_manifest$effective_recipe$study_filters,
                      filtered_config$recipe$study_filters),
            nrow(filtered_metadata) == 14L,
            identical(as.integer(table(filtered_metadata$sample_type)[c("sample", "QC", "blank")]),
                      c(9L, 3L, 2L)),
            all(filtered_metadata$part[filtered_metadata$sample_type == "sample"] == "leaf"),
            setequal(filtered_scores$sample, filtered_metadata$filename),
            setequal(filtered_pcoa$sample, filtered_metadata$filename),
            identical(sha256_file(file.path(study_dir, "tables", "pca_scores.tsv")), study_scores),
            completed_run(study_dir, study_hash), completed_run(filtered_dir, filtered_hash))
  filtered_comparison <- comparison
  filtered_comparison$study_hash <- filtered_hash
  filtered_comparison$sample_plan <- list(group_column = "group", groups = list(
    list(source = "WT", target = "WT"), list(source = "mutant", target = "mutant")))
  filtered_comparison_path <- file.path(batch, "filtered_comparison.yaml")
  write_yaml_file(filtered_comparison, filtered_comparison_path)
  filtered_child_config <- resolve_biostats_config(dataset_path, filtered_comparison_path, repo_root)
  filtered_child_validation <- validate_biostats_run(filtered_child_config)
  stopifnot(identical(filtered_child_validation$identity$preprocess_hash,
                      filtered_manifest$hashes$preprocess_hash),
            identical(as.integer(unlist(filtered_child_validation$validation$group_counts)),
                      c(3L, 3L)),
            all(filtered_child_validation$dataset$sample_metadata$part[
              filtered_child_validation$dataset$sample_metadata$sample_type == "sample"] == "leaf"))
  filtered_child_dir <- execute_biostats_run(filtered_child_config)
  filtered_child_metadata <- utils::read.delim(file.path(filtered_child_dir, "tables",
                                                         "comparison_sample_metadata.tsv"))
  stopifnot(nrow(filtered_child_metadata) == 6L, all(filtered_child_metadata$part == "leaf"),
            setequal(filtered_child_metadata$group, c("WT", "mutant")))
  broadened <- filtered_child_config
  broadened$recipe$sample_plan <- list(group_column = "part", groups = list(
    list(source = "leaf", target = "leaf"), list(source = "root", target = "root")))
  expect_error(validate_biostats_run(broadened), "unknown biological group source")
  comparison_with_filters <- filtered_child_config
  comparison_with_filters$recipe$study_filters <- filtered_recipe$study_filters
  expect_error(validate_biostats_run(comparison_with_filters), "Comparison recipes cannot specify study_filters")
  for (bad_filters in list(
    list(), list(list(column = "part", values = list())),
    list(list(column = "part", values = list(NA_character_))),
    list(list(column = "part", values = list(""))),
    list(list(column = "part", values = list("leaf", "leaf"))),
    list(list(column = "part", values = list("leaf")),
         list(column = "part", values = list("root"))),
    list(list(column = "part", values = list("leaf"), extra = "unexpected")))) {
    bad_config <- filtered_config
    bad_config$recipe$study_filters <- bad_filters
    expect_error(validate_biostats_run(bad_config), "study_filters")
  }
  for (bad_filters in list(
    list(list(column = "not_a_column", values = list("leaf"))),
    list(list(column = "part", values = list("flower"))),
    list(list(column = "part", values = list("leaf")),
         list(column = "sample_id", values = list("sample8"))))) {
    bad_config <- filtered_config
    bad_config$recipe$study_filters <- bad_filters
    expect_error(validate_biostats_run(bad_config), "Study filter|Study filters")
  }
  published <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
    c(shQuote(file.path(repo_root, "scripts", "publish_stats_dashboard.R")),
      "--batch", shQuote(batch)), stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(published, "status"))) stop(paste(published, collapse = "\n"))
  catalogue <- jsonlite::read_json(file.path(batch, "results", "stats", "dashboard", "runs.json"),
                                   simplifyVector = FALSE)
  entries <- catalogue$runs
  stopifnot(length(entries) == 5L,
            sum(vapply(entries, function(item) identical(item$kind, "study"), logical(1))) == 2L,
            sum(vapply(entries, function(item) identical(item$kind, "comparison"), logical(1))) == 3L)
  child <- Filter(function(item) identical(item$hash, first_child), entries)[[1L]]
  parent <- Filter(function(item) identical(item$hash, study_hash), entries)[[1L]]
  filtered_entry <- Filter(function(item) identical(item$hash, filtered_hash), entries)[[1L]]
  filtered_child_entry <- Filter(function(item) identical(item$hash, basename(filtered_child_dir)),
                                 entries)[[1L]]
  expected_filters <- lapply(filtered_config$recipe$study_filters, function(filter)
    list(column = filter$column, values = as.list(filter$values)))
  stopifnot(is.null(parent$study_filters),
            identical(filtered_entry$study_filters, expected_filters),
            identical(filtered_child_entry$study_filters, expected_filters))
  leaf_entry <- Filter(function(item) identical(item$hash, basename(leaf_dir)), entries)[[1L]]
  stopifnot(grepl("group: WT → WT, mutant → mutant; mutant vs WT", child$description,
                  fixed = TRUE),
            identical(child$selection$group_column, "group"),
            identical(vapply(child$selection$groups, `[[`, character(1), "source"),
                      c("WT", "mutant")),
            grepl("group + part:", leaf_entry$description, fixed = TRUE),
            identical(leaf_entry$selection$second_column, "part"),
            grepl('["mutant","leaf"] → mutant', leaf_entry$description, fixed = TRUE),
            !identical(child$description, leaf_entry$description))
  stopifnot(identical(parent$hashes$dataset_hash, study_manifest$hashes$dataset_hash),
            identical(parent$hashes$preprocess_hash, study_manifest$hashes$preprocess_hash),
            identical(child$hashes$dataset_hash, parent$hashes$dataset_hash),
            identical(child$hashes$preprocess_hash, parent$hashes$preprocess_hash))
  stopifnot(identical(child$study_hash, study_hash),
            identical(child$outputs[["tables/pca_scores.tsv"]], study_manifest$outputs[["tables/pca_scores.tsv"]]),
            identical(child$sources[["tables/differential.tsv"]],
                      paste("comparisons", study_hash, first_child, sep = "/")),
            is.null(child$sources[["tables/pca_scores.tsv"]]))
  writeLines("tampered", file.path(child_dir, "tables", "differential.tsv"))
  expect_error(completed_run(child_dir, first_child), "corrupt")
  stopifnot(completed_run(study_dir, study_hash))
})
local({
  metadata <- data.frame(sample_type = rep("sample", 6),
                         analysis_group = rep(c("untreated", "treated"), each = 3),
                         biological_unit = rep(c("leaf_1", "leaf_2", "leaf_3"), 2),
                         row.names = paste0("injection_", seq_len(6)))
  baselines <- c(3, 8, 15)
  differences <- c(1, 2, 4)
  log2_values <- matrix(c(baselines, baselines + differences), ncol = 1L,
                        dimnames = list(rownames(metadata), "measured_feature"))
  dataset <- list(raw = 2^log2_values, sample_metadata = metadata)
  design <- list(group = "analysis_group", block = "biological_unit", block_verified = TRUE,
                 contrasts = list(list(name = "treated_vs_untreated",
                                       numerator = "treated", denominator = "untreated")))
  recipe <- list(kind = "comparison", design = design,
                 analyses = list(differential = list(enabled = TRUE)))
  stopifnot(validate_dataset(dataset, recipe)$valid)
  fit <- run_differential(log2_values, metadata, design, "log2")
  paired <- stats::t.test(differences, mu = 0)
  stopifnot(nrow(fit) == 1L, identical(fit$effect_scale, "log2_fold_change"),
            isTRUE(all.equal(fit$effect, unname(paired$estimate))),
            isTRUE(all.equal(fit$statistic, unname(paired$statistic))),
            isTRUE(all.equal(fit$p_value, paired$p.value)),
            identical(fit$degrees_of_freedom, 2L))
  mismatched <- dataset
  mismatched$sample_metadata$biological_unit[6] <- "leaf_2"
  expect_error(validate_dataset(mismatched, recipe), "exactly one sample from each group")
})
local({
  metadata <- data.frame(group = rep(c("A", "B"), each = 4L),
                         row.names = paste0("stable_", seq_len(8L)))
  variable <- c(1, 3, 4, 8, 2, 3, 5, 9)
  near_constant <- c(rep(3, 4L), rep(3 + 1e-14, 4L))
  values <- cbind(variable = variable, numerical_noise = near_constant)
  rownames(values) <- rownames(metadata)
  design <- list(group = "group", contrasts = list(list(numerator = "B", denominator = "A")))
  differential <- run_differential(values, metadata, design, "log2")
  reference <- stats::t.test(variable[5:8], variable[1:4], var.equal = TRUE)$p.value
  stable <- differential[differential$feature_id == "variable", ]
  artifact <- differential[differential$feature_id == "numerical_noise", ]
  stopifnot(isTRUE(all.equal(stable$p_value, reference)),
            isTRUE(all.equal(stable$q_value, reference)),
            is.na(artifact$statistic), is.na(artifact$p_value), is.na(artifact$q_value))
  omnibus <- run_omnibus(values, metadata, "group")
  stable <- omnibus[omnibus$feature_id == "variable", ]
  artifact <- omnibus[omnibus$feature_id == "numerical_noise", ]
  stopifnot(isTRUE(all.equal(stable$q_value, stable$p_value)),
            is.na(artifact$statistic), is.na(artifact$p_value), is.na(artifact$q_value))
})

local({
  set.seed(42)
  values <- matrix(rexp(40) + 1, 8, 5,
                   dimnames = list(paste0("s", seq_len(8)), paste0("f", seq_len(5))))
  values[5:8, 1:2] <- values[5:8, 1:2] + 4
  samples <- data.frame(sample_type = rep("sample", 8), group = rep(c("A", "B"), each = 4),
                        row.names = rownames(values))
  ordination <- run_pca(values, samples, "group", 3L)
  stopifnot(identical(ordination$scores$sample, rownames(values)),
            identical(ordination$loadings$feature_id, colnames(values)),
            identical(names(ordination$scores)[2:4], paste0("PC", 1:3)),
            identical(names(ordination$loadings)[2:4], paste0("PC", 1:3)),
            all(ordination$variance$variance_percent > 0),
            sum(ordination$variance$variance_percent) <= 100.0001)
  supervised_recipe <- list(seed = 42L,
    roles = list(column = "sample_type", levels = list(sample = "sample", qc = "QC", blank = "blank")),
    preprocessing = list(blank_filter = list(enabled = FALSE), qc_rsd_filter = list(enabled = FALSE),
      missing_values = list(method = "half_minimum"), normalization = list(method = "none"),
      transformation = list(method = "log2"), scaling = list(method = "pareto")),
    design = list(group = "group"),
    analyses = list(plsda = list(enabled = TRUE, components = 1L, folds = 2L,
                                repeats = 2L, permutations = 19L)))
  progress_steps <- numeric()
  progress_totals <- numeric()
  progress_phases <- character()
  model <- run_supervised(list(raw = values, sample_metadata = samples), supervised_recipe,
    progress = function(phase, completed, total) {
      progress_steps <<- c(progress_steps, completed)
      progress_totals <<- c(progress_totals, total)
      progress_phases <<- c(progress_phases, phase)
    })
  stopifnot(identical(model$status, "validated"), model$summary$groups == 2L,
            nrow(model$scores) == 8L, identical(model$scores$sample, rownames(values)),
            nrow(model$fold_predictions) == 16L,
            all(table(model$fold_predictions$sample) == 2L),
            all(model$fold_predictions$predicted %in% c("A", "B")),
            model$summary$balanced_accuracy > 0.5,
            nrow(model$permutations) == 19L,
            model$summary$permutation_p_value >= 1/20,
            model$summary$permutation_p_value <= 1,
            identical(model$loadings$feature_id, colnames(values)),
            identical(names(model$loadings)[-1L], paste0("LV", seq_len(model$summary$full_fit_components))),
            all(vapply(model$loadings[-1L], function(axis) is.numeric(axis) && all(is.finite(axis)), logical(1))),
            identical(model$vip$feature_id, model$loadings$feature_id),
            identical(names(model$vip), c("feature_id", "vip")),
            is.numeric(model$vip$vip), all(is.finite(model$vip$vip) & model$vip$vip >= 0))
  expected_fits <- model$summary$folds * model$summary$repeats *
    (model$summary$permutations + 1L) + 1L
  permutation_progress <- startsWith(progress_phases, "Permutation ")
  stopifnot(all(progress_totals == expected_fits),
            identical(progress_steps[1L], 0),
            identical(progress_steps[length(progress_steps)], as.double(expected_fits)),
            all(diff(progress_steps) >= 0),
            sum(permutation_progress) == model$summary$folds * model$summary$repeats *
              model$summary$permutations,
            length(unique(progress_phases[permutation_progress])) == model$summary$permutations,
            identical(progress_phases[length(progress_phases)], "PLS-DA complete"))
})

local({
  values <- matrix(c(10, 100, 0, 20, 200, 0, 0, 0, 0,
                     30, 300, 0, 0, 1, 500), nrow = 5L, byrow = TRUE,
                   dimnames = list(paste0("s", seq_len(5L)), c("f1", "f2", "only_holdout")))
  samples <- data.frame(sample_type = rep("sample", 5L), row.names = rownames(values))
  recipe <- list(preprocessing = list(
    blank_filter = list(enabled = FALSE), qc_rsd_filter = list(enabled = FALSE),
    missing_values = list(method = "half_minimum"),
    normalization = list(method = "none"), transformation = list(method = "log2"),
    scaling = list(method = "none")))
  processed <- supervised_preprocess(
    list(raw = values, sample_metadata = samples), recipe, seq_len(5L), seq_len(4L), 5L)
  stopifnot(identical(colnames(processed$train), c("f1", "f2")),
            identical(colnames(processed$test), c("f1", "f2")),
            isTRUE(all.equal(unname(processed$train[3L, ]), log2(c(5, 50)))),
            isTRUE(all.equal(unname(processed$test[1L, ]), log2(c(5, 1)))))
})

cat("MAPP pipeline contract checks passed.\n")
