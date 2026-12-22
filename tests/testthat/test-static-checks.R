testthat::test_that("R scripts and R Markdown parse", {
  testthat::expect_no_error(invisible(parse(file.path(repo_root, "qc_batch_runner.R"))))

  generated_r <- tempfile(fileext = ".R")
  on.exit(unlink(generated_r), add = TRUE)
  template_path <- file.path(repo_root, "sample_QC.Rmd")
  purl_env <- new.env(parent = globalenv())
  purl_env$params <- rmarkdown::yaml_front_matter(template_path)$params
  knitr::purl(template_path, output = generated_r, quiet = TRUE, envir = purl_env)
  testthat::expect_no_error(invisible(parse(generated_r)))

  template_text <- paste(readLines(file.path(repo_root, "sample_QC.Rmd"), warn = FALSE), collapse = "\n")
  testthat::expect_match(template_text, "positive.quantile = 0.99", fixed = TRUE)
  testthat::expect_match(template_text, "hto_singlet_keep_mask", fixed = TRUE)
  testthat::expect_match(template_text, "hto_data <- GetAssayData(seurat, assay = 'HTO', layer = 'data')", fixed = TRUE)
  testthat::expect_match(template_text, "hto_singlet_expression_thresholds", fixed = TRUE)
  testthat::expect_match(template_text, "requireNamespace('scDblFinder'", fixed = TRUE)
  testthat::expect_match(template_text, "scDblFinder::recoverDoublets", fixed = TRUE)
  testthat::expect_match(template_text, "reducedDimNames(hto_sce)", fixed = TRUE)
  testthat::expect_match(template_text, "use.dimred = hto_dimreds$pca", fixed = TRUE)
  testthat::expect_match(template_text, "dimred = hto_dimreds$umap", fixed = TRUE)
  testthat::expect_no_match(template_text, "scran::recoverDoublets", fixed = TRUE)
  testthat::expect_no_match(template_text, "requireNamespace('scran'", fixed = TRUE)
  testthat::expect_match(template_text, "validate_raw_adt_path(params$use_adt, params$raw_adt_path)", fixed = TRUE)
  testthat::expect_match(template_text, "raw_adt_path <- ''", fixed = TRUE)
  testthat::expect_match(template_text, "input_path = params$raw_path, label = 'raw'", fixed = TRUE)
  testthat::expect_match(template_text, "adt_path = raw_adt_path", fixed = TRUE)
  testthat::expect_match(template_text, "drop_empty_features(assay_counts, paste('post-retention', modality))", fixed = TRUE)
  testthat::expect_match(template_text, "adt_matrix_raw <- adt_matrix_raw[final_adt_features, , drop = FALSE]", fixed = TRUE)
  testthat::expect_match(template_text, "resolve_dsb_raw_sizes(raw_matrix, adt_matrix_raw, colnames(seurat), 'DSB background diagnostic')", fixed = TRUE)
  testthat::expect_match(template_text, "resolve_dsb_raw_sizes(raw_matrix, adt_matrix_raw, colnames(seurat), 'DSB normalization')", fixed = TRUE)
  testthat::expect_lt(regexpr("```\\{r apply-filter}", template_text),
                      regexpr("```\\{r post-retention-hto-adt-feature-filter}", template_text))
  testthat::expect_lt(regexpr("```\\{r post-retention-hto-adt-feature-filter}", template_text),
                      regexpr("```\\{r adt-dsb-normalize", template_text))
  testthat::expect_no_match(template_text, "%in% Assays(seurat)", fixed = TRUE)
  testthat::expect_match(template_text, "SeuratObject::Assays(seurat)", fixed = TRUE)
  testthat::expect_match(template_text, "geom_vline(xintercept = hto_threshold, color = 'red'", fixed = TRUE)
  testthat::expect_no_match(template_text, "parse_hto_demux_thresholds", fixed = TRUE)
  testthat::expect_no_match(template_text, "params$hto_positive_quantile", fixed = TRUE)
  testthat::expect_no_match(template_text, "params$hto_filter_doublets_negatives", fixed = TRUE)
  testthat::expect_match(template_text, "use_soupx:        FALSE", fixed = TRUE)
  testthat::expect_match(template_text, "PARAM soupx_contamination", fixed = TRUE)
  testthat::expect_match(template_text, "SoupX::autoEstCont", fixed = TRUE)
  testthat::expect_match(template_text, "rho_fit$dd$useEst", fixed = TRUE)
  testthat::expect_match(template_text, "Accepted SoupX marker rho estimates", fixed = TRUE)
  testthat::expect_no_match(template_text, "SoupX::setDR", fixed = TRUE)
  testthat::expect_no_match(template_text, "SoupX::plotMarkerMap", fixed = TRUE)
  testthat::expect_no_match(template_text, "SoupX::plotMarkerDistribution", fixed = TRUE)
  testthat::expect_match(template_text, "SoupX::adjustCounts(soup_channel, roundToInt = TRUE, verbose = 0)", fixed = TRUE)
  testthat::expect_match(template_text, "soupx_uncorrected_counts <- NULL", fixed = TRUE)
  testthat::expect_match(template_text, "soupx_uncorrected_counts <- seurat", fixed = TRUE)
  testthat::expect_match(template_text, "seurat <- corrected_counts", fixed = TRUE)
  testthat::expect_match(template_text, 'seurat[["RNA_uncorrected"]] <- CreateAssayObject(counts = uncorrected_counts)', fixed = TRUE)
  testthat::expect_match(template_text, 'DefaultAssay(seurat) <- "RNA"', fixed = TRUE)
  testthat::expect_lt(
    regexpr("soupx_uncorrected_counts <- NULL", template_text),
    regexpr("```\\{r soupx-ambient-rna", template_text)
  )
  testthat::expect_match(template_text, "SoupX and CellBender cannot both be enabled", fixed = TRUE)
  testthat::expect_lt(
    regexpr("```\\{r soupx-ambient-rna", template_text),
    regexpr("```\\{r filter-lowly-detected-genes", template_text)
  )
})

testthat::test_that("recoverDoublets is exported by scDblFinder", {
  testthat::skip_if_not_installed("scDblFinder")
  testthat::expect_true("recoverDoublets" %in% getNamespaceExports("scDblFinder"))
})

testthat::test_that("runner forwards separate raw ADT background path", {
  runner_text <- paste(readLines(file.path(repo_root, "qc_batch_runner.R"), warn = FALSE),
                       collapse = "\n")
  testthat::expect_match(runner_text, "\"raw_adt_path\"", fixed = TRUE)
  testthat::expect_match(runner_text, "raw_adt_path     = row[[\"raw_adt_path\"]]", fixed = TRUE)
})

testthat::test_that("sample renders use a per-sample intermediates directory", {
  runner_text <- paste(readLines(file.path(repo_root, "qc_batch_runner.R"), warn = FALSE),
                       collapse = "\n")
  testthat::expect_match(runner_text, "intermediates_dir = sample_intermediates_dir", fixed = TRUE)
  testthat::expect_match(runner_text, "file.path(opt$output_dir, \"intermediates\", sample_name)", fixed = TRUE)
})

testthat::test_that("every FindClusters call names its graph explicitly", {
  for (rmd in c("sample_QC.Rmd", "merge_analysis.Rmd", "integrate_RNA.Rmd")) {
    lines <- readLines(file.path(repo_root, rmd), warn = FALSE)
    calls <- grep("FindClusters\\(", lines, value = TRUE)
    testthat::expect_gt(length(calls), 0L)
    testthat::expect_true(all(grepl("graph.name = ", calls, fixed = TRUE)), info = rmd)
  }
})

testthat::test_that("named graphs and cluster columns work with Seurat", {
  testthat::skip_if_not_installed("Seurat")
  set.seed(1)
  counts <- matrix(rpois(200 * 120, 2), nrow = 200,
                   dimnames = list(paste0("g", 1:200), paste0("c", 1:120)))
  obj <- suppressWarnings(Seurat::CreateSeuratObject(counts))
  obj <- suppressWarnings(Seurat::NormalizeData(obj, verbose = FALSE))
  obj <- suppressWarnings(Seurat::FindVariableFeatures(obj, verbose = FALSE))
  obj <- suppressWarnings(Seurat::ScaleData(obj, verbose = FALSE))
  obj <- suppressWarnings(Seurat::RunPCA(obj, npcs = 10, reduction.name = "PCA_RNA_sample", verbose = FALSE))
  obj <- Seurat::FindNeighbors(obj, reduction = "PCA_RNA_sample", dims = 1:10, assay = "RNA",
                               graph.name = c("RNA_sample_nn", "RNA_sample_snn"), verbose = FALSE)
  obj <- Seurat::FindClusters(obj, graph.name = "RNA_sample_snn", cluster.name = "RNA_sample_clusters",
                              algorithm = 1, verbose = FALSE)
  testthat::expect_true(all(c("RNA_sample_nn", "RNA_sample_snn") %in% names(obj@graphs)))
  testthat::expect_true("RNA_sample_clusters" %in% colnames(obj@meta.data))
})

testthat::test_that("integration level defaults to Sample and accepts Batch and Hash-tag", {
  runner_expressions <- parse(file.path(repo_root, "qc_batch_runner.R"))
  parser_assignment <- Filter(function(expression) {
    is.call(expression) && identical(expression[[1L]], as.name("<-")) &&
      identical(expression[[2L]], as.name("parse_cli_args"))
  }, runner_expressions)[[1L]]
  parser_environment <- new.env(parent = globalenv())
  eval(parser_assignment, envir = parser_environment)

  default_options <- parser_environment$parse_cli_args(c("--run_integration", "TRUE"))
  batch_options <- parser_environment$parse_cli_args(c(
    "--run_integration", "TRUE", "--integration_level", "Batch"
  ))
  testthat::expect_identical(default_options$integration_level, "Sample")
  testthat::expect_identical(batch_options$integration_level, "Batch")
  hashtag_options <- parser_environment$parse_cli_args(c(
    "--run_integration", "TRUE", "--integration_level", "hash-tag"
  ))
  testthat::expect_identical(hashtag_options$integration_level, "Hash-tag")
})

testthat::test_that("SoupX runner option defaults off and rejects CellBender", {
  runner_expressions <- parse(file.path(repo_root, "qc_batch_runner.R"))
  parser_assignment <- Filter(function(expression) {
    is.call(expression) && identical(expression[[1L]], as.name("<-")) &&
      identical(expression[[2L]], as.name("parse_cli_args"))
  }, runner_expressions)[[1L]]
  parser_environment <- new.env(parent = globalenv())
  eval(parser_assignment, envir = parser_environment)

  default_options <- parser_environment$parse_cli_args(character())
  testthat::expect_false(default_options$use_soupx)
  testthat::expect_true(
    "soupx_contamination" %in% names(load_transposed_sample_sheet(
      file.path(repo_root, "samples.csv")
    ))
  )
  testthat::expect_error(
    parser_environment$parse_cli_args(c(
      "--sample_sheet", "samples.csv", "--use_cellbender", "TRUE", "--use_soupx", "TRUE"
    )),
    "cannot be used together"
  )
})

testthat::test_that("runner and SLURM submitter forward SoupX options", {
  runner_text <- paste(readLines(file.path(repo_root, "qc_batch_runner.R"), warn = FALSE),
                       collapse = "\n")
  submitter_text <- paste(readLines(file.path(repo_root, "submit_QC_batch.sh"), warn = FALSE),
                          collapse = "\n")
  testthat::expect_match(runner_text, "use_soupx        = isTRUE(opt$use_soupx)", fixed = TRUE)
  testthat::expect_match(runner_text, 'soupx_contamination = row[["soupx_contamination"]]', fixed = TRUE)
  testthat::expect_match(runner_text, "normalize_sample_soupx_contamination", fixed = TRUE)
  testthat::expect_match(submitter_text, "--use_soupx", fixed = TRUE)
  testthat::expect_no_match(submitter_text, "--soupx_contamination", fixed = TRUE)
})

testthat::test_that("shell launchers parse without submitting jobs", {
  testthat::expect_identical(system2("bash", c("-n", file.path(repo_root, "submit_QC_batch.sh"))), 0L)
  testthat::expect_identical(system2("bash", c("-n", file.path(repo_root, "run_qc_batch_local.sh"))), 0L)
})

testthat::test_that("submitter extracts sample names from transposed header", {
  command <- paste(
    paste("head -n 1", shQuote(file.path(repo_root, "samples.csv")),
          "| cut -d',' --complement -f1 |"),
    "tr ',' '\\n' | tr -d '\\r'"
  )
  sample_names <- system2("bash", c("-c", shQuote(command)), stdout = TRUE)
  testthat::expect_identical(sample_names,
                             c("Control_1", "Control_2", "Treatment_1", "Pool_1"))
})