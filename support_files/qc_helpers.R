read_feature_reference_names <- function(feature_reference_path) {
  if (length(feature_reference_path) != 1L || is.na(feature_reference_path) ||
      !nzchar(trimws(feature_reference_path)) || !file.exists(feature_reference_path)) {
    stop("feature_reference_path must point to an existing file.", call. = FALSE)
  }

  feature_reference <- read.csv(feature_reference_path, stringsAsFactors = FALSE)
  if (!"name" %in% colnames(feature_reference)) {
    stop("Feature reference is missing the required 'name' column: ",
         feature_reference_path, call. = FALSE)
  }

  feature_names <- unique(trimws(as.character(feature_reference$name)))
  feature_names <- feature_names[!is.na(feature_names) & nzchar(feature_names)]
  if (length(feature_names) == 0L) {
    stop("Feature reference contains no non-empty feature names: ",
         feature_reference_path, call. = FALSE)
  }

  feature_names
}

centered_rolling_mean <- function(values, window) {
  n <- length(values)
  if (length(window) != 1L || is.na(window) || window < 1L ||
      window != floor(window) || window %% 2L != 1L || window > n) {
    stop("Rolling mean window must be an odd integer between 1 and length(values).",
         call. = FALSE)
  }
  if (any(!is.finite(values))) {
    stop("Rolling mean values must be finite.", call. = FALSE)
  }

  half_window <- (window - 1L) %/% 2L
  # Center before accumulating to limit cancellation, and keep flat windows
  # exactly flat so rounding does not invent local minima on plateaus.
  baseline <- values[[1L]]
  prefix <- c(0, cumsum(values - baseline))
  n_windows <- n - window + 1L
  starts <- seq_len(n_windows)
  ends <- starts + window - 1L
  means <- baseline + (prefix[ends + 1L] - prefix[starts]) / window
  changes <- c(0, cumsum(values[-1L] != values[-n]))
  constant <- changes[ends] == changes[starts]
  means[constant] <- values[starts[constant]]
  result <- rep(NA_real_, n)
  result[seq_len(n_windows) + half_window] <- means
  result
}

find_ambient_shelf <- function(bc_rank_data, cell_count_threshold,
                               smooth_fun = centered_rolling_mean) {
  valid_slope <- bc_rank_data[
    bc_rank_data$UMI_counts > 0 & !is.na(bc_rank_data$moving_slope),
    , drop = FALSE
  ]
  ambient_peak <- NULL
  ambient_shelf <- NULL
  first_drop_rank <- NA_real_
  second_drop_rank <- NA_real_
  average_ambient_rna_umi <- NA_real_

  if (nrow(valid_slope) > 20L) {
    slope_vals <- valid_slope$moving_slope
    smooth_k <- max(11L, as.integer(0.005 * length(slope_vals)))
    if (smooth_k %% 2L == 0L) smooth_k <- smooth_k + 1L
    smooth_k <- min(smooth_k, length(slope_vals) - (1L - length(slope_vals) %% 2L))
    slope_smooth <- smooth_fun(slope_vals, smooth_k)

    finite_idx <- which(is.finite(slope_smooth))
    if (length(finite_idx) >= 3L) {
      slope_finite <- slope_smooth[finite_idx]
      local_min_finite_idx <- which(
        slope_finite[2:(length(slope_finite) - 1L)] <= slope_finite[1:(length(slope_finite) - 2L)] &
          slope_finite[2:(length(slope_finite) - 1L)] <= slope_finite[3:length(slope_finite)]
      ) + 1L

      if (length(local_min_finite_idx) >= 2L) {
        local_min_idx <- finite_idx[local_min_finite_idx]
        deep_cutoff <- as.numeric(stats::quantile(slope_finite, probs = 0.20, names = FALSE))
        deep_min_idx <- local_min_idx[slope_smooth[local_min_idx] <= deep_cutoff]
        selected_min_idx <- if (length(deep_min_idx) >= 2L) {
          deep_min_idx
        } else {
          local_min_idx[order(slope_smooth[local_min_idx])[seq_len(min(2L, length(local_min_idx)))]]
        }

        if (length(selected_min_idx) >= 2L) {
          selected_min_idx <- sort(selected_min_idx)
          first_drop_rank <- valid_slope$rank[selected_min_idx[1L]]
          second_drop_rank <- valid_slope$rank[selected_min_idx[2L]]
          shelf_candidates <- valid_slope[
            valid_slope$rank > first_drop_rank & valid_slope$rank < second_drop_rank,
            , drop = FALSE
          ]
          if (nrow(shelf_candidates) > 0L) {
            ambient_shelf <- shelf_candidates
            average_ambient_rna_umi <- mean(ambient_shelf$UMI_counts, na.rm = TRUE)
            ambient_peak <- shelf_candidates[which.min(abs(shelf_candidates$moving_slope)), , drop = FALSE]
          }
        }
      }
    }
  }

  if (is.null(ambient_peak) && nrow(valid_slope) > 0L) {
    fallback_set <- valid_slope
    if (is.finite(cell_count_threshold)) {
      fallback_set <- valid_slope[valid_slope$UMI_counts <= cell_count_threshold, , drop = FALSE]
    }
    if (nrow(fallback_set) > 0L) {
      ambient_shelf <- fallback_set
      average_ambient_rna_umi <- mean(ambient_shelf$UMI_counts, na.rm = TRUE)
      ambient_peak <- fallback_set[which.min(abs(fallback_set$moving_slope)), , drop = FALSE]
    }
  }

  list(
    ambient_shelf = ambient_shelf,
    ambient_peak = ambient_peak,
    first_drop_rank = first_drop_rank,
    second_drop_rank = second_drop_rank,
    average_ambient_rna_umi = average_ambient_rna_umi
  )
}

barcode_plot_indices <- function(n, landmarks = integer(), max_points = 50000L) {
  if (n <= max_points) return(seq_len(n))
  linear_n <- max_points %/% 2L
  log_n <- max_points - linear_n
  indices <- c(
    round(seq(1, n, length.out = linear_n)),
    round(exp(seq(0, log(n), length.out = log_n))),
    landmarks
  )
  sort(unique(as.integer(indices[is.finite(indices) & indices >= 1 & indices <= n])))
}

select_10x_assay_matrix <- function(x, feature_types, label, input_path) {
  if (inherits(x, "Matrix") || is.matrix(x)) return(x)
  if (!is.list(x) || length(x) == 0L) {
    stop("Unsupported ", label, " input format at: ", input_path, call. = FALSE)
  }
  if (length(x) == 1L) return(x[[1L]])
  if (is.null(names(x)) || !any(nzchar(names(x)))) {
    stop("Multiple unnamed matrices detected in ", label, " input: ", input_path,
         call. = FALSE)
  }

  for (feature_type in feature_types) {
    match_idx <- which(tolower(names(x)) == tolower(feature_type))
    if (length(match_idx) > 0L) return(x[[match_idx[[1L]]]])
  }

  stop(
    "Could not find a requested feature type (", paste(feature_types, collapse = ", "),
    ") in ", label, " input: ", input_path,
    call. = FALSE
  )
}

validate_raw_adt_path <- function(use_adt, raw_adt_path) {
  if (!isTRUE(use_adt)) return(invisible(NULL))

  if (length(raw_adt_path) != 1L) {
    stop("raw_adt_path must be a single path when provided.", call. = FALSE)
  }
  if (is.na(raw_adt_path) || !nzchar(trimws(raw_adt_path))) return(invisible(NULL))
  if (!file.exists(raw_adt_path)) {
    stop("raw_adt_path must point to an existing raw ADT matrix when provided.",
         call. = FALSE)
  }

  invisible(raw_adt_path)
}

# Seurat rewrites '_' to '-' in feature names; do it up front so all matrices agree.
# Background-droplet bounds on log10 scale; NA overrides fall back to defaults.
resolve_dsb_raw_sizes <- function(raw_rna, raw_adt, retained_barcodes = character(), label = 'DSB') {
  if (is.null(raw_rna) || is.null(raw_adt)) {
    stop(label, ' requires raw RNA and raw ADT matrices.', call. = FALSE)
  }
  if (is.null(colnames(raw_rna)) || is.null(colnames(raw_adt))) {
    stop(label, ' raw matrices must have barcode column names.', call. = FALSE)
  }

  common_barcodes <- intersect(colnames(raw_rna), colnames(raw_adt))
  if (length(common_barcodes) == 0L) {
    stop(label, ' could not align raw RNA and raw ADT barcodes.', call. = FALSE)
  }

  rna_totals <- Matrix::colSums(raw_rna[, common_barcodes, drop = FALSE])
  prot_totals <- Matrix::colSums(raw_adt[, common_barcodes, drop = FALSE])
  rna_size <- log10(pmax(as.numeric(rna_totals), 1))
  prot_size <- log10(pmax(as.numeric(prot_totals), 1))

  if (max(rna_totals) <= 1) {
    stop(label, ' raw RNA totals are zero or one for every common barcode; cannot compute rna.size.',
         call. = FALSE)
  }
  if (max(prot_totals) <= 1) {
    stop(label, ' raw ADT totals are zero or one for every common barcode; cannot compute prot.size.',
         call. = FALSE)
  }

  retained_barcodes <- intersect(common_barcodes, retained_barcodes)
  list(
    common_barcodes = common_barcodes,
    rna_totals = rna_totals,
    prot_totals = prot_totals,
    rna_size = rna_size,
    prot_size = prot_size,
    retained_barcodes = retained_barcodes,
    is_background = !(common_barcodes %in% retained_barcodes)
  )
}

resolve_dsb_background_thresholds <- function(rna_size, prot_size, is_background,
                                              rna_max = NA, prot_min = NA, prot_max = NA,
                                              cell_rna_min = NA) {
  if (is.na(rna_max) && is.na(cell_rna_min)) {
    stop('dsb background RNA cap needs rna_max or cell_rna_min.', call. = FALSE)
  }
  list(
    rna_max  = if (!is.na(rna_max))  rna_max  else log10(cell_rna_min),
    prot_min = if (!is.na(prot_min)) prot_min else stats::quantile(prot_size[is_background], 0.25, names = FALSE),
    prot_max = if (!is.na(prot_max)) prot_max else stats::quantile(prot_size[is_background], 0.999, names = FALSE)
  )
}

normalize_feature_names <- function(names) {
  gsub("_", "-", names, fixed = TRUE)
}

dash_feature_names <- function(mat) {
  if (is.null(mat)) return(NULL)
  new_names <- normalize_feature_names(rownames(mat))
  if (anyDuplicated(new_names)) {
    stop("Feature names collide after '_' -> '-' conversion: ",
         paste(unique(new_names[duplicated(new_names)]), collapse = ", "), call. = FALSE)
  }
  rownames(mat) <- new_names
  mat
}

# Removes all-zero, zero-variance, or zero-mean features; returns the kept matrix and a per-feature report.
drop_empty_features <- function(mat, modality) {
  n_cells <- ncol(mat)
  feature_names <- rownames(mat)
  nonzero_counts <- Matrix::rowSums(mat != 0)
  all_zero <- nonzero_counts == 0
  high_zero_fraction <- (n_cells - nonzero_counts) / n_cells > 0.95
  row_means <- Matrix::rowMeans(mat)
  row_var <- if (n_cells > 1L) {
    (Matrix::rowSums(mat^2) - n_cells * row_means^2) / (n_cells - 1L)
  } else {
    rep(0, nrow(mat))
  }
  zero_var <- row_var <= 1e-12 * pmax(1, row_means^2)
  mean_zero <- row_means == 0
  reason <- ifelse(all_zero, 'all zero',
           ifelse(high_zero_fraction, '>95% zeros',
             ifelse(zero_var, 'zero variance',
               ifelse(mean_zero, 'mean zero', NA_character_))))
  removed <- !is.na(reason)
  if (all(removed)) {
    stop(modality, ' matrix has no non-empty features after filtering.', call. = FALSE)
  }
  report <- data.frame(
    feature = feature_names,
    status = ifelse(removed, 'removed', 'kept'),
    reason = reason,
    stringsAsFactors = FALSE
  )
  list(matrix = mat[!removed, , drop = FALSE], report = report)
}

split_antibody_capture <- function(ab_matrix, feature_names, hto_features) {
  if (is.null(rownames(ab_matrix))) {
    stop("Antibody Capture matrix must have feature row names.", call. = FALSE)
  }

  explicit_hto_names <- trimws(strsplit(as.character(hto_features), "[;,]")[[1L]])
  explicit_hto_names <- unique(explicit_hto_names[nzchar(explicit_hto_names)])

  # Without a feature reference (HTO-only runs), HTOs come from hto_features alone.
  if (is.null(feature_names)) {
    if (length(explicit_hto_names) == 0L) {
      stop("hto_features must be set when no feature reference is provided.", call. = FALSE)
    }
    missing_hto_rows <- setdiff(explicit_hto_names, rownames(ab_matrix))
    if (length(missing_hto_rows) > 0L) {
      stop("HTO feature names missing from Antibody Capture matrix: ",
           paste(missing_hto_rows, collapse = ", "), call. = FALSE)
    }
    return(list(hto = ab_matrix[explicit_hto_names, , drop = FALSE], adt = NULL))
  }

  missing_matrix_names <- setdiff(feature_names, rownames(ab_matrix))
  if (length(missing_matrix_names) > 0L) {
    stop("Feature reference names missing from Antibody Capture matrix: ",
         paste(missing_matrix_names, collapse = ", "), call. = FALSE)
  }

  missing_hto_names <- setdiff(explicit_hto_names, feature_names)
  if (length(missing_hto_names) > 0L) {
    stop("HTO feature names not found in feature reference: ",
         paste(missing_hto_names, collapse = ", "), call. = FALSE)
  }

  hto_names <- intersect(explicit_hto_names, feature_names)
  adt_names <- setdiff(feature_names, hto_names)

  list(
    hto = if (length(hto_names) > 0L) ab_matrix[hto_names, , drop = FALSE] else NULL,
    adt = if (length(adt_names) > 0L) ab_matrix[adt_names, , drop = FALSE] else NULL
  )
}

build_mad_table <- function(values, med, mad) {
  mad_level <- 5:-5
  empirical_cdf <- ecdf(values)
  filter_threshold <- med + mad_level * mad
  percentiles <- empirical_cdf(filter_threshold)
  data.frame(
    mad = mad_level,
    filter_threshold = filter_threshold,
    percent_below = percentiles,
    cells_below = percentiles * length(values),
    percent_above = 1 - percentiles,
    cells_above = (1 - percentiles) * length(values)
  )
}

resolve_adt_count_thresholds <- function(values, min_override = NA_real_, max_override = NA_real_) {
  values <- values[!is.na(values)]
  if (length(values) == 0L) {
    stop("Cannot resolve ADT count thresholds without non-missing values.", call. = FALSE)
  }

  median_value <- stats::median(values)
  mad_value <- stats::median(abs(values - median_value))
  list(
    median = median_value,
    mad = mad_value,
    min = if (is.na(min_override)) median_value - 4 * mad_value else min_override,
    max = if (is.na(max_override)) Inf else max_override
  )
}

adt_count_keep_mask <- function(values, min_threshold, max_threshold, enabled = TRUE) {
  if (!isTRUE(enabled)) return(rep(TRUE, length(values)))
  !is.na(values) & values > min_threshold & values <= max_threshold
}

hto_singlet_keep_mask <- function(hto_class) {
  !is.na(hto_class) & as.character(hto_class) == "Singlet"
}

hto_id_keep_mask <- function(hash_id, hto_ids_to_keep = "",
                             available_hto_ids = unique(hash_id)) {
  if (length(hto_ids_to_keep) != 1L) {
    stop("hto_ids_to_keep must be a single comma- or semicolon-separated string.",
         call. = FALSE)
  }
  if (is.na(hto_ids_to_keep) || !nzchar(trimws(hto_ids_to_keep))) {
    return(rep(TRUE, length(hash_id)))
  }

  keep_ids <- trimws(strsplit(as.character(hto_ids_to_keep), "[;,]")[[1L]])
  keep_ids <- unique(keep_ids[nzchar(keep_ids)])
  if (length(keep_ids) == 0L) {
    stop("hto_ids_to_keep must contain at least one HTO ID when not blank.",
         call. = FALSE)
  }
  normalized_keep_ids <- normalize_feature_names(keep_ids)
  missing_ids <- keep_ids[!normalized_keep_ids %in% normalize_feature_names(available_hto_ids)]
  if (length(missing_ids) > 0L) {
    stop("Requested HTO IDs not found in the HTO assay: ",
         paste(missing_ids, collapse = ", "), call. = FALSE)
  }

  !is.na(hash_id) & normalize_feature_names(as.character(hash_id)) %in% normalized_keep_ids
}

resolve_hto_doublet_dimreds <- function(reduced_dim_names) {
  reduced_dim_names <- as.character(reduced_dim_names)
  pca_names <- reduced_dim_names[grepl("pca", reduced_dim_names, ignore.case = TRUE)]
  umap_names <- reduced_dim_names[grepl("umap", reduced_dim_names, ignore.case = TRUE)]
  if (length(pca_names) == 0L || length(umap_names) == 0L) {
    stop("SingleCellExperiment conversion must preserve PCA and UMAP reduced dimensions.",
         call. = FALSE)
  }

  list(pca = pca_names[[1L]], umap = umap_names[[1L]])
}

hto_singlet_expression_thresholds <- function(expression_matrix, hto_class, hash_id) {
  feature_names <- rownames(expression_matrix)
  cell_names <- colnames(expression_matrix)
  if (is.null(feature_names) || is.null(cell_names)) {
    stop("HTO expression matrix must have feature and cell names.", call. = FALSE)
  }

  if (!is.null(names(hto_class)) && !is.null(names(hash_id))) {
    hto_class <- hto_class[cell_names]
    hash_id <- hash_id[cell_names]
  }
  if (length(hto_class) != length(cell_names) || length(hash_id) != length(cell_names)) {
    stop("HTO classification metadata must match the expression matrix cells.", call. = FALSE)
  }

  hto_class <- as.character(hto_class)
  hash_id <- as.character(hash_id)
  thresholds <- stats::setNames(rep(NA_real_, length(feature_names)), feature_names)
  for (feature_name in feature_names) {
    singlet_cells <- !is.na(hto_class) & hto_class == "Singlet" &
      !is.na(hash_id) & hash_id == feature_name
    expression_values <- as.numeric(expression_matrix[feature_name, singlet_cells, drop = TRUE])
    expression_values <- expression_values[is.finite(expression_values)]
    if (length(expression_values) > 0L) {
      thresholds[[feature_name]] <- min(expression_values)
    }
  }

  thresholds
}

resolve_soupx_contamination <- function(value = NA_real_) {
  if (is.null(value) || length(value) == 0L) return(NA_real_)
  if (length(value) != 1L) {
    stop("soupx_contamination must be a single number or NA.", call. = FALSE)
  }
  if (is.na(value)) return(NA_real_)

  if (is.character(value)) {
    value <- trimws(value)
    if (toupper(value) == "NA" || !nzchar(value)) return(NA_real_)
  }

  contamination <- suppressWarnings(as.numeric(value))
  if (length(contamination) != 1L ||
      is.na(contamination) || !is.finite(contamination) ||
      contamination < 0 || contamination >= 1) {
    stop("soupx_contamination must be NA or a number in [0, 1).", call. = FALSE)
  }

  contamination
}

normalize_sample_soupx_contamination <- function(values, sample_names) {
  if (length(values) != length(sample_names)) {
    stop("SoupX contamination values must match the sample-name count.", call. = FALSE)
  }

  vapply(seq_along(values), function(i) {
    tryCatch(
      resolve_soupx_contamination(values[[i]]),
      error = function(e) {
        stop(
          "Invalid soupx_contamination for sample '", sample_names[[i]],
          "': ", conditionMessage(e),
          call. = FALSE
        )
      }
    )
  }, numeric(1L), USE.NAMES = FALSE)
}

align_soupx_matrices <- function(raw_counts, filtered_counts) {
  validate_matrix <- function(mat, label) {
    if (!(inherits(mat, "Matrix") || is.matrix(mat)) ||
        is.null(rownames(mat)) || is.null(colnames(mat)) ||
        anyDuplicated(rownames(mat)) || anyDuplicated(colnames(mat))) {
      stop("SoupX ", label, " counts must be a matrix with unique feature and barcode names.",
           call. = FALSE)
    }
  }
  validate_matrix(raw_counts, "raw")
  validate_matrix(filtered_counts, "filtered")

  common_features <- intersect(rownames(filtered_counts), rownames(raw_counts))
  missing_barcodes <- setdiff(colnames(filtered_counts), colnames(raw_counts))
  if (length(common_features) == 0L || length(missing_barcodes) > 0L) {
    stop(
      "SoupX requires shared genes and all filtered barcodes in the raw matrix; ",
      length(common_features), " shared genes and ", length(missing_barcodes),
      " filtered barcodes missing from raw input.",
      call. = FALSE
    )
  }

  list(
    tod = raw_counts[common_features, , drop = FALSE],
    toc = filtered_counts[common_features, , drop = FALSE]
  )
}

replicate_groups_for_library <- function(metadata, library_id, use_hashtag) {
  if (!isTRUE(use_hashtag)) {
    return(rep(library_id, nrow(metadata)))
  }

  required <- c("HTO_sample", "replicate_id")
  missing <- setdiff(required, colnames(metadata))
  if (length(missing) > 0L) {
    stop("Hashtagged library '", library_id, "' is missing metadata: ",
         paste(missing, collapse = ", "), ". Re-run its sample QC.", call. = FALSE)
  }
  hto <- as.character(metadata$HTO_sample)
  replicate <- as.character(metadata$replicate_id)
  if (anyNA(hto) || any(!nzchar(trimws(hto))) ||
      anyNA(replicate) || any(!nzchar(trimws(replicate))) ||
      any(replicate != paste(library_id, hto, sep = "_"))) {
    stop("Invalid HTO_sample or replicate_id for library '", library_id,
         "'. Re-run its sample QC to restore library-qualified replicate IDs.",
         call. = FALSE)
  }
  replicate
}

validate_replicate_groups <- function(metadata) {
  required <- c("replicate_sample_id", "library_id")
  missing <- setdiff(required, colnames(metadata))
  if (length(missing) > 0L) {
    stop("Merged object is missing replicate grouping metadata: ",
         paste(missing, collapse = ", "),
         ". Re-merge the per-sample QC objects before rendering this report.",
         call. = FALSE)
  }
  groups <- as.character(metadata$replicate_sample_id)
  libraries <- as.character(metadata$library_id)
  if (anyNA(groups) || any(!nzchar(trimws(groups))) ||
      anyNA(libraries) || any(!nzchar(trimws(libraries)))) {
    stop("Replicate grouping or library IDs are missing or blank. Re-merge the per-sample QC objects.",
         call. = FALSE)
  }
  pairs <- unique(data.frame(group = groups, library = libraries, stringsAsFactors = FALSE))
  if (anyDuplicated(pairs$group)) {
    stop("Replicate sample IDs are shared across libraries. Resolve the conflicting IDs and re-merge.",
         call. = FALSE)
  }
  invisible(TRUE)
}

load_transposed_sample_sheet <- function(path,
                                         required_fields = c("sample_name", "filtered_path", "raw_path")) {
  sheet <- read.csv(
    path,
    stringsAsFactors = FALSE,
    strip.white = TRUE,
    check.names = FALSE,
    colClasses = "character"
  )
  if (ncol(sheet) < 2L || !identical(names(sheet)[[1L]], "field")) {
    stop("Transposed sample sheet must start with a 'field' column and at least one sample column.",
         call. = FALSE)
  }

  fields <- trimws(sheet[[1L]])
  if (anyNA(fields) || any(!nzchar(fields))) {
    stop("Sample sheet contains an empty field name.", call. = FALSE)
  }
  if (anyDuplicated(fields)) {
    stop("Duplicate field names found in transposed sample sheet.", call. = FALSE)
  }

  sample_names <- names(sheet)[-1L]
  if (anyNA(sample_names) || any(!nzchar(sample_names)) || anyDuplicated(sample_names)) {
    stop("Sample columns must have non-empty, unique names.", call. = FALSE)
  }

  missing_fields <- setdiff(required_fields, fields)
  if (length(missing_fields) > 0L) {
    stop("Sample sheet is missing required field(s): ",
         paste(missing_fields, collapse = ", "), call. = FALSE)
  }

  sample_sheet <- as.data.frame(t(as.matrix(sheet[-1L])), stringsAsFactors = FALSE,
                                optional = TRUE)
  names(sample_sheet) <- fields
  rownames(sample_sheet) <- NULL

  if (!identical(as.character(sample_sheet$sample_name), sample_names)) {
    stop("Each sample_name field value must match its sample column header.", call. = FALSE)
  }
  for (field in required_fields) {
    values <- sample_sheet[[field]]
    if (anyNA(values) || any(!nzchar(trimws(values)))) {
      stop("Required field '", field, "' contains a blank value.", call. = FALSE)
    }
  }
  if (anyDuplicated(sample_sheet$sample_name)) {
    stop("Duplicate sample_name entries found in sample sheet.", call. = FALSE)
  }

  sample_sheet
}

select_sample_rows <- function(sample_sheet, sample_name) {
  if (is.null(sample_name)) return(sample_sheet)

  selected <- sample_sheet[sample_sheet$sample_name == sample_name, , drop = FALSE]
  if (nrow(selected) == 0L) {
    stop("Sample '", sample_name, "' not found in sample sheet.", call. = FALSE)
  }
  selected
}