# Shared scientific fit/apply helpers. Publication stays with the declared SDK writers.
.atac_fit_reference <- function(readers, params, context, .score = FALSE) {
  genomic <- readers$genomic_source()
  library <- readers$motif_library()
  cached <- readers$motif_match_set()
  source_cells <- as.character(context$inputs$matrix$cells)
  source_features <- as.character(context$inputs$matrix$features)
  if (!identical(source_cells,
      as.character(unlist(genomic$cell_id, use.names = FALSE))) ||
      !identical(source_features, vapply(genomic$peaks,
        function(x) .atac_scalar(x$feature_id), character(1))) ||
      !identical(.atac_scalar(genomic$feature_type), "peak") ||
      !nzchar(.atac_scalar(genomic$genome_provider)))
    .atac_fail("authenticated source is not one ordered peak matrix with a genome provider")
  provider <- .atac_scalar(genomic$genome_provider)
  genome <- tryCatch(getExportedValue(provider, provider), error = identity)
  if (inherits(genome, "error") || !inherits(genome, "BSgenome"))
    .atac_fail("core-attested provider did not export a BSgenome singleton")
  provider_builds <- unique(stats::na.omit(as.character(
    GenomeInfoDb::genome(genome))))
  if (length(provider_builds) != 1L || !identical(provider_builds[[1L]],
      .atac_scalar(genomic$genome_build)))
    .atac_fail("installed genome provider build differs from the authenticated matrix build")
  library_row <- library$library
  if (nzchar(.atac_scalar(library_row$organism)) &&
      !identical(.atac_scalar(library_row$organism),
        .atac_scalar(genomic$organism)))
    .atac_fail("motif library organism differs from matrix organism")
  if (nzchar(.atac_scalar(library_row$genome_build)) &&
      !identical(.atac_scalar(library_row$genome_build),
        .atac_scalar(genomic$genome_build)))
    .atac_fail("motif library build differs from matrix genome build")
  full_ranges <- .atac_peak_ranges(genomic, provider)
  ranges <- full_ranges
  filtered <- .atac_filter_seqlevels(ranges, genome, params)
  ranges <- ranges[filtered$keep]
  features <- source_features[filtered$keep]
  chunks <- split(source_cells,
    ceiling(seq_along(source_cells) / as.integer(params$chunk_size)))
  pieces <- lapply(chunks, function(cells) {
    piece <- readers$chunks(features = source_features,
      cells = as.character(cells))
    if (!identical(as.character(piece$feature_id), source_features) ||
        !identical(as.character(piece$cell_id), as.character(cells)))
      .atac_fail("typed slice changed authenticated feature or cell order")
    methods::as(Matrix::Matrix(piece$values[filtered$keep, , drop = FALSE],
      sparse = TRUE), "dgCMatrix")
  })
  counts <- methods::as(do.call(cbind, pieces), "dgCMatrix")
  dimnames(counts) <- list(features, source_cells)
  materialized_dimensions <- as.integer(dim(counts))
  materialized_nonzeros <- as.integer(Matrix::nnzero(counts))
  materialized_bytes <- as.numeric(utils::object.size(counts))
  nonzero <- Matrix::rowSums(counts) > 0
  if (!any(nonzero)) .atac_fail("selected peak matrix contains no nonzero peaks")
  counts <- counts[nonzero, , drop = FALSE]
  ranges <- ranges[nonzero]
  features <- features[nonzero]
  motifs <- .atac_motifs(library, params$motifs)
  motif_meta <- data.frame(motif_key = names(motifs),
    motif_id = vapply(motifs, TFBSTools::ID, character(1)),
    motif_name = vapply(motifs, TFBSTools::name, character(1)),
    stringsAsFactors = FALSE)
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = counts), rowRanges = ranges,
    colData = S4Vectors::DataFrame(cell_id = source_cells,
      row.names = source_cells))
  se <- chromVAR::addGCBias(se, genome = genome)
  previous <- tryCatch(BiocParallel::registered(), error = identity)
  suppressWarnings(BiocParallel::register(BiocParallel::SerialParam(),
    default = TRUE))
  on.exit(if (is.list(previous) && length(previous)) try(
    suppressWarnings(BiocParallel::register(previous[[1L]], default = TRUE)),
    silent = TRUE), add = TRUE)
  match_source <- if (is.null(params$motif_match_set)) "computed" else
    "registry"
  matches <- if (identical(match_source, "computed"))
    motifmatchr::matchMotifs(pwms = motifs, subject = se,
      genome = genome, p.cutoff = as.numeric(params$motif_p_cutoff),
      w = as.integer(params$motif_w)) else
    .atac_cached_matches(cached, features, params$motifs, library, genomic)
  assay <- if (inherits(matches, "SummarizedExperiment"))
    SummarizedExperiment::assay(matches) else matches
  match_counts <- Matrix::colSums(assay)
  keep <- match_counts >= as.integer(params$min_motif_peaks)
  if (!is.null(params$max_motif_peaks)) keep <- keep &
    match_counts <= as.integer(params$max_motif_peaks)
  if (!any(keep)) .atac_fail("no motifs remain after peak-count filters")
  matches <- matches[, keep, drop = FALSE]
  assay <- if (inherits(matches, "SummarizedExperiment"))
    SummarizedExperiment::assay(matches) else matches
  match_counts <- as.integer(match_counts[keep])
  motif_meta <- motif_meta[match(colnames(assay), motif_meta$motif_key),
    , drop = FALSE]
  rng_before_background <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    get(".Random.seed", envir = .GlobalEnv) else NULL
  background <- .atac_background(se, params, .audit = TRUE)
  expectation <- chromVAR::computeExpectations(se)

  kernel <- match(features, source_features)
  full_expectation <- stats::setNames(numeric(length(source_features)), source_features)
  full_expectation[kernel] <- as.numeric(expectation)
  annotation_data <- if (inherits(matches, "SummarizedExperiment"))
    SummarizedExperiment::colData(matches) else S4Vectors::DataFrame(row.names = colnames(assay))
  state <- list(schema = "scwbATAC.chromvar.fitted_state.v1",
    full_features = source_features, full_ranges = full_ranges,
    seqlevel_mask = filtered$keep, kernel_features = features,
    kernel_indices = as.integer(kernel), ranges = ranges,
    fit_cells = source_cells,
    gc = as.numeric(SummarizedExperiment::rowData(se)$bias),
    healthy_peak_totals = as.numeric(Matrix::rowSums(counts)),
    expectation = expectation, full_expectation = full_expectation,
    matches = assay, annotation_data = annotation_data,
    motif_metadata = motif_meta, motifs = motifs[match(colnames(assay), names(motifs))],
    matched_peaks = match_counts, background_indices = background$indices,
    background_bias = background$bias, background_bias_attempt = background$attempt,
    zero_reference_policy = "reject_positive_query",
    rng = list(kind = RNGkind(), before_background = rng_before_background),
    params = params,
    backend = list(chromVAR = as.character(utils::packageVersion("chromVAR")),
      Matrix = as.character(utils::packageVersion("Matrix")),
      R = as.character(getRversion()),
      BiocParallel = as.character(utils::packageVersion("BiocParallel")),
      SummarizedExperiment = as.character(utils::packageVersion("SummarizedExperiment")),
      TFBSTools = as.character(utils::packageVersion("TFBSTools")),
      motifmatchr = as.character(utils::packageVersion("motifmatchr")),
      kernel = "chromVAR:::compute_deviations_single",
      minimum_expected_fragments = 1,
      execution = "BiocParallel::SerialParam",
      kernel_arguments = names(formals(utils::getFromNamespace("compute_deviations_single", "chromVAR")))),
    source = list(matrix_id = .atac_scalar(genomic$matrix_id),
      organism = .atac_scalar(genomic$organism), genome_build = .atac_scalar(genomic$genome_build),
      genome_provider = provider, genome_provider_version = as.character(utils::packageVersion(provider)),
      motif_library = .atac_scalar(library$motif_library), library = library_row,
      motif_match_set = params$motif_match_set, motif_match_source = match_source),
    fit_info = list(filtered = filtered,
      materialized_dimensions = materialized_dimensions,
      materialized_nonzeros = materialized_nonzeros, materialized_bytes = materialized_bytes))
  list(model = state, counts = counts,
    deviations = if (.score) .atac_score_reference(state, counts) else NULL)
}

.atac_with_serial <- function(code) {
  previous <- tryCatch(BiocParallel::registered(), error = identity)
  suppressWarnings(BiocParallel::register(BiocParallel::SerialParam(), default = TRUE))
  on.exit(if (is.list(previous) && length(previous)) try(
    suppressWarnings(BiocParallel::register(previous[[1L]], default = TRUE)), silent = TRUE), add = TRUE)
  force(code)
}

.atac_validate_fitted_state <- function(model) {
  if (!is.list(model) || !identical(model$schema, "scwbATAC.chromvar.fitted_state.v1"))
    .atac_fail("unsupported fitted chromVAR state")
  if (!identical(model$backend$chromVAR, as.character(utils::packageVersion("chromVAR"))) ||
      !identical(model$backend$Matrix, as.character(utils::packageVersion("Matrix"))) ||
      !identical(model$backend$kernel, "chromVAR:::compute_deviations_single") ||
      !identical(model$backend$minimum_expected_fragments, 1) ||
      !identical(model$backend$kernel_arguments, names(formals(utils::getFromNamespace("compute_deviations_single", "chromVAR")))))
    .atac_fail("fitted chromVAR backend version differs from the active backend")
  if (!identical(model$zero_reference_policy, "reject_positive_query"))
    .atac_fail("unsupported healthy-zero reference policy")
  features <- model$full_features; kernel <- model$kernel_indices
  if (!length(features) || anyNA(features) || anyDuplicated(features) ||
      !length(kernel) || anyNA(kernel) || anyDuplicated(kernel) ||
      any(kernel < 1L | kernel > length(features)) ||
      !identical(features[kernel], model$kernel_features) ||
      length(model$seqlevel_mask) != length(features) || anyNA(model$seqlevel_mask) ||
      !all(model$seqlevel_mask[kernel]) || length(model$expectation) != length(kernel) ||
      any(!is.finite(model$expectation) | model$expectation <= 0) ||
      length(model$full_expectation) != length(features) ||
      !identical(as.numeric(model$full_expectation[kernel]), as.numeric(model$expectation)) ||
      any(model$full_expectation[-kernel] != 0) ||
      !identical(as.integer(dim(model$matches)), c(length(kernel), nrow(model$motif_metadata))) ||
      !identical(rownames(model$matches), model$kernel_features) ||
      !identical(colnames(model$matches), model$motif_metadata$motif_key) ||
      nrow(model$background_indices) != length(kernel) ||
      anyNA(model$background_indices) || any(!is.finite(model$background_indices)) ||
      any(model$background_indices != floor(model$background_indices)) ||
      any(model$background_indices < 1L | model$background_indices > length(kernel)) ||
      length(model$gc) != length(kernel) || any(!is.finite(model$gc) | model$gc < 0 | model$gc > 1) ||
      length(model$full_ranges) != length(features) || !identical(names(model$full_ranges), features))
    .atac_fail("fitted chromVAR axes, expectation, matches or background indices are invalid")
  invisible(TRUE)
}

.atac_score_reference <- function(model, counts) {
  .atac_validate_fitted_state(model)
  if (!identical(rownames(counts), model$kernel_features) ||
      anyNA(counts@x) || any(!is.finite(counts@x) | counts@x < 0 | counts@x != floor(counts@x)))
    .atac_fail("query count block differs from the fitted ordered kernel axis or count policy")
  indices <- utils::getFromNamespace("convert_to_ix_list", "chromVAR")(methods::as(model$matches, "lMatrix"))
  kernel <- utils::getFromNamespace("compute_deviations_single", "chromVAR")
  results <- BiocParallel::bplapply(indices, kernel, counts_mat = counts,
    background_peaks = model$background_indices, expectation = model$expectation,
    threshold = model$backend$minimum_expected_fragments)
  z <- t(matrix(vapply(results, function(x) x[["z"]], numeric(ncol(counts))),
    nrow = ncol(counts), ncol = length(results)))
  raw <- t(matrix(vapply(results, function(x) x[["dev"]], numeric(ncol(counts))),
    nrow = ncol(counts), ncol = length(results)))
  dimnames(z) <- dimnames(raw) <- list(names(results), colnames(counts))
  annotation <- model$annotation_data
  annotation$fractionMatches <- vapply(results, function(x) x[["matches"]], 0)
  annotation$fractionBackgroundOverlap <- vapply(results, function(x) x[["overlap"]], 0)
  .atac_deviations(raw, z, annotation)
}

.atac_deviations <- function(raw, z, annotation) {
  out <- SummarizedExperiment::SummarizedExperiment(assays = list(deviations = raw, z = z),
    colData = S4Vectors::DataFrame(cell_id = colnames(z), row.names = colnames(z)), rowData = annotation)
  methods::new("chromVARDeviations", out)
}

.atac_query_block <- function(model, counts, feature_ids, cells, genomic = NULL, .diagnostics = FALSE) {
  .atac_validate_fitted_state(model)
  if (!identical(as.character(feature_ids), model$full_features) ||
      !identical(as.character(rownames(counts)), model$full_features) ||
      !identical(as.character(colnames(counts)), as.character(cells)))
    .atac_fail("query differs from the complete fitted ordered peak or cell axis")
  if (!is.null(genomic)) {
    ranges <- .atac_peak_ranges(genomic, model$source$genome_provider)
    if (!identical(ranges, model$full_ranges) ||
        !identical(.atac_scalar(genomic$organism), model$source$organism) ||
        !identical(.atac_scalar(genomic$genome_build), model$source$genome_build) ||
        !identical(.atac_scalar(genomic$genome_provider), model$source$genome_provider))
      .atac_fail("query peak ranges or genome metadata differ from the fitted reference")
  }
  diagnostics <- list(features = character(), cells = character(), count_mass = 0)
  zeros <- which(model$seqlevel_mask & model$full_expectation == 0)
  if (length(zeros)) {
    unsupported <- counts[zeros, , drop = FALSE]
    rows <- Matrix::rowSums(unsupported) > 0
    cols <- Matrix::colSums(unsupported) > 0
    diagnostics <- list(features = model$full_features[zeros[rows]], cells = cells[cols],
      count_mass = sum(unsupported))
    if (any(rows) && !.diagnostics) .atac_reject_unsupported(diagnostics$features,
      diagnostics$cells, diagnostics$count_mass)
  }
  kernel <- methods::as(counts[model$kernel_indices, , drop = FALSE], "dgCMatrix")
  if (.diagnostics) list(counts = kernel, unsupported = diagnostics) else kernel
}

.atac_reject_unsupported <- function(features, cells, mass) {
  .atac_fail(paste0("query has positive counts at ", length(features),
    " healthy-zero reference peaks in ", length(cells), " selected cells; unsupported count mass=", mass,
    "; peaks=", paste(utils::head(features, 20L), collapse = ","),
    "; cells=", paste(utils::head(cells, 20L), collapse = ","),
    ". Frozen expectation/background cannot support these features; no scores were emitted."))
}

.atac_reference_summary <- function(model, deviations) {
  provider <- model$source$genome_provider
  library <- list(motif_library = model$source$motif_library)
  library_row <- model$source$library
  genomic <- list(matrix_id = model$source$matrix_id, genome_build = model$source$genome_build,
    organism = model$source$organism)
  params <- model$params; match_source <- model$source$motif_match_source
  filtered <- model$fit_info$filtered; features <- model$kernel_features
  motif_meta <- model$motif_metadata; assay <- model$matches; match_counts <- model$matched_peaks
  materialized_dimensions <- model$fit_info$materialized_dimensions
  materialized_nonzeros <- model$fit_info$materialized_nonzeros
  materialized_bytes <- model$fit_info$materialized_bytes
  variability <- chromVAR::computeVariability(deviations,
    bootstrap_error = FALSE)
  z <- SummarizedExperiment::assay(deviations, "z")
  raw <- SummarizedExperiment::assay(deviations, "deviations")
  if (!identical(rownames(z), rownames(raw)) ||
      !identical(colnames(z), colnames(raw)))
    .atac_fail("deviation terminals disagree on their ordered axes")
  data <- as.data.frame(SummarizedExperiment::rowData(deviations))
  data$motif_key <- rownames(z)
  data$matched_peaks <- match_counts[match(data$motif_key,
    colnames(assay))]
  meta <- motif_meta[match(data$motif_key, motif_meta$motif_key),
    , drop = FALSE]
  variability$motif_key <- rownames(variability)
  summary <- data.frame(motif_key = as.character(data$motif_key),
    motif_id = as.character(meta$motif_id),
    motif_name = as.character(meta$motif_name),
    motif_library = .atac_scalar(library$motif_library),
    collection = .atac_scalar(library_row$collection),
    source_id = .atac_scalar(library_row$source_id),
    source_version = .atac_scalar(library_row$source_version),
    genome_pkg = provider,
    genome_build = .atac_scalar(genomic$genome_build),
    organism = .atac_scalar(genomic$organism),
    matched_peaks = as.integer(data$matched_peaks),
    fraction_matches = as.numeric(data$fractionMatches),
    fraction_background_overlap = as.numeric(
      data$fractionBackgroundOverlap),
    variability = as.numeric(variability$variability[match(
      data$motif_key, variability$motif_key)]),
    variability_p_value = as.numeric(variability$p_value[match(
      data$motif_key, variability$motif_key)]),
    variability_p_value_adj = as.numeric(variability$p_value_adj[match(
      data$motif_key, variability$motif_key)]),
    mean_abs_z = rowMeans(abs(z), na.rm = TRUE),
    stringsAsFactors = FALSE)
  list(z = z, raw = raw, summary = summary, meta = list(matrix_id = .atac_scalar(genomic$matrix_id),
        genome_pkg = provider,
        genome_provider_version = as.character(utils::packageVersion(provider)),
        motif_library = .atac_scalar(library$motif_library),
        motif_match_set = params$motif_match_set,
        motif_match_source = match_source,
        seqlevels_mode = params$seqlevels_mode,
        seqlevels_kept = filtered$kept,
        seqlevels_dropped = filtered$dropped,
        n_peaks_input = as.integer(filtered$input),
        n_peaks_retained = as.integer(filtered$retained),
        n_peaks_nonzero = as.integer(length(features)),
        n_motifs = as.integer(nrow(summary)),
        selected_materialized_matrix_dimensions =
          materialized_dimensions,
        selected_materialized_matrix_nonzeros = materialized_nonzeros,
        selected_materialized_matrix_bytes = materialized_bytes))
}

.atac_write_scores <- function(writers, result) {
  writers$declare_runtime_cell_family_keys(rownames(result$z))
  writers$write_terminal_primitive("deviation_z", .atac_family(result$z))
  writers$write_terminal_primitive("deviation_raw", .atac_family(result$raw))
  writers$write_terminal_primitive("motif_summary", scworkbench::wb_prim_obs_table(
    result$summary, table_type = "chromvar_summary", entity_kind = "motif", meta = result$meta))
  invisible(NULL)
}

.atac_with_fit_seed <- function(seed, code) {
  if (is.null(seed)) return(force(code))
  kind <- RNGkind(); had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  previous <- if (had) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    do.call(RNGkind, as.list(kind))
    if (had) assign(".Random.seed", previous, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(as.integer(seed))
  force(code)
}

.atac_chromvar_fit <- function(readers, writers, params, context) {
  fitted <- .atac_with_fit_seed(params$seed, .atac_fit_reference(readers, params, context))
  model <- fitted$model
  .atac_validate_fitted_state(model)
  indices <- utils::getFromNamespace("convert_to_ix_list", "chromVAR")(methods::as(model$matches, "lMatrix"))
  summary <- model$motif_metadata
  summary$matched_peaks <- as.integer(model$matched_peaks)
  summary$healthy_expectation_mass <- vapply(indices,
    function(index) sum(model$expectation[index]), numeric(1))
  summary$reference_cells <- length(model$fit_cells)
  writers$write_terminal_primitive("fit_summary", scworkbench::wb_prim_obs_table(summary,
    table_type = "chromvar_fit_summary", entity_kind = "motif", meta = list(
      source = model$source, backend = model$backend, seed = params$seed, rng_kind = model$rng$kind,
      n_peaks_input = length(model$full_features), n_peaks_fitted = length(model$kernel_features),
      n_peaks_healthy_zero = sum(model$seqlevel_mask & model$full_expectation == 0),
      background_iterations = ncol(model$background_indices), background_bias_attempt = model$background_bias_attempt,
      zero_reference_policy = model$zero_reference_policy)))
  tree <- writers$open_model_tree("model")
  saveRDS(model, tree$path(tree$primary_path), version = 3L, compress = FALSE)
  reference <- scworkbench::wb_prim_model_ref(params$model_id_out, "", engine = "chromvar")
  reference$model_type <- "chromvar_reference"
  tree$finish(reference)
  invisible(list(status = "ok"))
}

.atac_read_reference <- function(verified) {
  model <- unserialize(verified$read_bytes(verified$primary_path))
  .atac_validate_fitted_state(model)
  link <- verified$model_source_linkage
  if (!identical(as.character(verified$fitted_features), model$full_features) ||
      !identical(as.character(verified$fitted_cells), model$fit_cells) ||
      !identical(link$source_matrix_id, model$source$matrix_id) ||
      !identical(link$model_id, model$params$model_id_out))
    .atac_fail("fitted chromVAR state differs from its authenticated source, fit axis or operational model ID")
  model
}

.atac_chromvar_apply <- function(readers, writers, params, context) {
  verified <- readers$fitted_model()
  model <- .atac_read_reference(verified)
  genomic <- readers$genomic_source()
  features <- as.character(context$inputs$counts$features)
  cells <- as.character(context$inputs$counts$cells)
  if (!identical(features, model$full_features) ||
      !identical(.atac_scalar(genomic$feature_type), "peak"))
    .atac_fail("query requires the complete fitted ordered peak axis")
  parts <- scworkbench::wb_partition_axis(cells, as.integer(params$chunk_size))
  scored <- vector("list", length(parts)); max_bytes <- 0; total_nonzeros <- 0
  unsupported_features <- rep(FALSE, length(features)); unsupported_cells <- rep(FALSE, length(cells)); unsupported_mass <- 0
  .atac_with_serial(for (i in seq_along(parts)) {
    selected <- parts[[i]]
    piece <- readers$chunks(features = features, cells = selected)
    if (!identical(as.character(piece$feature_id), features) ||
        !identical(as.character(piece$cell_id), selected))
      .atac_fail("typed query slice changed authenticated feature or cell order")
    counts <- methods::as(Matrix::Matrix(piece$values, sparse = TRUE), "dgCMatrix")
    dimnames(counts) <- list(features, selected)
    total_nonzeros <- total_nonzeros + Matrix::nnzero(counts)
    max_bytes <- max(max_bytes, as.numeric(utils::object.size(counts)))
    checked <- .atac_query_block(model, counts, features, selected,
      genomic = if (i == 1L) genomic else NULL, .diagnostics = TRUE)
    if (length(checked$unsupported$features)) {
      unsupported_features[match(checked$unsupported$features, features)] <- TRUE
      unsupported_cells[match(checked$unsupported$cells, cells)] <- TRUE
      unsupported_mass <- unsupported_mass + checked$unsupported$count_mass
    }
    if (!any(unsupported_features)) scored[[i]] <- .atac_score_reference(model, checked$counts)
  })
  if (any(unsupported_features)) .atac_reject_unsupported(features[unsupported_features],
    cells[unsupported_cells], unsupported_mass)
  deviations <- if (length(scored) == 1L) scored[[1L]] else .atac_deviations(
    do.call(cbind, lapply(scored, SummarizedExperiment::assay, "deviations")),
    do.call(cbind, lapply(scored, SummarizedExperiment::assay, "z")),
    SummarizedExperiment::rowData(scored[[1L]]))
  result <- .atac_reference_summary(model, deviations)
  statistics <- c("variability", "variability_p_value", "variability_p_value_adj", "mean_abs_z")
  undefined <- !is.finite(as.matrix(result$summary[, statistics, drop = FALSE]))
  result$summary$n_finite_scores <- as.integer(rowSums(is.finite(result$z)))
  result$summary$undefined_statistics <- apply(undefined, 1L,
    function(row) paste(statistics[row], collapse = ","))
  result$summary$summary_status <- ifelse(result$summary$n_finite_scores == 0L, "no_finite_scores",
    ifelse(result$summary$n_finite_scores < 2L & rowSums(undefined) > 0L, "insufficient_cells",
      ifelse(rowSums(undefined) > 0L, "undefined_native_statistics", "ok")))
  for (field in statistics) result$summary[[field]][!is.finite(result$summary[[field]])] <- NA_real_
  result$meta <- list(query_matrix_id = .atac_scalar(genomic$matrix_id),
    reference_matrix_id = model$source$matrix_id, reference_model_id = model$params$model_id_out,
    reference_cells = length(model$fit_cells), query_cells = length(cells),
    n_peaks_input = length(model$full_features), n_peaks_fitted = length(model$kernel_features),
    n_peaks_healthy_zero = sum(model$seqlevel_mask & model$full_expectation == 0),
    zero_reference_policy = model$zero_reference_policy, unsupported_features = 0L,
    query_nonzeros = total_nonzeros, maximum_query_block_bytes = max_bytes,
    maximum_query_block_cells = max(lengths(parts)), backend = model$backend,
    expectation_source = "frozen_healthy_reference", background_source = "frozen_healthy_reference",
    undefined_summary_policy = "native nonfinite statistics stored as NA with per-motif status and named statistics")
  .atac_write_scores(writers, result)
  invisible(list(status = "ok"))
}
