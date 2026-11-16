.atac_fail <- function(message) stop(paste0("scwbATAC: ", message),
  call. = FALSE)

.atac_scalar <- function(value) if (is.null(value) || !length(value)) "" else
  as.character(value)[1L]

.atac_peak_ranges <- function(snapshot, genome_pkg) {
  rows <- snapshot$peaks
  ids <- vapply(rows, function(x) .atac_scalar(x$feature_id), character(1))
  chr <- vapply(rows, function(x) .atac_scalar(x$chr), character(1))
  start <- vapply(rows, function(x) as.integer(x$start %||% NA_integer_),
    integer(1))
  end <- vapply(rows, function(x) as.integer(x$end %||% NA_integer_),
    integer(1))
  bad <- !nzchar(chr) | is.na(start) | is.na(end)
  if (any(bad)) {
    parsed <- lapply(trimws(ids[bad]), function(id) {
      match <- regmatches(id, regexec(
        "^([^:]+):(\\d+)-(\\d+)$", id, perl = TRUE))[[1L]]
      if (length(match) != 4L) match <- regmatches(id, regexec(
        "^([^-]+)-(\\d+)-(\\d+)$", id, perl = TRUE))[[1L]]
      if (length(match) != 4L) c(NA_character_, NA_character_,
        NA_character_, NA_character_) else match
    })
    chr[bad] <- vapply(parsed, `[[`, character(1), 2L)
    start[bad] <- suppressWarnings(as.integer(vapply(parsed, `[[`,
      character(1), 3L)))
    end[bad] <- suppressWarnings(as.integer(vapply(parsed, `[[`,
      character(1), 4L)))
  }
  if (anyNA(chr) || any(!nzchar(chr)) || anyNA(start) || anyNA(end) ||
      any(start < 1L) || any(end < start))
    .atac_fail("peak coordinates are absent, malformed or unparseable")
  ranges <- GenomicRanges::GRanges(seqnames = chr,
    ranges = IRanges::IRanges(start = start, end = end))
  names(ranges) <- ids
  build <- sub("^.*\\.([A-Za-z0-9]+)$", "\\1", genome_pkg)
  if (!identical(build, genome_pkg)) GenomeInfoDb::genome(ranges) <- build
  ranges
}

.atac_filter_seqlevels <- function(ranges, genome, params) {
  seqs <- as.character(GenomicRanges::seqnames(ranges))
  observed <- unique(seqs)
  keep_levels <- if (identical(params$seqlevels_mode, "standard"))
    intersect(observed, as.character(
      GenomeInfoDb::standardChromosomes(genome))) else observed
  if (!is.null(params$seqlevels_include)) keep_levels <- intersect(
    keep_levels, as.character(params$seqlevels_include))
  if (!is.null(params$seqlevels_exclude)) keep_levels <- setdiff(
    keep_levels, as.character(params$seqlevels_exclude))
  keep <- seqs %in% keep_levels
  if (!any(keep)) .atac_fail("no peaks remain after seqlevel filtering")
  list(keep = keep, kept = unique(seqs[keep]),
    dropped = unique(seqs[!keep]), input = length(seqs),
    retained = sum(keep))
}

.atac_motif_from_json <- function(value) {
  payload <- jsonlite::fromJSON(.atac_scalar(value),
    simplifyVector = TRUE)
  raw <- payload$profileMatrix
  profile <- if (is.matrix(raw)) apply(raw, c(1, 2), as.numeric) else
    do.call(rbind, lapply(raw, as.numeric))
  rownames(profile) <- as.character(payload$rownames %||% c("A", "C",
    "G", "T"))
  TFBSTools::PFMatrix(ID = .atac_scalar(payload$ID),
    name = .atac_scalar(payload$name),
    matrixClass = .atac_scalar(payload$matrixClass),
    strand = .atac_scalar(payload$strand), bg = unlist(payload$bg),
    tags = payload$tags %||% list(), profileMatrix = profile)
}

.atac_motifs <- function(snapshot, selected) {
  rows <- snapshot$motifs
  if (!is.null(selected)) rows <- Filter(function(x)
    .atac_scalar(x$motif_key) %in% as.character(selected), rows)
  if (!length(rows) || any(vapply(rows, function(x)
      !nzchar(.atac_scalar(x$payload_json)), logical(1))))
    .atac_fail("selected motif library contains no usable PWM payloads")
  values <- lapply(rows, function(x) .atac_motif_from_json(x$payload_json))
  names(values) <- vapply(rows, function(x) .atac_scalar(x$motif_key),
    character(1))
  do.call(TFBSTools::PFMatrixList, values)
}

.atac_cached_matches <- function(snapshot, feature_ids, motif_keys,
    library_snapshot, genomic_snapshot) {
  row <- snapshot$match_set
  if (is.null(row) || !identical(.atac_scalar(row$matrix_id),
      .atac_scalar(genomic_snapshot$matrix_id)) ||
      !identical(.atac_scalar(row$motif_library),
        .atac_scalar(library_snapshot$motif_library)) ||
      !identical(.atac_scalar(row$organism),
        .atac_scalar(genomic_snapshot$organism)) ||
      !identical(.atac_scalar(row$genome_build),
        .atac_scalar(genomic_snapshot$genome_build)) ||
      !identical(.atac_scalar(row$genome_provider),
        .atac_scalar(genomic_snapshot$genome_provider)))
    .atac_fail("cached motif-match set is not bound to the selected matrix, library and genome")
  membership <- snapshot$membership
  selected <- if (is.null(motif_keys)) unique(vapply(membership,
    function(x) .atac_scalar(x$motif_key), character(1))) else
    unique(as.character(motif_keys))
  if (!length(selected)) selected <- vapply(library_snapshot$motifs,
    function(x) .atac_scalar(x$motif_key), character(1))
  if (!length(selected)) .atac_fail("cached match set has no motifs")
  i <- match(vapply(membership, function(x) .atac_scalar(x$feature_id),
    character(1)), feature_ids)
  j <- match(vapply(membership, function(x) .atac_scalar(x$motif_key),
    character(1)), selected)
  keep <- !is.na(i) & !is.na(j)
  Matrix::sparseMatrix(i = i[keep], j = j[keep],
    x = rep(TRUE, sum(keep)),
    dims = c(length(feature_ids), length(selected)),
    dimnames = list(feature_ids, selected))
}

.atac_background <- function(object, params, .audit = FALSE) {
  result <- function(indices, bias, attempt) {
    if (!.audit) return(indices)
    list(indices = indices, bias = as.numeric(bias), attempt = as.integer(attempt))
  }
  attempt <- function(bias = NULL) {
    args <- list(object = object,
      niterations = as.integer(params$background_iterations),
      w = as.numeric(params$background_w),
      bs = as.integer(params$background_bs))
    if (!is.null(bias)) args$bias <- as.numeric(bias)
    do.call(chromVAR::getBackgroundPeaks, args)
  }
  first <- tryCatch(attempt(), error = identity)
  if (!inherits(first, "error")) return(result(first, SummarizedExperiment::rowData(object)$bias, 0L))
  message <- conditionMessage(first)
  if (!grepl("chol.default\\(cov\\(norm_mat\\)\\)|leading minor",
      message, perl = TRUE)) stop(first)
  bias <- as.numeric(SummarizedExperiment::rowData(object)$bias)
  if (length(bias) != nrow(object)) stop(first)
  scale <- stats::sd(bias, na.rm = TRUE)
  if (!is.finite(scale) || scale <= 0) scale <- 1
  rank <- rank(bias, ties.method = "first") / max(1L, length(bias))
  attempt_index <- 0L
  for (candidate in list(bias + rank * scale * 1e-4,
      bias + rank * scale * 1e-3, bias + rank * scale * 1e-2, rank)) {
    attempt_index <- attempt_index + 1L
    candidate_result <- tryCatch(attempt(candidate), error = identity)
    if (!inherits(candidate_result, "error")) return(result(candidate_result, candidate, attempt_index))
    first <- candidate_result
  }
  stop(first)
}

.atac_family <- function(value) {
  scworkbench::wb_prim_cell_vector_family(
    key = rownames(value), cell_id = colnames(value),
    value = as.matrix(value), value_type = "continuous", row_order = "cell_major")
}

.atac_chromvar <- function(readers, writers, params, context) {
  fitted <- .atac_fit_reference(readers, params, context, .score = TRUE)
  result <- .atac_reference_summary(fitted$model, fitted$deviations)
  .atac_write_scores(writers, result)
  invisible(list(status = "ok"))
}
