# Signac method 1 uses count sums, including multiplicities, on both axes.
.atac_matrix_tfidf <- function(readers, writers, params, context) {
  features <- as.character(context$inputs$matrix$features)
  cells <- as.character(context$inputs$matrix$cells)
  scale <- params$scale_factor %||% 10000
  stopifnot(length(features) > 0L, length(cells) > 0L,
    is.finite(scale), scale > 0)
  blocks <- scworkbench::wb_partition_axis(cells, params$chunk_size %||% 256L)
  read <- function(ids) {
    x <- readers$matrix_chunks(features = features, cells = ids)$values
    methods::as(Matrix::Matrix(x, sparse = TRUE), "generalMatrix")
  }

  # The inverse document frequencies must not depend on the block boundaries.
  totals <- numeric(length(features))
  progress <- function(label, n) signalCondition(structure(
    list(message = label, call = NULL, phase = label, source = "tfidf",
         completed = as.character(n), total = as.character(length(cells)), unit = "cells"),
    class = c("scwb_progress_units", "condition")))
  done <- 0L
  for (ids in blocks) {
    totals <- totals + Matrix::rowSums(read(ids))
    done <- done + length(ids)
    progress("TF-IDF counted", done)
  }
  idf <- numeric(length(features))
  active <- totals > 0
  idf[active] <- length(cells) / totals[active]
  handle <- writers$open_matrix("matrix")
  empty <- 0L
  done <- 0L
  for (ids in blocks) {
    x <- read(ids)
    depth <- Matrix::colSums(x)
    empty <- empty + sum(depth == 0)
    depth[depth == 0] <- 1
    normalized <- Matrix::Diagonal(x = idf) %*%
      (x %*% Matrix::Diagonal(x = 1 / depth))
    normalized@x <- log1p(normalized@x * scale)
    handle$write_block(normalized, features, ids)
    done <- done + length(ids)
    progress("TF-IDF written", done)
  }
  meta <- list(source_matrix_id = context$input_ids$matrix,
    output_matrix_id = params$output_matrix_id, transform = "tfidf",
    method = 1L, scale_factor = scale)
  handle$finish(c(meta, list(source = "matrix_tfidf",
    description = "TF-IDF, Signac method 1, using full input-axis count totals.")))
  summary <- data.frame(meta, n_cells = length(cells), n_features = length(features),
    n_zero_library_cells = empty, n_zero_features = sum(!active))
  writers$write_terminal_primitive("summary",
    scworkbench::wb_prim_obs_table(summary, table_type = "matrix_tfidf_summary",
      entity_kind = "matrix", meta = meta))
  invisible(list(status = "ok"))
}
