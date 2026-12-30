test_tfidf_contract <- function() {
  scworkbench::wb_operation_pack_load("scwbATAC")
  root <- tempfile("tfidf-")
  b <- scworkbench::wb_init_bundle(root)
  on.exit({
    if (!is.null(b)) scworkbench::wb_close_bundle(b)
    unlink(root, recursive = TRUE)
  })
  x <- Matrix::Matrix(rbind(c(0, 3, 0, 5, 1), c(2, 1, 0, 4, 0),
    c(1, 0, 0, 0, 3), rep(0, 5)), sparse = TRUE,
    dimnames = list(paste0("peak", 1:4), paste0("cell", 1:5)))
  scworkbench::wb_define_cells(b, colnames(x))
  scworkbench::wb_attach_matrix(b, "peaks", x, feature_type = "peak")
  for (size in c(2L, 5L)) {
    target <- paste0("weighted", size)
    events <- list()
    run <- withCallingHandlers(
      scworkbench::wb_session_run_op(scworkbench::wb_session_new(), b,
        "scwbatac::matrix_tfidf", inputs = list(matrix = "peaks",
          output_matrix_id = target, chunk_size = size, min_cells = 1L)),
      scwb_progress_units = function(e) {
        if (identical(e$source, "tfidf")) events[[length(events) + 1L]] <<- e
      })
    expected <- as.character(pmin(seq_len(ceiling(ncol(x) / size)) * size, ncol(x)))
    stopifnot(identical(vapply(events, function(e) e$phase, ""),
                        rep(c("TF-IDF counted", "TF-IDF written"), each = length(expected))),
              identical(vapply(events, function(e) e$completed, ""), rep(expected, 2L)),
              all(vapply(events, function(e) e$total, "") == as.character(ncol(x))))
    summary <- run$run$outputs$summary$table
    stopifnot(summary$n_zero_library_cells == 1, summary$n_zero_features == 1)
    p <- scworkbench::wb_session_promote_current(b, run$session, outputs = "matrix")
    stopifnot(all(p$promoted$status == "ok"))
    scworkbench::wb_session_discard(run$session)
  }
  scworkbench::wb_close_bundle(b)
  b <- scworkbench::wb_open_bundle(root, read_only = TRUE)
  expected <- suppressWarnings(Signac::RunTFIDF(x, method = 1,
    scale.factor = 10000, verbose = FALSE))
  for (target in c("weighted2", "weighted5")) {
    y <- scworkbench::wb_slice(b, target, rownames(x), colnames(x))
    stopifnot(isTRUE(all.equal(as.matrix(y), as.matrix(expected), tolerance = 1e-14)))
  }
  TRUE
}
if (identical(Sys.getenv("SCWBATAC_RUN_TFIDF"), "1")) test_tfidf_contract()
