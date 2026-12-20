# Optional cross-pack integration test in the full-stack environment.
test_tfidf_trajectory <- function() {
  path <- tempfile("tfidf-trajectory-")
  on.exit(unlink(path, recursive = TRUE))
  ids <- sprintf("c%04d-1", 1:510)
  counts <- Matrix::Matrix(rbind(up = rep(c(0, 6), each = 255),
    down = rep(c(6, 0), each = 255), other = rep(4, 510)), sparse = TRUE)
  colnames(counts) <- ids
  b <- scworkbench::wb_init_bundle(path)
  scworkbench::wb_define_cells(b, ids, metadata = data.frame(
    cell_id = ids, time = floor(seq_along(ids) / 2)))
  scworkbench::wb_attach_matrix(b, "peaks", counts, feature_type = "peak")
  scworkbench::wb_close_bundle(b)

  client <- function() scwbClient::scwb_open(path,
    packs = c("scwbATAC", "scwbTrajectory"), progress = FALSE)
  wb <- client()
  pt <- wb$ops$core$metadata_cell_vector(source_column = "time", vector_name = "ptime")
  ptkey <- wb$keep(time = pt$vector)$time$key
  rs <- wb$results()
  fit <- wb$ops$scwbatac$matrix_tfidf(
    matrix = wb$get(rs$key[rs$id == "peaks"]), chunk_size = 100L)
  key <- wb$keep(weighted = fit$matrix, summary = fit$summary)$weighted$key
  wb$close()

  wb <- client()
  ans <- wb$ops$scwbtrajectory$trajectory_single_changepoint_regions(
    matrix = wb$get(key), pseudotime = wb$get(ptkey), features = c("up", "down"),
    cell_ids = rev(ids[6:505]), smooth_window = 200L, window_width = 100L,
    window_jump = 5L, window_min_size = 2L, direction_window = 100L,
    density_smooth_window = 100L, density_scale = 20, change_threshold = 30,
    non_finite_policy = "error", degenerate_bkp_policy = "drop")
  tab <- wb$data(ans$feature_single_changepoints)
  stopifnot(nrow(tab) == 2L, all(tab$analysed), all(tab$direction == tab$feature_id))
  wb$close()
  TRUE
}
if (identical(Sys.getenv("SCWBATAC_RUN_TRAJECTORY"), "1")) test_tfidf_trajectory()
