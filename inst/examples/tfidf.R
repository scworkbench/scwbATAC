# A full-cohort TF-IDF transform on a small sparse peak matrix.
library(scworkbench)
wb_operation_pack_load("scwbATAC")
root <- tempfile("tfidf-")
bundle <- wb_init_bundle(root)
x <- Matrix::Matrix(rbind(c(0, 3, 0, 5, 1), c(2, 1, 0, 4, 0),
  c(1, 0, 2, 0, 3)), sparse = TRUE,
  dimnames = list(paste0("peak", 1:3), paste0("cell", 1:5)))
wb_define_cells(bundle, colnames(x))
wb_attach_matrix(bundle, "peaks", x, feature_type = "peak")
run <- wb_session_run_op(wb_session_new(), bundle, "scwbatac::matrix_tfidf",
  inputs = list(matrix = "peaks", output_matrix_id = "weighted",
    scale_factor = 10000, min_cells = 1L))
wb_session_promote_current(bundle, run$session, outputs = "matrix")
wb_session_discard(run$session)
# Choose downstream subsets only after fitting on all cells and peaks.
print(wb_slice(bundle, "weighted", rownames(x)[1:2], colnames(x)[1:3]))
wb_close_bundle(bundle)
