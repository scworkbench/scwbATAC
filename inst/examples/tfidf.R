# A full-cohort TF-IDF transform on a small sparse peak matrix.
library(scworkbench)
root <- tempfile("tfidf-")
bundle <- wb_init_bundle(root)
x <- Matrix::Matrix(rbind(c(0, 3, 0, 5, 1), c(2, 1, 0, 4, 0),
  c(1, 0, 2, 0, 3)), sparse = TRUE,
  dimnames = list(paste0("peak", 1:3), paste0("cell", 1:5)))
wb_define_cells(bundle, colnames(x))
wb_attach_matrix(bundle, "peaks", x, feature_type = "peak")
wb_close_bundle(bundle)

wb <- scwbClient::scwb_open(root, packs = "scwbATAC")
tfidf <- wb$ops$matrix_tfidf(matrix = "peaks", output_matrix_id = "weighted",
                               scale_factor = 10000, min_cells = 1L)
saved <- wb$keep(tfidf)
# Review the output after fitting on all cells and peaks.
print(saved$matrix$preview())
wb$close()
