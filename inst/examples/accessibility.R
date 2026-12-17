# Use chromVAR's small hg19 dataset and three JASPAR motifs.
library(scworkbench)
wb_operation_pack_load("scwbATAC")
accessibility_data <- function() {
  root <- tempfile("scwbatac-pack-")
  bundle <- scworkbench::wb_init_bundle(root)
  data("mini_counts", package = "chromVAR", envir = environment())
  rr <- SummarizedExperiment::rowRanges(mini_counts)
  cells <- colnames(mini_counts)
  ids <- paste0(as.character(GenomicRanges::seqnames(rr)), ":",
    as.integer(GenomicRanges::start(rr)), "-",
    as.integer(GenomicRanges::end(rr)))
  counts <- SummarizedExperiment::assay(mini_counts, "counts")
  dimnames(counts) <- list(ids, cells)
  scworkbench::wb_define_cells(bundle, cells)
  scworkbench::wb_attach_matrix(bundle, "ATAC_counts",
    Matrix::Matrix(counts, sparse = TRUE), feature_type = "peak")
  scworkbench::wb_matrix_set_genome(bundle, "ATAC_counts",
    organism = "human", genome_build = "hg19",
    genome_provider = "BSgenome.Hsapiens.UCSC.hg19")
  scworkbench::wb_motif_library_import_jaspar(bundle,
    motif_library = "jaspar2020_core_human", jaspar_pkg = "JASPAR2020",
    species = "9606", collection = "CORE", organism = "human",
    genome_build = "hg19", motif_ids = c("MA0139.1", "MA1102.2",
      "MA0140.2"))
  list(root = root, bundle = bundle, cells = cells, features = ids)
}

x <- accessibility_data()
b <- x$bundle
peaks <- wb_session_run_op(wb_session_new(), b, "scwbatac::hvp_select",
  inputs = list(matrix = "ATAC_counts", depth_adjustment = TRUE, n_features = 50L))
print(head(peaks$run$outputs$selected_features$table))
invisible(wb_session_discard(peaks$session))
z <- wb_session_run_op(wb_session_new(), b, "scwbatac::chromvar",
  inputs = list(matrix = "ATAC_counts", motif_library = "jaspar2020_core_human"))
stopifnot(length(z$run$outputs$deviation_z$key) > 0L)
invisible(wb_session_discard(z$session))
fit <- wb_session_run_op(wb_session_new(), b, "scwbatac::chromvar_fit",
  inputs = list(matrix = "ATAC_counts", motif_library = "jaspar2020_core_human",
                model_id_out = "reference", seed = 12L))
# Re-score the same matrix to check feature alignment.
applied <- wb_session_run_op(fit$session, b, "scwbatac::chromvar_apply",
  inputs = list(model = wb_ref_run(fit$run$run_id, "model"), counts = "ATAC_counts"))
stopifnot(length(applied$run$outputs$deviation_z$key) > 0L)
invisible(wb_session_discard(applied$session))
wb_close_bundle(b)
