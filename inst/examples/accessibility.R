# Use chromVAR's small hg19 dataset and three JASPAR motifs.
library(scworkbench)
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
path <- x$root
wb_close_bundle(b)

wb <- scwbClient::scwb_open(path, packs = "scwbATAC")
peaks <- wb$ops$hvp_select(matrix = "ATAC_counts", depth_adjustment = TRUE, n_features = 50L)
print(head(peaks$selected_features$data()))
z <- wb$ops$chromvar(matrix = "ATAC_counts", motif_library = "jaspar2020_core_human")
stopifnot(length(z$deviation_z$keys()) > 0L)
fit <- wb$ops$chromvar_fit(matrix = "ATAC_counts", motif_library = "jaspar2020_core_human",
                model_id_out = "reference", seed = 12L)
# Re-score the same matrix to check feature alignment.
applied <- wb$ops$chromvar_apply(model = fit$model, counts = "ATAC_counts")
stopifnot(length(applied$deviation_z$keys()) > 0L)
saved <- wb$keep(applied)
wb$close()
