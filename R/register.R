`%||%` <- function(x, y) if (is.null(x)) y else x

#' Register the scwbATAC operation pack
#'
#' Activation authenticates the installed operation manifest and records the
#' fixed and matrix-selected dynamic R dependencies before dispatch.
#' @export
register_operation_pack <- function() {
  scworkbench::wb_operation_pack_register(
    system.file("scworkbench", "operation-pack.json", package = "scwbATAC"),
    list(`scwbatac::chromvar` = .atac_chromvar,
      `scwbatac::matrix_tfidf` = .atac_matrix_tfidf,
      `scwbatac::chromvar_fit` = .atac_chromvar_fit,
      `scwbatac::chromvar_apply` = .atac_chromvar_apply,
      `scwbatac::hvp_select` = .atac_hvp_select))
}
