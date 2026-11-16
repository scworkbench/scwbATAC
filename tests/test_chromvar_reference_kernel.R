# Focused method arithmetic and native edge policies, independent of genome data.
test_chromvar_reference_kernel <- function() {
  ns <- asNamespace('scwbATAC')
  score <- get('.atac_score_reference', ns)
  query <- get('.atac_query_block', ns)
  features <- paste0('peak', 1:6)
  ranges <- GenomicRanges::GRanges('chr1', IRanges::IRanges(seq(1, 51, 10), width=5))
  names(ranges) <- features
  matches <- Matrix::Matrix(matrix(c(TRUE,TRUE,FALSE,FALSE,FALSE,FALSE,
    FALSE,TRUE,TRUE,FALSE,FALSE,FALSE),6), sparse=TRUE)
  dimnames(matches) <- list(features,c('motif1','motif2'))
  bg <- matrix(c(2,3,4,5,6,1, 3,3,5,6,1,2, 4,5,6,1,2,3,
    5,6,1,2,3,4, 6,1,2,3,4,5),6)
  expectation <- c(.05,.1,.15,.2,.2,.3)
  model <- list(schema='scwbATAC.chromvar.fitted_state.v1',
    backend=list(chromVAR=as.character(utils::packageVersion('chromVAR')),
      Matrix=as.character(utils::packageVersion('Matrix')),
      kernel='chromVAR:::compute_deviations_single',minimum_expected_fragments=1,
      kernel_arguments=names(formals(getFromNamespace('compute_deviations_single','chromVAR')))),
    zero_reference_policy='reject_positive_query',full_features=features,
    full_ranges=ranges,seqlevel_mask=rep(TRUE,6),kernel_indices=1:6,
    kernel_features=features,expectation=expectation,full_expectation=expectation,
    matches=matches,motif_metadata=data.frame(motif_key=colnames(matches)),
    annotation_data=S4Vectors::DataFrame(row.names=colnames(matches)),
    background_indices=bg,gc=rep(.5,6))
  counts <- methods::as(Matrix::Matrix(matrix(c(10,20,5,10,15,40,
    20,0,25,10,30,15, 0,0,0,0,0,0),6,
    dimnames=list(features,c('q3','q1','empty'))),sparse=TRUE),'dgCMatrix')
  native <- score(model,counts)
  # Compute directly with ordinary indexed sums; duplicated indices count twice.
  for (j in 1:2) {
    ix <- which(matches[,j]);depth <- colSums(as.matrix(counts))
    exp <- sum(expectation[ix])*depth
    dev <- (colSums(as.matrix(counts[ix,,drop=FALSE]))-exp)/exp
    samples <- vapply(1:ncol(bg),function(k) {
      sampled <- bg[ix,k]
      expected <- sum(expectation[sampled])*depth
      (colSums(as.matrix(counts[sampled,,drop=FALSE]))-expected)/expected
    },numeric(ncol(counts)))
    raw <- dev-rowMeans(samples);z <- raw/apply(samples,1,stats::sd)
    raw[exp<1] <- NA;z[exp<1] <- NA
    stopifnot(isTRUE(all.equal(unname(raw),unname(SummarizedExperiment::assay(native,'deviations')[j,]),tolerance=1e-13)),
      isTRUE(all.equal(unname(z),unname(SummarizedExperiment::assay(native,'z')[j,]),tolerance=1e-13)))
  }
  for(i in 1:3) for(assay in c('z','deviations'))
    stopifnot(identical(SummarizedExperiment::assay(score(model,counts[,i,drop=FALSE]),assay),
      SummarizedExperiment::assay(native,assay)[,i,drop=FALSE]))
  # Full query with absent supported rows remains admissible.
  stopifnot(identical(query(model,counts,features,colnames(counts)),counts))
  expect_error <- function(code) stopifnot(inherits(tryCatch(force(code),error=identity),'error'))
  expect_error(query(model,counts[6:1,],rev(features),colnames(counts)))
  # Healthy-zero reference support is explicit and reports count mass.
  model$full_features <- c(features,'healthy_zero');model$seqlevel_mask <- rep(TRUE,7)
  model$full_expectation <- c(expectation,0);model$full_ranges <- c(ranges,ranges[1]);names(model$full_ranges)<-model$full_features
  full <- rbind(counts,healthy_zero=c(3,0,5))
  error <- tryCatch(query(model,full,rownames(full),colnames(full)),error=identity)
  stopifnot(inherits(error,'error'),grepl('unsupported count mass=8',conditionMessage(error),fixed=TRUE))
  k <- getFromNamespace('compute_deviations_single','chromVAR')
  toy <- Matrix::Matrix(matrix(c(1,9,0,10),2),sparse=TRUE)
  fixed <- matrix(c(1,2,1,2,1,2),2)
  low <- k(1L,toy,fixed,c(.01,.99));stopifnot(all(is.na(low$z)),all(is.na(low$dev)))
  degenerate <- k(1L,toy,fixed,c(.5,.5));stopifnot(all(!is.finite(degenerate$z)))
  TRUE
}
if(identical(Sys.getenv('SCWBATAC_RUN_REFERENCE_KERNEL'),'1')) {
  library(scwbATAC);stopifnot(test_chromvar_reference_kernel());cat('SCWBATAC_REFERENCE_KERNEL_PASS\n')
}
