# scwbATAC 0.1.5

- Add `scwbatac::matrix_tfidf` for Signac method 1 on raw counts. The
  matrix and normalization diagnostics are retained together.

# scwbATAC 0.1.3

- Add managed `chromvar_fit` healthy-reference models and `chromvar_apply`
  query scoring with exact full peak-axis authentication and frozen scientific
  expectations, motif matches and background indices.
- Share private fit/score helpers with `chromvar`, retaining its defaults,
  scientific outputs and summary.
- Reject healthy-zero/query-positive support across the whole selected query,
  with bounded feature/cell/count-mass diagnostics.
- Preserve native score missingness. New apply summaries identify undefined
  statistics and represent them as `NA` with per-motif reasons.
- Require scworkbench 0.1.11 for managed matrix models without an embedding.
