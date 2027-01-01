# scwbATAC

[Start here with scwbClient](https://github.com/scworkbench/scwbClient/blob/candidate/release-01/START-HERE.md) · Open a synthetic investigation and compare two analyses.


## Start with scwbClient

Open an existing bundle and inspect a method. The example uses its own synthetic data.

```r
wb <- scwbClient::scwb_open(path, packs = "scwbATAC")
wb$guide("chromvar_fit")
wb$example("chromvar_fit")
wb$close()
```

## Pack reference

`scwbATAC` provides TF-IDF, chromVAR and highly variable peak selection for scworkbench. Install the
pack and its Bioconductor dependencies, then explicitly load the installed pack
with `wb$activate("scwbATAC")` before execution. The engine
retains the matrix, genome-provider, motif-library and optional cached-match
registries; the pack receives only bounded authenticated readers and writers.

## chromVAR

The method emits `deviation_z` and `deviation_raw` as complete cell-major
`cell_vector_family` artifacts and `motif_summary` as the third terminal in
one atomic closure. Finite values and `NA_real_` retain exact cell/key
positions across promotion and recipient reopen. The pack rejects provider,
library, match-set and genome-build disagreements before terminal publication.

This is not a streaming method. It reads bounded typed matrix chunks and then
materializes the selected sparse peak-by-cell matrix for chromVAR. The
summary retains its materialized dimensions, nonzero count and R object size
as a bounded-resource observation, not a streaming claim. The
effective dependency versions and provider are recorded in transition
evidence; a serial BiocParallel setting does not guarantee deterministic
reruns across different dependency versions.

Historical unqualified core `chromvar` runs retain their recorded operation
identity. New executions use `scwbatac::chromvar`, and recipient artifact and
provenance inspection remains possible without activating this pack.

## Highly variable peak selection (0.1.4)

`scwbatac::hvp_select` ranks peaks from a peak-annotated raw count matrix
using binary accessibility. It reads ordered cell blocks and, by default,
ranks by per-peak residual variance after adjusting for the log-transformed
number of detected peaks in each cell. Set `depth_adjustment = FALSE` to
rank by raw binary variance. The detection-percentage bounds are inclusive.
The `selected_features` output contains every peak, its rank and a selection
flag. It and the `fit_summary` are retained together. This operation does
not change the existing chromVAR methods or capacity settings.

Run the source-worktree contract suite with `SCWBATAC_RUN_SUITE=1` and
`SCWBATAC_CORE_SOURCE` set to the exact compatible scworkbench worktree:

```sh
SCWBATAC_RUN_SUITE=1 SCWBATAC_CORE_SOURCE=/path/to/scworkbench \
  Rscript tests/run_contract_tests.R
```

The 0.1.1 declaration requires scworkbench >= 0.1.9 and permits up to
33,554,432 (2^25) rows in each complete deviation family, subject to the unchanged
10,000-key bound and the exact ordered motif-by-cell product seal. This finite
transport capacity is independent of biological motif/cell admission. Motif
peak-count filtering still determines the actual emitted motif axis.

This is not a RAM guarantee: two families' key/cell/value vectors alone can use
about 1.5 GiB at that ceiling, before matrices, strings, validation/publication
copies and serialization. SQLite publication uses bounded batches but receives
complete primitives. Bounded fixture qualification does not establish physical
publication capacity for every admitted shape. The numerical method, background
selection, seed behavior, output format and sparse input handling are unchanged.

For broad installed JASPAR selections, core's public importer supports
`tax_group="vertebrates", all_versions=FALSE` with an explicit distinct
`key_namespace`. Keep external motif IDs and source experimental-species tags;
use an analysis organism/build label only for the intended genome association.

## Reusable healthy-reference chromVAR (0.1.3)

Version 0.1.3 requires scworkbench >= 0.1.11. The existing
`scwbatac::chromvar` operation retains its parameters, defaults, output axes,
summary and numerical behavior. It and the new operations share private fit
and score helpers; they do not dispatch another operation internally.

Fit once on the healthy cells, then apply the managed reference to a different
matrix in the same authenticated bundle:

```r
wb <- scwbClient::scwb_open(path, packs = "scwbATAC")
fit <- wb$ops$chromvar_fit(matrix = "healthy_counts", motif_library = "vertebrate_core",
                            model_id_out = "healthy_chromvar", seed = 123L)
query <- wb$ops$chromvar_apply(model = fit$model, counts = "query_counts", chunk_size = 256L)
kept <- wb$keep(model = fit$model, query)
wb$close()
```

Fit emits a contained `model_ref` and `fit_summary` in one managed closure,
without creating an embedding. The model retains the complete ordered source
peak IDs and ranges, fitted cells, retained positive-reference peak axis, GC,
healthy peak totals and expectations, motif definitions and matches, background
indices and effective bias, seed/RNG state, method parameters, source metadata
and backend versions. An explicit seed isolates and restores caller RNG state;
`seed = NULL` follows the incoming RNG, as the convenience operation does.

Apply emits the same three terminal kinds as the convenience operation. It uses
only frozen expectations, matches and background indices. The query must have
the exact complete ordered fit peak axis, ranges, organism, build and genome
provider, including peaks whose healthy counts were zero. Cell IDs may differ
from the healthy cells. Use the common `cell_ids` selection to choose or reorder
query cells and `min_cells = 1L` when deliberately scoring fewer than the SDK's
default minimum of ten cells. Chunk size and selected companions do not alter
an individual cell's scores.

Any positive query count at a retained-sequence peak with zero healthy
expectation rejects the entire selected query before terminal publication. The
error reports affected peak/cell counts, unsupported count mass and at most
20 IDs of each kind. It never substitutes epsilon, drops these peaks, or adds
synthetic cells. Sequence exclusions requested during fit remain exclusions.
Healthy-supported peaks may have zero counts in the query. Native chromVAR
expected-fragment filtering (threshold 1) and missing values remain in force.
Zero-depth cells therefore have missing scores; zero background variance is
not regularized. The summary uses native chromVAR variability statistics. Apply represents
undefined native summary statistics as `NA`, with `n_finite_scores`,
`summary_status` and `undefined_statistics` naming the affected statistics and
reason (for example, `no_finite_scores` or `insufficient_cells`). This handling
applies only to the new apply summary; the convenience summary is unchanged.

The supported backend uses the installed chromVAR per-motif
`compute_deviations_single` kernel directly. Its public wrapper rejects
query-zero peak rows and reshapes one-cell results incorrectly for this use.
The model records this private kernel's signature, threshold and backend;
apply rejects different chromVAR or Matrix versions. Numerical qualification
also compares eligible queries against public `computeDeviations` with the
frozen expectations/backgrounds and checks independent arithmetic. No backend
algorithm is copied into production code.

A promoted model can be reused with `wb$get(model_key)` after recipient finalization, relocation and reopen. Keep its
managed source matrix and producer closure: this is an authenticated bundle
model, not a standalone portable RDS. Use public model readers for inspection.

Fit materializes the selected healthy sparse matrix. Apply reads sparse query
blocks, computes each block through the native kernel, and retains complete
motif-by-cell outputs for the existing compact-family writers. Smaller chunks
reduce count-block memory and increase repeated kernel/reader work; they do
not make publication streaming. Apply summary metadata records the largest
count block and selected nonzero count. The 2^25-row family bound and complete
primitive publication costs described above still apply. Bounded fixture
qualification is not a full-cohort memory or speed guarantee.

## Accessibility TF-IDF (0.1.5)

Use `scwbatac::matrix_tfidf` on raw counts. It implements Signac
`RunTFIDF(method = 1, idf = NULL)` with a default scale factor of 10,000.
For count x, cell total L, peak total P and N input cells the value is
`log1p((x / L) * (N / P) * scale_factor)`. Counts retain their multiplicity.
Empty rows and columns remain zero and are counted in the summary.
Two passes over cell blocks compute peak totals and then emit sparse output
blocks. The default block size is 256 cells.

For full-cohort TF-IDF, pass a reference to the complete count matrix.
Apply feature and cell restrictions downstream because prefiltering changes
the denominators. With scwbATAC and scwbTrajectory loaded in scwbClient,
use the retained key like this.

```r
fit <- wb$ops$scwbatac$matrix_tfidf(matrix = counts_ref, scale_factor = 10000)
saved <- wb$keep(weighted = fit$matrix, summary = fit$summary)
result <- wb$ops$scwbtrajectory$trajectory_single_changepoint_regions(
  matrix = wb$get(saved$weighted$key), pseudotime = time_ref,
  features = selected_peak_ids, cell_ids = ordered_cell_ids)
```

The [cross-pack integration test](tests/test_tfidf_trajectory.R) demonstrates
this handoff after reopening the bundle with a synthetic trajectory.
Run it in a full-stack environment with
`SCWBATAC_RUN_TRAJECTORY=1 Rscript tests/test_tfidf_trajectory.R`.
The [numeric contract](tests/test_tfidf_contract.R) uses Signac as a test
reference. Run it with
`SCWBATAC_RUN_TFIDF=1 Rscript tests/test_tfidf_contract.R`.

## Executable operation examples

* [tfidf.R](inst/examples/tfidf.R) — Normalize a sparse count matrix and read a subset.

* [accessibility.R](inst/examples/accessibility.R) — Select variable peaks, score motif deviations, fit a chromVAR reference and reapply it. Uses chromVAR mini_counts, JASPAR2020 and BSgenome.Hsapiens.UCSC.hg19.

Each script creates a temporary bundle. The small datasets and computation
budgets demonstrate the interfaces. Choose settings appropriate to the
scientific question before analyzing real data.

After installing the pack and its dependencies, run an example from the
repository root in a fresh process.

```sh
Rscript --vanilla inst/examples/accessibility.R
```

The [operation index](inst/scworkbench/examples.tsv) links every operation
to its installed example. With this pack active, use
`wb$guide("scwbatac::hvp_select")` in scwbClient to see the call template,
argument guidance and installed script path.

## Matrix measurements

All five operations take peak counts. Declare `layer = "counts"` and
`feature_type = "peak"` on import. Integer-value checks and method-specific
alignment checks still apply. The TF-IDF output carries the measurement
`tfidf` and cannot serve as raw peak counts.

## Progress during execution

The two passes of `matrix_tfidf` report cells counted for IDF and cells written after normalization. Each pass counts the selected cells independently.
