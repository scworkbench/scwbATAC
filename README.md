# scwbATAC

`scwbATAC` owns the `scwbatac::chromvar` method for scworkbench. Install the
pack and its Bioconductor dependencies, then explicitly load the installed pack
with `scworkbench::wb_operation_pack_load("scwbATAC")` before execution. The engine
retains the matrix, genome-provider, motif-library and optional cached-match
registries; the pack receives only bounded authenticated readers and writers.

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
