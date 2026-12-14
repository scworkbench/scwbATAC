# Arithmetic/manifest qualification; no large family payload is allocated.
test_chromvar_output_shape_contract <- function() {
  manifest<-system.file('scworkbench','operation-pack.json',package='scwbATAC')
  validated<-scworkbench::wb_operation_pack_manifest_validate(manifest)
  raw<-jsonlite::read_json(manifest,simplifyVector=FALSE)
  chromvar <- Filter(function(op) identical(op$name, "chromvar"), raw$operations)
  stopifnot(length(chromvar) == 1L)
  policies <- chromvar[[1L]]$dimension_policies
  stopifnot(length(policies)==2L,all(vapply(policies,function(x)x$maximum_rows==2^25,TRUE)),all(vapply(policies,function(x)x$maximum_keys==10000L,TRUE)))
  schema<-jsonlite::read_json(system.file('protocol','operation-contract.schema.json',package='scworkbench'),simplifyVector=FALSE)
  policy_schema<-Filter(function(x)identical(x$properties$policy$const,'runtime_ordered_cell_family_v1'),schema[['$defs']]$operation$properties$dimension_policies$items$oneOf)[[1]]
  for(bound in c(10000001,2^25,2^25+1)){
    p<-policies[[1]];p$maximum_rows<-bound;check<-scworkbench:::.wb_json_schema_validate_2020(p,policy_schema)
    stopifnot(identical(isTRUE(check$ok),bound<=2^25))
  }
  seal<-function(ncells,nkeys,budget=2^25){cells<-sprintf('cell_%05d',seq_len(ncells));grant<-list(maximum_keys=10000L,maximum_rows=budget,cell_count=length(cells),cell_order_identity=scworkbench:::.wb_operation_pack_v2_identity_plain('scworkbench.cell_order.v1',unname(as.list(cells))),row_order='cell_major_then_declared_key_v1');scworkbench:::.wb_operation_pack_v3_rfk_seal(grant,cells,sprintf('key_%04d',seq_len(nkeys)))}
  actual<-seal(26723L,746L);stopifnot(actual$row_count==19935358L)
  old<-try(seal(26723L,746L,10000000),silent=TRUE);stopifnot(inherits(old,'try-error'))
  at_limit<-seal(32768L,1024L);stopifnot(at_limit$row_count==2^25)
  exceeded<-try(seal(32769L,1024L),silent=TRUE);stopifnot(inherits(exceeded,'try-error'))
  # Scalar limit+1 is schema-rejected; no product-sized vector is constructed.
  cat('CHROMVAR_OUTPUT_SHAPE_BOUNDARIES_PASS requested_rows=19935358 ceiling=33554432\n');TRUE
}

if (identical(Sys.getenv('SCWBATAC_RUN_SHAPE',''),'1'))
  stopifnot(test_chromvar_output_shape_contract())
