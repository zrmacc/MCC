args<-commandArgs(TRUE);run<-normalizePath(args[1]);source(file.path(run,"scripts/common.R"))
bad<-data.table(task=c(23L,22L,24L,23L),version=c("updated","baseline","updated","baseline"))
checks<-rbindlist(lapply(seq_len(nrow(bad)),function(i) {
  b<-bad[i];name<-sprintf("batch_%03d.rds",b$task)
  original<-readRDS(file.path(run,"results",b$version,name))$results
  replay<-readRDS(file.path(run,"checks/post_save_replay/results",b$version,name))$results
  data.table(task=b$task,implementation=b$version,records=nrow(original),
    all_result_fields_equal=isTRUE(all.equal(original,replay,tolerance=1e-12)),
    estimate_error=scaled_max(original$estimate,replay$estimate),se_error=scaled_max(original$se,replay$se))
}))
fwrite(checks,file.path(run,"checks/post_save_numeric_replay.csv"));print(checks)
stopifnot(all(checks$all_result_fields_equal),max(checks$estimate_error)<=1e-12,max(checks$se_error)<=1e-12)
