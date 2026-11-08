args<-commandArgs(TRUE);run<-normalizePath(args[1]);source(file.path(run,"scripts/common.R"))
r<-readRDS(file.path(run,"tables/replicate_results.rds"));s<-fread(file.path(run,"tables/summary.csv"))
a<-read_json(file.path(run,"checks/completion.json"),simplifyVector=TRUE)
complete<-a$records==600000L && a$result_files==1500L
checks<-list();add<-function(name,value,tol)checks[[length(checks)+1L]]<<-data.table(check=name,value=value,tolerance=tol,passed=is.finite(value)&&value<=tol)
v<-r[is.finite(variance_first)&is.finite(variance_second)&is.finite(variance_cross)&is.finite(se)]
add("variance contribution identity",scaled_max(v$variance_first+v$variance_second+v$variance_cross,v$se^2),1e-9)
replay<-fread(file.path(run,"checks/replay_identity.csv"))
add("replay record count",abs(replay$records-60000),0)
add("inherited updated estimates reproduced",replay$estimate_error,1e-12)
add("inherited updated SEs reproduced",replay$se_error,1e-12)
ids<-if(file.exists(file.path(run,"checks/complete_data_identities.csv")))fread(file.path(run,"checks/complete_data_identities.csv")) else data.table()
add("complete-data identity count",abs(nrow(ids)-40),0)
if(nrow(ids)) {
add("complete-data OLS coefficients",max(ids$coef_error),1e-9)
add("complete-data HC3 covariance",max(ids$covariance_error),1e-9)
add("complete-data second-order term vanishes",max(ids$h12_max),1e-8)
}
errors<-numeric()
for(i in unique(round(seq(1,nrow(s),length.out=30)))) {
  row<-s[i];d<-r[implementation==row$implementation & stage==row$stage & scenario==row$scenario &
    n==row$n & tau==row$tau & type==row$type & method==row$method & term==row$term]
  z<-(d$estimate[d$inference_ok]-d$truth[d$inference_ok])/d$se[d$inference_ok]
  errors<-c(errors,abs(row$coverage-mean(abs(z)<=qnorm(.975))),
    abs(row$bias-mean(d$estimate[d$point_ok]-d$truth[d$point_ok])))
}
add("direct replicate summary controls",max(errors),1e-12)
add("coverage attempts per cell",max(abs(s$attempted-1000)),0)
add("total result records",abs(nrow(r)-600000L),0)
add("unique dataset count",abs(uniqueN(r$id)-20000L),0)
shares<-r$max_variance_share[is.finite(r$max_variance_share)]
add("subject variance shares in unit interval",max(c(0,-shares,shares-1)),1e-12)
if(file.exists(file.path(run,"checks/post_save_numeric_replay.csv"))) {
  post<-fread(file.path(run,"checks/post_save_numeric_replay.csv"))
  add("post-save script-error replay rows",abs(nrow(post)-4),0)
  add("post-save replay all fields agree",sum(!post$all_result_fields_equal),0)
  add("post-save replay estimates and SEs",max(post$estimate_error,post$se_error),1e-12)
}
out<-rbindlist(checks);fwrite(out,file.path(run,"checks/numerical_validation.csv"));print(out)
if(complete && any(!out$passed))stop("Review failed numerical checks; do not replace datasets")
