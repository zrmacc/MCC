args<-commandArgs(TRUE);run<-normalizePath(args[1]);source(file.path(run,"scripts/common.R"))
s<-fread(file.path(run,"tables/summary.csv"));p<-fread(file.path(run,"tables/paired_comparisons.csv"))
u<-s[implementation=="updated" & scheme=="unit"]
null<-u[primary_null==TRUE]
null[,primary_study:=grepl("^N",scenario)]
nullpairs<-p[scheme=="unit" & method=="regression" & term%in%c("A","A:Z") & grepl("^[NT]",scenario)]
ranked_null<-null[order(-reject_zero)]
low_coverage<-u[method=="regression"][order(coverage)]
bias<-u[method=="regression"][order(-abs(standardized_bias))]
weighted<-s[scenario%in%c("N0","N1") & type=="AUC" & method=="regression" & term=="(Intercept)"]
selected_null<-ranked_null[,.(scenario,n,tau,type,term,attempted,inference_evaluable,reject_zero,reject_zero_lower,reject_zero_upper)]
selected_low<-low_coverage[,.(scenario,n,tau,type,term,coverage,coverage_lower,coverage_upper,se_sd_ratio,z025,z975)]
selected_low<-merge(selected_low,s[implementation=="baseline" & scheme=="unit" & method=="regression",
  .(scenario,n,tau,type,term,baseline_coverage=coverage)],by=c("scenario","n","tau","type","term"),sort=FALSE)
selected_low[,coverage_difference:=coverage-baseline_coverage];setorder(selected_low,coverage)
selected_bias<-bias[,.(scenario,n,tau,type,term,truth,bias,bias_mcse,standardized_bias)]
selected_pair<-nullpairs[order(-abs(rejection_difference)),.(scenario,n,tau,type,term,
  paired_inference,rejection_difference,rejection_difference_mcse,rejection_difference_lower,rejection_difference_upper,
  updated_only_reject,baseline_only_reject)]
stats<-list(
  null_range=range(null$reject_zero),primary_null_range=range(null[primary_study==TRUE]$reject_zero),
  null_outside_wilson=sum(null$reject_zero_lower>.05 | null$reject_zero_upper<.05),null_cells=nrow(null),
  primary_null_outside_wilson=sum(null[primary_study==TRUE]$reject_zero_lower>.05 | null[primary_study==TRUE]$reject_zero_upper<.05),
  primary_null_cells=nrow(null[primary_study==TRUE]),
  max_null_pair_abs=max(abs(nullpairs$rejection_difference)),
  paired_coverage_change_range=range(p[scheme=="unit" & method=="regression"]$coverage_difference),
  regression_coverage_range=range(u[method=="regression"]$coverage),
  max_abs_standardized_bias=max(abs(u[method=="regression"]$standardized_bias)),
  max_unweighted_marginal_change=max(p[scheme=="unit" & method=="marginal"]$max_abs_estimate_difference),
  inference_failed_coefficient_rows=sum(u$inference_failures),
  weighted_intercept_baseline_standardized_bias=range(s[implementation=="baseline" & scheme!="unit" &
    method=="regression" & term=="(Intercept)" & type=="AUC"]$standardized_bias),
  weighted_intercept_updated_standardized_bias=range(s[implementation=="updated" & scheme!="unit" &
    method=="regression" & term=="(Intercept)" & type=="AUC"]$standardized_bias))
write_json(stats,file.path(run,"tables/key_findings.json"),auto_unbox=TRUE,pretty=TRUE)
fwrite(selected_null,file.path(run,"tables/report_null_cells.csv"))
fwrite(selected_low,file.path(run,"tables/report_coverage_cells.csv"))
fwrite(selected_bias,file.path(run,"tables/report_bias_cells.csv"))
fwrite(selected_pair,file.path(run,"tables/report_paired_null_cells.csv"))
fwrite(weighted[,.(implementation,scenario,n,scheme,tau,type,term,truth,bias,bias_mcse,standardized_bias,coverage)],
  file.path(run,"tables/report_weighted_intercept.csv"))
