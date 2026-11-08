args<-commandArgs(TRUE);run<-normalizePath(args[1]);source(file.path(run,"scripts/common.R"))
paths<-list.files(file.path(run,"results"),pattern="^batch_.*\\.rds$",recursive=TRUE,full.names=TRUE)
if(!length(paths))stop("No analysis output")
chunks<-lapply(paths,readRDS)
raw<-rbindlist(lapply(chunks,`[[`,"results"),fill=TRUE)
conditions<-rbindlist(lapply(chunks,`[[`,"conditions"),fill=TRUE)
if(!ncol(conditions))conditions<-data.table(id=integer(),rep=integer(),scenario=character(),n=integer(),
  implementation=character(),scheme=character(),tau=numeric(),type=character(),operation=character(),
  kind=character(),category=character(),message=character(),count=integer())
diagnostics<-rbindlist(lapply(chunks,`[[`,"diagnostics"),fill=TRUE)
controls<-rbindlist(lapply(chunks,`[[`,"controls"),fill=TRUE)
timings<-rbindlist(lapply(chunks,function(x)data.table(implementation=x$version,task=x$task,
  elapsed_seconds=x$elapsed_seconds,finished_utc=x$finished_utc)))
rm(chunks);gc()
key<-c("id","implementation","scheme","tau","type","method","term")
stopifnot(!anyDuplicated(raw[,..key]),all(is.finite(raw$truth)))
critical<-qnorm(.975)
raw[,`:=`(error_value=estimate-truth,z_true=ifelse(inference_ok,(estimate-truth)/se,NA_real_),
          z_zero=ifelse(inference_ok,estimate/se,NA_real_))]
raw[,`:=`(covers=ifelse(inference_ok,abs(z_true)<=critical,NA),
          reject_true=ifelse(inference_ok,abs(z_true)>critical,NA),
          reject_zero=ifelse(inference_ok,abs(z_zero)>critical,NA))]
raw[,primary_null:=method=="regression" & term%in%c("A","A:Z") & grepl("^[NT]",scenario)]
raw[,treatment_power:=method=="regression" & term=="A" & grepl("^B",scenario)]
# A returned model can still have a zero SE for one coefficient. Preserve
# that undefined Wald test explicitly, including in preexisting batch files.
undefined<-raw[point_ok & !inference_ok & !nzchar(error)]
if(nrow(undefined)) {
  undefined[,message:=paste0("Undefined Wald inference for coefficient ",term,": zero or nonfinite estimated SE")]
  conditions<-rbindlist(list(conditions,undefined[,.(id,rep,scenario,n,implementation,scheme,tau,type,
    operation="Wald inference",kind="undefined_inference",category="zero_or_nonfinite_SE",message,count=1L)]),fill=TRUE)
  raw[point_ok & !inference_ok & !nzchar(error),error:=paste0("Undefined Wald inference for coefficient ",term,": zero or nonfinite estimated SE")]
  missing_notes<-undefined[,.(inference_note=paste(message,collapse="; ")),by=.(id,implementation,scheme,tau,type)]
  diagnostics[missing_notes,on=.(id,implementation,scheme,tau,type),error:=i.inference_note]
}
fwrite(raw,file.path(run,"tables/replicate_results.csv.gz"))
saveRDS(raw,file.path(run,"tables/replicate_results.rds"))
fwrite(diagnostics,file.path(run,"tables/analysis_diagnostics.csv.gz"))
fwrite(conditions,file.path(run,"tables/conditions.csv.gz"))
fwrite(controls,file.path(run,"tables/weight_scaling_replicates.csv.gz"))
fwrite(timings,file.path(run,"tables/batch_timings.csv"))
wilson <- function(k,n) {
  if(n==0)return(c(NA_real_,NA_real_))
  p<-k/n;d<-1+critical^2/n;center<-(p+critical^2/(2*n))/d
  half<-critical*sqrt(p*(1-p)/n+critical^2/(4*n^2))/d
  c(max(0,center-half),min(1,center+half))
}
safe_mean <- function(x) if(length(x))mean(x) else NA_real_
safe_sd <- function(x) if(length(x)>1)sd(x) else NA_real_
safe_quantile <- function(x,p) if(length(x))unname(quantile(x,p)) else NA_real_
group<-c("implementation","scenario","n","scheme","tau","type","method","term")
summary<-raw[,{
  ep<-error_value[point_ok];ei<-error_value[inference_ok];ss<-se[inference_ok];z<-z_true[inference_ok]
  q0<-z_zero[inference_ok];ni<-length(ei);np<-length(ep);attempted<-.N
  nr<-sum(abs(z)>critical);nr0<-sum(abs(q0)>critical);nc<-sum(abs(z)<=critical)
  ci<-wilson(nr,ni);ci0<-wilson(nr0,ni);cic<-wilson(nc,ni)
  bias<-safe_mean(ep);sd_point<-safe_sd(ep);mcse<-sd_point/sqrt(np)
  list(truth=truth[1],attempted=attempted,point_evaluable=np,inference_evaluable=ni,
    point_failures=attempted-np,inference_failures=attempted-ni,
    bias=bias,absolute_bias=abs(bias),bias_mcse=mcse,bias_lower=bias-critical*mcse,bias_upper=bias+critical*mcse,
    empirical_sd=sd_point,standardized_bias=bias/sd_point,rmse=sqrt(safe_mean(ep^2)),
    inference_empirical_sd=safe_sd(ei),rms_se=sqrt(safe_mean(ss^2)),
    se_sd_ratio=sqrt(safe_mean(ss^2))/safe_sd(ei),
    mean_estimated_variance=safe_mean(se[point_ok & is.finite(se)]^2),
    estimated_variance_mcse=safe_sd(se[point_ok & is.finite(se)]^2)/sqrt(sum(point_ok & is.finite(se))),
    coverage=nc/ni,coverage_lower=cic[1],coverage_upper=cic[2],
    reject_true=nr/ni,reject_true_lower=ci[1],reject_true_upper=ci[2],
    reject_true_all_lower=nr/attempted,reject_true_all_upper=(nr+attempted-ni)/attempted,
    reject_zero=nr0/ni,reject_zero_lower=ci0[1],reject_zero_upper=ci0[2],
    reject_zero_all_lower=nr0/attempted,reject_zero_all_upper=(nr0+attempted-ni)/attempted,
    left_tail=safe_mean(z < -critical),right_tail=safe_mean(z > critical),
    z025=safe_quantile(z,.025),z500=safe_quantile(z,.5),z975=safe_quantile(z,.975),
    primary_null=primary_null[1],treatment_power=treatment_power[1])
},by=group]
fwrite(summary,file.path(run,"tables/summary.csv"))
fwrite(summary[primary_null==TRUE],file.path(run,"tables/type_I_error.csv"))
fwrite(summary[method=="marginal"],file.path(run,"tables/marginal_summary.csv"))
fwrite(summary[treatment_power==TRUE],file.path(run,"tables/treatment_power.csv"))
pairkey<-c("id","rep","scenario","n","scheme","tau","type","method","term")
cols<-c(pairkey,"estimate","se","truth","point_ok","inference_ok","covers","reject_true","reject_zero")
pairs<-merge(raw[implementation=="updated",..cols],raw[implementation=="baseline",..cols],
  by=pairkey,all=TRUE,suffixes=c("_updated","_baseline"))
stopifnot(all(pairs$truth_updated==pairs$truth_baseline,na.rm=TRUE))
pairgroup<-c("scenario","n","scheme","tau","type","method","term")
pair_summary<-pairs[,{
  point<-!is.na(point_ok_updated)&!is.na(point_ok_baseline)&point_ok_updated&point_ok_baseline
  infer<-!is.na(inference_ok_updated)&!is.na(inference_ok_baseline)&inference_ok_updated&inference_ok_baseline
  delta<-estimate_updated[point]-estimate_baseline[point]
  dt<-as.numeric(reject_true_updated[infer])-as.numeric(reject_true_baseline[infer])
  dz<-as.numeric(reject_zero_updated[infer])-as.numeric(reject_zero_baseline[infer])
  dc<-as.numeric(covers_updated[infer])-as.numeric(covers_baseline[infer])
  m<-sum(infer);mcse<-safe_sd(dz)/sqrt(m)
  list(attempted=.N,paired_point=sum(point),paired_inference=m,
    updated_inference_failures=sum(is.na(inference_ok_updated)|!inference_ok_updated),
    baseline_inference_failures=sum(is.na(inference_ok_baseline)|!inference_ok_baseline),
    estimate_difference=safe_mean(delta),estimate_difference_mcse=safe_sd(delta)/sqrt(sum(point)),
    max_abs_estimate_difference=if(length(delta))max(abs(delta)) else NA_real_,
    mean_se_difference=safe_mean(se_updated[infer]-se_baseline[infer]),
    rejection_difference=safe_mean(dz),rejection_difference_mcse=mcse,
    rejection_difference_lower=safe_mean(dz)-critical*mcse,rejection_difference_upper=safe_mean(dz)+critical*mcse,
    calibration_rejection_difference=safe_mean(dt),calibration_rejection_difference_mcse=safe_sd(dt)/sqrt(m),
    coverage_difference=safe_mean(dc),coverage_difference_mcse=safe_sd(dc)/sqrt(m),
    both_reject=sum(reject_zero_updated[infer]&reject_zero_baseline[infer]),
    neither_reject=sum(!reject_zero_updated[infer]&!reject_zero_baseline[infer]),
    updated_only_reject=sum(reject_zero_updated[infer]&!reject_zero_baseline[infer]),
    baseline_only_reject=sum(!reject_zero_updated[infer]&reject_zero_baseline[infer]))
},by=pairgroup]
fwrite(pair_summary,file.path(run,"tables/paired_comparisons.csv"))
fwrite(pairs,file.path(run,"tables/paired_replicates.csv.gz"))
if(nrow(controls)) {
  control_long<-melt(controls,id.vars=c("id","rep","scenario","n","implementation","scheme","tau","type"),
    variable.name="quantity",value.name="scaled_error")
  control_summary<-control_long[,.(attempted=.N,evaluable=sum(is.finite(scaled_error)),
    max_scaled_error=if(any(is.finite(scaled_error)))max(scaled_error[is.finite(scaled_error)]) else NA_real_),
    by=.(implementation,scenario,n,tau,type,quantity)]
  fwrite(control_summary,file.path(run,"tables/weight_scaling_summary.csv"))
}
t2<-summary[scenario=="T2" & method=="marginal"]
t2[,individual_variance:=ifelse(type=="MCF",(tau/4)*(1-tau/4),tau^3/12-tau^4/64)]
t2[,`:=`(analytic_estimator_variance=individual_variance/n,
         expected_unadjusted_plugin_variance=(n-1)*individual_variance/n^2,
         empirical_variance=empirical_sd^2)]
fwrite(t2,file.path(run,"tables/T2_analytic_variance.csv"))
if(nrow(conditions))fwrite(conditions[,.(count=sum(count)),by=.(implementation,operation,kind,category,message)],
  file.path(run,"tables/condition_summary.csv"))
fwrite(diagnostics[,.(attempted=.N,returned=sum(pseudo_reg_returned),point_evaluable=sum(regression_point_ok),
  inference_evaluable=sum(regression_inference_ok),marginal_inference_evaluable=sum(marginal_inference_ok),
  risk_zero=sum(risk_n==0),min_risk=min(risk_n)),by=.(implementation,scenario,n,scheme,tau,type)],
  file.path(run,"tables/diagnostic_summary.csv"))
completion<-diagnostics[,.(fits=.N,datasets=uniqueN(id)),by=.(implementation,scenario,n)]
fwrite(completion,file.path(run,"tables/completion.csv"))
audit<-list(analysis_files=length(paths),expected_files=480L,generated_files=length(list.files(file.path(run,"data"),pattern="^batch_.*rds$")),
  expected_generated_files=240L,distinct_datasets=uniqueN(raw$id),expected_datasets=12000L,
  coefficient_and_marginal_rows=nrow(raw),expected_rows=800000L,
  regression_fits_by_version=as.list(diagnostics[,.N,by=implementation]$N),
  point_failures=sum(!raw$point_ok),inference_failures=sum(!raw$inference_ok),
  maximum_target_refinement=max(abs(fread(file.path(run,"inputs/population_targets.csv"))$refinement_change)),
  summed_analysis_seconds=sum(timings$elapsed_seconds),finished_utc=format(Sys.time(),tz="UTC"))
write_json(audit,file.path(run,"checks/completion_audit.json"),pretty=TRUE,auto_unbox=TRUE)
cat("Summarized",nrow(raw),"rows from",uniqueN(raw$id),"datasets and",length(paths),"analysis batches\n")
