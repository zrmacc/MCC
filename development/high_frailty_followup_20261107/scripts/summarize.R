args<-commandArgs(TRUE);run<-normalizePath(args[1]);source(file.path(run,"scripts/common.R"))
config<-read_json(file.path(run,"inputs/configuration.json"),simplifyVector=TRUE)
files<-list.files(file.path(run,"results"),pattern="^batch_.*rds$",recursive=TRUE,full.names=TRUE)
parts<-lapply(files,readRDS);raw<-rbindlist(lapply(parts,`[[`,"results"),fill=TRUE)
conditions<-rbindlist(lapply(parts,`[[`,"conditions"),fill=TRUE)
identities<-rbindlist(lapply(parts,`[[`,"identities"),fill=TRUE)
timing<-rbindlist(lapply(parts,function(p)data.table(task=p$task,phase=p$phase,implementation=p$version,seconds=p$elapsed_seconds)))
inherited<-readRDS(file.path(run,"inputs/inherited_results.rds"))
old<-copy(inherited[implementation=="baseline"])
old[,`:=`(id=paste0("E_",id),stage="censored",cohort="inherited")]
core<-c("id","rep","scenario","n","implementation","stage","cohort","tau","type","method","term",
        "estimate","se","truth","point_ok","inference_ok","error")
raw<-rbindlist(list(raw,old[,..core]),fill=TRUE)
keys<-c("id","implementation","stage","tau","type","method","term")
stopifnot(!anyDuplicated(raw[,..keys]),all(is.finite(raw$truth)))
crit<-qnorm(.975)
raw[,`:=`(error_value=estimate-truth,z=ifelse(inference_ok,(estimate-truth)/se,NA_real_))]
raw[,`:=`(covers=ifelse(inference_ok,abs(z)<=crit,NA),left=ifelse(inference_ok,z< -crit,NA),
          right=ifelse(inference_ok,z>crit,NA))]
saveRDS(raw,file.path(run,"tables/replicate_results.rds"));fwrite(raw,file.path(run,"tables/replicate_results.csv.gz"))
if(ncol(conditions))fwrite(conditions,file.path(run,"tables/conditions.csv.gz"))
if(ncol(identities))fwrite(identities,file.path(run,"checks/complete_data_identities.csv"))
fwrite(timing,file.path(run,"tables/batch_timing.csv"))
ref<-copy(inherited[implementation=="updated"])[,id:=paste0("E_",id)]
replay<-merge(raw[cohort=="inherited" & implementation=="updated"],ref,
  by=c("id","tau","type","method","term"),suffixes=c("_replay","_original"))
fwrite(data.table(records=nrow(replay),expected=60000L,
  estimate_error=if(nrow(replay))scaled_max(replay$estimate_replay,replay$estimate_original) else NA_real_,
  se_error=if(nrow(replay))scaled_max(replay$se_replay,replay$se_original) else NA_real_),file.path(run,"checks/replay_identity.csv"))
wilson<-function(k,n) {
  if(!n)return(c(NA_real_,NA_real_))
  p<-k/n;den<-1+crit^2/n;middle<-(p+crit^2/(2*n))/den
  half<-crit*sqrt(p*(1-p)/n+crit^2/(4*n^2))/den
  c(max(0,middle-half),min(1,middle+half))
}
mean_safe<-function(v)if(length(v))mean(v) else NA_real_
sd_safe<-function(v)if(length(v)>1)sd(v) else NA_real_
finite_mean<-function(v)mean_safe(v[is.finite(v)])
finite_quantile<-function(v,p)if(any(is.finite(v)))as.numeric(quantile(v[is.finite(v)],p)) else NA_real_
cor_safe<-function(a,b)if(length(a)>2 && sd(a)>0 && sd(b)>0)cor(a,b) else NA_real_
skew<-function(v)if(length(v)>2 && sd(v)>0)mean((v-mean(v))^3)/sd(v)^3 else NA_real_
summarize_cell<-function(d) {
  e<-d$error_value[d$point_ok];infer<-d$inference_ok;ei<-d$error_value[infer];se<-d$se[infer];z<-d$z[infer]
  np<-length(e);ni<-length(ei);sd_infer<-sd_safe(ei);coverage<-mean_safe(abs(z)<=crit)
  nc<-sum(abs(z)<=crit);ci<-wilson(nc,ni);nl<-sum(z< -crit);nr<-sum(z>crit)
  cil<-wilson(nl,ni);cir<-wilson(nr,ni)
  list(truth=d$truth[1],attempted=nrow(d),point_evaluable=np,inference_evaluable=ni,
    inference_failures=nrow(d)-ni,bias=mean_safe(e),bias_mcse=sd_safe(e)/sqrt(np),
    empirical_sd=sd_safe(e),standardized_bias=mean_safe(e)/sd_safe(e),
    inference_sd=sd_infer,rms_se=sqrt(mean_safe(se^2)),se_sd_ratio=sqrt(mean_safe(se^2))/sd_infer,
    coverage=coverage,coverage_lower=ci[1],coverage_upper=ci[2],
    coverage_all_lower=nc/nrow(d),coverage_all_upper=(nc+nrow(d)-ni)/nrow(d),
    left_tail=nl/ni,left_lower=cil[1],left_upper=cil[2],right_tail=nr/ni,right_lower=cir[1],right_upper=cir[2],
    error_skew=skew(ei),studentized_skew=skew(z),
    error_SE_correlation=cor_safe(ei,se),se_cv=sd_safe(se)/mean_safe(se),
    z025=finite_quantile(z,.025),z500=finite_quantile(z,.5),z975=finite_quantile(z,.975),
    oracle_constant_SE_coverage=mean_safe(abs(ei)<=crit*sd_infer),
    oracle_constant_SE_left=mean_safe(ei < -crit*sd_infer),oracle_constant_SE_right=mean_safe(ei > crit*sd_infer),
    median_max_variance_share=finite_quantile(d$max_variance_share,.5),
    p90_max_variance_share=finite_quantile(d$max_variance_share,.9),
    median_max_leverage=finite_quantile(d$max_leverage,.5),
    first_variance_ratio=finite_mean(d$variance_first[infer])/mean_safe(se^2),
    second_variance_ratio=finite_mean(d$variance_second[infer])/mean_safe(se^2),
    cross_variance_ratio=finite_mean(d$variance_cross[infer])/mean_safe(se^2),
    median_risk=finite_quantile(d$risk_n,.5),p90_max_subject_events=finite_quantile(d$max_subject_events,.9))
}
group<-c("implementation","stage","scenario","n","tau","type","method","term")
summary<-raw[,summarize_cell(.SD),by=group]
fwrite(summary,file.path(run,"tables/summary.csv"))
fresh_comparison<-raw[scenario=="B3" & n%in%c(100,300) & stage=="censored",
  summarize_cell(.SD),by=c(group,"cohort")]
fwrite(fresh_comparison,file.path(run,"tables/B3_original_and_topup.csv"))
comparison_keys<-c("implementation","stage","scenario","tau","type","method","term")
small<-summary[n==100,.(implementation,stage,scenario,tau,type,method,term,coverage100=coverage,n100=inference_evaluable)]
large<-summary[n==2400,.(implementation,stage,scenario,tau,type,method,term,coverage2400=coverage,n2400=inference_evaluable)]
changes<-merge(small,large,by=comparison_keys)
changes[,`:=`(coverage_change=coverage2400-coverage100,
  change_mcse=sqrt(coverage100*(1-coverage100)/n100+coverage2400*(1-coverage2400)/n2400))]
changes[,`:=`(change_lower=coverage_change-crit*change_mcse,change_upper=coverage_change+crit*change_mcse)]
fwrite(changes,file.path(run,"tables/coverage_change_100_to_2400.csv"))
fresh_small<-fresh_comparison[cohort=="fresh" & n==100,
  .(implementation,stage,scenario,tau,type,method,term,coverage100=coverage,n100=inference_evaluable)]
fresh_change<-merge(fresh_small,large,by=comparison_keys)
fresh_change[,`:=`(coverage_change=coverage2400-coverage100,
  change_mcse=sqrt(coverage100*(1-coverage100)/n100+coverage2400*(1-coverage2400)/n2400))]
fresh_change[,`:=`(change_lower=coverage_change-crit*change_mcse,change_upper=coverage_change+crit*change_mcse)]
fwrite(fresh_change,file.path(run,"tables/B3_fresh_coverage_change_100_to_2400.csv"))
paircols<-c("id","rep","scenario","n","tau","type","method","term","estimate","se","inference_ok","covers","left","right")
pairs<-merge(raw[stage=="censored" & implementation=="updated",..paircols],
  raw[stage=="censored" & implementation=="baseline",..paircols],
  by=c("id","rep","scenario","n","tau","type","method","term"),suffixes=c("_updated","_baseline"),all=TRUE)
paired<-pairs[,{
  ok<-!is.na(inference_ok_updated)&!is.na(inference_ok_baseline)&inference_ok_updated&inference_ok_baseline
  dc<-as.numeric(covers_updated[ok])-as.numeric(covers_baseline[ok])
  de<-estimate_updated-estimate_baseline
  list(paired=sum(ok),mean_estimate_difference=finite_mean(de),coverage_difference=mean_safe(dc),
       coverage_difference_mcse=sd_safe(dc)/sqrt(sum(ok)),
       updated_only_coverage=sum(covers_updated[ok]&!covers_baseline[ok]),
       baseline_only_coverage=sum(!covers_updated[ok]&covers_baseline[ok]))
},by=.(scenario,n,tau,type,method,term)]
fwrite(paired,file.path(run,"tables/paired_implementations.csv"))
cohort_counts<-unique(raw[,.(id,n,scenario,stage,cohort)])[,.(datasets=.N,subjects=sum(n)),by=.(stage,cohort)]
# n varies within these groups, so sum(n) counts individual subjects correctly.
fwrite(cohort_counts,file.path(run,"checks/cohort_counts.csv"))
audit<-list(result_files=length(files),expected_result_files=1500L,new_dataset_batches=length(list.files(file.path(run,"data"),pattern="batch_.*rds$")),
  expected_new_dataset_batches=820L,distinct_datasets=uniqueN(raw$id),expected_distinct_datasets=20000L,
  records=nrow(raw),expected_records=600000L,inference_failures=sum(!raw$inference_ok),point_failures=sum(!raw$point_ok),
  summary_cells=nrow(summary),completed_utc=format(Sys.time(),tz="UTC"))
write_json(audit,file.path(run,"checks/completion.json"),pretty=TRUE,auto_unbox=TRUE)
cat("Summarized",nrow(raw),"records from",uniqueN(raw$id),"datasets\n")
