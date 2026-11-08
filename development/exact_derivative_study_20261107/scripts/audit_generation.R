args<-commandArgs(TRUE);run<-normalizePath(args[1]);source(file.path(run,"scripts/common.R"))
tasks<-fread(file.path(run,"inputs/tasks.csv"));seeds<-readRDS(file.path(run,"inputs/rng_streams.rds"))
metadata<-list();issues<-list()
for(j in seq_len(nrow(tasks))) {
  task<-tasks[j];datasets<-readRDS(file.path(run,"data",sprintf("batch_%03d.rds",task$task)))
  stopifnot(length(datasets)==task$last_id-task$first_id+1L)
  for(ds in datasets) {
    d<-ds$data;s<-ds$subject;terminal<-d[d$status!=1,,drop=FALSE]
    stopifnot(ds$id>=task$first_id,ds$id<=task$last_id,ds$scenario==task$scenario,ds$n==task$n,
      nrow(s)==ds$n,length(unique(d$idx))==ds$n,nrow(terminal)==ds$n,
      !anyDuplicated(terminal$idx),all(is.finite(d$time)),all(d$time>0),all(d$time<=4),
      all(d$status%in%0:2),identical(ds$seed,seeds[[ds$id]]),
      all(d$A==s$A[match(d$idx,s$idx)]),all(d$Z==s$Z[match(d$idx,s$idx)]),
      all(d$time<=terminal$time[match(d$idx,terminal$idx)]),
      identical(order(d$idx,d$time,d$status!=1),seq_len(nrow(d))))
    ties<-sum(d$status==1 & d$time==terminal$time[match(d$idx,terminal$idx)] &
                terminal$status[match(d$idx,terminal$idx)]==2)
    if(ds$scenario=="T1")stopifnot(ties==sum(terminal$status==2 & ds$marks[terminal$idx]==1L))
    if(ds$scenario=="T2")stopifnot(all(terminal$status==0),all(terminal$time==4),all(table(d$idx[d$status==1])==1L))
    poisson_residual<-poisson_exposure<-NA_real_
    if(ds$scenario!="T2") {
      cfg<-scenario(ds$scenario)
      lambda<-pmax(exp(cfg$beta_event[2]*s$A+cfg$beta_event[3]*s$Z),.05)
      delta<-pmax(cfg$base_death_rate*exp(cfg$beta_death[2]*s$A+cfg$beta_death[3]*s$Z),.05)
      terminal<-terminal[match(s$idx,terminal$idx),,drop=FALSE]
      stopifnot(scaled_max(terminal$event_rate,lambda*terminal$frailty)<1e-12,
                scaled_max(terminal$death_rate,delta*terminal$frailty)<1e-12)
      poisson_exposure<-sum(terminal$event_rate*terminal$time)
      poisson_residual<-sum(d$status==1)-ties-poisson_exposure
    }
    metadata[[length(metadata)+1L]]<-data.table(id=ds$id,scenario=ds$scenario,n=ds$n,rep=ds$rep,
      rows=nrow(d),events=sum(d$status==1),deaths=sum(d$status==2),death_time_recurrences=ties,
      treated=sum(s$A),sum_Z=sum(s$Z),sum_Z2=sum(s$Z^2),
      poisson_exposure=poisson_exposure,poisson_residual=poisson_residual)
  }
}
m<-rbindlist(metadata);stopifnot(nrow(m)==12000L,!anyDuplicated(m$id),identical(sort(m$id),1:12000))
fwrite(m,file.path(run,"checks/generated_dataset_audit.csv"))
totals<-m[,.(datasets=.N,subjects=.N*n[1L],rows=sum(rows),events=sum(events),deaths=sum(deaths),
  death_time_recurrences=sum(death_time_recurrences),treated_fraction=sum(treated)/(.N*n[1L]),
  mean_Z=sum(sum_Z)/(.N*n[1L]),second_moment_Z=sum(sum_Z2)/(.N*n[1L]),
  poisson_residual_z=if(all(is.na(poisson_exposure)))NA_real_ else sum(poisson_residual)/sqrt(sum(poisson_exposure))),
  by=.(scenario,n)]
fwrite(totals,file.path(run,"checks/generation_summary.csv"))
cat("Audited",nrow(m),"datasets and",sum(m$n),"subjects; all structural and rate checks passed\n")
print(totals)
