args<-commandArgs(TRUE);run<-normalizePath(args[1]);source(file.path(run,"scripts/common.R"))
tasks<-fread(file.path(run,"inputs/tasks.csv"))[phase!="replay"]
seeds<-readRDS(file.path(run,"inputs/rng_streams.rds"));rows<-list()
for(j in seq_len(nrow(tasks))) {
  task<-tasks[j];cases<-readRDS(file.path(run,"data",sprintf("batch_%03d.rds",task$task)))
  stopifnot(length(cases)==task$last_rep-task$first_rep+1L)
  cfg<-scenario(task$scenario)
  for(ds in cases) {
    d<-ds$data;s<-ds$subject;t<-d[d$status!=1,,drop=FALSE]
    index<-as.integer(sub("^F_","",ds$id))
    stopifnot(nrow(s)==ds$n,nrow(t)==ds$n,!anyDuplicated(t$idx),all(d$status%in%0:2),
      all(is.finite(d$time)),all(d$time>0),all(d$time<=4),identical(ds$seed,seeds[[index]]),
      ds$scenario==task$scenario,ds$n==task$n,ds$rep>=task$first_rep,ds$rep<=task$last_rep,
      all(d$time<=t$time[match(d$idx,t$idx)]),all(d$A==s$A[match(d$idx,s$idx)]),
      all(d$Z==s$Z[match(d$idx,s$idx)]),identical(order(d$idx,d$time,d$status!=1),seq_len(nrow(d))))
    t<-t[match(s$idx,t$idx),,drop=FALSE]
    lambda<-pmax(exp(cfg$beta_event[2]*s$A+cfg$beta_event[3]*s$Z),.05)
    delta<-pmax(cfg$base_death_rate*exp(cfg$beta_death[2]*s$A+cfg$beta_death[3]*s$Z),.05)
    stopifnot(scaled_max(t$event_rate,lambda*t$frailty)<1e-12,
      scaled_max(t$death_rate,delta*t$frailty)<1e-12,
      all(t$cens_rate==if(task$phase=="complete")0 else .25))
    exposure<-sum(t$event_rate*t$time)
    rows[[length(rows)+1L]]<-data.table(id=ds$id,phase=task$phase,scenario=ds$scenario,n=ds$n,rep=ds$rep,
      events=sum(d$status==1),deaths=sum(d$status==2),treated=sum(s$A),sum_Z=sum(s$Z),sum_Z2=sum(s$Z^2),
      poisson_exposure=exposure,poisson_residual=sum(d$status==1)-exposure)
  }
}
r<-rbindlist(rows);stopifnot(nrow(r)==17000L,!anyDuplicated(r$id))
fwrite(r,file.path(run,"checks/new_dataset_audit.csv"))
g<-r[,.(datasets=.N,subjects=.N*n[1],events=sum(events),deaths=sum(deaths),
  treated_fraction=sum(treated)/(.N*n[1]),mean_Z=sum(sum_Z)/(.N*n[1]),second_Z_moment=sum(sum_Z2)/(.N*n[1]),
  poisson_residual_z=sum(poisson_residual)/sqrt(sum(poisson_exposure))),by=.(phase,scenario,n)]
fwrite(g,file.path(run,"checks/generation_summary.csv"))
cat("Audited",nrow(r),"new datasets and",sum(r$n),"new subjects\n");print(g)
