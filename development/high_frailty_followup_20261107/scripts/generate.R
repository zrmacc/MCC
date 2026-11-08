args<-commandArgs(TRUE);run<-normalizePath(args[1]);task_id<-as.integer(args[2])
source(file.path(run,"scripts/common.R"));config<-read_json(file.path(run,"inputs/configuration.json"),simplifyVector=TRUE)
.libPaths(c(config$libraries$updated,.libPaths()));suppressPackageStartupMessages(library(MCC))
stopifnot(normalizePath(find.package("MCC"))==normalizePath(file.path(config$libraries$updated,"MCC")))
task<-fread(file.path(run,"inputs/tasks.csv"))[task==task_id]
if(task$phase=="replay")quit(status=0)
output<-file.path(run,"data",sprintf("batch_%03d.rds",task_id));if(file.exists(output))quit(status=0)
cfg<-scenario(task$scenario);seeds<-readRDS(file.path(run,"inputs/rng_streams.rds"));datasets<-list()
for(i in seq(task$first_fresh_id,task$last_fresh_id)) {
  if(past_deadline())stop("DEADLINE_REACHED")
  assign(".Random.seed",seeds[[i]],envir=.GlobalEnv)
  n<-task$n;s<-data.frame(idx=seq_len(n),A=rbinom(n,1,.5),Z=rnorm(n))
  x<-cbind(intercept=1,A=s$A,Z=s$Z,AZ=s$A*s$Z)
  d<-GenData(base_event_rate=1,base_death_rate=cfg$base_death_rate,beta_event=cfg$beta_event,
    beta_death=cfg$beta_death,censoring_rate=if(task$phase=="complete")0 else cfg$censoring_rate,
    covariates=x,death_frailty_variance=cfg$v,event_frailty_variance=0,frailty_variance=0,
    min_event_rate=.05,min_death_rate=.05,n=n,n_event_types=1L,tau=4)
  d<-d[order(d$idx,d$time,d$status!=1),,drop=FALSE];rownames(d)<-NULL
  datasets[[length(datasets)+1L]]<-list(id=paste0("F_",i),rep=task$first_rep+i-task$first_fresh_id,
    scenario=task$scenario,n=n,subject=s,data=d,seed=seeds[[i]])
}
atomic_rds(datasets,output);cat("Generated",task_id,task$phase,task$scenario,task$n,"\n")
