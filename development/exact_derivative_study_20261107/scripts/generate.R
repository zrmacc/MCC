args<-commandArgs(TRUE);run<-normalizePath(args[1]);task_id<-as.integer(args[2])
source(file.path(run,"scripts/common.R"))
.libPaths(c(file.path(run,"libraries/updated"),.libPaths()))
suppressPackageStartupMessages(library(MCC))
task<-fread(file.path(run,"inputs/tasks.csv"))[task==task_id]
output<-file.path(run,"data",sprintf("batch_%03d.rds",task_id))
if(file.exists(output))quit(status=0)
seeds<-readRDS(file.path(run,"inputs/rng_streams.rds"));cfg<-scenario(task$scenario)
datasets<-list()
for(i in seq.int(task$first_id,task$last_id)) {
  if(past_deadline())stop("DEADLINE_REACHED")
  assign(".Random.seed",seeds[[i]],envir=.GlobalEnv)
  n<-task$n;subject<-data.frame(idx=seq_len(n),A=rbinom(n,1,.5),Z=rnorm(n))
  design<-cbind(intercept=1,A=subject$A,Z=subject$Z,AZ=subject$A*subject$Z)
  marks<-if(task$scenario=="T1")rbinom(n,1,.4) else rep(0L,n)
  if(task$scenario=="T2") {
    d<-data.frame(idx=rep(seq_len(n),each=2),time=as.vector(rbind(runif(n,0,4),rep(4,n))),status=rep(c(1,0),n))
    d<-merge(d,subject,by="idx",sort=FALSE)
  } else {
    d<-GenData(base_event_rate=1,base_death_rate=cfg$base_death_rate,
      beta_event=cfg$beta_event,beta_death=cfg$beta_death,censoring_rate=cfg$censoring_rate,
      covariates=design,death_frailty_variance=cfg$v,event_frailty_variance=0,
      frailty_variance=0,min_event_rate=.05,min_death_rate=.05,n=n,n_event_types=1L,tau=4)
    if(task$scenario=="T1") {
      extra<-d[d$status==2 & marks[d$idx]==1L,,drop=FALSE];extra$status<-1L
      d<-rbind(d,extra)
    }
  }
  d<-d[order(d$idx,d$time,d$status!=1),,drop=FALSE];rownames(d)<-NULL
  stopifnot(nrow(subject)==length(unique(d$idx)),all(table(d$idx[d$status!=1])==1L))
  datasets[[length(datasets)+1L]]<-list(id=i,rep=task$first_rep+i-task$first_id,
    scenario=task$scenario,n=n,subject=subject,data=d,seed=seeds[[i]],marks=marks)
}
atomic_rds(datasets,output)
cat("Generated batch",task_id,"datasets",task$first_id,"through",task$last_id,"\n")
