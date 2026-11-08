args<-commandArgs(TRUE);run<-normalizePath(args[1])
source(file.path(run,"scripts/common.R"))
configs<-list();tasks<-list();dataset_id<-0L;task_id<-0L
for(id in all_scenarios)for(n in if(id %in% c("T1","T2"))100L else c(100L,300L)) {
  cfg<-scenario(id);configs[[length(configs)+1L]]<-data.table(scenario=id,n=n,reps=cfg$reps,
    censoring_rate=cfg$censoring_rate,base_death_rate=cfg$base_death_rate,frailty_variance=cfg$v,
    beta_event=paste(cfg$beta_event,collapse=","),beta_death=paste(cfg$beta_death,collapse=","))
  for(first in seq(1L,cfg$reps,by=50L)) {
    task_id<-task_id+1L;count<-min(50L,cfg$reps-first+1L)
    tasks[[task_id]]<-data.table(task=task_id,scenario=id,n=n,first_rep=first,last_rep=first+count-1L,
                              first_id=dataset_id+1L,last_id=dataset_id+count)
    dataset_id<-dataset_id+count
  }
}
fwrite(rbindlist(configs),file.path(run,"inputs/configurations.csv"))
tasks<-rbindlist(tasks);fwrite(tasks,file.path(run,"inputs/tasks.csv"))
stopifnot(dataset_id==12000L,nrow(tasks)==240L)
RNGkind("L'Ecuyer-CMRG");set.seed(2026110701)
seeds<-vector("list",12000L);seeds[[1]]<-.Random.seed
for(i in 2:12000)seeds[[i]]<-parallel::nextRNGStream(seeds[[i-1L]])
saveRDS(seeds,file.path(run,"inputs/rng_streams.rds"))
targets<-list()
for(id in all_scenarios)for(scheme in if(id%in%c("N0","N1"))c("unit","double","subject") else "unit")
  for(tau in c(2,3.5))for(type in c("MCF","AUC")) {
    coarse<-population_target(id,tau,type,scheme,1e-9)
    fine<-population_target(id,tau,type,scheme,1e-11)
    targets[[length(targets)+1L]]<-data.table(scenario=id,scheme=scheme,tau=tau,type=type,
      term=names(fine),truth=as.numeric(fine),refinement_change=as.numeric(fine-coarse))
  }
targets<-rbindlist(targets);stopifnot(all(is.finite(targets$truth)),max(abs(targets$refinement_change))<1e-8)
fwrite(targets,file.path(run,"inputs/population_targets.csv"))
writeLines(capture.output(sessionInfo()),file.path(run,"inputs/session_setup.txt"))
cat("Configured",dataset_id,"datasets; maximum truth refinement change",max(abs(targets$refinement_change)),"\n")
