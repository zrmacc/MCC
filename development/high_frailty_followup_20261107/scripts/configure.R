args<-commandArgs(TRUE);run<-normalizePath(args[1]);source(file.path(run,"scripts/common.R"))
parent<-normalizePath(file.path(run,"../exact_derivative_study_20261107"))
tasks<-list();task_id<-0L;fresh_id<-0L
add_tasks<-function(phase,sc,n,first,last,batch) {
  for(start in seq(first,last,by=batch)) {
    end<-min(last,start+batch-1L);task_id<<-task_id+1L;count<-end-start+1L
    tasks[[length(tasks)+1L]]<<-data.table(task=task_id,phase=phase,scenario=sc,n=n,first_rep=start,last_rep=end,
      first_fresh_id=fresh_id+1L,last_fresh_id=fresh_id+count,source="")
    fresh_id<<-fresh_id+count
  }
}
for(n in c(2400L,1200L,600L))for(sc in c("N3","B3"))add_tasks("primary",sc,n,1L,1000L,10L)
for(n in c(100L,300L))add_tasks("primary","B3",n,501L,1000L,50L)
old_tasks<-fread(file.path(parent,"inputs/tasks.csv"))[scenario%in%c("N3","B3")]
for(j in seq_len(nrow(old_tasks))) {
  t<-old_tasks[j];task_id<-task_id+1L
  tasks[[length(tasks)+1L]]<-data.table(task=task_id,phase="replay",scenario=t$scenario,n=t$n,
    first_rep=t$first_rep,last_rep=t$last_rep,first_fresh_id=NA_integer_,last_fresh_id=NA_integer_,
    source=file.path(parent,"data",sprintf("batch_%03d.rds",t$task)))
}
for(n in c(100L,300L,600L,1200L,2400L))for(sc in c("N3","B3"))add_tasks("complete",sc,n,1L,1000L,50L)
tasks<-rbindlist(tasks);stopifnot(fresh_id==17000L,nrow(tasks)==880L)
fwrite(tasks,file.path(run,"inputs/tasks.csv"))
RNGkind("L'Ecuyer-CMRG");set.seed(2026110803)
seeds<-vector("list",17000L);seeds[[1]]<-.Random.seed
for(i in 2:17000)seeds[[i]]<-parallel::nextRNGStream(seeds[[i-1L]])
old_seeds<-readRDS(file.path(parent,"inputs/rng_streams.rds"))
stopifnot(!any(vapply(seeds,paste,character(1),collapse=",")%in%vapply(old_seeds,paste,character(1),collapse=",")))
saveRDS(seeds,file.path(run,"inputs/rng_streams.rds"))
truth<-fread(file.path(parent,"inputs/population_targets.csv"))[scenario%in%c("N3","B3") & scheme=="unit"]
fwrite(truth,file.path(run,"inputs/population_targets.csv"))
old<-readRDS(file.path(parent,"tables/replicate_results.rds"))[scenario%in%c("N3","B3") & scheme=="unit"]
saveRDS(old,file.path(run,"inputs/inherited_results.rds"))
write_json(list(parent=parent,cutoff_utc="2026-11-08 16:00:00",primary_total=10000,new_primary=7000,
  complete_controls=10000,new_total=17000,seed=2026110803,original_stream_overlap=0,
  libraries=list(updated=file.path(parent,"libraries/updated"),baseline=file.path(parent,"libraries/baseline"))),
  file.path(run,"inputs/configuration.json"),pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),file.path(run,"inputs/session_configuration.txt"))
cat("Configured",nrow(tasks),"tasks and",fresh_id,"new datasets\n")
