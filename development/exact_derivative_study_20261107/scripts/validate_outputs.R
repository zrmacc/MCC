args<-commandArgs(TRUE);run<-normalizePath(args[1]);source(file.path(run,"scripts/common.R"))
truth<-fread(file.path(run,"inputs/population_targets.csv"))
raw<-readRDS(file.path(run,"tables/replicate_results.rds"));summary<-fread(file.path(run,"tables/summary.csv"))
pairs<-fread(file.path(run,"tables/paired_comparisons.csv"));scaling<-fread(file.path(run,"tables/weight_scaling_summary.csv"))
checks<-list()
record<-function(name,value,tolerance) {
  checks[[length(checks)+1L]]<<-data.table(check=name,value=value,tolerance=tolerance,passed=is.finite(value)&&value<=tolerance)
}
cc<-log(1.5);floor_cut<-log(.05)/cc
rate_mean<-exp(cc^2/2)*pnorm(cc-floor_cut)+.05*pnorm(floor_cut)
rate_z<-exp(cc^2/2)*(cc*pnorm(cc-floor_cut)+dnorm(floor_cut-cc))-.05*dnorm(floor_cut)
errors<-numeric()
for(sc in c("N0","N1","T1","T2"))for(weight in if(sc%in%c("N0","N1"))c("unit","double","subject") else "unit")
  for(tt in c(2,3.5))for(tp in c("MCF","AUC")) {
    if(sc=="T2")expected<-c(if(tp=="MCF")tt/4 else tt^2/8,0) else {
      mean_rate<-if(sc=="N0")1 else rate_mean;z_rate<-if(sc=="N0")0 else rate_z
      if(weight=="subject") {
        mean_rate<-mean_rate+.5*if(sc=="N0") .5 else exp(cc^2/2)*pnorm(cc)
        z_rate<-z_rate+.5*if(sc=="N0") dnorm(0) else exp(cc^2/2)*(cc*pnorm(cc)+dnorm(cc))
      }
      mult<-if(weight=="double")2 else 1
      if(sc=="T1")mean_rate<-mean_rate+.4*.25
      exposure<-if(tp=="MCF") -expm1(-.25*tt)/.25 else (tt+expm1(-.25*tt)/.25)/.25
      expected<-mult*c(mean_rate,z_rate)*exposure
    }
    got<-truth[scenario==sc & scheme==weight & tau==tt & type==tp]
    expected<-setNames(c(expected[1],expected[1],0,expected[2],0),c("marginal","(Intercept)","A","Z","A:Z"))
    errors<-c(errors,scaled_max(got$truth,expected[got$term]))
  }
record("population targets versus closed-form normal moments",max(errors),1e-10)
record("population quadrature and truncation refinement",max(abs(truth$refinement_change)),1e-8)
record("updated constant-weight identities",max(scaling[implementation=="updated"]$max_scaled_error,na.rm=TRUE),1e-9)
record("unchanged unweighted marginal point estimates",max(pairs[scheme=="unit" & method=="marginal"]$max_abs_estimate_difference,na.rm=TRUE),1e-12)
# Independently reconstruct every available single-event control from individual outcomes.
data_files<-list.files(file.path(run,"data"),pattern="^batch_.*rds$",full.names=TRUE)
tasks<-fread(file.path(run,"inputs/tasks.csv"));wanted_tasks<-tasks[scenario=="T2"]$task
point_errors<-se_errors<-numeric()
for(task in wanted_tasks)for(ds in readRDS(file.path(run,"data",sprintf("batch_%03d.rds",task)))) {
  for(tt in c(2,3.5))for(tp in c("MCF","AUC")) {
    event_times<-ds$data$time[ds$data$status==1]
    y<-if(tp=="MCF")as.numeric(event_times<=tt) else pmax(tt-event_times,0)
    got<-raw[id==ds$id & implementation=="updated" & tau==tt & type==tp]
    if(!nrow(got))next
    marginal<-got[method=="marginal"]
    point_errors<-c(point_errors,scaled_max(marginal$estimate,mean(y)))
    exact_se<-sqrt(mean((y-mean(y))^2)/ds$n)
    se_errors<-c(se_errors,scaled_max(marginal$se,exact_se))
    subjects<-ds$subject
    subjects$y<-y[match(subjects$idx,ds$data$idx[ds$data$status==1])]
    fit<-lm(y~A*Z,data=subjects,x=TRUE)
    bread<-solve(crossprod(fit$x));g<-fit$x*as.numeric(residuals(fit)/(1-hatvalues(fit)))
    V<-bread%*%crossprod(g)%*%bread
    gr<-got[method=="regression"]
    point_errors<-c(point_errors,scaled_max(gr$estimate,coef(fit)[gr$term]))
    se_errors<-c(se_errors,scaled_max(gr$se,sqrt(diag(V))[gr$term]))
  }
}
if(length(point_errors))record("T2 complete-data point estimates",max(point_errors),1e-10)
if(length(se_errors))record("T2 complete-data variance and HC3 SE",max(se_errors),1e-10)
# Direct spot checks of aggregate bias and rejection counts from replicate data.
aggregate_errors<-numeric()
for(j in unique(round(seq(1,nrow(summary),length.out=min(25,nrow(summary)))))) {
  cell<-summary[j]
  d<-raw[implementation==cell$implementation & scenario==cell$scenario & n==cell$n &
    scheme==cell$scheme & tau==cell$tau & type==cell$type & method==cell$method & term==cell$term]
  aggregate_errors<-c(aggregate_errors,abs(cell$bias-mean(d$error_value[d$point_ok])),
    abs(cell$reject_zero-mean(d$reject_zero[d$inference_ok])))
}
record("summary versus direct replicate calculations",max(aggregate_errors,na.rm=TRUE),1e-12)
# Bound the omitted normal tails in the refined truth integrals, including Z moments.
radius<-12
tail0<-exp(cc^2/2)*(pnorm(cc-radius)+pnorm(-radius-cc))+.05*2*pnorm(-radius)
tail1<-exp(cc^2/2)*(cc*(pnorm(cc-radius)-pnorm(-radius-cc))+dnorm(radius-cc)+dnorm(radius+cc))+.1*dnorm(radius)
# Max inverse-Gram absolute row sum is 6; max weight is 2; tau <= 3.5.
bound<-6*2*max(3.5^2/2,3.5)*max(tail0,tail1)+6*2*.4*3.5*max(2*pnorm(-radius),2*dnorm(radius))
record("bound on omitted population target tails",bound,1e-20)
result<-rbindlist(checks);fwrite(result,file.path(run,"checks/numerical_validation.csv"))
print(result)
if(any(!result$passed))stop("A numerical validation check failed; see saved table")
