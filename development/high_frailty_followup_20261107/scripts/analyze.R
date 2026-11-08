args<-commandArgs(TRUE);run<-normalizePath(args[1]);version<-args[2];task_id<-as.integer(args[3])
source(file.path(run,"scripts/common.R"));config<-read_json(file.path(run,"inputs/configuration.json"),simplifyVector=TRUE)
.libPaths(c(config$libraries[[version]],.libPaths()));suppressPackageStartupMessages(library(MCC))
stopifnot(normalizePath(find.package("MCC"))==normalizePath(file.path(config$libraries[[version]],"MCC")))
task<-fread(file.path(run,"inputs/tasks.csv"))[task==task_id]
dir.create(file.path(run,"results",version),showWarnings=FALSE)
output<-file.path(run,"results",version,sprintf("batch_%03d.rds",task_id));if(file.exists(output))quit(status=0)
source_data<-if(task$phase=="replay")task$source else file.path(run,"data",sprintf("batch_%03d.rds",task_id))
datasets<-readRDS(source_data);targets<-fread(file.path(run,"inputs/population_targets.csv"))
rows<-conditions<-identities<-list();started<-Sys.time();terms<-c("(Intercept)","A","Z","A:Z")
record_condition<-function(cap,meta,operation) {
  if(nzchar(cap$error))conditions[[length(conditions)+1L]]<<-cbind(meta,data.table(operation=operation,kind="error",message=cap$error,count=1L))
  if(length(cap$warnings)) {
    w<-as.data.table(table(cap$warnings));setnames(w,c("message","count"))
    conditions[[length(conditions)+1L]]<<-cbind(meta[rep(1L,nrow(w))],w[,`:=`(operation=operation,kind="warning")])
  }
}
outcomes<-function(data,n,tau,type) {
  keep<-data$status==1 & data$time<=tau;y<-numeric(n)
  if(!any(keep))return(y)
  if(type=="MCF")return(tabulate(data$idx[keep],nbins=n))
  v<-rowsum(tau-data$time[keep],data$idx[keep],reorder=FALSE)
  y[as.integer(rownames(v))]<-v[,1];y
}
add_rows<-function(meta,method,names,estimate,se,truth,first,second,cross,contrib,lev,error,extra) {
  ok<-is.finite(estimate)&is.finite(se)&se>0;err<-rep(error,length(estimate))
  err[!ok & !nzchar(err)]<-"Undefined Wald inference: zero or nonfinite SE"
  share<-if(is.null(contrib))rep(NA_real_,length(estimate)) else apply(contrib,2,function(v) {
    total<-sum(v^2);if(total>0)max(v^2)/total else NA_real_
  })
  rows[[length(rows)+1L]]<<-cbind(meta[rep(1L,length(estimate))],data.table(method=method,term=names,
    estimate=as.numeric(estimate),se=as.numeric(se),truth=as.numeric(truth),point_ok=is.finite(estimate),inference_ok=ok,
    error=err,variance_first=as.numeric(first),variance_second=as.numeric(second),variance_cross=as.numeric(cross),
    max_variance_share=share,max_leverage=lev,max_abs_Z=extra$max_abs_Z,risk_n=extra$risk_n,
    total_events=extra$total_events,max_subject_events=extra$max_subject_events,
    no_event_fraction=extra$no_event_fraction))
}
for(ds in datasets) {
  if(past_deadline())break
  if(task$phase=="replay")ds$id<-paste0("E_",ds$id)
  data<-ds$data;s<-ds$subject;n<-ds$n;x<-model.matrix(~A*Z,s)
  base<-data.table(id=as.character(ds$id),rep=ds$rep,scenario=ds$scenario,n=n,implementation=version,
    stage=if(task$phase=="complete")"complete" else "censored",cohort=if(task$phase=="replay")"inherited" else "fresh")
  mc<-NULL
  if(task$phase!="complete") {
    cm<-capture_call(function()CalcMCF(data$idx,data$status,data$time,calc_var=TRUE))
    record_condition(cm,copy(base)[,`:=`(tau=NA_real_,type="paths")],"CalcMCF");mc<-cm$value
    if(!is.null(mc))inc<-c(1,head(mc$surv,-1L))*mc$weighted_event_rate
  }
  for(tau in c(2,3.5))for(type in c("MCF","AUC")) {
    if(past_deadline())break
    meta<-copy(base)[,`:=`(tau=tau,type=type)]
    wanted_scenario<-ds$scenario;wanted_tau<-tau;wanted_type<-type
    tr<-targets[scenario==wanted_scenario & tau==wanted_tau & type==wanted_type]
    tr<-setNames(tr$truth,tr$term)
    y<-outcomes(data,n,tau,type)
    count<-outcomes(data,n,tau,"MCF")
    extra<-list(max_abs_Z=max(abs(s$Z)),risk_n=sum(tapply(data$time,data$idx,max)>=tau),
      total_events=sum(count),max_subject_events=max(count),no_event_fraction=mean(count==0))
    if(task$phase=="complete") {
      marginal<-mean(y);psi<-y-marginal;se_m<-sqrt(sum(psi^2))/n
      add_rows(meta,"marginal","marginal",marginal,se_m,tr["marginal"],se_m^2,0,0,matrix(psi/n,ncol=1),NA_real_,"",extra)
      fit<-lm.fit(x,y);bread<-solve(crossprod(x));lev<-rowSums((x%*%bread)*x)
      g<-x*as.numeric(fit$residuals/(1-lev));g_beta<-g%*%bread
      covariance<-crossprod(g_beta);estimate<-fit$coefficients;se<-sqrt(diag(covariance))
      add_rows(meta,"regression",terms,estimate,se,tr[terms],se^2,rep(0,4),rep(0,4),g_beta,max(lev),"",extra)
      if(ds$rep==1L) {
        check<-capture_call(function()PseudoReg(~A*Z,data,tau=tau,type=type,covariates=s))
        record_condition(check,meta,"complete-data identity")
        identities[[length(identities)+1L]]<-cbind(meta,data.table(
          coef_error=if(is.null(check$value))NA_real_ else scaled_max(coef(check$value),estimate),
          covariance_error=if(is.null(check$value))NA_real_ else scaled_max(vcov(check$value),covariance),
          h12_max=if(is.null(check$value))NA_real_ else max(abs(check$value$h12)),error=check$error))
      }
    } else {
      marginal<-se_m<-NA_real_;marginal_error<-cm$error
      if(!is.null(mc)) {
        if(type=="MCF") {
          at<-which(mc$time<=tau);marginal<-if(length(at))tail(mc$mcf[at],1) else 0
          se_m<-if(length(at))tail(mc$se_mcf[at],1) else 0
        } else {
          marginal<-sum(pmax(tau-mc$time,0)*inc)
          ac<-capture_call(function()VarAUC(data,tau,mcf=mc,return_psi=TRUE))
          record_condition(ac,meta,"VarAUC");marginal_error<-ac$error
          if(!is.null(ac$value))se_m<-sqrt(mean(ac$value$psi^2)/n)
        }
      }
      add_rows(meta,"marginal","marginal",marginal,se_m,tr["marginal"],se_m^2,0,0,NULL,NA_real_,marginal_error,extra)
      fc<-capture_call(function()PseudoReg(~A*Z,data,tau=tau,type=type,covariates=s))
      record_condition(fc,meta,"PseudoReg");fit<-fc$value
      estimate<-se<-first<-second<-cross<-rep(NA_real_,4);g_beta<-NULL;lev<-NA_real_
      if(!is.null(fit)) {
        estimate<-coef(fit)[terms];se<-sqrt(diag(vcov(fit)))[terms]
        bread<-solve(crossprod(fit$fit$x));g1<-fit$h11_hc3%*%bread;g2<-fit$h12%*%bread
        g_beta<-g1+g2;first<-colSums(g1^2);second<-colSums(g2^2);cross<-2*colSums(g1*g2)
        lev<-max(fit$leverage)
        if(scaled_max(first+second+cross,se^2)>1e-9)stop("Variance decomposition mismatch")
      } else {
        fallback<-capture_call(function(){
          p<-GenPseudo(data,tau=tau,type=type);ss<-s[match(p$idx,s$idx),,drop=FALSE]
          ss$y<-p$pseudo;f<-lm(y~A*Z,data=ss,na.action=na.fail)
          if(f$rank!=4L)stop("Rank-deficient point estimate")
          coef(f)[terms]
        });record_condition(fallback,meta,"point fallback")
        if(!is.null(fallback$value))estimate<-fallback$value
      }
      add_rows(meta,"regression",terms,estimate,se,tr[terms],first,second,cross,g_beta,lev,fc$error,extra)
    }
  }
}
atomic_rds(list(results=rbindlist(rows,fill=TRUE),conditions=rbindlist(conditions,fill=TRUE),
  identities=rbindlist(identities,fill=TRUE),task=task_id,phase=task$phase,version=version,source_data=source_data,
  elapsed_seconds=as.numeric(difftime(Sys.time(),started,units="secs")),session=capture.output(sessionInfo())),output)
cat("Finished",version,"task",task_id,task$phase,"N=",task$n,"in",as.numeric(difftime(Sys.time(),started,units="secs")),"seconds\n")
