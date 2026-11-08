args<-commandArgs(TRUE);run<-normalizePath(args[1]);version<-args[2];task_id<-as.integer(args[3])
source(file.path(run,"scripts/common.R"))
.libPaths(c(file.path(run,"libraries",version),.libPaths()))
suppressPackageStartupMessages(library(MCC))
stopifnot(normalizePath(find.package("MCC"))==normalizePath(file.path(run,"libraries",version,"MCC")))
dir.create(file.path(run,"results",version),showWarnings=FALSE)
output<-file.path(run,"results",version,sprintf("batch_%03d.rds",task_id))
if(file.exists(output))quit(status=0)
datasets<-readRDS(file.path(run,"data",sprintf("batch_%03d.rds",task_id)))
targets<-fread(file.path(run,"inputs/population_targets.csv"))
rows<-conditions<-diagnostics<-controls<-list();started<-Sys.time()
record_conditions <- function(call,meta,operation) {
  if(nzchar(call$error))conditions[[length(conditions)+1L]]<<-cbind(meta,data.table(
    operation=operation,kind="error",category="analysis",message=call$error,count=1L))
  if(length(call$warnings)) {
    w<-as.data.table(table(call$warnings));setnames(w,c("message","count"))
    w[,`:=`(operation=operation,kind="warning",category=ifelse(grepl("deprecated|deprecat",message),"deprecation","analysis"))]
    conditions[[length(conditions)+1L]]<<-cbind(meta[rep(1L,nrow(w))],w)
  }
}
for(ds in datasets) {
  if(past_deadline())break
  data<-ds$data;subject<-ds$subject;n<-ds$n
  base_meta<-data.table(id=ds$id,rep=ds$rep,scenario=ds$scenario,n=n,implementation=version)
  schemes<-if(ds$scenario%in%c("N0","N1"))c("unit","double","subject") else "unit"
  cache<-list()
  for(scheme in schemes) {
    weights<-weights_for(data,scheme)
    path_meta<-copy(base_meta)[,`:=`(scheme=scheme,tau=NA_real_,type="paths")]
    mc<-capture_call(function()CalcMCF(data$idx,data$status,data$time,jump_weights=weights,calc_var=TRUE))
    record_conditions(mc,path_meta,"CalcMCF");mcf<-mc$value
    if(!is.null(mcf)) {
      previous_survival<-c(1,head(mcf$surv,-1L))
      increments<-previous_survival*mcf$weighted_event_rate
    }
    for(tau in c(2,3.5))for(type in c("MCF","AUC")) {
      if(past_deadline())break
      meta<-copy(base_meta)[,`:=`(scheme=scheme,tau=tau,type=type)]
      wanted_scheme<-scheme;wanted_tau<-tau;wanted_type<-type
      truth<-targets[scenario==ds$scenario & scheme==wanted_scheme & tau==wanted_tau & type==wanted_type]
      truth<-setNames(truth$truth,truth$term)
      risk_n<-sum(vapply(split(data$time,data$idx),max,numeric(1))>=tau)
      point<-se<-NA_real_;marginal_error<-mc$error
      if(!is.null(mcf)) {
        if(type=="MCF") {
          at<-which(mcf$time<=tau)
          point<-if(length(at))tail(mcf$mcf[at],1) else 0
          se<-if(length(at))tail(mcf$se_mcf[at],1) else 0
        } else {
          point<-sum(pmax(tau-mcf$time,0)*increments)
          ac<-capture_call(function()VarAUC(data,tau,mcf=mcf,return_psi=TRUE,jump_weights=weights))
          record_conditions(ac,meta,"VarAUC");marginal_error<-ac$error
          if(!is.null(ac$value))se<-sqrt(mean(ac$value$psi^2)/n)
        }
      }
      marginal_ok<-is.finite(point)&&is.finite(se)&&se>0
      if(!marginal_ok && !nzchar(marginal_error))marginal_error<-"zero or nonfinite marginal estimate/SE"
      rows[[length(rows)+1L]]<-cbind(meta,data.table(method="marginal",term="marginal",
        estimate=point,se=se,truth=truth[["marginal"]],point_ok=is.finite(point),inference_ok=marginal_ok,
        error=marginal_error,point_source="marginal functional"))
      fc<-capture_call(function()PseudoReg(~A*Z,data,tau=tau,type=type,covariates=subject,jump_weights=weights))
      record_conditions(fc,meta,"PseudoReg");fit<-fc$value
      terms<-c("(Intercept)","A","Z","A:Z")
      estimate<-ses<-setNames(rep(NA_real_,4),terms);covariance<-matrix(NA_real_,4,4)
      pseudo<-rep(NA_real_,n);fit_error<-fc$error;point_source<-"PseudoReg"
      if(!is.null(fit)) {
        estimate[]<-coef(fit)[terms];covariance<-vcov(fit)[terms,terms,drop=FALSE]
        ses[]<-sqrt(diag(covariance));pseudo<-fit$pseudo$pseudo
      } else {
        # Preserve an evaluable OLS point estimate when only inference fails.
        fallback<-capture_call(function(){
          p<-GenPseudo(data,tau=tau,type=type,jump_weights=weights)
          s<-subject[match(p$idx,subject$idx),,drop=FALSE]
          s$pseudo<-p$pseudo
          list(coef=coef(lm(pseudo~A*Z,data=s,na.action=na.fail)),pseudo=p$pseudo)
        })
        record_conditions(fallback,meta,"point fallback")
        if(!is.null(fallback$value)) {estimate[]<-fallback$value$coef[terms];pseudo<-fallback$value$pseudo}
        point_source<-"GenPseudo + lm fallback"
      }
      inference_ok<-is.finite(estimate)&is.finite(ses)&ses>0
      rows[[length(rows)+1L]]<-cbind(meta[rep(1L,4)],data.table(method="regression",term=terms,
        estimate=unname(estimate),se=unname(ses),truth=unname(truth[terms]),
        point_ok=is.finite(estimate),inference_ok=inference_ok,error=fit_error,point_source=point_source))
      diagnostics[[length(diagnostics)+1L]]<-cbind(meta,data.table(
        risk_n=risk_n,recurrent_rows=sum(data$status==1 & data$time<=tau),
        deaths=sum(data$status==2 & data$time<=tau),random_censorings=sum(data$status==0 & data$time<tau),
        pseudo_reg_returned=!is.null(fit),regression_point_ok=all(is.finite(estimate)),
        regression_inference_ok=all(inference_ok),marginal_inference_ok=marginal_ok,error=fit_error,
        max_leverage=if(is.null(fit))NA_real_ else max(fit$leverage)))
      current<-list(estimate=estimate,se=ses,covariance=covariance,pseudo=pseudo,
                    marginal=point,marginal_se=se,truth=truth[terms])
      key<-paste(tau,type)
      if(scheme=="unit")cache[[key]]<-current
      if(scheme=="double") {
        original<-cache[[key]]
        controls[[length(controls)+1L]]<-cbind(meta,data.table(
          coefficient_error=scaled_max(estimate,2*original$estimate),
          pseudo_error=scaled_max(pseudo,2*original$pseudo),se_error=scaled_max(ses,2*original$se),
          covariance_error=scaled_max(covariance,4*original$covariance),
          studentized_error=scaled_max((estimate-truth[terms])/ses,
            (original$estimate-original$truth)/original$se),
          marginal_error=scaled_max(point,2*original$marginal),
          marginal_se_error=scaled_max(se,2*original$marginal_se)))
      }
    }
  }
}
atomic_rds(list(results=rbindlist(rows,fill=TRUE),conditions=rbindlist(conditions,fill=TRUE),
  diagnostics=rbindlist(diagnostics,fill=TRUE),controls=rbindlist(controls,fill=TRUE),
  task=task_id,version=version,elapsed_seconds=as.numeric(difftime(Sys.time(),started,units="secs")),
  completed_ids=unique(vapply(rows,function(x)x$id[1],integer(1))),
  session=capture.output(sessionInfo()),library=find.package("MCC"),finished_utc=format(Sys.time(),tz="UTC")),output)
cat(version,"batch",task_id,"finished in",as.numeric(difftime(Sys.time(),started,units="secs")),"seconds\n")
