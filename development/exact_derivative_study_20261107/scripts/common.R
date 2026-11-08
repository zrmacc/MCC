# Shared configuration, population truth, and output helpers. No production edits.
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
data.table::setDTthreads(1L)
deadline <- as.POSIXct(Sys.getenv("MCC_STUDY_DEADLINE_UTC","2026-11-08 16:00:00"),tz="UTC")
past_deadline <- function() Sys.time() >= deadline
atomic_rds <- function(object, path) {
  temporary <- paste0(path, ".", Sys.getpid(), ".tmp")
  saveRDS(object, temporary, compress = "gzip")
  stopifnot(file.rename(temporary, path))
}
scenario <- function(id) {
  out <- list(id=id, beta_event=c(0,0,log(1.5),0), beta_death=c(0,0,0,0),
              base_death_rate=.25, censoring_rate=.25, v=0, reps=1000L)
  if(id=="N0") {out$beta_event<-rep(0,4);out$censoring_rate<-0}
  if(id=="N2") {out$base_death_rate<-.5;out$beta_death[3]<-log(1.5);out$censoring_rate<-.5}
  if(id=="N3") {out$beta_death[3]<-log(1.5);out$v<-3}
  if(id %in% c("B1","B3")) out$beta_event[2]<-log(.75)
  if(id=="B2") out$beta_death[2]<-log(.75)
  if(id=="B3") out$v<-3
  if(id %in% c("B1","B2","B3","T1","T2"))out$reps<-500L
  out
}
all_scenarios <- c("N0","N1","N2","N3","B1","B2","B3","T1","T2")
weights_for <- function(data, scheme) {
  if(scheme=="unit") return(rep(1,nrow(data)))
  ifelse(data$status==1, if(scheme=="double") 2 else 1+.5*(data$Z>0), 1)
}
laplace <- function(t, delta, v) if(v==0)exp(-delta*t) else (1+v*delta*t)^(-1/v)
integral_laplace <- function(t, delta, v) {
  if(v==0)return(-expm1(-delta*t)/delta)
  if(v==1)return(log1p(delta*t)/delta)
  expm1((1-1/v)*log1p(v*delta*t))/(v*delta*(1-1/v))
}
conditional_target <- function(id,A,Z,tau,type,scheme="unit") {
  cfg<-scenario(id)
  if(id=="T2")value<-rep(if(type=="MCF")tau/4 else tau^2/8,length(Z)) else {
    lambda<-pmax(exp(cfg$beta_event[2]*A+cfg$beta_event[3]*Z),.05)
    delta<-pmax(cfg$base_death_rate*exp(cfg$beta_death[2]*A+cfg$beta_death[3]*Z),.05)
    factor<-lambda/delta + if(id=="T1") .4 else 0
    value<-factor*if(type=="MCF") 1-laplace(tau,delta,cfg$v) else tau-integral_laplace(tau,delta,cfg$v)
  }
  value*switch(scheme,unit=1,double=2,subject=1+.5*(Z>0))
}
population_target <- function(id,tau,type,scheme,tol) {
  # Split all possible floor boundaries and the discontinuous weight exactly.
  cfg<-scenario(id); boundaries<-0
  for(a in 0:1) {
    if(cfg$beta_event[3]!=0)boundaries<-c(boundaries,(log(.05)-cfg$beta_event[2]*a)/cfg$beta_event[3])
    if(cfg$beta_death[3]!=0)boundaries<-c(boundaries,(log(.05/cfg$base_death_rate)-cfg$beta_death[2]*a)/cfg$beta_death[3])
  }
  # Finite normal-tail truncation avoids exp overflow at the enormous nodes
  # used by infinite-interval quadrature. Refine the truncation as well as
  # quadrature tolerance; omitted normal log-linear moments are negligible.
  radius<-if(tol>=1e-9)10 else 12
  cuts<-c(-radius,sort(unique(boundaries[abs(boundaries)<radius])),radius)
  integrate_z <- function(a,moment) {
    sum(vapply(seq_len(length(cuts)-1L),function(j)integrate(function(z)
      conditional_target(id,a,z,tau,type,scheme)*z^moment*dnorm(z),
      cuts[j],cuts[j+1L],abs.tol=tol,rel.tol=tol,subdivisions=1000L)$value,numeric(1)))
  }
  m0<-integrate_z(0,0);m1<-integrate_z(1,0)
  z0<-integrate_z(0,1);z1<-integrate_z(1,1)
  # E[W W'] is known from independent Bernoulli(.5) and standard normal Z.
  A<-matrix(c(1,.5,0,0,.5,.5,0,0,0,0,1,.5,0,0,.5,.5),4,4)
  beta<-as.vector(solve(A,c((m0+m1)/2,m1/2,(z0+z1)/2,z1/2)))
  c(marginal=(m0+m1)/2,setNames(beta,c("(Intercept)","A","Z","A:Z")))
}
capture_call <- function(fun) {
  warnings<-character()
  answer<-tryCatch(withCallingHandlers(fun(),warning=function(w){
    warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")
  }),error=function(e)e)
  list(value=if(inherits(answer,"error"))NULL else answer,
       error=if(inherits(answer,"error"))conditionMessage(answer) else "",warnings=warnings)
}
scaled_max <- function(x,y) {
  if(length(x)!=length(y)||any(!is.finite(c(x,y))))return(NA_real_)
  max(abs(x-y)/pmax(1,abs(x),abs(y)))
}
