args<-commandArgs(TRUE);run<-normalizePath(args[1]);source(file.path(run,"scripts/common.R"))
suppressPackageStartupMessages({library(ggplot2);library(ragg)})
options(device=function(...)grDevices::pdf(file=NULL))
s<-fread(file.path(run,"tables/summary.csv"));raw<-readRDS(file.path(run,"tables/replicate_results.rds"))
a<-read_json(file.path(run,"checks/completion.json"),simplifyVector=TRUE)
status<-if(a$records==600000L && a$result_files==1500L)"1,000 replicates per cell; N denotes total subjects" else "INTERIM: fixed-budget run incomplete"
terms<-c("(Intercept)","A","Z","A:Z");labels<-c("Intercept","Treatment","Covariate Z","Treatment x Z")
s[,`:=`(term_label=factor(term,levels=terms,labels=labels),estimand=ifelse(type=="AUC","AUMCF","MCF"),
        scenario=factor(scenario,levels=c("N3","B3")))]
theme_study<-theme_bw(base_size=12)+theme(legend.position="top",panel.grid.minor=element_blank(),
  panel.grid.major.x=element_blank(),panel.grid.major.y=element_line(colour="grey93",linewidth=.25),
  strip.background=element_blank(),strip.text=element_text(face="bold"),panel.border=element_blank(),
  axis.line=element_line(colour="black",linewidth=.3),plot.title=element_text(face="bold",size=15),
  plot.subtitle=element_text(size=10),plot.caption=element_text(hjust=0,size=9),plot.margin=margin(10,14,10,10))
percent<-function(x)paste0(format(100*x,trim=TRUE,digits=3),"%")
axis_n<-function()scale_x_log10(breaks=c(100,300,600,1200,2400),labels=c("100","300","600","1200","2400"))
catalog<-list()
save_figure<-function(p,name,title,width=14,height=8) {
  ggsave(file.path(run,"figures",paste0(name,".png")),p,device=ragg::agg_png,dpi=180,width=width,height=height,bg="white")
  ggsave(file.path(run,"figures",paste0(name,".pdf")),p,device=grDevices::pdf,width=width,height=height,bg="white",useDingbats=FALSE)
  catalog[[length(catalog)+1L]]<<-data.table(file=paste0(name,".png"),pdf=paste0(name,".pdf"),title=title,
    caption="",width_inches=width,height_inches=height)
}
methods<-c("Updated, censored","Pre-change, censored","Complete follow-up HC3")
colours<-c(`Updated, censored`="#176699",`Pre-change, censored`="#999999",`Complete follow-up HC3`="#21836B")
c<-s[method=="regression"]
c[,analysis:=factor(ifelse(stage=="complete",methods[3],ifelse(implementation=="updated",methods[1],methods[2])),levels=methods)]
for(tp in c("MCF","AUC"))for(tt in c(2,3.5)) {
  d<-c[type==tp & tau==tt];name<-if(tp=="AUC")"AUMCF" else "MCF"
  low<-max(0,min(.85,d$coverage_lower,na.rm=TRUE)-.015)
  p<-ggplot(d,aes(n,coverage,colour=analysis,shape=analysis,group=analysis))+theme_study+
    geom_hline(yintercept=.95,linetype="dashed",colour="grey45",linewidth=.35)+
    geom_errorbar(aes(ymin=coverage_lower,ymax=coverage_upper),width=.04,linewidth=.4,position=position_dodge(.045))+
    geom_line(linewidth=.5,alpha=.8,position=position_dodge(.045))+
    geom_point(size=2,position=position_dodge(.045))+facet_grid(scenario~term_label)+axis_n()+
    scale_colour_manual(name=NULL,values=colours)+scale_shape_manual(name=NULL,values=c(16,1,17))+
    scale_y_continuous(labels=percent)+coord_cartesian(ylim=c(low,1))+
    labs(title=paste0(name," coverage as sample size increases: horizon ",tt),subtitle=status,
      x="Total sample size (log scale)",y="95% Wald interval coverage",
      caption="Bars: 95% Wilson Monte Carlo intervals. Complete-follow-up controls use independent datasets and ordinary HC3 OLS.")
  save_figure(p,paste0("figure_1_coverage_",name,"_tau",gsub("[.]","_",tt)),paste(name,"coverage at horizon",tt))
}
d<-s[implementation=="updated" & stage=="censored" & method=="regression" & term%in%c("(Intercept)","Z") & tau==3.5]
m<-melt(d,id.vars=c("scenario","n","estimand","term_label"),
  measure.vars=c("se_cv","error_SE_correlation","median_max_variance_share"),variable.name="metric",value.name="value")
m[,metric:=factor(metric,levels=c("se_cv","error_SE_correlation","median_max_variance_share"),
  labels=c("SE coefficient of variation","Error-SE correlation","Median largest variance share"))]
p<-ggplot(m,aes(n,value,colour=term_label,linetype=estimand,group=interaction(term_label,estimand)))+theme_study+
  geom_line(linewidth=.7)+geom_point(size=1.8)+facet_grid(scenario~metric,scales="free_y")+axis_n()+
  scale_colour_manual(name="Coefficient",values=c(Intercept="#176699",`Covariate Z`="#B15A25"))+
  labs(title="Studentization and variance-contribution diagnostics",subtitle=paste(status,"| Updated, censored; horizon 3.5"),
    x="Total sample size (log scale)",y=NULL,
    caption="The largest variance share is the largest squared subject contribution divided by the sum. Correlation need not vanish as SE variability shrinks.")
save_figure(p,"figure_2_studentization_diagnostics","SE variability, dependence, and variance concentration",width=14,height=8)
d<-s[implementation=="updated" & stage=="censored" & method=="regression" & term%in%c("(Intercept)","Z") & tau==3.5]
left<-d[,.(scenario,n,estimand,term_label,tail="Lower tail",rate=left_tail,low=left_lower,high=left_upper)]
right<-d[,.(scenario,n,estimand,term_label,tail="Upper tail",rate=right_tail,low=right_lower,high=right_upper)]
t<-rbindlist(list(left,right));t[,panel:=factor(paste(scenario,term_label,sep=" | "),
  levels=c("N3 | Intercept","N3 | Covariate Z","B3 | Intercept","B3 | Covariate Z"))]
p<-ggplot(t,aes(n,rate,colour=tail,group=tail))+theme_study+
  geom_hline(yintercept=.025,linetype="dashed",colour="grey45",linewidth=.35)+
  geom_errorbar(aes(ymin=low,ymax=high),width=.04,linewidth=.4,position=position_dodge(.04))+
  geom_line(linewidth=.6,position=position_dodge(.04))+geom_point(size=1.8,position=position_dodge(.04))+
  facet_grid(estimand~panel)+axis_n()+scale_y_continuous(labels=percent)+
  scale_colour_manual(name=NULL,values=c(`Lower tail`="#176699",`Upper tail`="#B15A25"))+
  labs(title="Separate Wald tail-error probabilities",subtitle=paste(status,"| Updated, censored; horizon 3.5"),
    x="Total sample size (log scale)",y="Tail-error probability",
    caption="Lower tail: studentized error < -1.96; upper tail: error > 1.96. Dashed line: nominal 2.5% per tail; bars: Wilson Monte Carlo intervals.")
save_figure(p,"figure_3_tail_errors","Lower and upper Wald tail errors",width=15,height=8)
d<-s[implementation=="updated" & method=="regression" & term%in%c("(Intercept)","Z") & tau==3.5]
d[,`:=`(followup=ifelse(stage=="censored","Censored","Complete follow-up"),
  panel=factor(paste(scenario,estimand,sep=" | "),levels=c("N3 | MCF","N3 | AUMCF","B3 | MCF","B3 | AUMCF")))]
wald<-copy(d)[,`:=`(procedure="Actual Wald",value=coverage)]
oracle<-copy(d)[,`:=`(procedure="Constant-SD diagnostic",value=oracle_constant_SE_coverage)]
o<-rbindlist(list(wald,oracle),fill=TRUE)
p<-ggplot(o,aes(n,value,colour=followup,linetype=procedure,group=interaction(followup,procedure)))+theme_study+
  geom_hline(yintercept=.95,linetype="dashed",colour="grey60",linewidth=.3)+
  geom_line(linewidth=.65)+geom_point(size=1.5)+facet_grid(panel~term_label)+axis_n()+scale_y_continuous(labels=percent)+
  scale_colour_manual(name="Observation",values=c(Censored="#176699",`Complete follow-up`="#21836B"))+
  labs(title="Actual coverage versus a constant empirical-SD diagnostic",subtitle=paste(status,"| Horizon 3.5"),
    x="Total sample size (log scale)",y="Coverage",
    caption="The dashed diagnostic replaces each SE by the cell's empirical sampling SD. It uses simulation truth and is not an implementable interval.")
save_figure(p,"figure_4_constant_SD_diagnostic","Wald and empirical-SD diagnostic coverage",width=11,height=12)
q<-raw[implementation=="updated" & stage=="censored" & scenario=="B3" & n%in%c(100,300,2400) &
  method=="regression" & term%in%c("(Intercept)","Z") & tau==3.5 & inference_ok==TRUE]
if(nrow(q)) {
qq<-q[,{
  prob<-seq(.005,.995,length.out=199)
  .(normal=qnorm(prob),observed=as.numeric(quantile(z,prob)))
},by=.(n,type,term)]
qq[,`:=`(sample=factor(paste("N =",n),levels=paste("N =",c(100,300,2400))),
  term_label=factor(term,levels=c("(Intercept)","Z"),labels=c("Intercept","Covariate Z")),
  estimand=ifelse(type=="AUC","AUMCF","MCF"))]
p<-ggplot(qq,aes(normal,observed,colour=estimand))+theme_study+
  geom_abline(slope=1,intercept=0,linetype="dashed",colour="grey45",linewidth=.35)+
  geom_line(linewidth=.65)+facet_grid(term_label~sample)+
  scale_colour_manual(name="Estimand",values=c(MCF="#176699",AUMCF="#B15A25"))+
  labs(title="B3 studentized errors: change in distribution with N",subtitle=paste(status,"| Updated, censored; horizon 3.5"),
    x="Standard normal quantile",y="Observed studentized-error quantile",
    caption="Probabilities from 0.005 to 0.995. Dashed line: standard normal reference; curves are Monte Carlo quantile estimates.")
save_figure(p,"figure_5_studentized_quantiles","B3 studentized-error quantile comparison",width=13,height=8)
}
catalog<-rbindlist(catalog);setorder(catalog,file);fwrite(catalog,file.path(run,"figures/catalog.csv"))
cat("Exported",nrow(catalog),"figures as PNG and vector PDF\n")
