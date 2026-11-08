args<-commandArgs(TRUE);run<-normalizePath(args[1]);source(file.path(run,"scripts/common.R"))
suppressPackageStartupMessages({library(ggplot2);library(ragg)})
options(device=function(...)grDevices::pdf(file=NULL))
raw<-readRDS(file.path(run,"tables/replicate_results.rds"))
summary<-fread(file.path(run,"tables/summary.csv"))
audit<-read_json(file.path(run,"checks/completion_audit.json"),simplifyVector=TRUE)
complete<-audit$coefficient_and_marginal_rows==800000 && audit$analysis_files==480
critical<-qnorm(.975)
status<-if(complete)"Fixed-budget study: 12,000 datasets" else "INTERIM: incomplete fixed-budget study"
terms<-c("marginal","(Intercept)","A","Z","A:Z")
term_labels<-c("Marginal","Intercept","Treatment","Covariate Z","Treatment x Z")
decorate<-function(d) {
  d<-copy(d)
  d[,`:=`(sample_size=factor(n,levels=c(100,300)),
    scenario=factor(scenario,levels=all_scenarios),
    implementation=factor(implementation,levels=c("baseline","updated"),labels=c("Pre-change","Updated")),
    term_label=factor(term,levels=terms,labels=term_labels),horizon=paste0("Horizon = ",tau))]
  d
}
raw<-decorate(raw);summary<-decorate(summary)
style<-theme_bw(base_size=12)+theme(
  legend.position="top",panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
  panel.grid.major.y=element_line(colour="grey93",linewidth=.25),
  strip.background=element_blank(),strip.text=element_text(face="bold"),
  panel.border=element_blank(),axis.line=element_line(colour="black",linewidth=.3),
  plot.title=element_text(face="bold",size=15),plot.subtitle=element_text(size=10,colour="grey30"),
  plot.caption=element_text(hjust=0,size=9),legend.title=element_text(size=11),
  plot.margin=margin(10,16,10,10))
blue<-scale_colour_manual(name="Total N",values=c(`100`="#7DAACB",`300`="#15527E"),drop=FALSE)
shapes<-scale_shape_manual(name="Implementation",values=c(`Pre-change`=1,Updated=16),drop=FALSE)
percent<-function(x)paste0(format(100*x,trim=TRUE,digits=3),"%")
catalog<-list()
save_figure<-function(plot,name,title,width=13,height=7.5,caption="") {
  png<-file.path(run,"figures",paste0(name,".png"));pdf<-file.path(run,"figures",paste0(name,".pdf"))
  ggsave(png,plot,device=ragg::agg_png,width=width,height=height,units="in",dpi=180,bg="white",limitsize=FALSE)
  ggsave(pdf,plot,device=grDevices::pdf,width=width,height=height,units="in",bg="white",limitsize=FALSE,useDingbats=FALSE)
  catalog[[length(catalog)+1L]]<<-data.table(file=paste0(name,".png"),pdf=paste0(name,".pdf"),
    title=title,caption=caption,width_inches=width,height_inches=height)
}
pd<-position_dodge(width=.65)
for(type_id in c("MCF","AUC")) {
  label<-if(type_id=="AUC")"AUMCF" else "MCF";letter<-if(type_id=="MCF")"a" else "b"
  b<-raw[implementation=="Updated" & grepl("^B",scenario) & scheme=="unit" & method=="regression" & point_ok==TRUE & type==type_id]
  if(nrow(b)) {
    b[,panel:=factor(paste(horizon,term_label,sep=" | "),levels=as.vector(t(outer(
      paste0("Horizon = ",c(2,3.5)),term_labels[-1],paste,sep=" | "))))]
    p<-ggplot(b,aes(scenario,error_value,fill=sample_size))+style+
      geom_hline(yintercept=0,linetype="dashed",linewidth=.35,colour="grey45")+
      geom_boxplot(outlier.size=.25,outlier.alpha=.35,linewidth=.3,width=.7,position=pd)+
      stat_summary(fun=mean,geom="point",shape=23,size=1.5,fill="white",position=pd)+
      facet_wrap(~panel,ncol=4,scales="free_y")+
      scale_fill_manual(name="Total N",values=c(`100`="#ACCBE1",`300`="#347EAF"),drop=FALSE)+
      labs(title=paste(label,"regression: estimation error"),subtitle=paste(status,"| Updated implementation"),
        x="Bias-study configuration",y="Estimate - population target",
        caption="Boxes show replicate estimation errors; white diamonds show mean error. Dashed line: zero bias. Each panel has its own y scale.")
    save_figure(p,paste0("figure_1",letter,"_bias_",label),paste(label,"regression estimation error"))
  }
  c<-summary[scheme=="unit" & method=="regression" & type==type_id]
  c[,panel:=factor(paste(horizon,term_label,sep=" | "),levels=as.vector(t(outer(
    paste0("Horizon = ",c(2,3.5)),term_labels[-1],paste,sep=" | "))))]
  if(nrow(c)) {
    ymin<-max(0,min(.85,c$coverage_lower,na.rm=TRUE)-.015)
    p<-ggplot(c,aes(scenario,coverage,colour=sample_size,shape=implementation,group=interaction(sample_size,implementation)))+style+
      geom_hline(yintercept=.95,linetype="dashed",linewidth=.35,colour="grey45")+
      geom_errorbar(aes(ymin=coverage_lower,ymax=coverage_upper),width=.18,linewidth=.4,position=pd)+
      geom_point(size=2,stroke=.8,position=pd)+facet_wrap(~panel,ncol=4)+blue+shapes+
      scale_y_continuous(labels=percent,breaks=seq(0,1,.05))+
      coord_cartesian(ylim=c(ymin,1))+
      labs(title=paste(label,"regression: 95% confidence-interval coverage"),subtitle=status,
        x="Configuration",y="Coverage",caption="Bars: 95% Wilson Monte Carlo intervals. Dashed line: nominal 95% coverage. N is total subjects.")
    save_figure(p,paste0("figure_2",letter,"_coverage_",label),paste(label,"coefficient coverage"),width=15,height=8)
  }
  t<-summary[scheme=="unit" & primary_null==TRUE & type==type_id]
  if(nrow(t)) {
    upper<-max(.10,t$reject_zero_upper,na.rm=TRUE)+.005
    p<-ggplot(t,aes(scenario,reject_zero,colour=sample_size,shape=implementation,group=interaction(sample_size,implementation)))+style+
      geom_hline(yintercept=.05,linetype="dashed",linewidth=.35,colour="grey45")+
      geom_errorbar(aes(ymin=reject_zero_lower,ymax=reject_zero_upper),width=.18,linewidth=.45,position=pd)+
      geom_point(size=2.3,stroke=.8,position=pd)+facet_grid(horizon~term_label)+blue+shapes+
      scale_y_continuous(labels=percent,breaks=seq(0,1,.025))+
      coord_cartesian(ylim=c(0,upper))+
      labs(title=paste(label,"regression: type I error"),subtitle=status,x="Null configuration",y="Rejection probability",
        caption="Separate two-sided Wald tests of treatment and treatment x Z. Bars: 95% Wilson Monte Carlo intervals. Dashed line: 5%.")
    save_figure(p,paste0("figure_3",letter,"_type_I_error_",label),paste(label,"treatment and interaction type I error"),width=11,height=7.5)
  }
  s<-summary[scheme=="unit" & type==type_id & is.finite(rms_se) & is.finite(inference_empirical_sd)]
  if(nrow(s)) {
    p<-ggplot(s,aes(inference_empirical_sd,rms_se,colour=implementation,shape=sample_size))+style+
      geom_abline(slope=1,intercept=0,linetype="dashed",colour="grey45",linewidth=.35)+
      geom_point(size=2,alpha=.8)+facet_grid(horizon~term_label,scales="free")+
      scale_colour_manual(name="Implementation",values=c(`Pre-change`="#9A9A9A",Updated="#176699"))+
      scale_shape_manual(name="Total N",values=c(`100`=16,`300`=17),drop=FALSE)+
      labs(title=paste(label,": estimated versus empirical standard errors"),subtitle=status,
        x="Empirical SD on inference-evaluable replicates",y="RMS reported SE",
        caption="Each point is a configuration/sample-size cell. Dashed line: equality. Both quantities use the same evaluable replicates.")
    save_figure(p,paste0("figure_4",letter,"_SE_calibration_",label),paste(label,"standard-error calibration"),width=16,height=7)
  }
}
for(nn in c(100,300)) {
  w<-raw[scenario%in%c("N0","N1") & n==nn & type=="AUC" & method=="regression" & point_ok==TRUE]
  if(nrow(w)) {
    w[,weight_label:=factor(scheme,levels=c("unit","double","subject"),labels=c("Unit","Constant 2","Subject-specific"))]
    w[,panel:=factor(paste(horizon,term_label,sep=" | "),levels=as.vector(t(outer(
      paste0("Horizon = ",c(2,3.5)),term_labels[-1],paste,sep=" | "))))]
    # Separate configurations rather than pool their distinct sampling laws.
    for(sc in c("N0","N1"))if(any(w$scenario==sc)) {
      p<-ggplot(w[scenario==sc],aes(weight_label,error_value,fill=implementation))+style+
        geom_hline(yintercept=0,linetype="dashed",linewidth=.35,colour="grey45")+
        geom_boxplot(outlier.size=.25,outlier.alpha=.35,linewidth=.3,width=.7,position=pd)+
        stat_summary(fun=mean,geom="point",shape=23,size=1.5,fill="white",position=pd)+
        facet_wrap(~panel,ncol=4,scales="free_y")+
        scale_fill_manual(name="Implementation",values=c(`Pre-change`="#C5C5C5",Updated="#3984B6"))+
        labs(title=paste0("Weighted AUMCF regression: ",sc,", total N = ",nn),subtitle=status,
          x="Event weights",y="Estimate - matching weighted population target",
          caption="Boxes: replicate errors. White diamonds: mean error. Each weight scheme has its own analytically integrated target.")
      save_figure(p,paste0("figure_5_weighted_AUMCF_",sc,"_N",nn),paste("Weighted AUMCF",sc,"N",nn),width=14,height=7.5)
    }
  }
}
t2<-fread(file.path(run,"tables/T2_analytic_variance.csv"))
if(nrow(t2)) {
  t2<-decorate(t2);t2[,estimand:=factor(ifelse(type=="AUC","AUMCF","MCF"),levels=c("MCF","AUMCF"))]
  analytic<-unique(t2[,.(tau,estimand,analytic_estimator_variance,empirical_variance)])
  # Sampling estimates are identical across implementations in this control.
  analytic<-unique(analytic,by=c("tau","estimand"))
  p<-ggplot(t2,aes(factor(tau),mean_estimated_variance,colour=implementation,group=implementation))+style+
    geom_line(position=position_dodge(width=.18),linewidth=.6)+
    geom_errorbar(aes(ymin=mean_estimated_variance-critical*estimated_variance_mcse,
      ymax=mean_estimated_variance+critical*estimated_variance_mcse),width=.12,position=position_dodge(width=.18))+
    geom_point(position=position_dodge(width=.18),size=2.5)+
    geom_point(data=analytic,colour="black",size=3,inherit.aes=FALSE,
      mapping=aes(x=factor(tau),y=analytic_estimator_variance,shape="Analytic variance"))+
    geom_point(data=analytic,mapping=aes(x=factor(tau),y=empirical_variance,shape="Empirical variance"),
      colour="black",size=2.7,inherit.aes=FALSE)+
    facet_wrap(~estimand,scales="free_y")+
    scale_colour_manual(name="Mean reported variance",values=c(`Pre-change`="#999999",Updated="#176699"))+
    scale_shape_manual(name="Reference",values=c(`Analytic variance`=4,`Empirical variance`=5))+
    labs(title="Single-event control: pointwise variance",subtitle=paste(status,"| Total N = 100"),
      x="Horizon",y="Variance of the marginal estimator",
      caption="Bars: mean reported variance +/- 1.96 Monte Carlo SE. Crosses: analytic sampling variance; diamonds: empirical sampling variance.")
  save_figure(p,"figure_6_decreasing_variance_control","Analytic single-event variance control",width=11,height=6.5)
}
q<-raw[implementation=="Updated" & scenario%in%c("N3","B3") & method=="regression" & term=="(Intercept)" & tau==3.5 & inference_ok==TRUE]
if(nrow(q)) {
  qq<-q[,{
    prob<-seq(.005,.995,length.out=199)
    .(normal_quantile=qnorm(prob),observed_quantile=as.numeric(quantile(z_true,prob)))
  },by=.(scenario,n,type)]
  qq[,`:=`(estimand=ifelse(type=="AUC","AUMCF","MCF"),sample=paste("Total N =",n))]
  p<-ggplot(qq,aes(normal_quantile,observed_quantile,colour=estimand))+style+
    geom_abline(slope=1,intercept=0,linetype="dashed",colour="grey45",linewidth=.35)+
    geom_line(linewidth=.7)+facet_grid(scenario~sample)+
    scale_colour_manual(name="Estimand",values=c(MCF="#176699",AUMCF="#B15A25"))+
    labs(title="High-frailty intercept: studentized-error quantiles",subtitle=paste(status,"| Updated implementation; horizon = 3.5"),
      x="Standard normal quantile",y="Observed studentized-error quantile",
      caption="Quantile probabilities range from 0.005 to 0.995. Dashed line: standard normal reference. Skewness can impair Wald coverage.")
  save_figure(p,"figure_7_high_frailty_studentization","High-frailty intercept studentization",width=10,height=7)
}
catalog_table<-rbindlist(catalog);setorder(catalog_table,file)
fwrite(catalog_table,file.path(run,"figures/catalog.csv"))
cat("Created",length(catalog),"figures as PNG and PDF\n")
