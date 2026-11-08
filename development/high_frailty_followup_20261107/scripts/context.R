args<-commandArgs(TRUE);run<-normalizePath(args[1]);source(file.path(run,"scripts/common.R"))
c<-read_json(file.path(run,"inputs/configuration.json"),simplifyVector=TRUE)
p<-fread(file.path(c$parent,"tables/summary.csv"))
context<-p[scenario=="B1" & implementation=="updated" & scheme=="unit" & method=="regression"]
fwrite(context,file.path(run,"inputs/zero_frailty_context.csv"))
cat("Saved original B1 zero-frailty context; these records are not additional follow-up replicates\n")
