library(survival)
p="03_results/04_bulk/"
x=read.delim(paste0(p,'GSE17538_center_audit.tsv'))
res=list()
for(kind in c("MCC","VMC","within_center")){
 d=if(kind=='within_center')x else subset(x,center==kind)
 d$stage=factor(d$stage)
 f=coxph(Surv(OS,death) ~ within_center_MST+age+sex+strata(stage)+strata(center),data=d)
 r=cor.test(d$within_center_MST,d$CD8,method='spearman',exact=FALSE)
 res[[kind]]=data.frame(center=kind,n=nrow(d),deaths=sum(d$death),HR=exp(coef(f)[1]),lo=exp(confint(f)[1,1]),hi=exp(confint(f)[1,2]),P=summary(f)$coefficients[1,5],rho_CD8=r$estimate,P_CD8=r$p.value)
}
write.table(do.call(rbind,res),paste0(p,'GSE17538_by_center.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
