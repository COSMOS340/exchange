suppressPackageStartupMessages(library(survival))
path='03_results/01_spatial_protein_gate1/'
d=read.delim(paste0(path,'Orion_author40.tsv'))
d$os=1-d$OSCensor
d$pfs=1-d$PFSCensor
r=list()
for(k in c('co_CD68','co_CD163')) for(ep in c('os','pfs')) for(adj in c(FALSE,TRUE)){
 a=d
 a$x=as.numeric(scale(a[[k]]))
 a$t=if(ep=='os')a$OSDays else a$PFSDays
 a$event=a[[ep]]
 model=if(adj)Surv(t,event)~x+mean_CD8ap else Surv(t,event)~x
 m=coxph(model,data=a)
 b=unname(coef(m)['x']); se=sqrt(vcov(m)['x','x'])
 r[[length(r)+1]]=data.frame(endpoint=ep,marker=k,adjust_CD8=adj,n=m$n,events=m$nevent,HR=exp(b),lo=exp(b-1.96*se),hi=exp(b+1.96*se),p=2*pnorm(-abs(b/se)))
}
write.table(do.call(rbind,r),paste0(path,'Orion_author40_survival.tsv'),sep='\t',quote=F,row.names=F)
