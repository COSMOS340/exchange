suppressPackageStartupMessages(library(survival))
dir='03_results/01_spatial_protein_gate1/'
res=list()
for(p in c('CODEX','IMC','Orion')){
 a=read.delim(paste0(dir,p,'_patients.tsv'),check.names=F)
 if(p=='Orion'){a$pfs=1-a$PFSCensor;a$os=1-a$OSCensor}
 pairs=switch(p,CODEX=list(c('OS','OS_Censor'),c('DFS','DFS_Censor')),IMC=list(c('binary','recur'),c('binary','under5')),Orion=list(c('PFSDays','pfs'),c('OSDays','os')))
 for(pair in pairs)for(adj in c('coverage','MST','coverage+CAF+TAM+CD8+epi')){
  v=strsplit(adj,'+',fixed=T)[[1]]; d=a[complete.cases(a[,c(v,pair[pair!='binary'])]),]
  d$event=d[[pair[2]]]; binary=pair[1]=='binary'
  if(!binary)d$time=d[[pair[1]]]
  n=nrow(d);ev=sum(d$event);info=if(binary)min(ev,n-ev) else ev
  msg=if(info<5*length(v)) 'low_information' else 'exploratory'
  stat=rep(NA,4)
  if(n>length(v)+5 && info>=max(3,length(v)) && all(sapply(d[,v,drop=F],sd)>0)){
   d[,v]=scale(d[,v,drop=F])
   f=as.formula(paste(if(binary)'event ~' else 'Surv(time,event) ~',adj))
   fit=try(if(binary) glm(f,data=d,family=binomial()) else coxph(f,data=d),silent=T)
   if(!inherits(fit,'try-error')){
    term=v[1]; stopifnot(term%in%names(coef(fit))); b=unname(coef(fit)[term]);se=sqrt(vcov(fit)[term,term]);stat=c(exp(b),exp(b-1.96*se),exp(b+1.96*se),2*pnorm(-abs(b/se)))
   }
  }
  res[[length(res)+1]]=data.frame(platform=p,endpoint=pair[2],model=adj,n=n,events=ev,measure=if(binary)'OR' else 'HR',effect=stat[1],lo=stat[2],hi=stat[3],p=stat[4],status=msg)
 }
}
write.table(do.call(rbind,res),paste0(dir,'followup.tsv'),sep='\t',quote=F,row.names=F)
