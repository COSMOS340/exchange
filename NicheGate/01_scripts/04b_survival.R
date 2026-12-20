suppressPackageStartupMessages(library(survival))
dir='03_results/04_bulk/'
saveT=function(x,file)write.table(x,paste0(dir,file,'.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
rows=list();corr=list();resp=list();split=list()
readT=function(file)read.delim(file,check.names=FALSE,na.strings=c('','NA','N/A','[Not Available]','[Not Applicable]'))
for(fn in list.files(dir,pattern='_scores.tsv$',full.names=T)){
 d=readT(fn);name=d$cohort[1]
 if(name=="IMvigor210"){
  twice=d$patient%in%d$patient[duplicated(d$patient)]
  stopifnot(nrow(unique(d[twice,c("patient","response","immune","OS","death","sex","ECOG")]))==1)
  for(k in c("MST","CAF","TAM","CD8","Epi"))d[twice,k]=mean(d[twice,k])
  d=d[!duplicated(d$patient),];d$MST=as.numeric(scale(d$MST));saveT(d,"IMvigor210_patient")
 }
 stopifnot(!anyDuplicated(d$patient))
 if(sum(complete.cases(d[,c('CD8','MST')]))>3){
  a=cor.test(d$MST,d$CD8,method='spearman',exact=F)
  corr[[name]]=data.frame(cohort=name,n=sum(complete.cases(d[,c('CD8','MST')])),rho=unname(a$estimate),p=a$p.value)
 }
 if('response'%in%names(d)){
  levels=c('response',if('immune'%in%names(d))'immune')
  for(k in levels){
   a=if(k=='immune')subset(d,immune%in%c('excluded','inflamed')) else subset(d,!is.na(response))
   a$y=if(k=='immune')as.numeric(a$immune=='excluded') else a$response
   a=a[complete.cases(a[,c('y','MST')]),];stat=rep(NA,4)
   if(min(sum(a$y==1),sum(a$y==0))>=5){
    fit=glm(y~MST,data=a,family=binomial());b=coef(fit)[2];se=sqrt(vcov(fit)[2,2]);stat=c(exp(b),exp(b-1.96*se),exp(b+1.96*se),2*pnorm(-abs(b/se)))
   }
   resp[[paste(name,k)]]=data.frame(cohort=name,test=k,n=nrow(a),positive=sum(a$y==1),med1=median(a$MST[a$y==1]),med0=median(a$MST[a$y==0]),OR=stat[1],lo=stat[2],hi=stat[3],p=stat[4])
  }
 }
 if(!'OS'%in%names(d))next
 if('stage'%in%names(d)){
  d$stage=sub('^Stage ','',d$stage);d$stage[!d$stage%in%c('I','II','III','IV','0','1','2','3','4')]=NA
 }
 if('CMS'%in%names(d))d$CMS[d$CMS=='Unclassified']=NA
 for(endpoint in c('OS',if('secondary'%in%names(d))d$secondary[1])){
  d$t=suppressWarnings(as.numeric(if(endpoint=='OS')d$OS else d$secondary_time));d$ev=if(endpoint=='OS')d$death else d$secondary_event
  a=subset(d,is.finite(t)&t>0&ev%in%c(0,1)&is.finite(MST))
  mods=list(crude='MST')
  if('age'%in%names(a)){
   mods$clinical=c('MST','age','sex','stage')
   if('MMR'%in%names(a))mods$extended=c(mods$clinical,'MMR',if('CMS'%in%names(a))'CMS')
   if('CMS'%in%names(a))mods$CMS=c(mods$clinical,'CMS')
  }else mods$clinical=c('MST','sex','ECOG')
  a$high=as.numeric(a$MST>median(a$MST));mods$median_split='high'
  for(cl in names(mods)){
   vars=mods[[cl]];v=a[complete.cases(a[,vars,drop=F]),]
   if(nrow(v)<10)next
   if('sex'%in%vars)v$sex=factor(v$sex)
   if('stage'%in%vars)v$stage=factor(v$stage)
   terms1=ifelse(vars=='stage','strata(stage)',vars)
   f=as.formula(paste('Surv(t,ev) ~',paste(terms1,collapse='+')))
   stat=rep(NA,6);info='low_events';k=ncol(model.matrix(reformulate(setdiff(vars,'stage')),v))-1
   if(sum(v$ev)>=5*k || (k==1 && sum(v$ev)>=3)){
    fit=try(coxph(f,data=v,x=T),silent=T)
    if(!inherits(fit,'try-error')){
     b=coef(fit)[1];se=sqrt(vcov(fit)[1,1]);ph=try(cox.zph(fit)$table[1,3],silent=T)
     stat=c(exp(b),exp(b-1.96*se),exp(b+1.96*se),2*pnorm(-abs(b/se)),if(inherits(ph,'try-error'))NA else ph,se)
     info=if(sum(v$ev)<10*k)'sparse' else 'fit'
     if(any(is.na(coef(fit)))||any(diag(vcov(fit))>1e3))info='unstable'
    }
   }
   rows[[length(rows)+1]]=data.frame(cohort=name,endpoint=endpoint,unit=d$time_unit[1],model=cl,covariates=paste(terms1,collapse='+'),n=nrow(v),events=sum(v$ev),n_omitted=nrow(d)-nrow(v),df=k,HR=stat[1],lo=stat[2],hi=stat[3],p=stat[4],PH=stat[5],se=stat[6],flag=info)
  }
 }
}
a=do.call(rbind,rows);a$q=NA;ii=which(a$model=='clinical'&a$endpoint=='OS'&a$cohort%in%c('TCGA','GSE39582','GSE17538'));a$q[ii]=p.adjust(a$p[ii],'BH')
saveT(a,'cox');saveT(do.call(rbind,corr),'CD8_correlations')
d=readT('03_results/02_scrna/GSE205506_timing.tsv')
for(t in c('pre','post')){
 a=subset(d,time==t);resp[[t]]=data.frame(cohort=paste0('GSE205506_',t),test='pCR',n=nrow(a),positive=sum(a$response=='pCR'),med1=median(a$MST[a$response=='pCR']),med0=median(a$MST[a$response!='pCR']),OR=NA,lo=NA,hi=NA,p=NA)
}
saveT(do.call(rbind,resp),'response')
