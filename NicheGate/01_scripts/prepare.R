suppressPackageStartupMessages(library(Biobase))
write_tsv=function(x,name)write.table(x,paste0('02_data/sources/',name,'.tsv'),sep='\t',quote=F,row.names=F)
lr=readRDS(Sys.glob("../00_Raw_Data_Lake/Reference_DB/Prior_Network/Niche*/lr_network*.rds"))
write_tsv(lr,'lr')
load(Sys.glob('02_data/CRC/Bulk_RNA/Chemo*/IMvigor210_cds.RData'))
print(class(cds)); print(names(attributes(cds)))
p=attr(cds,"phenoData")@data; fm=attr(cds,"featureData")@data
print(colnames(p));print(head(fm));print(colnames(attr(cds,"assayData")$counts)[1:4]);print(colnames(p))
write_tsv(data.frame(sample=rownames(p),p,check.names=FALSE),'imv_pheno')
write_tsv(data.frame(gene=rownames(fm),fm,check.names=FALSE),'imv_genes')
g=c("FAP","POSTN","ACTA2","COL1A1","SPP1","C1QC","DAB2","CD163","CD8A","CD8B","CD3D","CD3E","EPCAM","KRT8","KRT18","CD44","ITGAV","PLAU","PLAUR","THBS2","TGFB1","CXCL12")
m=attr(cds,"assayData")$counts
stopifnot(identical(rownames(p),colnames(m)),identical(rownames(fm),rownames(m)))
idx=fm$symbol%in%g
write_tsv(data.frame(symbol=fm$symbol[idx],log2(1+1e6*sweep(m[idx,],2,colSums(m),'/')),check.names=FALSE),'imv_logcpm')
