cl<-readRDS('E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/04_downstream_chain/data/TCGA_CESC_clinical.rds')
print(cl[cl$OS_time==0 | is.na(cl$OS_time), c('sampleId','histology','OS_time','OS_event','PFS_time','DSS_time')])
print(table(cl$OS_time==0, cl$histology))