#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(openxlsx);library(jsonlite)})
group<-commandArgs(TRUE)[1]
root<-file.path(normalizePath(Sys.getenv('CH4_BASE','.'),mustWork=TRUE),'selection_scans/diploshic_coast_anc_moments_refit_20261110')
out<-file.path(root,'groups',group,'production/results/evaluation1500')
wb<-createWorkbook();addWorksheet(wb,'README')
info<-data.frame(Item=c('Evaluation','Panel size','Limitations','Empirical predictions','Intervals','Thresholds'),
 Description=c('Existing model_selection histories; no extra final histories used',
 '1,500 held-out simulations; 300 per class; excluded from weight fitting and early stopping',
 'Fresh coastal replacement panel; conditional on the fitted demographic/rate/selection assumptions',
 'Frozen classifier; empirical probabilities unchanged; overlapping windows are not independent events',
 'Wilson95% for class metrics; 1,000 class-stratified history bootstrap accuracy intervals',
 'Individual winning-class score and combined P(Hard)+P(Soft) are reported separately; >= cutoffs'))
writeData(wb,'README',info);setColWidths(wb,'README',1:2,c(24,110));freezePane(wb,'README',firstRow=TRUE)
m<-fromJSON(file.path(out,'metrics.json'));addWorksheet(wb,'Model_summary')
summary<-data.frame(Metric=c('Five-class balanced accuracy','Hard+Soft vs Neutral AUC','Hard vs Soft AUC',
 'Hard vs Soft binary accuracy','Five-class accuracy on true Hard/Soft','Grouped three-class balanced accuracy'),
 Value=c(m$five_class$balanced_accuracy,m$five_class$selection_vs_neutral_AUC,m$five_class$hard_vs_soft_AUC,
 m$hard_soft_binary$accuracy,m$hard_soft_binary$five_class_accuracy_on_true_hard_soft,m$grouped_three_class$balanced_accuracy))
writeData(wb,'Model_summary',summary);setColWidths(wb,'Model_summary',1:2,c(48,20))
for(path in list.files(out,pattern='\\.tsv$',full.names=TRUE)){
 name<-substr(sub('\\.tsv$','',basename(path)),1,31);d<-read.delim(path,check.names=FALSE,na.strings=c('','NA'))
 addWorksheet(wb,name);writeData(wb,name,d,withFilter=TRUE);freezePane(wb,name,firstRow=TRUE)
 setColWidths(wb,name,seq_len(ncol(d)),pmin(36,pmax(12,nchar(names(d))+2)))
}
saveWorkbook(wb,file.path(out,'heldout_evaluation_tables.xlsx'),overwrite=TRUE)
