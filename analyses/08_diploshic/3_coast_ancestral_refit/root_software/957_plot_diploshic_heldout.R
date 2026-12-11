#!/usr/bin/env Rscript
# Frozen-model evaluation and empirical summaries; no fitting or resampling here.
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(jsonlite);library(grid)})
args<-commandArgs(TRUE);group<-args[1]
base<-normalizePath(Sys.getenv('CH4_BASE','.'),mustWork=TRUE)
root<-file.path(base,'selection_scans/diploshic_coast_anc_moments_refit_20261110')
data<-file.path(root,'groups',group,'production/results/evaluation1500')
fig<-file.path(root,'figures',group);dir.create(fig,recursive=TRUE,showWarnings=FALSE)
qa<-file.path(fig,'qa');dir.create(qa,showWarnings=FALSE)
skill<-'/path/to/figure_qa_helpers/scripts'
source(file.path(skill,'panel_alignment.R'))
rd<-function(name)read.delim(file.path(data,paste0(name,'.tsv')),check.names=FALSE,na.strings=c('','NA'))
classes<-c('hard','neutral','soft','linkedSoft','linkedHard')
display<-c(hard='Hard',neutral='Neutral',soft='Soft',linkedSoft='Linked\nSoft',linkedHard='Linked\nHard',unassigned='Unassigned')
pal<-c(hard='#B86751',neutral='#898C91',soft='#477E9F',linkedSoft='#97B8CC',linkedHard='#DDB4A5',unassigned='#E4E5E7')
title<-switch(group,north_der_node968='North derived',north_anc_node672='North ancestral',coast_der_node1057='Coast derived',coast_anc_node997='Coast ancestral',south_der_node1194='South derived',south_anc_node1145_noSCH='South ancestral')
theme_set(theme_classic(base_size=7.3,base_family='sans')+theme(
 axis.text=element_text(size=6.5,colour='black'),axis.title=element_text(size=7.2),
 plot.title=element_text(size=7.8,face='bold',margin=margin(b=6)),
 legend.title=element_text(size=6.5),legend.text=element_text(size=6.2),
 legend.key.height=unit(8,'pt'),legend.key.width=unit(12,'pt'),
 plot.margin=margin(7,8,7,7),panel.grid=element_blank(),
 plot.background=element_rect(fill='white',colour=NA),legend.background=element_blank()))
unit_axis<-scale_y_continuous(limits=c(0,1),breaks=c(0,.5,1),labels=c('0','0.5','1'))
measure_layout<-function(plot,path,w,h){
 # Measure final panel viewports; unresolved gtable null units are not physical
 # rectangles and must not be accepted as an alignment audit.
 g<-patchworkGrob(plot);probe<-tempfile(fileext='.pdf')
 cairo_pdf(probe,width=w,height=h,family='sans');grid.newpage();grid.draw(g);grid.force()
 rows<-.nature_alignment_panel_rows(g);panels<-list()
 for(i in seq_len(nrow(rows))){
  row<-rows[i,];vp<-paste0(row$name,'.',row$t,'-',row$l,'-',row$b,'-',row$r)
  available<-grid.ls(viewports=TRUE,grobs=FALSE,print=FALSE)$name
  if(!vp %in% available){
   candidates<-unique(available[startsWith(available,paste0(row$name,'.'))])
   if(length(candidates)!=1)stop('Cannot identify final rendered panel viewport')
   vp<-candidates[[1]]
  }
  seekViewport(vp);a<-deviceLoc(unit(0,'npc'),unit(0,'npc'),valueOnly=TRUE);b<-deviceLoc(unit(1,'npc'),unit(1,'npc'),valueOnly=TRUE);upViewport(0)
  panels[[i]]<-list(id=letters[i],bbox_pt=c(a$x,a$y,b$x,b$y)*72,grid_id='patchwork-grid-1',
   row_start=row$t-1L,row_stop=row$b,col_start=row$l-1L,col_stop=row$r)
 }
 dev.off();unlink(probe)
 manifest<-list(schema_version=1L,backend='r-patchwork',figure=list(width_pt=w*72,height_pt=h*72),panels=panels,
  exemptions=list(),measurement='Final rendered R panel viewport corners on cairo device')
 write_json(manifest,paste0(path,'.alignment-layout.json'),auto_unbox=TRUE,pretty=TRUE,digits=NA)
 status<-system2(file.path(base,'tools/discoal_report_env/bin/python'),
  c(shQuote(file.path(skill,'audit_panel_alignment.py')),shQuote(paste0(path,'.alignment-layout.json')),
    '--json-out',shQuote(paste0(path,'.alignment.json')),'--strict'))
 if(status!=0)stop('Rendered panel alignment requires repair')
}
saveplot<-function(plot,name,width=183,height=220){
 path<-file.path(fig,name);w<-width/25.4;h<-height/25.4
 measure_layout(plot,path,w,h)
 grDevices::cairo_pdf(paste0(path,'.pdf'),width=w,height=h,family='sans')
 print(plot);grDevices::dev.off()
 svglite::svglite(paste0(path,'.svg'),width=w,height=h)
 print(plot);grDevices::dev.off()
 ggsave(paste0(path,'.png'),plot,width=w,height=h,dpi=300,device=ragg::agg_png,bg='white')
 saveRDS(plot,paste0(path,'.rds'))
}
cm<-rd('confusion');cm$truth<-factor(cm$truth,levels=rev(classes));cm$prediction<-factor(cm$prediction,levels=classes)
p1<-ggplot(cm,aes(prediction,truth,fill=rate))+geom_tile(colour='white',linewidth=.3)+
 geom_text(aes(label=sprintf('%.0f%%',rate*100),colour=rate>.55),size=2.1,show.legend=FALSE)+
 scale_colour_manual(values=c('FALSE'='black','TRUE'='white'),guide='none')+
 scale_fill_gradient(low='#F0F3F5',high='#285B78',limits=c(0,1),guide='none')+
 scale_x_discrete(labels=display)+scale_y_discrete(labels=display)+
 labs(title='Five-class prediction errors',x='Predicted model',y='True model')+theme(axis.line=element_blank(),axis.ticks=element_blank())
metrics<-fromJSON(file.path(data,'metrics.json'))
gc<-metrics$grouped_three_class$confusion;gl<-c('Hard + linked','Soft + linked','Neutral')
gcm<-expand.grid(truth=1:3,prediction=1:3);gcm$n<-as.vector(gc);gcm$rate<-gcm$n/rowSums(gc)[gcm$truth]
gcm$truth<-factor(gcm$truth,levels=3:1,labels=rev(gl));gcm$prediction<-factor(gcm$prediction,levels=1:3,labels=gl)
p2<-ggplot(gcm,aes(prediction,truth,fill=rate))+geom_tile(colour='white',linewidth=.3)+
 geom_text(aes(label=sprintf('%.0f%%',rate*100),colour=rate>.55),size=2.1,show.legend=FALSE)+
 scale_colour_manual(values=c('FALSE'='black','TRUE'='white'),guide='none')+
 scale_fill_gradient(low='#F0F3F5',high='#285B78',limits=c(0,1),guide='none')+
 labs(title='Hard / soft / neutral, including linked',x='Predicted group',y='True group')+theme(axis.line=element_blank(),axis.ticks=element_blank())
ca<-rd('class_accuracy')
acc<-rbind(data.frame(class_name=ca$class_name,metric='Recall',value=ca$recall,low=ca$recall_low,high=ca$recall_high),
 data.frame(class_name=ca$class_name,metric='Precision',value=ca$precision,low=ca$precision_low,high=ca$precision_high))
acc$class_name<-factor(acc$class_name,levels=classes)
p3<-ggplot(acc,aes(class_name,value,colour=metric,group=metric))+
 geom_errorbar(aes(ymin=low,ymax=high),width=.12,linewidth=.35,position=position_dodge(.4))+
 geom_point(size=1.7,position=position_dodge(.4))+unit_axis+scale_x_discrete(labels=display)+
 scale_colour_manual(values=c(Recall='#477E9F',Precision='#B86751'))+
 labs(title='Class accuracy and precision',x=NULL,y='Fraction',colour=NULL)+theme(legend.position='bottom')
roc<-rd('ROC');pr<-rd('PR');au<-rd('AUC')
labels<-setNames(sprintf('%s (%.3f)',c('Hard+Soft / Neutral','Hard / Soft','Central / Other'),au$AUC),au$comparison)
cpal<-c('Hard + Soft vs Neutral'='#477E9F','Hard vs Soft'='#B86751','Central vs Neutral + Linked'='#626A73')
p4<-ggplot(roc,aes(false_positive_rate,true_positive_rate,colour=comparison))+
 annotate('segment',x=0,y=0,xend=1,yend=1,colour='grey75',linewidth=.3,linetype=2)+geom_line(linewidth=.6)+unit_axis+
 scale_x_continuous(limits=c(0,1),breaks=c(0,.5,1))+scale_colour_manual(values=cpal,labels=labels)+
 labs(title='Discrimination: ROC curves (AUC)',x='False positive rate',y='True positive rate',colour=NULL)+
 theme(legend.position='bottom')+guides(colour=guide_legend(ncol=1))
p5<-ggplot(pr,aes(recall,precision,colour=comparison))+geom_line(linewidth=.6)+unit_axis+
 scale_x_continuous(limits=c(0,1),breaks=c(0,.5,1))+scale_colour_manual(values=cpal,guide='none')+
 labs(title='Precision–recall curves',x='Recall',y='Precision')
cal<-rd('calibration')
p6<-ggplot(cal,aes(mean_score,accuracy))+annotate('segment',x=0,y=0,xend=1,yend=1,colour='grey70',linewidth=.35,linetype=2)+
 geom_errorbar(aes(ymin=low,ymax=high),width=.012,linewidth=.35,colour='#477E9F')+
 geom_point(size=1.6,colour='#477E9F')+unit_axis+scale_x_continuous(limits=c(0,1),breaks=c(0,.5,1))+
 labs(title='Score reliability on held-out simulations',x='Mean winning-class score',y='Observed correct fraction')
valid<-wrap_plots(list(p1,p2,p3,p4,p5,p6),ncol=2,byrow=TRUE)+
 plot_layout(guides='collect')+
 plot_annotation(title=paste(title,': model evaluation'),subtitle='1,500 held-out simulations; 300 per class; previously inspected evaluation panel',
 tag_levels='a',theme=theme(plot.title=element_text(size=10,face='bold'),plot.subtitle=element_text(size=7),plot.tag=element_text(size=9,face='bold')))
valid<-valid & theme(legend.position='bottom')
saveplot(valid,'01_validation',height=222)

support<-rd('empirical_class_support');support$predicted_class<-factor(support$predicted_class,levels=c(classes,'unassigned'))
uncut<-subset(support,threshold==0 & predicted_class!='unassigned');uncut$callability<-factor(uncut$callability,levels=c(.15,.25,.4),labels=c('15%','25%','40%'))
p7<-ggplot(uncut,aes(callability,fraction,fill=predicted_class))+geom_col(width=.68,colour='white',linewidth=.2)+
 scale_fill_manual(values=pal,labels=display,drop=FALSE,guide='none')+unit_axis+
 labs(title='Predicted fractions by callability filter',x='Minimum callable fraction in every subwindow',y='Fraction of eligible windows',fill='Predicted class')+
 theme(legend.position='bottom')+guides(fill='none')
ss<-subset(support,callability==.15);ss$cutoff<-factor(ss$threshold,levels=c(0,.5,.6,.7,.8,.9,.95,.99),labels=c('0','.5','.6','.7','.8','.9','.95','.99'))
p8<-ggplot(ss,aes(cutoff,fraction,fill=predicted_class))+geom_col(width=.8,colour='white',linewidth=.15)+
 scale_fill_manual(values=pal,labels=display,drop=FALSE)+unit_axis+
 labs(title='Individual class-score thresholds',x='Minimum winning-class score',y='Fraction of all eligible windows',fill='Predicted class')+
 theme(legend.position='bottom')+guides(fill=guide_legend(ncol=3))
central<-subset(rd('empirical_central_support'),callability==.15)
central$cutoff<-factor(central$threshold,levels=c(0,.5,.6,.7,.8,.9,.95,.99),labels=c('0','.5','.6','.7','.8','.9','.95','.99'))
p9<-ggplot(central,aes(cutoff,fraction_combined_support,group=1))+geom_line(linewidth=.6,colour='#477E9F')+
 geom_point(size=1.8,colour='#477E9F')+geom_text(aes(label=n_combined_support),nudge_y=.085,nudge_x=.25,size=2.2)+
 scale_y_continuous(limits=c(0,1.10),breaks=c(0,.5,1),labels=c('0','0.5','1'))+
 labs(title='Combined central-sweep support',x='Minimum P(Hard) + P(Soft)',y='Fraction of all eligible windows')
es<-rd('empirical_scores');es$outside<-ifelse(es$outside_feature_envelopes %in% c(TRUE,'True','TRUE'),'Outside reference envelope','Within reference envelope')
p10<-ggplot(es,aes(min_callable_fraction,central_sweep_score,colour=outside))+
 geom_point(size=.45,alpha=.45)+unit_axis+
 scale_colour_manual(values=c('Within reference envelope'='#898C91','Outside reference envelope'='#B86751'))+
 labs(title='Empirical coverage and central support',x='Minimum callable fraction',y='P(Hard) + P(Soft)',colour=NULL)+
 theme(legend.position='bottom')+guides(colour=guide_legend(ncol=1,override.aes=list(size=1.4,alpha=1)))
emp<-wrap_plots(list(p7,p8,p9,p10),ncol=2)+plot_layout(guides='collect')+plot_annotation(title=paste(title,': empirical window predictions'),
 subtitle=paste(nrow(es),'eligible 50-kb targets; score thresholds do not establish empirical correctness'),
 tag_levels='a',theme=theme(plot.title=element_text(size=10,face='bold'),plot.subtitle=element_text(size=7),plot.tag=element_text(size=9,face='bold')))
emp<-emp & theme(legend.position='bottom')
saveplot(emp,'02_empirical_support',height=172)

strata<-rd('parameter_strata');panels<-list();param_names<-c(s='Selection coefficient s',r='Recombination rate',mu='Mutation rate',tau_4N='Time since fixation (4Ne units)',f0='Standing frequency at selection onset')
for(parameter in names(param_names)){
 d<-strata[strata$parameter==parameter,,drop=FALSE]
 stopifnot(all(d$parameter==parameter))
 if(parameter=='s')d<-subset(d,lower_inclusive>=.001)
 if(parameter=='r')d<-subset(d,lower_inclusive<8e-8)
 if(parameter=='f0')d<-subset(d,upper_exclusive<=.05001)
 d$bin<-sprintf('%.2g–%.2g',d$lower_inclusive,d$upper_exclusive)
 d$bin<-factor(d$bin,levels=unique(d$bin[order(d$lower_inclusive)]));d$true_class<-factor(d$true_class,levels=classes)
 panels[[length(panels)+1]]<-ggplot(d,aes(bin,recall,group=true_class,colour=true_class))+
  geom_errorbar(aes(ymin=low,ymax=high),width=.06,linewidth=.25,position=position_dodge(.25))+
  geom_line(linewidth=.45,position=position_dodge(.25))+geom_point(size=1.3,position=position_dodge(.25))+
  unit_axis+scale_colour_manual(values=pal,labels=display,drop=FALSE,guide='none')+
  labs(title=param_names[parameter],x='Parameter interval',y='Correct classification fraction',colour='True class')+theme(legend.position='bottom')+guides(colour='none')
}
ca<-rd('callability_strata');ca$bin<-sprintf('%.0f–%.0f%%',ca$lower*100,pmin(ca$upper,1)*100);ca$bin<-factor(ca$bin,levels=unique(ca$bin[order(ca$lower)]));ca$class_name<-factor(ca$class_name,levels=classes)
panels[[6]]<-ggplot(ca,aes(bin,recall,group=class_name,colour=class_name))+
 geom_errorbar(aes(ymin=low,ymax=high),width=.06,linewidth=.25,position=position_dodge(.25))+
 geom_line(linewidth=.45,position=position_dodge(.25))+geom_point(size=1.3,position=position_dodge(.25))+
 unit_axis+scale_colour_manual(values=pal,labels=display,drop=FALSE)+
 labs(title='Callability',x='Minimum callable fraction',y='Correct classification fraction',colour='True class')+
 theme(legend.position='bottom')+guides(colour=guide_legend(ncol=3))
strat<-wrap_plots(panels,ncol=2)+plot_layout(guides='collect')+plot_annotation(title=paste(title,': performance across parameters'),
 subtitle='Wilson 95% intervals; sample counts and all prediction outcomes are retained in source tables',tag_levels='a',
 theme=theme(plot.title=element_text(size=10,face='bold'),plot.subtitle=element_text(size=7),plot.tag=element_text(size=9,face='bold')))
strat<-strat & theme(legend.position='bottom')
saveplot(strat,'03_parameter_performance',height=220)
write_json(list(state='rendered',backend='R',group=group,figures=c('01_validation','02_empirical_support','03_parameter_performance'),
 source_data=data,minimum_text_pt=5.5,formats=c('PDF','SVG','PNG300dpi','RDS'),
 intervals='Wilson95% for recalls/precision; class-stratified bootstrap accuracy intervals retained in tables',
 panel_roles=list(validation='Errors,grouping,class performance,discrimination,and reliability',empirical='Callability,individual-score thresholds,combined support,and reference coverage',strata='Conditions under which accuracy changes')),
 file.path(fig,'figure_contract.json'),auto_unbox=TRUE,pretty=TRUE)
