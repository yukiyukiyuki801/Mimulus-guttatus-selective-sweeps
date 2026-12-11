#!/usr/bin/env Rscript
# Structural adaptation of the completed Stairway comparison style.
# Native point histories only; no bootstrap or confidence ribbon is implied.
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(jsonlite);library(svglite);library(ragg)})
args<-commandArgs(trailingOnly=FALSE)
self<-sub('^--file=','',args[grepl('^--file=',args)])
root<-normalizePath(file.path(dirname(self),'..'))
base<-dirname(dirname(root))
options<-commandArgs(trailingOnly=TRUE);which_set<-if(length(options))options[1] else 'all'
stopifnot(which_set %in% c('all','species','species_completed','six_groups','three_clades'))
completed_only<-which_set=='species_completed'
missing_ids<-character()
skill<-'/path/to/figure_qa_helpers/scripts'
source(file.path(skill,'panel_alignment.R'))
source(file.path(base,'selection_scans/relate_north_split_CI_ranked_plots_20261109/software/rendered_panel_alignment.R'))
python<-file.path(base,'tools/discoal_report_env/bin/python')
qa_dir<-file.path(root,'design/figure_workflow_20261115/qa');dir.create(qa_dir,recursive=TRUE,showWarnings=FALSE)
figdir<-file.path(root,'figures');dir.create(figdir,showWarnings=FALSE)
primary<-read_json(file.path(root,'design/datasets.json'),simplifyVector=TRUE)
stopifnot(nrow(primary)==18)
sets<-list(
 species=c('guttatus_species','nasutus_species','corallinus_species','glaucescens_species','decorus_species','tilingii_species','caespitosa_species','minor_species','laciniatus_species'),
 six_groups=c('north_anc','north_der','coast_anc','coast_der','south_anc','south_der'),
 three_clades=c('north_clade','coast_clade','south_clade'))
labels<-c(guttatus_species='M. guttatus',nasutus_species='M. nasutus',corallinus_species='M. corallinus',glaucescens_species='M. glaucescens',decorus_species='M. decorus',tilingii_species='M. tilingii',caespitosa_species='M. caespitosa',minor_species='M. minor',laciniatus_species='M. laciniatus',north_anc='North ancestral',north_der='North derived',coast_anc='Coast ancestral',coast_der='Coast derived',south_anc='South ancestral',south_der='South derived',north_clade='North',coast_clade='Coast',south_clade='South')
colors<-c(guttatus_species='#333333',nasutus_species='#AA3377',corallinus_species='#D55E00',glaucescens_species='#009E73',decorus_species='#0072B2',tilingii_species='#332288',caespitosa_species='#B08000',minor_species='#777777',laciniatus_species='#56B4E9',north_anc='#1F78B4',north_der='#1F78B4',coast_anc='#2CA25F',coast_der='#2CA25F',south_anc='#D95F5F',south_der='#D95F5F',north_clade='#1F78B4',coast_clade='#2CA25F',south_clade='#D95F5F')
line_types<-setNames(rep('solid',length(labels)),names(labels));line_types[c('north_der','coast_der','south_der')]<-'42'
if(which_set!='all')sets<-sets[if(completed_only)'species' else which_set]
if(completed_only){
 original_ids<-sets$species
 available<-vapply(original_ids,function(id)file.exists(file.path(root,'results/cases',paste0('fit_',id,'.json'))),logical(1))
 missing_ids<-original_ids[!available];sets$species<-original_ids[available]
 stopifnot(length(sets$species)>0)
 write_json(list(completed=sets$species,missing=missing_ids,expected=original_ids,partial=TRUE),file.path(qa_dir,'species_completion_membership.json'),pretty=TRUE,auto_unbox=TRUE)
}
requested<-unique(unlist(sets));primary<-primary[match(requested,primary$id),,drop=FALSE]
full<-list();draw<-list();numeric_QA<-list()
for(i in seq_len(nrow(primary))){
 id<-primary$id[i];d<-read.delim(file.path(root,'results/curves',paste0(id,'.tsv')),check.names=FALSE)
 stopifnot(nrow(d)>1,all(is.finite(d$year)),min(d$year)==0,all(diff(d$year)>0),all(is.finite(d$Ne)),all(d$Ne>0))
 d$dataset<-id;d$label<-unname(labels[id]);d$n_individuals<-primary$n_individuals[i]
 full[[id]]<-d;draw[[id]]<-d
 numeric_QA[[id]]<-list(source_rows=nrow(d),render_vertices=nrow(d),original_interval_boundaries_preserved=TRUE,minimum_year=min(d$year),maximum_year=max(d$year),present='Native model first interval includes year0',excluded_rows=0,uncertainty='No bootstrap interval available')
}
source_data<-do.call(rbind,full)
con<-gzfile(file.path(root,'results',paste0('comparison_source_',which_set,'.tsv.gz')),'wt');write.table(source_data,con,sep='\t',quote=FALSE,row.names=FALSE);close(con)
write_json(numeric_QA,file.path(qa_dir,paste0('numeric_',which_set,'.json')),pretty=TRUE,auto_unbox=TRUE,digits=NA)
write.table(data.frame(dataset=names(labels),label=unname(labels),color=unname(colors[names(labels)]),linetype=unname(line_types[names(labels)])),file.path(root,'results/plot_group_key.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
theme_set(theme_classic(base_size=8,base_family='Helvetica'))
theme_update(axis.text=element_text(size=7.5,color='black'),axis.title=element_text(size=8.5),axis.title.x=element_text(margin=margin(t=6)),axis.title.y=element_text(margin=margin(r=6)),axis.line=element_line(linewidth=.35),axis.ticks=element_line(linewidth=.3),plot.title=element_text(size=10,face='bold',margin=margin(b=7)),plot.tag=element_text(size=10,face='bold'),legend.text=element_text(size=8),legend.key.width=unit(25,'pt'),legend.key.height=unit(11,'pt'),legend.spacing.x=unit(5,'pt'),legend.box.spacing=unit(4,'pt'),legend.margin=margin(4,0,0,0),plot.caption=element_text(size=7,hjust=0,margin=margin(t=7)),plot.margin=margin(7,9,7,7),plot.background=element_blank(),panel.background=element_blank())
format_years<-function(x){
 sapply(x,function(v){v<-signif(v,10);if(v==0)return('Present');if(v>=1e6)return(paste0(format(v/1e6,trim=TRUE,scientific=FALSE),'M'));if(v>=1e3)return(paste0(format(v/1e3,trim=TRUE,scientific=FALSE),'k'));format(v,trim=TRUE,scientific=FALSE)})
}
make_plot<-function(key,log_time=TRUE,common_x=NULL){
 ids<-sets[[key]];d<-do.call(rbind,draw[ids]);d$dataset<-factor(d$dataset,levels=ids)
 stopifnot(all(d$year>=0),all(is.finite(d$Ne)),all(d$Ne>=0))
 title<-switch(key,species='All species',six_groups='Six focal groups',three_clades='Three clades (30 representatives each)')
 if(completed_only)title<-sprintf('Species histories (%d/9 complete)',length(ids))
 yr<-range(d$year);yr<-if(is.null(common_x)) yr else common_x
 stopifnot(all(d$Ne>0))
 ne_limits<-c(min(d$Ne)/1.12,max(d$Ne)*1.12)
 ne_breaks<-10^seq(floor(log10(ne_limits[1])),ceiling(log10(ne_limits[2])))
 ne_breaks<-ne_breaks[ne_breaks>=ne_limits[1]&ne_breaks<=ne_limits[2]]
 p<-ggplot(d,aes(x=year,y=Ne,color=dataset,linetype=dataset,group=dataset))+
  geom_step(direction='hv',linewidth=.65,lineend='butt')+
  scale_color_manual(values=colors[ids],breaks=ids,labels=labels[ids],name=NULL)+
  scale_linetype_manual(values=line_types[ids],breaks=ids,labels=labels[ids],name=NULL)+
  scale_y_log10(limits=ne_limits,breaks=ne_breaks,labels=format_years,expand=expansion(mult=c(.015,.015)))+
  labs(title=title,x=if(log_time)'Time before present (years; compressed log scale)' else 'Time before present (years)',y='Effective population size, Ne (log scale)')+
  theme(legend.position='bottom')+
  guides(color=guide_legend(ncol=3,byrow=key!='six_groups',override.aes=list(linewidth=.85)),linetype=guide_legend(ncol=3,byrow=key!='six_groups'))
 if(key=='species')p<-p+theme(legend.text=element_text(face='italic',size=8))
 if(log_time){
  upper<-max(2e6,yr[2]*1.02)
  # Smooth pseudo-log axis is linear very near present and log-like in older
  # time, compressing the uninformative sub-1000-year range without discarding
  # native estimates. Exact t=0 is labelled Present;no decimal-year ticks.
  breaks<-c(0,1000,10000,100000,1000000);breaks<-breaks[breaks<=upper]
  p<-p+scale_x_continuous(trans=scales::pseudo_log_trans(sigma=1000,base=10),limits=c(0,upper),breaks=breaks,labels=format_years,expand=expansion(mult=c(.04,.01)))
 }else{
  upper<-max(2e6,yr[2]*1.02)
  ticks<-pretty(c(0,upper),n=4);ticks<-ticks[ticks>=0 & ticks<=upper]
  p<-p+scale_x_continuous(limits=c(0,upper),breaks=ticks,labels=format_years,expand=expansion(mult=c(.04,.02)))
 }
 p
}
exports<-list()
export_plot<-function(p,name,width_mm=183,height_mm=118,multi=FALSE,description=''){
 prefix<-file.path(figdir,name);width<-width_mm/25.4;height<-height_mm/25.4
 if(multi){
  require_patchwork_panel_alignment(p,paste0(prefix,'.alignment-layout.json'),paste0(prefix,'.alignment.json'),width,height,panel_ids=c('a','b','c'),column_groups=list(c('a','b','c')),audit_script=file.path(skill,'audit_panel_alignment.py'),python=python,overlay_svg=paste0(prefix,'.alignment.svg'),strict=TRUE)
 }else write_json(list(verdict='NOT APPLICABLE',reason='Single plot-area overlay'),paste0(prefix,'.alignment.json'),auto_unbox=TRUE,pretty=TRUE)
 # Native PDF provides separate selectable Helvetica text traces in this R setup.
 grDevices::pdf(paste0(prefix,'.pdf'),width=width,height=height,family='Helvetica',useDingbats=FALSE,bg='white');print(p);dev.off()
 svglite::svglite(paste0(prefix,'.svg'),width=width,height=height,bg='white');print(p);dev.off()
 ragg::agg_png(paste0(prefix,'.png'),width=width,height=height,units='in',res=300,background='white');print(p);dev.off()
 ragg::agg_tiff(paste0(prefix,'.tiff'),width=width,height=height,units='in',res=600,compression='lzw',background='white');print(p);dev.off()
 exports[[name]]<<-list(width_mm=width_mm,height_mm=height_mm,description=description,multi_panel=multi)
 message('EXPORTED ',name)
}
for(log_time in c(TRUE,FALSE)){
 axis<-if(log_time)'log_time' else 'linear_time'
 for(j in seq_along(sets)){
  key<-names(sets)[j]
  caption<-'SMC++ point estimates; confidence intervals have not been computed.'
  if(key=='species' && 'guttatus_species' %in% sets[[key]])caption<-paste(caption,'M. guttatus: 90 representatives (30 per clade).',sep='\n')
  if(key=='three_clades')caption<-paste(caption,'Saved tree-based representatives: 30 per clade.',sep='\n')
  if(completed_only)caption<-paste(caption,paste(strwrap(paste('Interim comparison. Not yet available:',paste(unname(labels[missing_ids]),collapse=', ')),width=105),collapse='\n'),sep='\n')
  p<-make_plot(key,log_time)+labs(caption=caption)
  export_plot(p,sprintf('%02d_%s%s_%s',match(key,c('species','six_groups','three_clades')),key,if(completed_only)'_completed_only' else '',axis),description=paste(key,axis,'log10Ne;native point estimates;no CI;original interval boundaries and full range',if(completed_only)'interim;missing datasets explicitly listed' else ''))
 }
 if(which_set!='all')next
 xr<-range(source_data$year)
 plots<-lapply(names(sets),function(k)make_plot(k,log_time,common_x=xr))
 # Equalize rendered legend-box heights so panel gutters remain identical even
 # though the species, six-group and clade legends use three,two and one rows.
 measure_file<-tempfile(fileext='.pdf')
 grDevices::pdf(measure_file,width=183/25.4,height=238/25.4,family='Helvetica',useDingbats=FALSE)
 legend_heights<-vapply(plots,function(p){g<-ggplotGrob(p);i<-which(g$layout$name=='guide-box-bottom');grid::convertHeight(sum(g$grobs[[i]]$heights),'pt',valueOnly=TRUE)},numeric(1))
 dev.off();unlink(measure_file)
 plots<-lapply(seq_along(plots),function(i)plots[[i]]+theme(legend.box.margin=margin(b=if(i==length(plots))0 else max(legend_heights)-legend_heights[i])))
 combined<-wrap_plots(plots,ncol=1)+plot_annotation(tag_levels='a',caption='SMC++ point estimates; no confidence intervals. Ne axes are logarithmic.')&theme(plot.tag=element_text(size=10,face='bold'),plot.tag.position=c(0.04,1),plot.caption=element_text(size=7,hjust=0))
 export_plot(combined,paste0('00_all_comparisons_',axis),height_mm=238,multi=TRUE,description='Hierarchical comparison: species, six focal groups, and three full clades; common time extent')
}
write_json(exports,file.path(root,'design/figure_workflow_20261115',paste0('export_manifest_',which_set,'.json')),pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),file.path(root,'design/figure_workflow_20261115',paste0('R_sessionInfo_',which_set,'.txt')))
