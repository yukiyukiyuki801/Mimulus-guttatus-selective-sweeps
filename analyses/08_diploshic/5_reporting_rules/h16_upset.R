#!/usr/bin/env Rscript
# H16 UpSet plots: exact six-group membership patterns of diPloSHIC selected windows under current rules
# (SNP-poor removed in all six groups; P(hard)+P(soft) >= cutoff; hard/soft by the 3-fold rule). Every nonempty pattern is shown
# (no top-N truncation). Bars coloured by the number of clades in the pattern. Arg: cutoff (0.9 default, or 0.7).
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(ragg)})
args<-commandArgs(TRUE);cut<-if(length(args))as.numeric(args[1]) else 0.9
W<-'/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/hardsoft_colonization_hypotheses_20261112'
X<-read.delim(file.path(W,'results/H16_six_group_patterns.tsv'),colClasses=c(pattern='character'));X<-X[X$cutoff==cut,]
lv<-c('North anc','North der','South anc','South der','Coast anc','Coast der');ccol<-c('North'='#0072B2','South'='#D55E00','Coast'='#009E73')
kcol<-c('1 group'='grey55','1 clade (anc + der)'='#7570b3','2 clades'='#e6ab02','3 clades'='#d95f02')
one<-function(set,title,leg=TRUE){x<-X[X$set==set,];x<-x[order(-x$windows,x$n_groups),];x$id<-factor(seq_len(nrow(x)))
 x$cl<-sapply(x$pattern,function(p){g<-lv[strsplit(p,'')[[1]]=='1'];nc<-length(unique(sub(' .*','',g)))
  if(length(g)==1)'1 group' else if(nc==1)'1 clade (anc + der)' else paste(nc,'clades')});x$cl<-factor(x$cl,levels=names(kcol))
 m<-do.call(rbind,lapply(seq_len(nrow(x)),function(i)data.frame(id=x$id[i],group=factor(lv,levels=rev(lv)),on=strsplit(x$pattern[i],'')[[1]]=='1')))
 sz<-data.frame(group=factor(lv,levels=rev(lv)),n=sapply(seq_along(lv),function(j)sum(x$windows[substr(x$pattern,j,j)=='1'])))
 top<-ggplot(x,aes(id,windows,fill=cl))+geom_col(width=.75,show.legend=leg)+geom_text(aes(label=windows),vjust=-.3,size=2.2)+
  scale_fill_manual(values=kcol,name='Pattern spans',drop=FALSE)+scale_y_continuous(expand=expansion(c(0,.12)))+
  labs(x=NULL,y='Windows',title=title)+theme_classic(base_size=8)+theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),plot.title=element_text(face='bold',size=9))
 lines<-do.call(rbind,lapply(split(m[m$on,],m$id[m$on]),function(d)if(nrow(d)>1)data.frame(id=d$id[1],lo=min(as.integer(d$group)),hi=max(as.integer(d$group))) else NULL))
 dots<-ggplot(m,aes(id,group))+geom_point(aes(colour=on),size=1.9)+scale_colour_manual(values=c('TRUE'='black','FALSE'='grey88'),guide='none')+
  {if(!is.null(lines))geom_segment(data=lines,aes(x=id,xend=id,y=lo,yend=hi),inherit.aes=FALSE,linewidth=.5)}+
  labs(x=NULL,y=NULL)+theme_minimal(base_size=8)+theme(axis.text.x=element_blank(),panel.grid=element_blank(),
  axis.text.y=element_text(colour=ccol[sub(' .*','',rev(lv))]))
 left<-ggplot(sz,aes(n,group))+geom_col(fill='grey40',width=.7)+geom_text(aes(label=n),hjust=1.1,size=2.2,colour='black')+scale_x_reverse(expand=expansion(c(.25,0)))+
  labs(x='Selected\nwindows',y=NULL)+theme_classic(base_size=7)+theme(axis.text.y=element_blank(),axis.ticks.y=element_blank())
 (plot_spacer()+top+left+dots)+plot_layout(ncol=2,widths=c(1,6),heights=c(2.2,1))}
p<-one('any',sprintf('A  Hard + soft (any type, incl. ambiguous): P(hard)+P(soft) >= %.1f',cut))/one('hard','B  Hard (P(hard) >= 3 P(soft))',FALSE)/one('soft','C  Soft (P(soft) >= 3 P(hard))',FALSE)+
 plot_layout(guides='collect')&theme(legend.position='bottom')
p<-p+plot_annotation(caption=paste0('Exact membership patterns of diPloSHIC 50-kb selected windows among the six groups; universe = 4,365 targets passing the SNP-poor filter (>= 200 SNPs, >= 30% callable) in all six groups. ',
 'All nonempty patterns shown.\nLeft bars: total selected windows per group (within this universe). Hard/soft subsets exclude ambiguous windows, so a window can be in A but in neither B nor C. Overlap of windows does not show that the same allele was selected. '),
 theme=theme(plot.caption=element_text(size=6,hjust=0)))
t<-file.path(W,'figures',sprintf('H16_upset_six_groups_support%s',sub('\\.','',sprintf('%.1f',cut))));ggsave(paste0(t,'.png'),p,width=12,height=13,device=agg_png,dpi=220,bg='white')
grDevices::pdf(paste0(t,'.pdf'),width=12,height=13,family='Helvetica',useDingbats=FALSE,bg='white');print(p);invisible(dev.off())
# Slide-size single-set versions (25 Nov 2026)
for(k in list(c('any','Hard + soft (any type)','any'),c('hard','Hard (3-fold rule)','hard'),c('soft','Soft (3-fold rule)','soft'))){
 q<-one(k[1],sprintf('%s: P(hard)+P(soft) >= %.1f, SNP-poor windows removed',k[2],cut))&theme(legend.position='bottom')
 tt<-paste0(t,'_',k[3]);ggsave(paste0(tt,'.png'),q,width=13,height=5.6,device=agg_png,dpi=220,bg='white')}
