#!/usr/bin/env Rscript
# , 25 Nov 2026: six one-population moments Ne(t) histories used for diPloSHIC training (discoal); log time and log Ne.
suppressPackageStartupMessages({library(ggplot2);library(ragg)})
R<-'/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/diploshic_single_cnn_s001_20261101/figures'
d<-read.delim(file.path(R,'diploshic_training_demographies_six_groups.tsv'))
lab<-c(north_anc_node672='North anc',north_der_node968='North der',south_anc_node1145_noSCH='South anc',south_der_node1194='South der',coast_anc_node997='Coast anc',coast_der_node1057='Coast der')
cc<-c(North='#0072B2',South='#D55E00',Coast='#009E73')
st<-do.call(rbind,lapply(split(d,d$group),function(x){x<-x[order(x$epoch),];t<-c(pmax(x$start_generations_ago,1),1e6)
 data.frame(group=x$group[1],x=as.vector(rbind(t[-length(t)],t[-1])),y=rep(x$diploid_Ne,each=2))}))
st$g<-factor(lab[st$group],levels=lab);st$clade<-factor(sub(' .*','',st$g),levels=names(cc));st$stage<-ifelse(grepl('anc',st$g),'ancestral','derived')
p<-ggplot(st,aes(x,y,colour=clade,linetype=stage,group=g))+geom_line(linewidth=.9)+scale_x_log10(breaks=10^(0:6),labels=c('1','10','100','1k','10k','100k','1M'))+
 scale_y_log10(breaks=10^(2:7),labels=c('100','1k','10k','100k','1M','10M'))+scale_colour_manual(values=cc,name='Clade')+scale_linetype_manual(values=c(ancestral='solid',derived='22'),name='Group')+
 labs(x='Generations ago (1 generation = 1 year)',y='Diploid Ne',title='diPloSHIC training demographies (one-population moments fits, used in discoal)')+
 theme_classic(base_size=12)+theme(legend.key.width=unit(1.4,'cm'),plot.title=element_text(size=12,face='bold'))
ggsave(file.path(R,'diploshic_training_demographies_six_groups.png'),p,width=10,height=5,dpi=250,device=agg_png,bg='white')
grDevices::pdf(file.path(R,'diploshic_training_demographies_six_groups.pdf'),width=10,height=5,family='Helvetica',useDingbats=FALSE);print(p);invisible(dev.off())
