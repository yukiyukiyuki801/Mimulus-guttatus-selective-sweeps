#!/usr/bin/env Rscript
# s30 (24 Nov 2026): simplified view of the 11 nasutus-introgression x selection overlap windows,
# restricted to the three groups of interest (user request): South derived, South ancestral, nasutus.
# Left: Relate local tree at the core SNP (s27 trees, same as s29) pruned to South der + South anc + nasutus haplotypes, topology only,
#       tip strips = group and core allele. Right: pies of the nasutus-like core-allele frequency in each group from ORIGINAL called
#       genotypes (s26_overlap_cores.tsv; laciniatus, Coast and other South samples not shown).
suppressPackageStartupMessages({library(ape);library(ggtree);library(ggplot2);library(patchwork);library(ragg)})
R<-'/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113';W<-file.path(R,'work/species_genealogy')
C<-read.delim(file.path(R,'results/s26_overlap_cores.tsv'))
# Optional args (slide-size versions): output suffix, comma-separated window keys chrom_core_pos1, ncol, width, height
args<-commandArgs(TRUE);suffix<-if(length(args)>=1)args[1] else '';ncl<-if(length(args)>=3)as.integer(args[3]) else 3
W_<-if(length(args)>=4)as.numeric(args[4]) else 15;H_<-if(length(args)>=5)as.numeric(args[5]) else 17
if(length(args)>=2){keep_k<-strsplit(args[2],',')[[1]];C<-C[match(keep_k,paste0(C$chrom,'_',C$core_pos1)),]}
Gn<-read.delim(file.path(R,'results/s30_overlap_genes_with_symbols.tsv'),na.strings=c('','NA'))
glab<-function(x){f<-sub('^\\(.*?\\) [A-Z0-9]+ - ','',x$Arabidopsis_function);f<-sub('Arabidopsis protein of unknown function \\((DUF[0-9]+)\\)','\\1 protein',f);f<-ifelse(is.na(f),'',ifelse(nchar(f)>40,paste0(sub(' [^ ]*$','',substr(f,1,40)),'...'),f))
 l<-ifelse(!is.na(x$Arabidopsis_symbol)&!grepl('^AT[0-9]G',x$Arabidopsis_symbol),paste0(x$Arabidopsis_symbol,'-like'),ifelse(f!='',f,ifelse(is.na(x$Arabidopsis_id),'no Arabidopsis hit',x$Arabidopsis_id)))
 paste0(sub('Migut\\.','',x$gene_id),' ',l)}
keep<-c('South der','South anc','nasutus');cols<-c('South der'='#0072B2','South anc'='#56B4E9','nasutus'='#D55E00')
acol<-c('nasutus-like'='black','other'='grey85')
panels<-list()
for(r in seq_len(nrow(C))){k<-paste0(C$chrom[r],'_',C$core_pos1[r])
 tr<-read.tree(text=readLines(file.path(W,paste0(k,'.tree.newick')))[1])
 tp<-read.delim(file.path(W,paste0(k,'.tips.tsv')));tp$label<-as.character(tp$tip)
 if(mean(tp$core_derived[tp$taxon=='nasutus'])<.5) tp$core_derived<-1-tp$core_derived
 tp<-tp[tp$taxon%in%keep,];tr<-keep.tip(tr,intersect(tr$tip.label,tp$label))
 tp$group<-factor(tp$taxon,levels=keep);tp$allele<-factor(ifelse(tp$core_derived==1,'nasutus-like','other'),levels=names(acol))
 sel<-gsub('south_(anc|der):','South \\1 ',gsub(',',', ',C$types[r]))
 pt<-ggtree(tr,branch.length='none',linewidth=.15)%<+%tp[,c('label','group','allele')]+
  geom_tile(data=td_filter(isTip),aes(x=x+2,fill=group),width=2.5,height=1)+
  geom_tile(data=td_filter(isTip),aes(x=x+5,fill=allele),width=2.5,height=1)+
  scale_fill_manual(values=c(cols,acol),breaks=c(keep,names(acol)),labels=c(keep,'nasutus-like core allele','other allele'),name=NULL,drop=FALSE)+
  labs(title=sprintf('%s:%.2f Mb (core %s)',C$chrom[r],C$start0[r]/1e6,format(C$core_pos1[r],big.mark=',')),
       subtitle=paste0(sprintf('selection: %s; fdM %.2f%s',sel,C$f_dM[r],ifelse(C$diagnostic_core[r],'','; no diagnostic SNP')),'\nGenes: ',
   paste(strwrap(paste(glab(Gn[Gn$window==sprintf('%s:%.2f',C$chrom[r],C$start0[r]/1e6),]),collapse='; '),width=round(95*(W_/ncl)/5)),collapse='\n')))+
  theme(plot.title=element_text(size=7.5,face='bold'),plot.subtitle=element_text(size=5.6,lineheight=.95),legend.position='bottom',legend.text=element_text(size=7))
 f<-c(`South der`=C$f_South_der[r],`South anc`=C$f_South_anc[r],nasutus=C$f_nasutus[r])
 pd<-do.call(rbind,lapply(keep,function(g)data.frame(group=factor(g,levels=keep),allele=factor(names(acol),levels=names(acol)),v=c(f[g],1-f[g]))))
 pp<-ggplot(pd,aes(x=1,y=v,fill=allele))+geom_col(width=1,colour='white',linewidth=.2)+coord_polar(theta='y')+
  facet_wrap(~group,ncol=1,strip.position='left')+scale_fill_manual(values=acol,guide='none')+
  geom_text(data=pd[pd$allele=='nasutus-like',],aes(x=1,y=.5,label=sprintf('%.2f',v)),inherit.aes=FALSE,colour='#D55E00',size=2.6,fontface='bold',nudge_x=.75)+
  theme_void()+theme(strip.text.y.left=element_text(size=6.5,angle=0,hjust=1),panel.spacing=unit(1,'pt'))
 panels[[k]]<-pt+pp+plot_layout(widths=c(3.2,1))}
pg<-wrap_plots(panels,ncol=ncl)+plot_layout(guides='collect')&theme(legend.position='bottom')
capt<-gsub('\n',' ',paste0('Nasutus-introgression (top 5% fdM) x selection (P(hard)+P(soft) >= 0.9, SNP-poor removed) windows. Trees: Relate local tree at the core SNP (region +-300 kb phased with Beagle 5.4,',
 ' Porch-polarised), pruned to South derived, South ancestral and nasutus haplotypes;\ntopology only. Pies and numbers: frequency of the nasutus-like core allele (black) from original called genotypes. Genes: all genes overlapping the 50-kb window (Migut v3.1 IDs without prefix); -like = Arabidopsis best-hit symbol, orthology not confirmed. Phasing/genealogy uncertainty not modelled. '));capt<-paste(strwrap(capt,width=round(W_*21)),collapse='\n')
pg<-pg+plot_annotation(caption=capt,theme=theme(plot.caption=element_text(size=6.5,hjust=0)))
t<-file.path(R,'figures',paste0('13_overlap_windows_genealogy_freq_three_groups',suffix));ggsave(paste0(t,'.png'),pg,width=W_,height=H_,device=agg_png,dpi=200,bg='white')
grDevices::pdf(paste0(t,'.pdf'),width=W_,height=H_,family='Helvetica',useDingbats=FALSE,bg='white');print(pg);invisible(dev.off())
