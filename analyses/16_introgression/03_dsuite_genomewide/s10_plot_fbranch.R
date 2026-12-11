#!/usr/bin/env Rscript
# f-branch figure (native Dsuite Fbranch values) with tree topology on rows and columns.
# Rows = every branch of the taxon tree (tips and ancestral branches, Dsuite order); columns = partner taxon (P3).
# White = tested, fb = 0 (p >= 0.01 or sharing attributed to the sister branch); grey = not testable on this tree.
# Values >= 0.02 printed; * = fb also > 0 at Bonferroni p < 0.05/220.
suppressPackageStartupMessages({library(ape);library(ggplot2);library(patchwork);library(svglite);library(ragg)})
R<-'/gpfs/ycga/work/coughlan/ps2327/mimulus/ch4/selection_scans/species_level_introgression_20261113'
O<-file.path(R,'dsuite/out/main')
rd<-function(f){x<-read.delim(f,nrows=22,check.names=FALSE);x$Outgroup<-NULL;x}
F1<-rd(file.path(O,'fbranch_p0.01.txt'));FB<-rd(file.path(O,'fbranch_p0.000227.txt'))
tr<-read.tree(file.path(R,'dsuite/sets/taxon_tree.nwk'));tr<-drop.tip(tr,'Outgroup')
nice<-c(gutN='guttatus North',gutS='guttatus South',gutC='guttatus Coast',nasutus='nasutus',laciniatus='laciniatus',glaucescens='glaucescens',
 corallinus='corallinus',northern_decorus='N. decorus',southern_decorus='S. decorus',tilingii='tilingii',caespitosa='caespitosa',minor='minor')
nt<-Ntip(tr);root<-nt+1
desc<-function(n) if(n<=nt) tr$tip.label[n] else tr$tip.label[sort(unlist(lapply(Descendants(tr,n,'tips'),identity)))]
Descendants<-function(tr,n,type) list(phangorn_free(n))
phangorn_free<-function(n){if(n<=nt) return(n);unlist(lapply(tr$edge[tr$edge[,1]==n,2],phangorn_free))}
# preorder rows: node then children (Dsuite order); depth = number of edges from root
rows<-list();dep<-c();par<-c()
walk<-function(n,d,p){rows[[length(rows)+1]]<<-n;dep[as.character(n)]<<-d;par[as.character(n)]<<-p
 for(ch in tr$edge[tr$edge[,1]==n,2]) walk(ch,d+1,n)}
for(ch in tr$edge[tr$edge[,1]==root,2]) walk(ch,1,root)
rows<-unlist(rows);nr<-length(rows);y<-setNames(nr:1,as.character(rows))
tipset<-function(n) tr$tip.label[phangorn_free(n)]
key<-sapply(rows,function(n) paste(tipset(n),collapse=','))
short<-c(gutN='gutN',gutS='gutS',gutC='gutC',nasutus='nas',laciniatus='lac',glaucescens='glauc',corallinus='coral',northern_decorus='N.dec',southern_decorus='S.dec',tilingii='til',caespitosa='caesp',minor='min')
lab<-sapply(rows,function(n) if(n<=nt) nice[tr$tip.label[n]] else if(length(tipset(n))>7) 'ancestor (decorus + corallinus + guttatus group)' else paste0('ancestor (',paste(short[tipset(n)],collapse=', '),')'))
# row tree segments
seg<-do.call(rbind,lapply(rows,function(n){p<-par[as.character(n)];yp<-if(p==root) nr+1 else y[as.character(p)]
 rbind(data.frame(x=dep[as.character(n)]-1,xend=dep[as.character(n)]-1,yv=yp,yend=y[as.character(n)]),
       data.frame(x=dep[as.character(n)]-1,xend=dep[as.character(n)],yv=y[as.character(n)],yend=y[as.character(n)]))}))
maxd<-max(dep)
lt<-data.frame(y=y,x=dep[as.character(rows)],lab=lab,tip=rows<=nt)
p_tree<-ggplot()+geom_segment(data=seg,aes(x=x,xend=xend,y=yv,yend=yend),linewidth=.45)+
 geom_segment(data=lt[!lt$tip,],aes(x=x,xend=maxd+.3,y=y,yend=y),linetype='dotted',colour='#7A9CC6',linewidth=.35)+
 geom_text(data=lt,aes(x=maxd+.45,y=y,label=lab,fontface=ifelse(tip,'italic','plain')),hjust=0,size=ifelse(lt$tip,2.6,2.2))+
 scale_x_continuous(limits=c(0,maxd+8.2),expand=c(0,0))+scale_y_continuous(limits=c(.5,nr+1),expand=c(0,0))+theme_void()
# heatmap
cols<-tr$tip.label
M<-do.call(rbind,lapply(seq_along(rows),function(i){r1<-F1[F1$branch_descendants==key[i],];r2<-FB[FB$branch_descendants==key[i],]
 data.frame(y=y[i],col=factor(cols,levels=cols),fb=as.numeric(r1[1,cols]),fbB=as.numeric(r2[1,cols]))}))
M$txt<-ifelse(is.na(M$fb),'',ifelse(M$fb==0,'0',paste0(ifelse(M$fb<.005,'<0.01',sprintf('%.2f',M$fb)),ifelse(!is.na(M$fbB)&M$fbB>0,'*',''))))
p_heat<-ggplot(M,aes(col,y))+geom_tile(aes(fill=fb),colour='#BDBDBD',linewidth=.3)+
 geom_text(aes(label=txt,colour=fb>.2),size=2.0,show.legend=FALSE)+scale_colour_manual(values=c(`FALSE`='#222222',`TRUE`='white'),na.value='#222222')+
 scale_fill_gradientn(colours=c('#FFFFFF','#FDE0C5','#F59E72','#D7472F','#7F0000'),limits=c(0,.4),na.value='#D9D9D9',name=expression(f[b]))+
 scale_y_continuous(limits=c(.5,nr+1),expand=c(0,0))+scale_x_discrete(labels=nice[cols],position='top')+
 theme_minimal(base_size=8)+theme(axis.title=element_blank(),axis.text.y=element_blank(),axis.text.x=element_blank(),panel.grid=element_blank(),
 legend.key.height=unit(14,'mm'),legend.key.width=unit(3,'mm'))
# column tree on top (cladogram, tips at heatmap columns)
xp<-setNames(seq_along(cols),cols)
cx<-function(n) if(n<=nt) xp[tr$tip.label[n]] else mean(range(sapply(tr$edge[tr$edge[,1]==n,2],cx)))
dd<-c(setNames(0,root));for(i in seq_len(nrow(tr$edge))) NULL
nd<-function(n) if(n==root) 0 else dep[as.character(n)]
cs<-do.call(rbind,lapply(c(root,rows[rows>nt]),function(n){ch<-tr$edge[tr$edge[,1]==n,2];xs<-sapply(ch,cx)
 rbind(data.frame(x=min(xs),xend=max(xs),yv=-nd(n),yend=-nd(n)),
       do.call(rbind,lapply(seq_along(ch),function(k) data.frame(x=xs[k],xend=xs[k],yv=-nd(n),yend=-(if(ch[k]<=nt) maxd+.2 else nd(ch[k]))))))}))
p_top<-ggplot()+geom_segment(data=cs,aes(x=x,xend=xend,y=yv,yend=yend),linewidth=.45)+
 geom_text(data=data.frame(x=xp,lab=nice[cols]),aes(x=x,y=-maxd-.45,label=lab),angle=55,hjust=1,vjust=1,size=2.55,fontface='italic')+
 scale_x_continuous(limits=c(.5,length(cols)+.5),expand=c(0,0))+scale_y_continuous(limits=c(-maxd-3.4,.3),expand=c(0,0))+theme_void()
des<-'#B\nAC'
p<-p_top+p_tree+p_heat+plot_layout(design=c(area(1,2,1,2),area(2,1,2,1),area(2,2,2,2)),widths=c(1.05,1.25),heights=c(.42,1))+
 plot_annotation(caption=paste0('f-branch (native Dsuite Fbranch, p < 0.01). Rows: branches of the taxon tree (tips and ancestral branches); columns: partner taxon.\n',
 '0 = tested, fb = 0 (not significant, or sharing assigned to the sister branch). Grey = not testable on this tree (partner inside the branch\'s own clade or its sister).\n',
 'All tested values shown (0 = no significant excess); * = also significant at Bonferroni p < 0.05/220. Porch (M. glabratus) outgroup. Batch-control D <= 0.009.\nAbbreviations in ancestral rows: til tilingii, caesp caespitosa, min minor, N./S.dec decorus, coral corallinus, glauc glaucescens, nas nasutus, lac laciniatus.'),
 theme=theme(plot.caption=element_text(size=6.3,hjust=0)))
t<-file.path(R,'figures','03_fbranch_tree_dsuite');w<-8.6;h<-7.6
grDevices::pdf(paste0(t,'.pdf'),width=w,height=h,family='Helvetica',useDingbats=FALSE,bg='white');print(p);invisible(dev.off())
svglite::svglite(paste0(t,'.svg'),width=w,height=h,bg='white');print(p);invisible(dev.off())
ggsave(paste0(t,'.png'),p,width=w,height=h,device=agg_png,dpi=300,bg='white')
