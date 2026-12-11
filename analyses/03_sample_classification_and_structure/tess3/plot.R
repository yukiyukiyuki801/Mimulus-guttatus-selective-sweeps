#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(sf);library(ggplot2);library(patchwork);library(scatterpie);library(svglite);library(ragg);library(rnaturalearth);library(jsonlite)})
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(args[1]);fast_only<-length(args)>1&&args[2]=='--fast-only'
.libPaths(c(file.path(root,'software/R_library'),.libPaths()))
source('/path/to/figure_qa_helpers/scripts/panel_alignment.R')
#coord_sf panels have expanded names in this installed ggplot2/patchwork version.
#Keep the exact rendered gtable rows; only extend the audit row-name recognizer.
.nature_alignment_panel_rows<-function(grob){
  nm<-grob$layout$name
  keep<-grepl('^panel(?:-[0-9]+)?$',nm,perl=TRUE)|grepl('^panel; panel, .*-[0-9]+$',nm)
  rows<-grob$layout[keep,,drop=FALSE]
  stopifnot(nrow(rows)>=2)
  rows[order(rows$t,rows$l),,drop=FALSE]
}
source(file.path(root,'software/map_panel_alignment.R'))
projection<-'+proj=aea +lat_1=20 +lat_2=60 +lat_0=40 +lon_0=-130 +datum=WGS84 +units=m +no_defs'
pal<-c(C01='#D95F5F',C02='#1F78B4',C03='#E69F00');labels<-c(C01='Component 1',C02='Component 2',C03='Component 3')
meta<-read.delim(file.path(root,'inputs/samples_in_genotype_order.tsv'),check.names=FALSE)
fast<-read.delim(file.path(root,'inputs/fastmixture_K3_accepted662_current_plot_colors.tsv'),check.names=FALSE)
stopifnot(identical(meta$IID,fast$IID))
location_means<-function(q,name){
  stopifnot(identical(meta$IID,q$IID));d<-cbind(meta,q[,c('C01','C02','C03')]);d$site<-paste(d$Long,d$Lat,sep=':')
  splitd<-split(d,d$site)
  loc<-do.call(rbind,lapply(splitd,function(z)data.frame(Long=z$Long[1],Lat=z$Lat[1],n_individuals=nrow(z),PopCode=paste(sort(unique(z$PopCode)),collapse=';'),
    C01=mean(z$C01),C02=mean(z$C02),C03=mean(z$C03))))
  rownames(loc)<-NULL;stopifnot(nrow(loc)==281,max(abs(rowSums(loc[,c('C01','C02','C03')])-1))<1e-6)
  points<-st_as_sf(loc,coords=c('Long','Lat'),crs=4326,remove=FALSE);xy<-st_coordinates(st_transform(points,projection));loc$x<-xy[,1];loc$y<-xy[,2]
  loc$dominant_component<-factor(c('C01','C02','C03')[max.col(as.matrix(loc[,c('C01','C02','C03')]),ties.method='first')],levels=names(pal))
  write.table(loc,file.path(root,'results',paste0(name,'_sampling_location_means.tsv')),sep='\t',quote=FALSE,row.names=FALSE);loc
}
lf<-location_means(fast,'fastmixture_K3')
world<-rnaturalearth::ne_countries(scale=110,returnclass='sf');world<-world[world$continent=='North America',]
world<-st_make_valid(st_transform(world,projection));xlim<-range(lf$x)+c(-140000,140000);ylim<-range(lf$y)+c(-140000,140000)
#Pre-clip source geometry as well as the display viewport. This keeps native
#vector paths inside the map panel and makes PDF geometry audits interpretable.
map_box<-st_as_sfc(st_bbox(c(xmin=xlim[1],ymin=ylim[1],xmax=xlim[2],ymax=ylim[2]),crs=st_crs(projection)))
world<-suppressWarnings(st_intersection(world,map_box))
theme_set(theme_classic(base_size=8,base_family='Helvetica')+theme(axis.text=element_text(size=7),axis.title=element_text(size=8),
  plot.background=element_rect(fill='white',colour=NA),panel.background=element_rect(fill='white',colour=NA),
  plot.title=element_text(size=9,face='bold'),plot.subtitle=element_text(size=7),plot.caption=element_text(size=7,hjust=0),
  legend.title=element_blank(),legend.text=element_text(size=7),legend.key.width=unit(3,'mm'),legend.key.height=unit(3,'mm'),legend.spacing.x=unit(2,'mm'),plot.margin=margin(6,7,6,6)))
axes<-function(p)p+coord_sf(crs=st_crs(projection),xlim=xlim,ylim=ylim,expand=FALSE)+labs(x='Longitude',y='Latitude')
pies<-function(loc,title){
  axes(ggplot()+geom_sf(data=world,fill='grey96',colour='grey65',linewidth=.25)+
    geom_scatterpie(data=loc,aes(x=x,y=y,r=30000),cols=names(pal),colour='grey25',linewidth=.12)+
    scale_fill_manual(values=pal,labels=labels,drop=FALSE)+labs(title=title,subtitle='Mean ancestry at 281 sampling coordinates'))
}
export<-function(p,name,width_mm=183,height_mm=145){
  stem<-file.path(root,'figures',name);w<-width_mm/25.4;h<-height_mm/25.4
  if(inherits(p,'patchwork'))require_patchwork_panel_alignment(p,manifest_path=paste0(stem,'.alignment-layout.json'),report_path=paste0(stem,'.alignment.json'),
    overlay_svg=paste0(stem,'.alignment.svg'),width_in=w,height_in=h,tolerance_pt=1.5,gutter_tolerance_pt=1.5,strict=TRUE,
    audit_script='/path/to/figure_qa_helpers/scripts/audit_panel_alignment.py',
    python=file.path(dirname(dirname(root)),'tools/discoal_report_env/bin/python'))
  cairo_pdf(paste0(stem,'.pdf'),width=w,height=h,family='Helvetica');print(p);dev.off()
  svglite::svglite(paste0(stem,'.svg'),width=w,height=h);print(p);dev.off()
  ggsave(paste0(stem,'.png'),p,width=w,height=h,device=agg_png,dpi=300)
  ggsave(paste0(stem,'.tiff'),p,width=w,height=h,device=agg_tiff,dpi=600,compression='lzw')
}
p<-pies(lf,'Fastmixture K = 3')+labs(caption='662 accepted samples; five known contaminants excluded.\nPies show location means; equal size does not encode sample count.')+theme(legend.position='bottom')
export(p,'01_fastmixture_K3_sampling_map',120,145)
if(fast_only)quit(save='no')
tess<-read.delim(file.path(root,'results/TESS3_K3_individual_ancestry_aligned.tsv'),check.names=FALSE);lt<-location_means(tess,'TESS3_K3')
p<-(pies(lf,'A  Fastmixture K = 3')|pies(lt,'B  TESS3 K = 3'))+plot_layout(guides='collect')+
  plot_annotation(caption='Same 662 accepted individuals and 120,365 SNPs. Pies show location means; equal size does not encode sample count.\nTESS3 includes spatial regularization. Fastmixture uses the existing 667-sample fit, displayed for the 662 accepted samples.') & theme(legend.position='bottom')
export(p,'02_TESS3_fastmixture_K3_sampling_comparison',183,120)

#Descriptive surfaces use the author interpolator; they are not inferred range
#boundaries and do not alter any sampled ancestry estimate.
suppressPackageStartupMessages(library(tess3r))
basepoints<-st_as_sf(lf,coords=c('x','y'),crs=projection,remove=FALSE)
hull<-st_convex_hull(st_union(basepoints));land<-st_union(world)
step<-25000
grid<-expand.grid(x=seq(xlim[1],xlim[2],by=step),y=seq(ylim[1],ylim[2],by=step))
gp<-st_as_sf(grid,coords=c('x','y'),crs=projection,remove=FALSE)
keep<-lengths(st_intersects(gp,hull))>0&lengths(st_intersects(gp,land))>0;grid<-grid[keep,]
surface<-function(loc,name,title){
  model<-FieldsTpsModel();pred<-matrix(0,nrow(grid),3);interp_warnings<-character()
  for(j in 1:3){fit<-withCallingHandlers(model(as.matrix(loc[,c('x','y')])/1000,loc[[names(pal)[j]]]),
    warning=function(w){interp_warnings<<-c(interp_warnings,paste(names(pal)[j],conditionMessage(w)))})
    pred[,j]<-as.numeric(predict(fit,as.matrix(grid[,c('x','y')])/1000))}
  raw<-pred;pred[pred<0]<-0;pred[pred>1]<-1;pred<-pred/rowSums(pred)
  stopifnot(all(is.finite(pred)),max(abs(rowSums(pred)-1))<1e-6)
  rgb_basis<-t(col2rgb(pal))/255;mix<-pred%*%rgb_basis;cols<-rgb(mix[,1],mix[,2],mix[,3]);z<-cbind(grid,setNames(as.data.frame(pred),names(pal)))
  z$color<-cols;write.table(z,file.path(root,'results',paste0(name,'_descriptive_surface_grid.tsv')),sep='\t',quote=FALSE,row.names=FALSE)
  write_json(list(grid_points=nrow(grid),grid_resolution_m=step,author_interpolator='FieldsTpsModel/GCV',outside_sampling_hull_and_land_excluded=TRUE,
    predicted_values_outside_0_1_before_color_clip=sum(raw<0|raw>1),clip_and_renormalize_for_display_only=TRUE,
    interpolation_warnings=interp_warnings),file.path(root,'results',paste0(name,'_interpolation_diagnostics.json')),auto_unbox=TRUE,pretty=TRUE)
  axes(ggplot()+geom_sf(data=world,fill='grey96',colour='grey65',linewidth=.25)+
    geom_tile(data=z,aes(x=x,y=y,fill=color),width=step,height=step)+scale_fill_identity()+
    geom_point(data=loc,aes(x=x,y=y,colour=dominant_component),size=.6)+
    scale_colour_manual(values=pal,labels=labels,drop=FALSE)+labs(title=title,subtitle='Descriptive interpolation; points are sampled locations'))
}
ss<-(surface(lf,'fastmixture_K3','A  Fastmixture K = 3')|surface(lt,'TESS3_K3','B  TESS3 K = 3'))+plot_layout(guides='collect')+
  plot_annotation(caption='Thin-plate interpolation is limited to land within the sampling convex hull. Grey areas have no displayed interpolation.\nMixed colours represent interpolated ancestry; point colours show dominant ancestry at sampled sites. Surfaces are not species-range boundaries.') & theme(legend.position='bottom')
export(ss,'03_K3_descriptive_spatial_surfaces',183,120)
capture.output(sessionInfo(),file=file.path(root,'results/R_sessionInfo.txt'))
