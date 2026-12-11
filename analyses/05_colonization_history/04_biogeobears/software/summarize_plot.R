#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(BioGeoBEARS);library(ape);library(sf);library(jsonlite)})
base <- normalizePath(Sys.getenv("CH4_BASE_DIR","."),mustWork=TRUE)
out <- Sys.getenv("BIOGEO_RUN_DIR",file.path(base,"herodotools/biogeobears_23tips_AD_single_region_20261027"))
fig <- file.path(out,"figures");dir.create(fig,recursive=TRUE,showWarnings=FALSE)
max_range <- if(file.exists(file.path(out,"inputs/max_range_size.txt"))) as.integer(readLines(file.path(out,"inputs/max_range_size.txt"),n=1)) else 2L
stopifnot(max_range %in% c(1L,2L))
qa <- file.path(fig,"qa");dir.create(qa,showWarnings=FALSE)
models <- c("DEC","DECJ","DIVALIKE","DIVALIKEJ","BAYAREALIKE","BAYAREALIKEJ")
files <- list.files(file.path(out,"runs"),pattern="^summary.tsv$",recursive=TRUE,full.names=TRUE)
fail_files <- list.files(file.path(out,"runs"),pattern="^failure.tsv$",recursive=TRUE,full.names=TRUE)
stopifnot(length(files)+length(fail_files)==18L,length(files)>0L)
x <- do.call(rbind,lapply(files,read.delim))
stopifnot(all(is.finite(x$log_likelihood)),all(x$log_likelihood > -1e40))
models <- intersect(models,unique(x$model))
wt <- function(x,n) write.table(x,file.path(out,n),sep="\t",quote=FALSE,row.names=FALSE)
wt(x,"all_optimization_starts.tsv")
best <- do.call(rbind,lapply(models,function(m) {
 z <- x[x$model==m,];b <- z[which.max(z$log_likelihood),]
 b$starts_within_0d01_logLik <- sum(max(z$log_likelihood)-z$log_likelihood<=.01)
 b$logLik_start_range <- diff(range(z$log_likelihood));b
}))
best$AIC <- -2*best$log_likelihood+2*best$n_parameters
best$AICc <- best$AIC+2*best$n_parameters*(best$n_parameters+1)/(best$n_tips-best$n_parameters-1)
best$delta_AIC <- best$AIC-min(best$AIC);best$delta_AICc <- best$AICc-min(best$AICc)
best$AIC_weight <- exp(-best$delta_AIC/2)/sum(exp(-best$delta_AIC/2))
best$AICc_weight <- exp(-best$delta_AICc/2)/sum(exp(-best$delta_AICc/2))
best <- best[order(best$AICc),];wt(best,"model_comparison.tsv")
selected <- best$model[1];writeLines(selected,file.path(out,"selected_model.txt"))
tr <- read.tree(file.path(out,"inputs/tree.nwk"))
stopifnot(Ntip(tr)==22L,is.ultrametric(tr),is.binary(tr))
tree_height <- max(node.depth.edgelength(tr))
plottr <- tr; plottr$edge.length <- plottr$edge.length/tree_height
node_ages <- read.delim(file.path(dirname(out),"design/dated_node_mapping.tsv"))
node_ages$node <- match(node_ages$node_label,c(tr$tip.label,tr$node.label))
stopifnot(!anyNA(node_ages$node),nrow(node_ages)==43L)
wt(node_ages,"dated_node_ages.tsv")
clade_cols <- c(N="#1F78B4",S="#D95F5F",C="#2CA25F")
obs <- as.matrix(read.delim(file.path(out,"inputs/tip_ranges.tsv"),row.names=1,check.names=FALSE))
storage.mode(obs) <- "numeric"
areas <- colnames(obs)
four_regions <- file.exists(file.path(out,"inputs/four_evoregions.txt"))
stopifnot(four_regions)
all_area_cols <- if(four_regions) c(A="#E16A86",B="#909800",C="#00AD9A",D="#9183E6") else setNames(hcl.colors(8,"Dark 3"),LETTERS[1:8])
if(four_regions) stopifnot(identical(areas,c("A","B","C","D")))
area_cols <- all_area_cols[areas]
stopifnot(all(rowSums(obs)<=2L),setequal(rownames(obs),tr$tip.label))
single_tip <- file.exists(file.path(out,"inputs/coding_mode.txt"))
if(single_tip) stopifnot(all(rowSums(obs)==1L))
states <- list(integer(0));for(k in seq_len(max_range)) states <- c(states,combn(seq_along(areas),k,simplify=FALSE))
codes <- vapply(states,function(s) if(!length(s)) "null" else paste(areas[s],collapse="+"),character(1))
state_cols <- vapply(states,function(s) {
 if(!length(s)) return("#333333")
 z <- col2rgb(area_cols[s]);rgb(rowMeans(z)[1],rowMeans(z)[2],rowMeans(z)[3],maxColorValue=255)
},character(1))
wt(data.frame(state_index=seq_along(states),state=codes,n_areas=lengths(states),color=state_cols),"range_state_color_key.tsv")
get_prob <- function(res) {
 p <- as.matrix(res$ML_marginal_prob_each_state_at_branch_top_AT_node)
 stopifnot(nrow(p)==Ntip(tr)+tr$Nnode,ncol(p)==length(states),all(is.finite(p)),all(p>=-1e-8),max(abs(rowSums(p)-1))<1e-5)
 # Verify package state order rather than assuming an arbitrary column order.
 s <- res$inputs$states_list
 if(!is.null(s)) {
  s <- lapply(s,function(z) if(!length(z)||all(is.na(z))) integer(0) else as.integer(z)+1L)
  got <- vapply(s,function(z) if(!length(z)) "null" else paste(areas[z],collapse="+"),character(1))
  stopifnot(setequal(got,codes));p <- p[,match(codes,got),drop=FALSE]
 }
 colnames(p) <- codes;p
}
allprob <- list();allmodal <- list()
for(m in models) {
 start <- best$start[best$model==m]
 res <- readRDS(file.path(out,"runs",m,paste0("start",start),"result.rds"))
 p <- get_prob(res);allprob[[m]] <- p
 labels <- c(tr$tip.label,tr$node.label)
 d <- data.frame(model=m,node=rep(seq_len(nrow(p)),ncol(p)),node_label=rep(labels,ncol(p)),
   state=rep(codes,each=nrow(p)),probability=as.vector(p))
 wt(d,paste0(m,"_node_range_probabilities.tsv"))
 modal <- max.col(p,ties.method="first")
 allmodal[[m]] <- data.frame(model=m,node=seq_len(nrow(p)),node_label=labels,
  modal_range=codes[modal],modal_probability=p[cbind(seq_len(nrow(p)),modal)],node_type=ifelse(seq_len(nrow(p))<=Ntip(tr),"tip","internal"))
}
wt(do.call(rbind,allmodal),"all_models_modal_node_ranges.tsv")
# Map the existing locality-derived regions; no ENM occupancy or invented boundaries.
cells <- read.delim(file.path(out,if(four_regions) "inputs/region_cells.tsv" else "inputs/locality_regions.tsv"))
stopifnot(all(areas %in% unique(cells$evoregion)),!anyNA(cells$Long),!anyNA(cells$Lat))
map_cols <- all_area_cols[cells$evoregion]
map_cols[!cells$evoregion %in% areas] <- "#999999"
sf_use_s2(FALSE)
raw_world <- st_transform(st_as_sf(maps::map("world",fill=TRUE,plot=FALSE)),4326)
bb <- st_bbox(c(xmin=min(cells$Long)-4,ymin=min(cells$Lat)-3,xmax=max(cells$Long)+4,ymax=max(cells$Lat)+3),crs=st_crs(4326))
world <- suppressWarnings(st_transform(st_crop(raw_world,bb),5070))
if(four_regions) {
 polygons <- lapply(seq_len(nrow(cells)),function(i) {
  x <- cells$Long[i];y <- cells$Lat[i]
  st_polygon(list(matrix(c(x-.25,y-.25,x+.25,y-.25,x+.25,y+.25,x-.25,y+.25,x-.25,y-.25),ncol=2,byrow=TRUE)))
 })
 zones <- st_transform(st_sf(cells,geometry=st_sfc(polygons,crs=4326)),5070)
} else zones <- st_transform(st_as_sf(cells,coords=c("Long","Lat"),crs=4326),5070)
mapbb <- st_bbox(zones)
coords <- st_coordinates(st_transform(st_as_sf(cells,coords=c("Long","Lat"),crs=4326),5070))
saveRDS(list(cells=cells,projected_bbox=mapbb,projection="EPSG:5070"),file.path(out,"map_source_data.rds"))
manifest <- NULL
measure_panel <- function(id) {
 f <- par("fig");p <- par("plt");w <- dev.size("in")[1]*72;h <- dev.size("in")[2]*72
 list(id=id,bbox_pt=c((f[1]+p[1]*diff(f[1:2]))*w,(f[3]+p[3]*diff(f[3:4]))*h,
 (f[1]+p[2]*diff(f[1:2]))*w,(f[3]+p[4]*diff(f[3:4]))*h))
}
draw <- function(m,measure=FALSE) {
 p <- allprob[[m]];nt <- Ntip(tr);inn <- (nt+1):(nt+tr$Nnode)
 modal <- max.col(p,ties.method="first")
 par(family="Helvetica",ps=10)
 par(fig=c(0,.65,.18,1),mar=c(4,1.0,2.3,1),new=FALSE)
 plot(plottr,show.tip.label=FALSE,no.margin=FALSE,x.lim=c(-.04,1.52),y.lim=c(-1.8,nt+1),
  xaxs="i",yaxs="i",edge.color=state_cols[modal[tr$edge[,1]]],edge.width=1.4)
 pp <- get("last_plot.phylo",envir=.PlotPhyloEnv)
 nodelabels(node=inn,pie=p[inn,,drop=FALSE],piecol=state_cols,cex=.58,frame="none")
 # Five major ages are annotated to keep the pies legible. Every node's age
 # and dating interval is also exported; pie uncertainty conditions on this tree.
 for(param in c("t_n136","t_n137","t_n138","t_n168","t_n184")) {
  k <- match(param,c(tr$tip.label,tr$node.label));stopifnot(!is.na(k))
  nx <- pp$xx[k];ny <- pp$yy[k]
  dy <- if(param %in% c("t_n136","t_n184")) -.63 else .63
  tx <- nx+.018;ty <- ny+dy
  segments(nx,ny,tx,ty-sign(dy)*.18,col="grey45",lwd=.45)
  text(tx,ty,sprintf("%.3f",tree_height*(1-nx)),adj=c(0,.5),cex=.62,col="black")
 }
 for(i in seq_len(nt)) {
  y <- pp$yy[i];present <- which(obs[tr$tip.label[i],areas]>0)
  for(j in seq_along(present)) rect(1.028+(j-1)*.025,y-.17,1.028+j*.025,y+.17,
    col=area_cols[present[j]],border="white",lwd=.4)
  text(1.093,y,tr$tip.label[i],adj=c(0,.5),cex=.85,col=clade_cols[substr(tr$tip.label[i],1,1)],font=2)
 }
 text(-.04,nt+.7,"a",font=2,adj=c(0,.5),cex=1.1)
 text(.05,nt+.7,paste0(gsub("J$","+J",m),"; one region per tip; ancestral max = ",max_range),adj=c(0,.5),cex=.95)
 age_ticks <- seq(0,1,.25)
 axis(1,at=1-age_ticks/tree_height,labels=formatC(age_ticks,format="f",digits=2),cex.axis=.8)
 mtext("Time before present (million years)",side=1,line=2.3,cex=.85)
 shown <- which(lengths(states)==1L | (lengths(states)==2L & apply(p[inn,,drop=FALSE],2,max)>=.01))
 text(-.03,-.55,"Pies: range probabilities; branches: modal range",adj=0,cex=.78)
 text(-.03,-1.35,"Tip boxes: assigned region; tip name colors: clades",adj=0,cex=.78)
 lp <- measure_panel("tree")
 par(fig=c(.65,1,.18,1),mar=c(4,1,2.3,1),new=TRUE)
 # Expand projected limits to fit this device rectangle without distorting geography.
 xr <- as.numeric(mapbb[c("xmin","xmax")]);yr <- as.numeric(mapbb[c("ymin","ymax")]);pin <- par("pin")
 xc <- mean(xr);yc <- mean(yr);dx <- diff(xr)*1.12;dy <- diff(yr)*1.12
 if(dx/dy<pin[1]/pin[2]) dx <- dy*pin[1]/pin[2] else dy <- dx*pin[2]/pin[1]
 plot(NA,xlim=xc+c(-1,1)*dx/2,ylim=yc+c(-1,1)*dy/2,xaxs="i",yaxs="i",axes=FALSE,xlab="",ylab="")
 plot(st_geometry(world),col="grey95",border="grey65",lwd=.4,add=TRUE)
 if(four_regions) plot(st_geometry(zones),col=map_cols,border=NA,add=TRUE) else
  plot(st_geometry(zones),bg=map_cols,col="white",pch=21,cex=.65,lwd=.25,add=TRUE)
 plot(st_geometry(world),col=NA,border="grey45",lwd=.45,add=TRUE)
 box(col="grey60",lwd=.6)
 u <- par("usr")
 text(u[1]+.025*diff(u[1:2]),u[4]-.025*diff(u[3:4]),"b",font=2,adj=c(0,1),cex=1.1)
 map_legend <- paste("Region",areas);map_legend_cols <- area_cols
 if(any(!cells$evoregion %in% areas)) {
  map_legend <- c(map_legend,"Other locality cluster");map_legend_cols <- c(map_legend_cols,"#999999")
 }
 legend("bottomleft",legend=map_legend,fill=map_legend_cols,border="white",bty="n",cex=.78,inset=.02,ncol=2)
 mtext(if(four_regions) "Original four evoregions (0.5-degree cells)" else "Sampled localities colored by region",side=1,line=2.3,cex=.8)
 mp <- measure_panel("map")
 if(measure) manifest <<- list(schema_version=1,backend="r-base",figure=list(width_pt=dev.size("in")[1]*72,height_pt=dev.size("in")[2]*72),
  panels=list(lp,mp),row_groups=list(c("tree","map")),exemptions=list(list(checks=list("panel-width"),panels=c("tree","map"),reason="Tree is primary evidence; map is geographic key with intentionally narrower width")))
 # Integrated key: every possible range color, including mixed colors, plus
 # the separate three-clade palette used for tip names.
 par(fig=c(0,1,0,.18),mar=c(0,1,0,1),new=TRUE)
 plot(NA,xlim=c(0,1),ylim=c(0,1),xaxs="i",yaxs="i",axes=FALSE,xlab="",ylab="")
 text(.025,.88,"Geographic range colors: pies, branches, tip boxes and map",adj=0,font=2,cex=.85)
 legend(.025,.72,legend=ifelse(codes=="null","Null",codes),fill=state_cols,border="grey40",ncol=length(codes),bty="n",cex=.82,x.intersp=.6,y.intersp=1.1)
 text(.025,.32,"Tip name colors:",adj=0,font=2,cex=.85)
 legend(.18,.40,legend=c("Northern","Southern","Coastal"),pch=15,col=clade_cols[c("N","S","C")],text.col=clade_cols[c("N","S","C")],ncol=3,bty="n",cex=.85,x.intersp=.7)
 text(.025,.13,"Age labels: major-node posterior medians (Ma); all node ages and dating intervals are in the tables.",adj=0,cex=.73)
 text(.025,.035,if(max_range==2) "A+B denotes a two-region range; Null denotes an empty range. Paired-range colors mix the two constituent colors." else "Ancestors and observed tips are restricted to one of A-D; Null denotes an empty range.",adj=0,cex=.78)
}
suffix <- paste0("_tree_pies_zones_max",max_range)
for(m in models) {
 n <- file.path(fig,paste0("BioGeoBEARS_",gsub("J$","plusJ",m),suffix))
 cairo_pdf(paste0(n,".pdf"),width=11,height=9.2,family="Helvetica");draw(m,TRUE);dev.off()
 ragg::agg_tiff(paste0(n,".tiff"),width=11,height=9.2,units="in",res=600,compression="lzw");draw(m);dev.off()
 write_json(manifest,paste0(n,".alignment-layout.json"),auto_unbox=TRUE,pretty=TRUE)
 png(paste0(n,".png"),width=3300,height=2760,res=300,type="cairo");draw(m);dev.off()
 svglite::svglite(paste0(n,".svg"),width=11,height=9.2);draw(m);dev.off()
}
main <- paste0("BioGeoBEARS_",gsub("J$","plusJ",selected),suffix)
 file.copy(file.path(fig,paste0(main,c(".pdf",".png",".svg",".tiff"))),file.path(fig,paste0("BioGeoBEARS_selected_model",suffix,c(".pdf",".png",".svg",".tiff"))),overwrite=TRUE)
draw_key <- function() {
 par(family="Helvetica",ps=10,mar=c(1,1,1,1));plot.new();plot.window(xlim=c(0,1),ylim=c(0,1))
 nr <- ceiling(length(states)/if(length(states)<=11) 2 else 3)
 for(i in seq_along(states)) {
  col <- (i-1)%/%nr;row <- (i-1)%%nr;xx <- .02+col*if(length(states)<=11) .47 else .33;yy <- .96-row*.82/max(1,nr-1)
  rect(xx,yy-.013,xx+.025,yy+.013,col=state_cols[i],border="grey45")
  text(xx+.038,yy,codes[i],adj=c(0,.5),cex=.9)
 }
 text(.02,.035,"Single-area colors match the map; two-area colors mix their constituent colors.",adj=0,cex=.8)
}
cairo_pdf(file.path(fig,"BioGeoBEARS_range_state_color_key.pdf"),width=7.2,height=5,family="Helvetica");draw_key();dev.off()
png(file.path(fig,"BioGeoBEARS_range_state_color_key.png"),width=2160,height=1500,res=300,type="cairo");draw_key();dev.off()
svglite::svglite(file.path(fig,"BioGeoBEARS_range_state_color_key.svg"),width=7.2,height=5);draw_key();dev.off()
region_summary <- do.call(rbind,lapply(areas,function(a) {
 z <- cells[cells$evoregion==a,];data.frame(region=a,color=area_cols[a],n_map_units=nrow(z),map_unit=if(four_regions) "original_0d5_degree_grid_cell" else "sampled_locality",median_longitude=median(z$Long),median_latitude=median(z$Lat),
 min_longitude=min(z$Long),max_longitude=max(z$Long),min_latitude=min(z$Lat),max_latitude=max(z$Lat))
}));wt(region_summary,"region_geographic_summary.tsv")
root <- Ntip(tr)+1L;rootp <- allprob[[selected]][root,]
wt(data.frame(model=selected,state=codes,probability=rootp),"selected_model_root_range_probabilities.tsv")
writeLines(c(paste("Selected model by AICc:",selected),paste("Tips:",Ntip(tr),"; regions:",length(areas),"; maximum ancestral range:",max_range,"; starts per model: 3"),
 paste("Observed tips each occupy one region; ancestral maximum is",max_range),
 paste("Root range:",names(which.max(rootp)),"probability",format(max(rootp),digits=5)),
 "Tree uses calibrated posterior-median branch durations in million years. A single tree conditions all fits; dating uncertainty is not integrated.",
 "All pairwise ranges permitted; no borrowed orchid island adjacency or geological dispersal multipliers.",
 "Pies show complete joint-range probabilities, not renormalized marginal area probabilities.",
 "AICc weights are relative to six candidate models; they are not posterior model probabilities.",
 "Branch colors show modal parent-node ranges; one tip box shows its observed region; tip label colors show three clades. Five major node medians and the calendar-time scale are shown; every node age/interval is exported.",
 "Mixed range-state colors are arithmetic mixtures of the established area palette, as in the reused workflow.",
 "Review parameter-boundary flags and optimization repeatability before interpreting a model's advantage."),file.path(out,"analysis_summary.txt"))
capture.output(sessionInfo(),file=file.path(out,"R_sessionInfo.txt"))
cat(readLines(file.path(out,"analysis_summary.txt")),sep="\n")
