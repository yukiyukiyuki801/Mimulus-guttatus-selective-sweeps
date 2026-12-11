#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(BioGeoBEARS);library(ape);library(ggplot2)})
base <- normalizePath(Sys.getenv("CH4_BASE_DIR","."),mustWork=TRUE)
root <- Sys.getenv("BIOGEO_RUN_DIR",file.path(base,"herodotools/biogeobears_23tips_AD_single_region_20261027"))
max_range <- if(file.exists(file.path(root,"inputs/max_range_size.txt"))) as.integer(readLines(file.path(root,"inputs/max_range_size.txt"),n=1)) else 2L
if(max_range==1L) source(file.path(base,"scripts/906_max1_cladogenesis_reference_kernel.R"))
stopifnot(file.exists(file.path(root,"inputs/four_evoregions.txt")))
out <- file.path(root,"bsm_100");dir.create(out,recursive=TRUE,showWarnings=FALSE)
fits <- read.delim(file.path(root,"model_comparison.tsv"));model <- fits$model[which.min(fits$AICc)]
res <- readRDS(file.path(root,"runs",model,paste0("start",fits$start[fits$model==model]),"result.rds"))
areas <- colnames(read.delim(file.path(root,"inputs/tip_ranges.tsv"),row.names=1,check.names=FALSE))
stopifnot(identical(areas,c("A","B","C","D")))
if(file.exists(file.path(out,"bsm_complete.rds"))) bsm <- readRDS(file.path(out,"bsm_complete.rds")) else {
 inputs <- get_inputs_for_stochastic_mapping(res=res)
 saveRDS(inputs,file.path(out,"stochastic_mapping_inputs.rds"))
 set.seed(20261108+max_range)
 bsm <- runBSM(res,stochastic_mapping_inputs_list=inputs,maxnum_maps_to_try=200,nummaps_goal=100,
  maxtries_per_branch=40000,save_after_every_try=TRUE,savedir=out,seedval=20261108+max_range,wait_before_save=.01,master_nodenum_toPrint=0)
 saveRDS(bsm,file.path(out,"bsm_complete.rds"))
}
stopifnot(length(bsm$RES_clado_events_tables)==100L,length(bsm$RES_ana_events_tables)==100L)
event_cache <- file.path(out,"event_counts_and_directions.rds")
if(file.exists(event_cache)) {
 cached <- readRDS(event_cache);counts <- cached$counts;src <- cached$source_area_histories
} else {
 src <- simulate_source_areas_ana_clado(res,bsm$RES_clado_events_tables,bsm$RES_ana_events_tables,areas)
 counts <- count_ana_clado_events(src$clado_events_tables,src$ana_events_tables,areas,areas)
 saveRDS(list(counts=counts,source_area_histories=src),event_cache)
}
for(n in names(counts)) {
 z <- counts[[n]]
 if(length(dim(z))==2 && length(z)>0) write.table(z,file.path(out,paste0(n,".tsv")),sep="\t",quote=FALSE,col.names=NA)
}
canon <- counts$summary_counts_BSMs
labs <- c(j="Founder / jump",d="Range expansion",e="Range contraction",v="Vicariance",y="Narrow sympatry",s="Subset sympatry",a="Range switching")
canonical <- c(j="founder",d="d",e="e",v="vicariance",y="sympatry",s="subset",a="a")
tab <- data.frame(model=model,event_code=names(labs),event_type=unname(labs),
 mean_count=as.numeric(canon["means",canonical]),sd_count=as.numeric(canon["stdevs",canonical]))
stopifnot(all(is.finite(tab$mean_count)),all(tab$mean_count>=0),all(tab$sd_count>=0))
# Raw tables include a root placeholder without an event type; count only
# explicitly labelled events, then cross-check the canonical summaries.
permap <- do.call(rbind,lapply(seq_len(100),function(i) {
 ct <- src$clado_events_tables[[i]];types <- as.character(ct$clado_event_type)
 types <- types[!is.na(types) & nzchar(trimws(types))]
 cc <- sub(".*\\(([a-z])\\)$","\\1",types)
 stopifnot(length(cc)==Ntip(read.tree(file.path(root,"inputs/tree.nwk")))-1L,all(cc %in% c("j","y","s","v")))
 at <- src$ana_events_tables[[i]]
 ac <- if(is.data.frame(at) && "event_type" %in% names(at)) as.character(at$event_type) else character(0)
 ac <- ac[!is.na(ac) & nzchar(trimws(ac))]
 if(length(ac)) ac <- sub(".*\\(([a-z])\\)$","\\1",ac)
 stopifnot(all(ac %in% c("a","d","e")))
 vals <- table(factor(c(cc,ac),levels=names(labs)))
 data.frame(map=i,as.list(setNames(as.integer(vals),names(labs))))
}))
stopifnot(max(abs(colMeans(permap[,names(labs)])-tab$mean_count))<1e-8)
write.table(permap,file.path(out,"event_counts_per_map.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
tab$percent_all_events <- 100*tab$mean_count/sum(tab$mean_count)
tab$event_class <- ifelse(tab$event_code %in% c("a","d","e"),"anagenetic","cladogenetic")
tab$percent_within_class <- ave(tab$mean_count,tab$event_class,FUN=function(z) if(sum(z)>0)100*z/sum(z) else rep(NA_real_,length(z)))
write.table(tab,file.path(out,"bsm_event_mean_sd_and_ratios.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
dir.create(file.path(out,"figures"),showWarnings=FALSE)
tab$event_type <- factor(tab$event_type,levels=rev(unname(labs)))
pal <- c(j="#D55E00",d="#0072B2",e="#999999",v="#CC79A7",y="#009E73",s="#E6AB02",a="#56B4E9")
p <- ggplot(tab,aes(x=mean_count,y=event_type,color=event_code))+
 geom_errorbar(aes(xmin=pmax(0,mean_count-sd_count),xmax=mean_count+sd_count),orientation="y",width=.2,linewidth=.5)+
 geom_point(size=3)+scale_color_manual(values=pal,guide="none")+
 scale_x_continuous(expand=expansion(mult=c(.02,.1)))+
 labs(x="Mean event count per map (± SD)",y=NULL)+theme_classic(base_size=10,base_family="sans")+
 theme(plot.margin=margin(8,12,8,8))
n <- file.path(out,"figures/BSM_event_counts_mean_SD")
cairo_pdf(paste0(n,".pdf"),width=7.2,height=4.4,family="sans");print(p);dev.off()
 ragg::agg_tiff(paste0(n,".tiff"),width=7.2,height=4.4,units="in",res=600,compression="lzw");print(p);dev.off()
png(paste0(n,".png"),width=2160,height=1320,res=300,type="cairo");print(p);dev.off()
svglite::svglite(paste0(n,".svg"),width=7.2,height=4.4);print(p);dev.off()
writeLines(c(paste("Model:",model),paste("Completed100stochastic maps; original A-D evoregions,22singleton tips,ancestral maximum",max_range),
 "Event means and SD describe conditional mapping uncertainty,not independent biological replicates.",
 "Canonical BioGeoBEARS event counts are authoritative; all source/destination count tables are retained.",
 "Calibrated median branch durations in Ma; event histories condition on one tree and fitted parameters. BSM does not select the model or integrate dating uncertainty."),file.path(out,"README.txt"))
capture.output(sessionInfo(),file=file.path(out,"R_sessionInfo.txt"))
