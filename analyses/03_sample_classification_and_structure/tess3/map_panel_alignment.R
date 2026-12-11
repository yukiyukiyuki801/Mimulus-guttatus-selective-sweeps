#Render-only compatibility adapter: measure actual drawn coord_sf viewports.
#The shared helper's null-unit conversion returns zero-sized map panels with
#this ggplot2/patchwork version. The blocking auditor and tolerance are unchanged.
write_patchwork_panel_layout <- function(plot,manifest_path,width_in,height_in,
  panel_ids=NULL,row_groups=NULL,column_groups=NULL,exemptions=list()) {
  probe <- tempfile(fileext='.pdf')
  grDevices::cairo_pdf(probe,width=width_in,height=height_in,family='Helvetica')
  on.exit({grDevices::dev.off();unlink(probe)},add=TRUE)
  grob <- patchwork::patchworkGrob(plot)
  rows <- .nature_alignment_panel_rows(grob)
  if(is.null(panel_ids))panel_ids<-letters[seq_len(nrow(rows))]
  stopifnot(length(panel_ids)==nrow(rows),!anyDuplicated(panel_ids))
  grid::grid.newpage();grid::grid.draw(grob);grid::grid.force()
  panels <- lapply(seq_len(nrow(rows)),function(i){
    r<-rows[i,]
    vp<-paste0(r$name,'.',r$t,'-',r$l,'-',r$b,'-',r$r)
    grid::upViewport(0);grid::seekViewport(vp)
    lower<-grid::deviceLoc(grid::unit(0,'npc'),grid::unit(0,'npc'),valueOnly=TRUE)
    upper<-grid::deviceLoc(grid::unit(1,'npc'),grid::unit(1,'npc'),valueOnly=TRUE)
    bbox<-unname(c(lower$x,lower$y,upper$x,upper$y))*72
    stopifnot(all(is.finite(bbox)),bbox[3]>bbox[1],bbox[4]>bbox[2])
    list(id=panel_ids[i],bbox_pt=bbox,grid_id='patchwork-grid-1',
      row_start=as.integer(r$t-1),row_stop=as.integer(r$b),
      col_start=as.integer(r$l-1),col_stop=as.integer(r$r),
      measured_viewport=vp)
  })
  manifest<-list(schema_version=1L,backend='r-patchwork-rendered-coord_sf',
    figure=list(width_pt=width_in*72,height_pt=height_in*72),
    panels=panels,exemptions=exemptions,
    measurement='Cairo at export dimensions; drawn viewport deviceLoc corners; no unresolved null-unit conversion')
  if(!is.null(row_groups))manifest$row_groups<-.nature_alignment_groups(row_groups)
  if(!is.null(column_groups))manifest$column_groups<-.nature_alignment_groups(column_groups)
  jsonlite::write_json(manifest,manifest_path,auto_unbox=TRUE,pretty=TRUE,digits=NA)
  invisible(manifest)
}
