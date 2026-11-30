# Count fragments overlapping each exact ChIP interval and reproduce the pooled F4B contrast.
promoter_celltype_atac <- function(sites,all_sites,project,tables,cell_influence=FALSE){
  qc_file <- file.path(project,"study/downstream/telencephalon_ATAC_analysis/qc/telencephalon_ATAC_per_cell_QC.tsv.gz")
  q <- fread(qc_file)[litter=="A_Run2" & sex=="Female" & atac_qc_primary==TRUE,
    .(cell,population=updated_celltype,gt=zygosity,nfrag=atac_nfrag,frip=FRiP_consensus,tss=TSS.enrichment)]
  q <- q[, .SD[between(nfrag,max(tapply(nfrag,gt,min)),min(tapply(nfrag,gt,max)))],by=population]
  bins <- function(x,n) findInterval(x,unique(quantile(x,seq(0,1,length.out=n+1))),all.inside=TRUE)
  q[,b:=bins(log10(nfrag),5),by=population]
  q[,qb:=interaction(b,bins(frip,3),bins(tss,3),drop=TRUE),by=population]
  balance <- function(gt) min(sum(gt=="Control"),sum(gt=="Het"))/as.numeric(table(gt)[gt])
  q[,w:=balance(gt),by=.(population,b)];q[,qw:=balance(gt),by=.(population,qb)]
  libs <- fread(file.path(tables,"reference_depth_balance.tsv.gz"))
  q <- merge(q,libs,by=c("population","gt"))
  fragfile <- file.path(project,"study/downstream/results/atac/fragments/09_relaxed_run2_all_rna.fragments.tsv.gz")
  if (cell_influence) {
    # Same test population and depth bins, additionally balanced across projected developmental position.
    pt <- fread(file.path(dirname(tables),"../figure_2/data/AB_projection.tsv.gz"))[
      litter=="A_Run2" & sex=="Female" & is.finite(pt_raw),.(cell,population=telen_label,gt=zygosity,pt_raw)]
    stopifnot(!anyDuplicated(pt$cell))
    paired <- merge(q,pt,by=c("cell","population","gt"))
    paired <- paired[, .SD[between(pt_raw,max(tapply(pt_raw,gt,min)),min(tapply(pt_raw,gt,max)))],by=population]
    paired[,pt_bin:=bins(pt_raw,3),by=population]
    paired[,pw:=balance(gt),by=.(population,b,pt_bin)]
    q[paired,on="cell",pw:=i.pw]
    q[is.na(pw),pw:=0]
    q[,pt_lib:=sum(pw*nfrag),by=.(population,gt)]
  }
  windows <- unique(sites[,.(site,feature)])
  results <- lapply(seq_len(nrow(windows)),function(i){
    raw <- fread(cmd=paste("tabix",shQuote(fragfile),shQuote(windows$feature[i])),header=FALSE,select=4L,col.names="cell")
    data <- merge(q,raw[,.(frags=.N),by=cell],by="cell",all.x=TRUE)
    data[is.na(frags),frags:=0L]
    vals <- data[,.(signal=sum(frags*w*target_lib/primary_library),matched=sum(frags*qw*target_lib/QC_library),
                    support=sum(w[frags>0]),qsupport=sum(qw[frags>0]),cells=sum(frags>0 & w>0)),by=.(gt,population)]
    both <- dcast(vals,population~gt,value.var=c("signal","matched","support","qsupport","cells"))
    pooled <- all_sites[site==windows$site[i]]
    stopifnot(abs(log2((sum(both$signal_Het)+2)/(sum(both$signal_Control)+2))-pooled$log2_ATAC)<1e-8,
              abs(log2((sum(both$matched_Het)+2)/(sum(both$matched_Control)+2))-pooled$QC_log2)<1e-8)
    rows <- both[,.(site=windows$site[i],population,celltype_depth_support=support_Control+support_Het,
            celltype_qc_support=qsupport_Control+qsupport_Het,cells_Control,cells_Het,
            celltype_ATAC_log2=log2((signal_Het+2)/(signal_Control+2)),celltype_QC_log2=log2((matched_Het+2)/(matched_Control+2)))]
    if(cell_influence){
      # Extreme log ratios after omitting the fragments of any single contributing cell,
      # keeping the original balancing factors and library exposures fixed.
      maxima <- data[,.(largest=max(frags*w*target_lib/primary_library)),by=.(gt,population)]
      maxima <- dcast(maxima,population~gt,value.var="largest")
      stopifnot(identical(rows$population,maxima$population))
      stage <- data[pt_lib>0,.(atac=sum(frags*pw*target_lib/pt_lib),support=sum(pw[frags>0])),by=.(population,gt)]
      stage <- dcast(stage,population~gt,value.var=c("atac","support"))
      stage[,pt_coverage:=support_Het+support_Control]
      stage[,pt_log2:=log2((atac_Het+2)/(atac_Control+2))]
      rows[stage,on="population",`:=`(depth_PT_support=i.pt_coverage,depth_PT_ATAC_log2=i.pt_log2)]
      rows[,drop_one_min_log2:=log2((both$signal_Het-maxima$Het+2)/(both$signal_Control+2))]
      rows[,drop_one_max_log2:=log2((both$signal_Het+2)/(both$signal_Control-maxima$Control+2))]
    }
    rows
  })
  cells <- merge(sites,rbindlist(results),by="site",allow.cartesian=TRUE)
  cells[,celltype_ATAC_candidate:=celltype_depth_support>=5-1e-8 & celltype_qc_support>=3-1e-8 &
           abs(celltype_ATAC_log2)>=.5 & sign(celltype_ATAC_log2)==sign(celltype_QC_log2)]
  cells
}
