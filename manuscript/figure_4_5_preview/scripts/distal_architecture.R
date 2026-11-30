suppressPackageStartupMessages({library(data.table);library(GenomicRanges);library(rtracklayer)})
arg <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))
preview <- dirname(dirname(normalizePath(arg)))
out <- file.path(preview,"tables"); public <- file.path(dirname(dirname(preview)),"public_3Dgenome_4DN")
all <- fread(file.path(out,"all_CTCF_peaks_annotated.tsv.gz")); chip <- GRanges(all$feature)
d <- all[eligible & distance_to_TSS_bp>2000]
stopifnot(all(d$genomic_class!="Promoter"),!anyDuplicated(d$site))
g <- GRanges(d$feature)
bd <- fread(file.path(public,"bonev_2017/4dn/Bonev_NPC_boundaries_4DNFIMMHY96D.bed.gz"),header=FALSE)
bound <- GRanges(bd$V1,IRanges(bd$V2+1,bd$V3))
d[,NPC_boundary:=overlapsAny(g,bound)]
d[,NPC_boundary_5kb:=near_NPC_boundary]
ranges_for <- function(tbl,side) GRanges(tbl[[paste0("chr",side)]],IRanges(tbl[[paste0("start",side)]]+1,tbl[[paste0("end",side)]]))
links <- list(); liftaudit <- list()
mark <- function(x,y,model,ids){
  stopifnot(length(x)==length(y),length(x)==length(ids))
  hx <- findOverlaps(g,x); hy <- findOverlaps(g,y)
  rows <- function(h,other,side) data.table(site=d$site[queryHits(h)],dataset=model,loop=ids[subjectHits(h)],
                       anchor_side=side,opposite_anchor=as.character(other[subjectHits(h)]),
                       opposite_has_CTCF=overlapsAny(other,chip)[subjectHits(h)])
  L<-rbind(rows(hx,y,1L),rows(hy,x,2L))
  d[,(paste0(model,"_anchor")):=site %chin% L$site]
  d[,(paste0(model,"_two_CTCF_anchors")):=site %chin% L[opposite_has_CTCF==TRUE,site]]
  L
}
yu<-fread(file.path(public,"yu_2024_forebrain/GSE200114_e14.5_FB_combined_downsampled_MAPS_call.bedpe.gz"))
links[["PLAC"]] <- mark(ranges_for(yu,1),ranges_for(yu,2),"Forebrain_PLAC",seq_len(nrow(yu)))
folder<-file.path(public,"beagan_2020_neural_loops")
chfile<-tempfile(fileext=".chain")
stopifnot(system2("gzip",c("-dc",shQuote(file.path(folder,"mm9ToMm10.over.chain.gz"))),stdout=chfile)==0)
chain<-import.chain(chfile);unlink(chfile)
for(model in c("NPC","CN")){
  t<-fread(file.path(folder,paste0(model,"_loops_mm9.tsv.gz")))
  x<-ranges_for(t,1); y<-ranges_for(t,2)
  lift <- function(z){
    v<-liftOver(z,chain)
    ok<-which(lengths(v)==1)
    a<-unlist(v[ok],use.names=FALSE)
    good<-as.character(seqnames(a))==as.character(seqnames(z[ok])) & width(a)>=.95*width(z[ok]) & width(a)<=1.05*width(z[ok])
    list(idx=ok[good],g=a[good])
  }
  lx<-lift(x); ly<-lift(y); both<-intersect(lx$idx,ly$idx)
  links[[model]]<-mark(lx$g[match(both,lx$idx)],ly$g[match(both,ly$idx)],model,both)
  liftaudit[[model]]<-data.table(model,source_loops=nrow(t),mapped_loops=length(both))
}
fwrite(rbindlist(liftaudit),file.path(out,"loop_liftover_audit.tsv"),sep="\t")
fwrite(rbindlist(links),file.path(out,"distal_loop_memberships.tsv.gz"),sep="\t")
flags<-c("NPC_boundary","NPC_boundary_5kb","Forebrain_PLAC_anchor","Forebrain_PLAC_two_CTCF_anchors",
         "NPC_anchor","NPC_two_CTCF_anchors","CN_anchor","CN_two_CTCF_anchors")
# Compare each direction with the other eligible distal peaks. Stratify on coverage and distance to TSS.
bin <- function(x,k) findInterval(x,unique(quantile(x,seq(0,1,length.out=k+1))),all.inside=TRUE)
d[,stratum:=interaction(bin(depth_support,4),bin(distance_to_TSS_bp,3),drop=TRUE)]
tests<-rbindlist(lapply(flags,function(f)rbindlist(lapply(c("Lower in Het","Higher in Het"),function(arm){
  hit<-d$direction==arm; a<-d[[f]]
  tabs<-table(factor(hit,levels=c(TRUE,FALSE)),factor(a,levels=c(TRUE,FALSE)),d$stratum)
  m<-mantelhaen.test(tabs,correct=FALSE)
  data.table(annotation=f,direction=arm,overlaps=sum(hit & a),candidates=sum(hit),eligible_overlaps=sum(a),
             eligible=nrow(d),OR=unname(m$estimate),ci_low=m$conf.int[1],ci_high=m$conf.int[2],p=m$p.value)
}))))
tests[,FDR:=p.adjust(p,"BH")];fwrite(tests,file.path(out,"distal_architecture_summary.tsv"),sep="\t")
cs<-fread(file.path(out,"reference_distal_contacts.tsv.gz"))
d[cs[,.(contact_genes=paste(sort(unique(gene)),collapse=", ")),by=site],on="site",contact_genes:=i.contact_genes]
setorder(d,direction,-depth_support)
fwrite(d[,c("site","feature","direction","genomic_class","chromhmm","distance_to_TSS_bp","contact_genes","canonical_motif",
  "depth_support","raw_cells_Control","raw_cells_Het","log2_ATAC","QC_log2",flags),with=FALSE],
       file.path(out,"distal_architecture_sites.tsv"),sep="\t",na="NA")
print(tests[,.(annotation,direction,overlaps,candidates,OR=round(OR,2),FDR=signif(FDR,2))])
