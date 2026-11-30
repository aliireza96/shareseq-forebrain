# Run from figure_2/scripts with Rscript conference_forest.R.
# Reuse the original conference ggplot layers, on the A/B-only projection.
suppressPackageStartupMessages({library(ggplot2); library(readr); library(dplyr)})
arg <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
fig <- dirname(dirname(normalizePath(arg)))
plot_script <- normalizePath(file.path(fig, "../../study/intermediates/ptw_fig22_redesign/scripts/01_panels.R"))
source(file.path(dirname(plot_script), "00_common.R"))
cells <- read_tsv(file.path(fig, "data/AB_projection.tsv.gz"), show_col_types=FALSE)
stopifnot(nrow(cells)==7831, !anyDuplicated(cells$cell), setequal(cells$litter,LITTERS),
          setequal(cells$telen_label,CT_ORDER), all(is.finite(cells$pt_adj)))
centres <- cells |> filter(zygosity=="Control") |> group_by(telen_label,litter) |>
  summarise(centre=median(pt_raw),.groups="drop")
check <- left_join(cells, centres, by=c("telen_label","litter"))
stopifnot(max(abs(check$pt_adj - (check$pt_raw-check$centre))) < 1e-10)

set.seed(42)
one_contrast <- function(ct,sx) {
  d <- filter(cells, telen_label==ct, sex==sx)
  h <- d$pt_adj[d$zygosity=="Het"]; c0 <- d$pt_adj[d$zygosity=="Control"]
  stopifnot(length(h)>=20,length(c0)>=20)
  strata <- split(d$pt_adj, list(d$zygosity,d$litter), drop=TRUE)
  bootstrap <- replicate(1000,{
    b <- lapply(strata,function(x) x[sample.int(length(x),length(x),replace=TRUE)])
    median(unlist(b[startsWith(names(b),"Het.")])) -
      median(unlist(b[startsWith(names(b),"Control.")]))
  })
  bounds <- quantile(bootstrap,c(.025,.975),names=FALSE)
  tibble(telen_label=ct,sex=sx,n_het=length(h),n_ctrl=length(c0),
         shift=median(h)-median(c0),p=suppressWarnings(wilcox.test(h,c0)$p.value),
         lo=bounds[1],hi=bounds[2])
}
P <- bind_rows(lapply(CT_ORDER,function(ct) bind_rows(lapply(c("Female","Male"),function(sx) one_contrast(ct,sx))))) |>
  mutate(FDR=p.adjust(p,"BH"),sig=FDR<.05,
         section=factor(unname(SECTION[telen_label]),levels=c("Dorsal","Ventral")),
         telen_label=factor(telen_label,levels=rev(CT_ORDER)),sex=factor(sex,levels=c("Female","Male")))
previous <- read_tsv(file.path(fig,"../../study/intermediates/ptw_fig22_redesign/tables/C_shift_with_bootstrap_CI.tsv"),show_col_types=FALSE) |>
  select(telen_label,sex,n_het,n_ctrl,conference_shift=shift,conference_FDR=FDR)
comparison <- inner_join(P,previous,by=c("telen_label","sex","n_het","n_ctrl"))
stopifnot(nrow(comparison)==14)
write_tsv(comparison,file.path(fig,"data/2B_conference_method_AB.tsv"))

# Evaluate only the original forest plot expression, without running other conference analyses.
exprs <- parse(plot_script)
assignment <- Filter(function(expr) is.call(expr) && identical(expr[[1]],as.name("<-")) &&
                       identical(expr[[2]],as.name("pC")), as.list(exprs))
stopifnot(length(assignment)==1)
PDW <- .62
eval(assignment[[1]])
pC <- pC + labs(title=NULL)
for (ext in c("pdf","svg")) {
  ggsave(file.path(fig,"panels",paste0("2B_conference_method_AB.",ext)), pC,
         width=8.6,height=4.35,bg="white",device=if(ext=="pdf") cairo_pdf else grDevices::svg)
}
