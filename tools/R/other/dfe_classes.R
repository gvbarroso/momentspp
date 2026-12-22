
library(data.table)
library(tidyverse)
library(GenomicRanges)
library(R.utils)
library(patchwork)
library(rtracklayer)
library(viridis)  

setwd("~/Desktop/dfe_classes/")

L <- 1e7 # chr length
l <- 500 # element length
n <- 1e3 # num elements
V <- L - n * l

# draw n-1 gaps, compute last deterministically
n1 <- n - 1L
repeat {
  gaps <- rgeom(n1, prob=n / V)
  last <- V - sum(gaps)
  if(last >= 1L) break
}

intergenic_lengths <- c(gaps, last)

elems <- c(rbind(intergenic_lengths, rep(l, n)))
elements <- data.table(chr="chr1", start=data.table::shift(cumsum(elems), fill=0L), end=cumsum(elems)) # BED format 0-based
s <- -rgamma(n=n, shape=0.2, scale=0.005) # element-specific selection coefficients
elements[, s := c(rbind(0, s))]
elements[, u := rgamma(n=2*n, shape=2, scale=6.25e-9)]
elements[, r := rgamma(n=2*n, shape=1, scale=1e-8)]

fwrite(elements, "elements_shape0.2_scale0.005.csv.gz")

# getting predictions from irregular maps, performed with moments++ and bgshr
dfe_10k <- fread("equilibrium/Ne10k/B_Ne10k_dfe.csv")
elemss_10k <- fread("equilibrium/Ne10k/B_Ne10k_elemss.csv")
flat_10k <- fread("equilibrium/Ne10k/B_Ne10k_flat.csv")

dfe_50k <- fread("equilibrium/Ne50k/B_Ne50k_dfe.csv")
elemss_50k <- fread("equilibrium/Ne50k/B_Ne50k_elemss.csv")
flat_50k <- fread("equilibrium/Ne50k/B_Ne50k_flat.csv")

pred_10k <- data.table(pos=dfe_10k$sites,
                       dfe=dfe_10k$B_6,
                       elemss=elemss_10k$B_6,
                       flat=flat_10k$B_6)
pred_10k$Ne <- 1e4

pred_50k <- data.table(pos=dfe_50k$sites,
                       dfe=dfe_50k$B_6,
                       elemss=elemss_50k$B_6,
                       flat=flat_50k$B_6)
pred_50k$Ne <- 5e4

pred_dt <- rbindlist(list(pred_10k, pred_50k), use.names=TRUE, fill=TRUE)
m_pred <- pivot_longer(pred_dt, cols=c("dfe", "elemss", "flat"), names_to="model", values_to="B") %>% setDT()

p <- ggplot(m_pred[pos < 2e6,], aes(x=pos / 1e3)) + theme_bw() +
  facet_wrap(~Ne, nrow=1) + 
  geom_path(aes(y=B, color=model), linewidth=0.75) +
  geom_point(shape=2, aes(y=B, color=model), size=2) +
  scale_x_continuous(breaks=seq(from=0, to=2e4, by=250)) +
  scale_y_continuous(breaks=pretty_breaks()) +
  scale_color_manual(values=c("dfe"="purple3", "elemss"="brown1", "flat"="seagreen4"),
                     name=NULL) +
  labs(title=NULL, x="Position (kb)", y="B") +
  theme(strip.text=element_text(size=14),
        axis.text.x=element_text(size=14),
        axis.text.y=element_text(size=14),
        axis.title.y=element_text(size=22),
        axis.title.x=element_text(size=18),
        legend.position="bottom")

save_plot("bp250.pdf", p, base_height=7, base_width=14)

b <- 1e+3 # 1 kb bins
bs <- rep(b, floor(L / b)) 
bins <- data.table(chr="chr1", start=data.table::shift(cumsum(bs) + 1, n=1L, fill=1L), end=cumsum(bs))
gr_bins <- makeGRangesFromDataFrame(bins)
bins[, bins_1kb := .I]

pred_dt_w <- pivot_wider(pred_dt, names_from=Ne, values_from=c(dfe, elemss, flat)) %>% setDT()

gap <- 250 # interval of B-value predictions
pred_dt_w[, `:=` (start=pos - gap / 2 + 1, end=pos + gap / 2, chr="chr1")]
pred_gr <- makeGRangesFromDataFrame(pred_dt_w, keep.extra.columns=T)

pred_dt_w[, B_bins := .I]

hits <- findOverlaps(query=pred_gr, subject=gr_bins)
hit_list <- data.table(B_bins=queryHits(hits), bins_1kb=subjectHits(hits))

pred_bins <- merge(pred_dt_w, hit_list, by="B_bins")
pred_bins <- merge(dplyr::select(pred_bins, -c(pos, chr)), bins, by="bins_1kb")

setnames(pred_bins, "start.x", "start_B")
setnames(pred_bins, "end.x", "end_B")
setnames(pred_bins, "start.y", "start_1kb")
setnames(pred_bins, "end.y", "end_1kb")

pred_bins <- pred_bins[, `:=` (mean_dfe_10000=mean(dfe_10000),
                               mean_elemss_10000=mean(elemss_10000),
                               mean_flat_10000=mean(flat_10000),
                               mean_dfe_50000=mean(dfe_50000),
                               mean_elemss_50000=mean(elemss_50000),
                               mean_flat_50000=mean(flat_50000)), by=bins_1kb][!duplicated(bins_1kb)] %>%
  dplyr::select(., c(start_1kb, end_1kb, mean_dfe_10000, mean_elemss_10000, mean_flat_10000,
                     mean_dfe_50000, mean_elemss_50000, mean_flat_50000))

pred_bins[, `:=`(bin_1kb=.I, bin_10kb=(.I - 1) %/% 10, bin_100kb=(.I - 1) %/% 100, bin_1Mb=(.I - 1) %/% 1000)]
bin_cols <- c("bin_1kb", "bin_10kb", "bin_100kb", "bin_1Mb")
result <- lapply(bin_cols, function(bc) pred_bins[, lapply(.SD, mean), .SDcols=patterns("^mean_"), by=get(bc)])
names(result) <- bin_cols

result[[1]][, start := seq(0, 1e7-1e3, 1e3)]
result[[2]][, start := seq(0, 1e7-1e4, 1e4)]
result[[3]][, start := seq(0, 1e7-1e5, 1e5)]
result[[4]][, start := seq(0, 1e7-1e6, 1e6)]
result[[1]][, end := seq(1e3, 1e7, 1e3)]
result[[2]][, end := seq(1e4, 1e7, 1e4)]
result[[3]][, end := seq(1e5, 1e7, 1e5)]
result[[4]][, end := seq(1e6, 1e7, 1e6)]

# split by Ne to simplify plots
list_bins_Ne10k <- vector("list", 4)
list_bins_Ne50k <- vector("list", 4)

for(i in 1:length(result)) {
  
  dt <- result[[i]]
  dt[, scale := end - start]
  
  m_pred <- pivot_longer(dt, cols=starts_with("mean_"), values_to="B", names_to="model") %>% setDT()
  m_pred[, Ne := as.integer(tstrsplit(model, "_")[[3]])]
  m_pred[, model := as.character(tstrsplit(model, "_")[[2]])]
  
  b_avg_10k <- ggplot(filter(m_pred, Ne==1e4), aes(x=start / 1e6)) + theme_bw() +
    geom_path(aes(y=B, color=model), linewidth=0.75) +
    geom_point(shape=2, aes(y=B, color=model), size=2) +
    scale_x_continuous(breaks=seq(from=0, to=10, by=1)) +
    scale_y_continuous(breaks=pretty_breaks()) +
    scale_color_manual(values=c("dfe"="purple3", "elemss"="brown1", "flat"="seagreen4"),
                       name=NULL) +
    labs(title=NULL, x="Position (Mb)", y=paste0("B (", unique(dt$scale/1e3), " kb)"))
  
  if(i==length(result)) {
    b_avg_10k <- b_avg_10k +
      theme(axis.text.x=element_text(size=14),
            axis.text.y=element_text(size=14),
            axis.title.y=element_text(size=16),
            axis.title.x=element_text(size=16),
            legend.position="bottom")
  }
  
  else {
    b_avg_10k <- b_avg_10k +
      theme(axis.text.x=element_blank(),
            axis.ticks.x=element_blank(),
            axis.text.y=element_text(size=14),
            axis.title.y=element_text(size=16),
            axis.title.x=element_blank(),
            legend.position="none")
  }
  list_bins_Ne10k[[i]] <- b_avg_10k
  
  b_avg_50k <- ggplot(filter(m_pred, Ne==5e4), aes(x=start / 1e6)) + theme_bw() +
    geom_path(aes(y=B, color=model), linewidth=0.75) +
    geom_point(shape=2, aes(y=B, color=model), size=2) +
    scale_x_continuous(breaks=seq(from=0, to=10, by=1)) +
    scale_y_continuous(breaks=pretty_breaks()) +
    scale_color_manual(values=c("dfe"="purple3", "elemss"="brown1", "flat"="seagreen4"),
                       name=NULL) +
    labs(title=NULL, x="Position (Mb)", y=paste0("B (", unique(dt$scale/1e3), " kb)"))
  
  if(i==length(result)) {
    b_avg_50k <- b_avg_50k +
    theme(axis.text.x=element_text(size=14),
          axis.text.y=element_text(size=14),
          axis.title.y=element_text(size=16),
          axis.title.x=element_text(size=16),
          legend.position="bottom")
  }
  
  else {
    b_avg_50k <- b_avg_50k +
      theme(axis.text.x=element_blank(),
            axis.ticks.x=element_blank(),
            axis.text.y=element_text(size=14),
            axis.title.y=element_text(size=16),
            axis.title.x=element_blank(),
            legend.position="none")
  }
  
  list_bins_Ne50k[[i]] <- b_avg_50k
}

pNe10k <- plot_grid(plotlist=list_bins_Ne10k, ncol=1, rel_heights=c(1, 1, 1, 1.6))
pNe50k <- plot_grid(plotlist=list_bins_Ne50k, ncol=1, rel_heights=c(1, 1, 1, 1.6))

save_plot("maps_10kb-1Mb_Ne10k.pdf", pNe10k, base_height=15, base_width=10)
save_plot("maps_10kb-1Mb_Ne50k.pdf", pNe50k, base_height=15, base_width=10)

# getting maps used to make predictions
maps <- fread("elements_shape0.2_scale0.005.csv.gz")

maps[, start := start + 1L] # to 1-based inclusive intervals
maps_gr <- makeGRangesFromDataFrame(maps, keep.extra.columns=T)

maps[, elem_bins := .I]
hits <- findOverlaps(query=maps_gr, subject=gr_bins)
hit_list <- data.table(elem_bins=queryHits(hits), bins_1kb=subjectHits(hits))

elem_bins <- merge(maps, hit_list, by="elem_bins")
elem_bins <- merge(dplyr::select(elem_bins, -chr), bins, by="bins_1kb")
names(elem_bins) <- c("bins_1kb", "elem_bins", "start_elem", "end_elem", "s", "u", "r", "chr", "start_1kb", "end_1kb")

elem_bins[, id := .I]
elem_bins[, overlap := min(end_1kb, end_elem) - max(start_1kb, start_elem) + 1, by=id]
elem_bins <- elem_bins[, `:=` (mean_u=sum(u * overlap / b),
                               mean_r=sum(r * overlap / b),
                               mean_s=sum(s * overlap / b),
                               del_sites=sum(overlap[s < 0])), by=bins_1kb][!duplicated(bins_1kb)] %>%
  dplyr::select(., c(start_1kb, end_1kb, mean_u, mean_r, mean_s, del_sites))
elem_bins[, start := start_1kb - 1L] # back to 0-based half-open (BED)
elem_bins[, end := end_1kb] # back to 0-based half-open (BED)

comb_dt <- merge(elem_bins, result[[1]], by=c("start", "end"), all.x=TRUE) %>% 
  dplyr::select(., -c(start_1kb, end_1kb, get))

tbl_segment <- comb_dt[start >= 5e5 & start <= 1.5e6] %>%
  pivot_longer(cols=matches("mean_.*_(10000|50000)$"),
               names_to="model",
               values_to="B") %>% setDT()

tbl_segment[, Ne := as.integer(tstrsplit(model, "_")[[3]])]
tbl_segment[, model := as.character(tstrsplit(model, "_")[[2]])]

dt_10k <- tbl_segment[Ne==1e4,]
dt_50k <- tbl_segment[Ne==5e4,]

p_rec <- ggplot(tbl_segment, aes(x=start/1e6, y=mean_r * 1e8)) +
  geom_step(color="burlywood") + theme_classic() + labs(x=NULL, y="r") +
  theme(panel.border=element_rect(color="black", fill=NA, linewidth=1),
        axis.text.x=element_blank(),
        axis.title.y=element_text(size=14),
        axis.text.y=element_text(size=12),
        axis.ticks.x=element_blank(),
        legend.position="none")

p_mut <- ggplot(tbl_segment, aes(x=start/1e6, y=mean_u * 1e8)) +
  geom_step(color="orchid") + theme_classic() + labs(x=NULL, y=expression(mu)) +
  theme(panel.border=element_rect(color="black", fill=NA, linewidth=1),
        axis.text.x=element_blank(),
        axis.title.y=element_text(size=14),
        axis.text.y=element_text(size=12),
        axis.ticks.x=element_blank(),
        legend.position="none")

p_del <- ggplot(tbl_segment, aes(x=start/1e6, y=100*del_sites/1e3)) +
  theme_classic() + geom_step(color="brown1") + labs(x=NULL, y=" % del. sites") +
  theme(panel.border=element_rect(color="black", fill=NA, linewidth=1),
        axis.text.x=element_blank(),
        axis.title.y=element_text(size=14),
        axis.text.y=element_text(size=12),
        axis.ticks.x=element_blank(),
        legend.position="none")

p_B_10k <- ggplot(dt_10k, aes(x=start/1e6, y=B)) +
  theme_classic() + geom_step(aes(color=model)) +
  scale_color_manual(values=c("elemss"="brown1", "flat"="seagreen4", "dfe"="purple3")) +
  labs(x="Position (Mb)", y="B (1 kb)") +
  theme(panel.border=element_rect(color="black", fill=NA, linewidth=1),
        axis.text.x=element_text(size=14),
        axis.title=element_text(size=14),
        axis.text.y=element_text(size=12),
        legend.position="bottom")

p_B_50k <- ggplot(dt_50k, aes(x=start/1e6, y=B)) +
  theme_classic() + geom_step(aes(color=model)) +
  scale_color_manual(values=c("elemss"="brown1", "flat"="seagreen4", "dfe"="purple3")) +
  labs(x="Position (Mb)", y="B (1 kb)") +
  theme(panel.border=element_rect(color="black", fill=NA, linewidth=1),
        axis.text.x=element_text(size=14),
        axis.title=element_text(size=14),
        axis.text.y=element_text(size=12),
        legend.position="bottom")

barcode <- ggplot(tbl_segment[del_sites > 0]) +
  geom_segment(aes(x=start, xend=end, y=0, yend=0,
                   color=mean_s, alpha=pmin(del_sites, 5), linewidth=pmin(del_sites, 5))) +
  scale_color_viridis_c(name="mean_s", option="viridis") +
  scale_alpha_continuous(range=c(0.4, 1), guide="none") +
  scale_size_continuous(range=c(0.3, 1.2), guide="none") +
  labs(x=NULL, y=NULL, title=NULL) +
  theme_classic() + guides(linewidth="none") +
  theme(panel.border=element_rect(color="black", fill=NA, linewidth=1),
        axis.text=element_blank(), 
        axis.ticks=element_blank(),
        legend.position="none")

maps_1kb_Ne10k <- p_rec / p_mut / barcode / p_B_10k  + 
  plot_layout(heights=c(1, 1, 0.5, 6)) &
  theme(plot.margin=unit(c(0,0,0,0), "pt"), panel.spacing=unit(0, "pt"))

maps_1kb_Ne50k <- p_rec / p_mut / barcode / p_B_50k  + 
  plot_layout(heights=c(1, 1, 0.5, 6)) &
  theme(plot.margin=unit(c(0,0,0,0), "pt"), panel.spacing=unit(0, "pt"))

save_plot("maps_1kb_Ne10k.pdf", maps_1kb_Ne10k, base_height=12, base_width=10)
save_plot("maps_1kb_Ne50k.pdf", maps_1kb_Ne50k, base_height=12, base_width=10)

# detailed multi-panel plot without binning
pred_dt[, seqnames := "chr1"]
pred_dt[, start := pos - gap / 2 + 1]
pred_dt[, end := pos + gap / 2]

pred_gr <- makeGRangesFromDataFrame(pred_dt, keep.extra.columns=TRUE)
hits <- findOverlaps(query=maps_gr, subject=pred_gr)
hit_list <- data.table(elem_bins=queryHits(hits), pred_bins=subjectHits(hits))

pred_dt[, pred_bins := .I]

elem_bins <- merge(maps, hit_list, by="elem_bins")
elem_bins <- merge(elem_bins, pred_dt, by="pred_bins")

setnames(elem_bins, "start.x", "start_elem")
setnames(elem_bins, "end.x", "end_elem")
setnames(elem_bins, "start.y", "start_pred")
setnames(elem_bins, "end.y", "end_pred")

m_pred <- pivot_longer(elem_bins, cols=c("dfe", "elemss", "flat"), names_to="model", values_to="B") %>% setDT()

dt_10k <- m_pred[Ne==1e4 & pos > 5e5 & pos < 1e6,]
dt_50k <- m_pred[Ne==5e4 & pos > 5e5 & pos < 1e6,]

p_rec <- ggplot(dt_10k, aes(x=pos/1e6, y=r * 1e8)) +
  geom_step(color="burlywood") + theme_classic() + labs(x=NULL, y="r") +
  theme(panel.border=element_rect(color="black", fill=NA, linewidth=1),
        axis.text.x=element_blank(),
        axis.title.y=element_text(size=14),
        axis.text.y=element_text(size=12),
        axis.ticks.x=element_blank(),
        legend.position="none")

p_mut <- ggplot(dt_10k, aes(x=pos/1e6, y=u * 1e8)) +
  geom_step(color="orchid") + theme_classic() + labs(x=NULL, y=expression(mu)) +
  theme(panel.border=element_rect(color="black", fill=NA, linewidth=1),
        axis.text.x=element_blank(),
        axis.title.y=element_text(size=14),
        axis.text.y=element_text(size=12),
        axis.ticks.x=element_blank(),
        legend.position="none")

barcode <- ggplot(dt_10k[s < 0]) +
  geom_segment(aes(x=start_elem, xend=end_elem, y=0, yend=0, color=s, linewidth=6)) +
  scale_color_viridis_c(name="s", option="viridis") + labs(x=NULL, y=NULL, title=NULL) +
  theme_classic() + guides(linewidth="none") +
  theme(panel.border=element_rect(color="black", fill=NA, linewidth=1),
        axis.text=element_blank(), 
        axis.ticks=element_blank(),
        legend.position="none")

p_B_10k <- ggplot(dt_10k, aes(x=pos/1e6, y=B)) +
  theme_classic() + geom_step(aes(color=model)) +
  scale_color_manual(values=c("elemss"="brown1", "flat"="seagreen4","dfe"="purple3"),
                     name=NULL) +
  labs(x="Position (Mb)", y="B") +
  theme(panel.border=element_rect(color="black", fill=NA, linewidth=1),
        axis.text.x=element_text(size=14),
        axis.title.y=element_text(size=14),
        axis.text.y=element_text(size=12),
        legend.position="bottom")

p_B_50k <- ggplot(dt_50k, aes(x=pos/1e6, y=B)) +
  theme_classic() + geom_step(aes(color=model)) +
  scale_color_manual(values=c("elemss"="brown1", "flat"="seagreen4", "dfe"="purple3"),
                     name=NULL) +
  labs(x="Position (Mb)", y="B") +
  theme(panel.border=element_rect(color="black", fill=NA, linewidth=1),
        axis.text.x=element_text(size=14),
        axis.title.y=element_text(size=14),
        axis.text.y=element_text(size=12),
        legend.position="bottom")

bp250_Ne10k <- p_rec / p_mut / barcode / p_B_10k + 
  plot_layout(heights=c(1, 1, 0.3, 7)) &
  theme(plot.margin=unit(c(0,0,0,0), "pt"), panel.spacing=unit(0, "pt"))

bp250_Ne10k
save_plot("maps_bp250_Ne10k.pdf", bp250_Ne10k, base_height=12, base_width=10)

bp250_Ne50k <- p_rec / p_mut / barcode / p_B_50k  + 
  plot_layout(heights=c(1, 1, 0.3, 7)) &
  theme(plot.margin=unit(c(0,0,0,0), "pt"), panel.spacing=unit(0, "pt"))

bp250_Ne50k
save_plot("maps_bp250_Ne50k.pdf", bp250_Ne50k, base_height=12, base_width=10)
