# Figure 2: chromothripsis in lung carcinoids (panels B, C, F)
# Run from src/figure_codes: Rscript Figure2.R   (PDFs are written to output/)
source("common.R")
suppressPackageStartupMessages({
  library(GenomicRanges)
})

hg19 <- read_reference("hg19.coordinates.csv")
genedf <- read_reference("genes.GRCh37.csv")
cytoband <- read_reference("cytoband.hg19.csv")
if (has_protected("facets_fits.csv")) sa <- read_protected("facets_fits.csv")          # purity and ploidy per tumor
if (has_protected("probe_logratio.csv")) probe_lr <- read_protected("probe_logratio.csv")  # probe-level log2 ratios

## ---- Figure 2B, top: LNT164 WGS copy number and SVs
if (has_protected("LNT164.wgs_purity.csv", "LNT164.wgs_segments.csv", "LNT164.wgs_bins.csv", "LNT164.wgs_sv.csv")) {
  w <- "LNT164"
  purity <- read_protected("LNT164.wgs_purity.csv")
  wgs_cnv <- read_protected("LNT164.wgs_segments.csv")  # PURPLE allele-specific segments
  wgs_bin <- read_protected("LNT164.wgs_bins.csv")      # COBALT read depth, median copy number per 100 kb
  wgs_sv <- read_protected("LNT164.wgs_sv.csv")         # GRIDSS/PURPLE PASS SVs

  # Plotting WGS genome-wide CN with SVs
  sv.type.color <- function(type){
    switch(type,
           DEL    = rgb(0/255, 0/255, 255/255, .3),
           DUP    = rgb(0/255, 128/255, 128/255, .3),
           h2hINV = rgb(220/255, 20/255, 60/255, .3),
           t2tINV = rgb(128/255, 128/255, 0/255, .3),
           rgb(85/255, 26/255, 139/255, .3)) # TRA / anything else
  }
  margin.for <- function(val) 4.1 + max(0, nchar(as.character(round(1.1 * val))) - 2) * 0.8
  # y-axis set by read-depth-backed CN; PURPLE segments with 0 COBALT windows (CN inferred from SV junctions only) may exceed it and are capped in navy
  k <- max(c(wgs_cnv$copyNumber[wgs_cnv$depthWindowCount > 0], wgs_bin$tcn_estimate))
  v <- max(wgs_sv$vf)
  xlim <- c(hg19$add_values[1], hg19$add_values[nrow(hg19)]+hg19$length[nrow(hg19)])

  pdf(file.path(out_dir, "Figure2B.LNT164_WGS.pdf"), height = 5, width = 14)
  par(mar = c(5.1, margin.for(k), 4.1, margin.for(v)))

  # SV track (bottom layer, right axis): height = vf
  plot(NULL, xlim = xlim, ylim = c(0, 1.1*v), frame = FALSE, axes = FALSE, xlab = "", ylab = "")
  axis(side = 4, las = 1, lwd = 2/3)
  mtext("SV support (VF)", side = 4, line = margin.for(v) - 1.1)
  theta <- seq(0, pi, len = 100)
  for (i in 1:nrow(wgs_sv)){
    svcol <- sv.type.color(wgs_sv$type[i])
    updown <- if (wgs_sv$type[i] %in% c("DUP", "t2tINV")) -1 else 1
    x <- abs(wgs_sv$plot.pos2[i] - wgs_sv$plot.pos1[i])/2*cos(theta) + (wgs_sv$plot.pos1[i] + wgs_sv$plot.pos2[i])/2
    y <- updown*v*0.1*sin(theta) + wgs_sv$vf[i]
    lines(x, y, col = svcol, xpd = TRUE, lwd = 2/3)
    segments(wgs_sv$plot.pos1[i], 0, wgs_sv$plot.pos1[i], wgs_sv$vf[i], xpd = TRUE, col = svcol, lwd = 2/3)
    segments(wgs_sv$plot.pos2[i], 0, wgs_sv$plot.pos2[i], wgs_sv$vf[i], xpd = TRUE, col = svcol, lwd = 2/3)
  }

  # CN track (top layer, left axis)
  par(new = TRUE)
  plot(NULL, xlim = xlim, ylim = c(0, k), ylab = "Allelic copy number", xlab = "", las=1, xaxt = "n", frame = FALSE, main = paste0(w, " (WGS; purity = ", sprintf("%.2f", purity$purity), ", ploidy = ", sprintf("%.2f", purity$ploidy), ")"), lwd = 2/3)
  axis(side = 1, labels = F, at = hg19$add_values, lwd = 2/3)
  text(x = hg19$text_location[1:24], y = -0.1*k, labels = hg19$chr[1:24], xpd=NA)
  abline(v = hg19$add_values, col = "gray", lwd = 2/3)
  points(wgs_bin$plot.mid, wgs_bin$tcn_estimate, col = "#9FB6CD", pch=20, cex=0.1)
  cap <- wgs_cnv$copyNumber > k
  segments(wgs_cnv$plot.start[!cap], wgs_cnv$copyNumber[!cap], wgs_cnv$plot.end[!cap], wgs_cnv$copyNumber[!cap], lwd = 2, col = "#DC143C")
  if (any(cap)){
    segments(wgs_cnv$plot.start[cap], k, wgs_cnv$plot.end[cap], k, col = "navy", lwd = 3)
  }
  segments(wgs_cnv$plot.start, pmin(wgs_cnv$minorAlleleCopyNumber, k), wgs_cnv$plot.end, pmin(wgs_cnv$minorAlleleCopyNumber, k), lwd = 2, col = "#27408B")
  for (i in c("CCND1", "TERC")){
    abline(v = genedf$start[genedf$gene == i] + hg19$add_values[hg19$chr == genedf$chromosome[genedf$gene == i]], col = "pink")
  }
  dev.off()
}

## ---- Figure 2B, bottom: LNT164 MSK-IMPACT, genome-wide (y-axis matched to the WGS plot) and chromosome 3 and 11 insets
if (has_protected("LNT164.wgs_purity.csv", "LNT164.wgs_segments.csv", "LNT164.wgs_bins.csv", "LNT164.wgs_sv.csv", "facets_segments.csv", "facets_fits.csv", "probe_logratio.csv")) {
  j <- sa$SAMPLE_ID[sa$PATIENT_ID == w][1]

  # lr = log2 tumor/normal per probe, converted to total copy number with the FACETS purity and ploidy
  kw <- max(c(wgs_cnv$copyNumber[wgs_cnv$depthWindowCount > 0], wgs_bin$tcn_estimate))  # WGS plot's y-axis maximum
  vw <- max(wgs_sv$vf)
  pdf(file.path(out_dir, "Figure2B.LNT164_IMPACT.pdf"), height = 5, width = 14)
  par(mar = c(5.1, margin.for(kw), 4.1, margin.for(vw)))
  plot(NULL, xlim = c(hg19$add_values[1], hg19$add_values[nrow(hg19)]+hg19$length[nrow(hg19)]), ylim = c(0, kw), ylab = "Allelic copy number", xlab = "", las=1, xaxt = "n", frame = FALSE, main = paste0(w, " (maximal Ki-67 = ", ca$KI67MAX[ca$PATIENT_ID == w], "%)"), lwd = 2/3)
  axis(side = 1, labels = F, at = hg19$add_values, lwd = 2/3)
  text(x = hg19$text_location[1:24], y = -0.1*kw, labels = hg19$chr[1:24], xpd=NA)
  abline(v = hg19$add_values, col = "gray", lwd = 2/3)

  df <- probe_lr[probe_lr$sample == j,]
  stopifnot(nrow(df) > 0)
  df$start <- as.numeric(sub("^.*:([0-9]+)-.*$", "\\1", df$region))
  df$end <- as.numeric(sub("^.*-([0-9]+)$", "\\1", df$region))
  f <- sa$purity[sa$SAMPLE_ID == j]
  p <- sa$ploidy[sa$SAMPLE_ID == j]
  df$tcn_estimate <- ((f*p + (1-f)*2)*2^df$lr - (1-f)*2)/f
  df$maploc <- round((df$start + df$end)/2)
  df$plot.maploc <- 0
  for (i in as.character(c(c(1:23), "X"))){
    df$plot.maploc[df$chr == i] <- df$maploc[df$chr == i] + hg19$add_values[hg19$chr == i]
  }
  points(df$plot.maploc, df$tcn_estimate, col = "#9FB6CD", pch=20, cex=0.1)

  df <- read_cncf(j)
  df$lcn[is.na(df$lcn)] <- 1
  df <- df[,c("chrom", "loc.start", "loc.end", "tcn", "lcn")]
  colnames(df) <- c("chrom", "start", "end", "tcn", "lcn")
  df$chrom <- as.character(df$chrom)
  df$chrom[df$chrom == "23"] <- "X"
  df$plot.start <- 0
  df$plot.end <- 0
  for (i in unique(df$chrom)){
    df$plot.start[df$chrom == i] <- df$start[df$chrom == i] + hg19$add_values[hg19$chr == i]
    df$plot.end[df$chrom == i] <- df$end[df$chrom == i] + hg19$add_values[hg19$chr == i]
  }
  segments(df$plot.start, df$tcn, df$plot.end, df$tcn, lwd = 2, col = "#DC143C")
  segments(df$plot.start, df$lcn, df$plot.end, df$lcn, lwd = 2, col = "#27408B")
  for (i in c("CCND1", "TERC")){
    abline(v = genedf$start[genedf$gene == i] + hg19$add_values[hg19$chr == genedf$chromosome[genedf$gene == i]], col = "pink")
  }
  dev.off()

  # Inset 1: chromosome 3 zoom-in
  k <- "3"
  l <- 3.5
  pdf(file.path(out_dir, "Figure2B.LNT164_IMPACT_chr3.pdf"), height = 2.7, width = l)
  plot(NULL, xlim = c(0, hg19$length[hg19$chr == k]), ylim = c(0, 4), ylab = "Allelic copy number", xlab = "", main = paste(j, ", chromosome ", k), las=1, xaxt = "n", frame = FALSE, lwd = 2/3)

  df <- probe_lr[probe_lr$sample == j,]
  stopifnot(nrow(df) > 0)
  df$start <- as.numeric(sub("^.*:([0-9]+)-.*$", "\\1", df$region))
  df$end <- as.numeric(sub("^.*-([0-9]+)$", "\\1", df$region))
  f <- sa$purity[sa$SAMPLE_ID == j]
  p <- sa$ploidy[sa$SAMPLE_ID == j]
  df$tcn_estimate <- ((f*p + (1-f)*2)*2^df$lr - (1-f)*2)/f
  df$maploc <- round((df$start + df$end)/2)
  df <- df[df$chr == k,]
  df <- df[!is.na(df$lr),]
  points(df$maploc[df$tcn_estimate < 4], df$tcn_estimate[df$tcn_estimate < 4], col = "#9FB6CD", pch=20, cex=0.1)
  points(df$maploc[df$tcn_estimate >= 4], rep(4, sum(df$tcn_estimate >= 4)), col = "navy", pch=20, cex=1)

  df <- read_cncf(j)
  df$lcn[is.na(df$lcn)] <- 1
  df <- df[,c("chrom", "loc.start", "loc.end", "tcn", "lcn")]
  colnames(df) <- c("chrom", "start", "end", "tcn", "lcn")
  df$chrom <- as.character(df$chrom)
  df$chrom[df$chrom == "23"] <- "X"
  df <- df[df$chrom == k,]
  segments(df$start, df$tcn, df$end, df$tcn, lwd = 2, col = "#DC143C")
  segments(df$start, df$lcn, df$end, df$lcn, lwd = 2, col = "#27408B")
  dev.off()

  # Inset 2: chromosome 11 zoom-in
  k <- "11"
  l <- 3
  pdf(file.path(out_dir, "Figure2B.LNT164_IMPACT_chr11.pdf"), height = 2.7, width = l)
  plot(NULL, xlim = c(0, hg19$length[hg19$chr == k]), ylim = c(0, 4), ylab = "Allelic copy number", xlab = "", main = paste(j, ", chromosome ", k), las=1, xaxt = "n", frame = FALSE, lwd = 2/3)

  df <- probe_lr[probe_lr$sample == j,]
  stopifnot(nrow(df) > 0)
  df$start <- as.numeric(sub("^.*:([0-9]+)-.*$", "\\1", df$region))
  df$end <- as.numeric(sub("^.*-([0-9]+)$", "\\1", df$region))
  f <- sa$purity[sa$SAMPLE_ID == j]
  p <- sa$ploidy[sa$SAMPLE_ID == j]
  df$tcn_estimate <- ((f*p + (1-f)*2)*2^df$lr - (1-f)*2)/f
  df$maploc <- round((df$start + df$end)/2)
  df <- df[df$chr == k,]
  df <- df[!is.na(df$lr),]
  points(df$maploc[df$tcn_estimate < 4], df$tcn_estimate[df$tcn_estimate < 4], col = "#9FB6CD", pch=20, cex=0.1)
  points(df$maploc[df$tcn_estimate >= 4], rep(4, sum(df$tcn_estimate >= 4)), col = "navy", pch=20, cex=1)

  df <- read_cncf(j)
  df$lcn[is.na(df$lcn)] <- 1
  df <- df[,c("chrom", "loc.start", "loc.end", "tcn", "lcn")]
  colnames(df) <- c("chrom", "start", "end", "tcn", "lcn")
  df$chrom <- as.character(df$chrom)
  df$chrom[df$chrom == "23"] <- "X"
  df <- df[df$chrom == k,]
  segments(df$start, df$tcn, df$end, df$tcn, lwd = 2, col = "#DC143C")
  segments(df$start, df$lcn, df$end, df$lcn, lwd = 2, col = "#27408B")
  dev.off()
}

## ---- Figure 2C: copy-number heatmap
# Reviewed chromothripsis chromosomes; amplified = a segment >= 3x ploidy or an amplified gene on that chromosome
bracket <- function(x) ifelse(is.na(x) | x == "", "", paste0("[", gsub(",", "]-[", x), "]"))
ctx_rv <- read.csv(file.path(data_dir, "chromothripsis_chromosomes.csv"), header = TRUE, as.is = TRUE)
ctx_rv <- ctx_rv[ctx_rv$drawn_in_fig2c == "yes", ]
ctx_rv <- ctx_rv[order(ctx_rv$fig2c_row), ]
ctx_rv$chr_ctx <- bracket(ctx_rv$chromothripsis_chroms)
ctx_rv$amp_union <- bracket(ctx_rv$amplified_chroms)
modcol <- c("#3182BD","#9ECAE1","#F0FFFF","#FDCC8A","#F79763","#F2663D","#E42127","#BB1E3A","#961C46","#6A2539","#412028","#000000")
if (has_protected("facets_segments.csv")) {
  pdf(file.path(out_dir, "Figure2C.heatmap.pdf"), height = 5.8, width = 9)
  par(mar = c(2, 6.1, 2, 2.1))
  plot(NULL, xlim = c(hg19$add_values[1], hg19$add_values[nrow(hg19)]+hg19$length[nrow(hg19)]), ylim = c(0, nrow(ctx_rv)), ylab = "", xlab = "", las=1, xaxt = "n", yaxt = "n", frame = FALSE, main = paste0("CN profiles of lung carcinoids with chromothripsis (n=", nrow(ctx_rv), ")"))
  axis(side = 1, labels = F, at = hg19$add_values)
  axis(side = 2, at = c(1:nrow(ctx_rv))-0.5, labels = FALSE)
  mtext(ctx_rv$study_id, side = 2, at = c(1:nrow(ctx_rv))-0.5, las = 1, line = 1, cex = 0.6)  # every label drawn (axis() drops overlapping ones)
  title(ylab = "Sample", line = 4.5)
  abline(v = hg19$add_values, col = "darkgray")
  text(x = hg19$text_location[1:24], y = -3, labels = hg19$chr[1:24], xpd=NA)
  for (i in 1:nrow(ctx_rv)){
    df <- read_cncf(ctx_rv$sample_id[i])
    df <- df[,c("chrom", "loc.start", "loc.end", "tcn.em", "lcn.em")]
    colnames(df) <- c("chrom", "start", "end", "tcn", "lcn")
    df$chrom <- as.character(df$chrom)
    df$chrom[df$chrom == "23"] <- "X"
    df$plot.start <- 0
    df$plot.end <- 0
    for (j in unique(df$chrom)){
      df$plot.start[df$chrom == j] <- df$start[df$chrom == j] + hg19$add_values[hg19$chr == j]
      df$plot.end[df$chrom == j] <- df$end[df$chrom == j] + hg19$add_values[hg19$chr == j]
    }
    df$tcn[df$tcn > 11] <- 11
    for (j in 1:nrow(df)){
      rect(df$plot.start[j], i-1, df$plot.end[j], i, col = modcol[df$tcn[j]+1], border = NA)
    }
    # Reviewed chromosomes: pink if amplified by either rule, black otherwise
    for (j in strsplit(ctx_rv$chr_ctx[i], "-", fixed = T)[[1]]){
      k <- str_sub(j, 2, nchar(j)-1)
      polygon(c(hg19$add_values[hg19$chr == k], hg19$add_values[hg19$chr == k] + hg19$length[hg19$chr == k], hg19$add_values[hg19$chr == k] + hg19$length[hg19$chr == k], hg19$add_values[hg19$chr == k]), c(i-1,i-1,i,i), lwd = 1,
              border = ifelse(j %in% strsplit(ctx_rv$amp_union[i], "-", fixed = T)[[1]], "#FF1493", "black"))
    }
  }
  legend("topright", legend = c(0:11), fill=modcol)
  dev.off()
}

## ---- Figure 2C, bottom: average copy number
if (has_protected("facets_segments.csv", "facets_fits.csv")) {
  # Create GRanges object for CNV segments and compute disjoint regions with average CNV values
  gr_list <- GRangesList()
  for (j in sa$SAMPLE_ID[sa$fig2c_mean_track]){
    df <- read_cncf(j)
    cnvdf <- df
    cnvdf$chrom <- as.character(cnvdf$chrom)
    cnvdf$chrom[cnvdf$chrom == "23"] <- "X"
    cnvdf$chrom <- paste0("chr", cnvdf$chrom)
    cnvdf <- cnvdf[,c("chrom", "loc.start", "loc.end", "tcn.em")]
    colnames(cnvdf) <- c("seqnames", "start", "end", "value")
    gr <- makeGRangesFromDataFrame(cnvdf, ignore.strand = T, keep.extra.columns = T)
    gr_list <- c(gr_list, GRangesList(gr))
  }
  ul <- unlist(gr_list)
  gr <- disjoin(ul, with.revmap = T)
  revmap <- mcols(gr)$revmap
  gr_values <- extractList(mcols(ul)$value, revmap)
  mcols(gr)$value <- mean(gr_values)
  seqlengths(gr) <- hg19$length[1:23]

  df <- data.frame(gr)
  df <- df[,c("seqnames", "start", "end", "value")]
  colnames(df)[1] <- "chrom"
  colnames(df)[4] <- "avg"
  df$plot.start <- 0
  df$plot.end <- 0
  for (i in unique(df$chrom)){
    df$plot.start[df$chrom == i] <- df$start[df$chrom == i] + hg19$add_values[hg19$chr == strsplit(i, "chr", fixed = T)[[1]][2]]
    df$plot.end[df$chrom == i] <- df$end[df$chrom == i] + hg19$add_values[hg19$chr == strsplit(i, "chr", fixed = T)[[1]][2]]
  }

  pdf(file.path(out_dir, "Figure2C.average_copy_number.pdf"), height = 3, width = 9)
  par(mar = c(2, 6.1, 2, 2.1))
  plot(NULL, xlim = c(hg19$add_values[1], hg19$add_values[nrow(hg19)]), ylim = c(0, 10), ylab = "Copy number", xlab = "", las=1, xaxt = "n", frame = FALSE, main = paste0("Average CN of lung carcinoids with chromothripsis (n=", sum(sa$fig2c_mean_track), ")"))
  axis(side = 1, labels = F, at = hg19$add_values)
  text(x = hg19$text_location[1:23], y = -1, labels = hg19$chr[1:23], xpd=NA)
  abline(v = hg19$add_values, col = "gray")
  for (i in c("MYCL", "MDM4", "EIF1AX", "CCND1", "CDK4", "MDM2", "RB1", "TP53")){
    abline(v = genedf$start[genedf$gene == i] + hg19$add_values[hg19$chr == genedf$chromosome[genedf$gene == i]], col = "pink")
  }
  for (i in c("MEN1", "ARID1A", "ATM")){
    abline(v = genedf$start[genedf$gene == i] + hg19$add_values[hg19$chr == genedf$chromosome[genedf$gene == i]], col = "lightblue")
  }
  for (i in c("RB1", "TP53")){
    abline(v = genedf$start[genedf$gene == i] + hg19$add_values[hg19$chr == genedf$chromosome[genedf$gene == i]], col = "lightgreen")
  }
  segments(x0 = df$plot.start, y0 = df$avg, x1 = df$plot.end, y1 = df$avg, col = "darkblue", lwd = 2)
  dev.off()
}

## ---- Figure 2F: LNT041 chromosome 1
if (has_protected("facets_segments.csv", "facets_fits.csv", "probe_logratio.csv")) {
  w <- "LNT041"
  j <- sa$SAMPLE_ID[sa$PATIENT_ID == w][1]
  k <- "1"
  # Chromothripsis case plotting using integer copy number from FACETS
  options(scipen = 999)

  # Chromosome plot
  pdf(file.path(out_dir, "Figure2F.LNT041_chr1.pdf"), height = 4, width = 6)
  plot(c(), xlim = c(1, hg19$length[hg19$chr == k]), ylim = c(0, 20), frame = F, xlab = "Position", ylab = "Copy number", main = paste0("Chromosome ", k, " chromothripsis in ", w), las = 1)

  df <- probe_lr[probe_lr$sample == j,]
  stopifnot(nrow(df) > 0)
  df$start <- as.numeric(sub("^.*:([0-9]+)-.*$", "\\1", df$region))
  df$end <- as.numeric(sub("^.*-([0-9]+)$", "\\1", df$region))
  f <- sa$purity[sa$SAMPLE_ID == j]
  p <- sa$ploidy[sa$SAMPLE_ID == j]
  df$tcn_estimate <- ((f*p + (1-f)*2)*2^df$lr - (1-f)*2)/f
  df$maploc <- round((df$start + df$end)/2)
  df <- df[df$chr == k & is.finite(df$tcn_estimate),]
  points(df$maploc, df$tcn_estimate, col = "#9FB6CD", pch=20, cex=0.1)

  df <- read_cncf(j)
  df$lcn[is.na(df$lcn)] <- 1
  df <- df[,c("chrom", "loc.start", "loc.end", "tcn", "lcn")]
  colnames(df) <- c("chrom", "start", "end", "tcn", "lcn")
  df$chrom <- as.character(df$chrom)
  df$chrom[df$chrom == "23"] <- "X"
  df <- df[df$chrom == k,]
  segments(df$start, df$tcn, df$end, df$tcn, lwd = 1, col = "#DC143C")
  segments(df$start, df$lcn, df$end, df$lcn, lwd = 1, col = "#27408B")
  for (i in c("MYCL", "ARID1A")){
    abline(v = genedf$start[genedf$gene == i], col = "pink")
  }

  rect(cytoband$start[cytoband$chr == k], -2, cytoband$end[cytoband$chr == k], -1, col = cytoband$color[cytoband$chr == k], xpd = T, lwd = 0.5)
  dev.off()
}

## ---- Figure 2F: LNT238 chromosome 11
if (has_protected("facets_segments.csv", "facets_fits.csv", "probe_logratio.csv")) {
  w <- "LNT238"
  j <- sa$SAMPLE_ID[sa$PATIENT_ID == w][1]
  k <- "11"
  # Chromothripsis case plotting using integer copy number from FACETS
  options(scipen = 999)

  # Chromosome plot (y-axis 0-25 so the CCND1 amplicon, FACETS TCN 21 and probe TCN up to 24.6, is shown)
  pdf(file.path(out_dir, "Figure2F.LNT238_chr11.pdf"), height = 4, width = 3.7)
  plot(c(), xlim = c(1, hg19$length[hg19$chr == k]), ylim = c(0, 25), frame = F, xlab = "Position", ylab = "Copy number", main = paste0("Chromosome ", k, " chromothripsis in ", w), las = 1)

  df <- probe_lr[probe_lr$sample == j,]
  stopifnot(nrow(df) > 0)
  df$start <- as.numeric(sub("^.*:([0-9]+)-.*$", "\\1", df$region))
  df$end <- as.numeric(sub("^.*-([0-9]+)$", "\\1", df$region))
  f <- sa$purity[sa$SAMPLE_ID == j]
  p <- sa$ploidy[sa$SAMPLE_ID == j]
  df$tcn_estimate <- ((f*p + (1-f)*2)*2^df$lr - (1-f)*2)/f
  df$maploc <- round((df$start + df$end)/2)
  df <- df[df$chr == k & is.finite(df$tcn_estimate),]
  points(df$maploc, df$tcn_estimate, col = "#9FB6CD", pch=20, cex=0.1)

  df <- read_cncf(j)
  df$lcn[is.na(df$lcn)] <- 1
  df <- df[,c("chrom", "loc.start", "loc.end", "tcn", "lcn")]
  colnames(df) <- c("chrom", "start", "end", "tcn", "lcn")
  df$chrom <- as.character(df$chrom)
  df$chrom[df$chrom == "23"] <- "X"
  df <- df[df$chrom == k,]
  segments(df$start, df$tcn, df$end, df$tcn, lwd = 1, col = "#DC143C")
  segments(df$start, df$lcn, df$end, df$lcn, lwd = 1, col = "#27408B")
  for (i in c("MEN1", "CCND1", "ATM")){
    abline(v = genedf$start[genedf$gene == i], col = "pink")
  }

  rect(cytoband$start[cytoband$chr == k], -2, cytoband$end[cytoband$chr == k], -1, col = cytoband$color[cytoband$chr == k], xpd = T, lwd = 0.5)
  dev.off()
}
