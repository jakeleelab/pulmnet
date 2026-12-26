# Figure 3: neuroendocrine tumors of three primary sites (panels A, B)
# Run from src/figure_codes: Rscript Figure3.R   (PDFs are written to output/)
source("common.R")
suppressPackageStartupMessages({
  library(ComplexHeatmap)
})

hg19 <- read_reference("hg19.coordinates.csv")
genedf <- read_reference("genes.GRCh37.csv")
cytoband <- read_reference("cytoband.hg19.csv")
if (has_protected("facets_fits.csv")) sa <- read_protected("facets_fits.csv")          # purity and ploidy per tumor

## ---- Figure 3A: oncoprints
geneofi_net <- c("EIF1AX", "ARID1A", "MEN1", "DAXX", "ATRX", "ATM", "SETD2", "KRAS", "PTEN", "TSC2", "CDKN1B", "CDKN2A", "CDKN2B", "CCND1", "MDM2", "CDK4", "MDM4", "MYCL", "RB1", "TP53")
rows <- c("WGD", "Chromothripsis", geneofi_net)
cohorts <- c(pancnet = "Pancreatic NETs", carcinoid = "Pulmonary carcinoids/NETs", ginet = "Gastrointestinal NETs")

# Row x patient matrix per cohort, chromothripsis cases first and then genes in row order
net <- read.csv(file.path(data_dir, "net_alterations.csv"), header = TRUE, as.is = TRUE)
mats <- lapply(names(cohorts), function(k) {
  d <- net[net$cohort == k, ]
  m <- t(as.matrix(d[, rows]))
  m[is.na(m)] <- ""
  colnames(m) <- d$study_id
  for (r in rev(c("Chromothripsis", geneofi_net))) m <- m[, order(m[r, ], decreasing = TRUE)]
  m
})
names(mats) <- names(cohorts)
n_pt <- sapply(mats, ncol)

# Alteration frequency and enrichment (each cohort vs the other two pooled)
altered <- sapply(mats, function(m) rowSums(m != ""))
pct <- sweep(altered, 2, n_pt[colnames(altered)], "/")
enr <- expand.grid(row = rows, cohort = names(cohorts), stringsAsFactors = FALSE)
for (i in seq_len(nrow(enr))) {
  r <- enr$row[i]; k <- enr$cohort[i]
  a <- altered[r, k]; n <- n_pt[k]
  b <- sum(altered[r, setdiff(names(cohorts), k)]); nb <- sum(n_pt[setdiff(names(cohorts), k)])
  ft <- fisher.test(matrix(c(a, n - a, b, nb - b), 2))
  enr$n_altered[i] <- a; enr$n[i] <- n; enr$pct[i] <- a / n
  enr$n_altered_others[i] <- b; enr$n_others[i] <- nb; enr$pct_others[i] <- b / nb
  enr$odds_ratio[i] <- unname(ft$estimate); enr$p[i] <- ft$p.value
}
enr$fdr <- p.adjust(enr$p, method = "BH")
enr$enriched <- enr$fdr < 0.1 & enr$pct > enr$pct_others
shade <- matrix(enr$enriched, nrow = length(rows), dimnames = list(rows, names(cohorts)))
write.table(enr, file.path(out_dir, "Figure3A.enrichment.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(round(100 * pct))
print(enr[enr$enriched, c("row", "cohort", "n_altered", "n", "pct", "pct_others", "odds_ratio", "fdr")])

col <- c(missense = "#006400", nonsense = "#000000", splice = "#FF34B3", inframe = "#CD0000", frameshift = "#0000CD",
         mutation = "#8B4513", Amp = "#EE2C2C", Del = "#00688B", sv = "#9ACD32", upstrea_reg = "#00BFFF", nonstop = "#800080",
         wgd = "#000000", chromothripsis = "#800080")
bg_col <- "#E0E0E0"
shade_col <- "#F4C7CF"

rect_fun <- function(fill, wf, hf) {
  force(fill); force(wf); force(hf)  # evaluate now: these closures are created in a loop
  function(x, y, w, h, j, i) grid.rect(x, y, w * wf, h * hf, gp = gpar(fill = fill, col = NA))
}
make_alter_fun <- function(shade_rows) {
  af <- list(background = function(x, y, w, h, j, i) grid.rect(x, y, w * 0.9, h * 0.9, gp = gpar(fill = ifelse(shade_rows[i], shade_col, bg_col), col = NA)),
             Amp = rect_fun(col["Amp"], 0.9, 0.9), Del = rect_fun(col["Del"], 0.9, 0.9),
             sv = rect_fun(col["sv"], 0.9, 0.7), wgd = rect_fun(col["wgd"], 0.9, 0.9),
             chromothripsis = rect_fun(col["chromothripsis"], 0.9, 0.9))
  for (t in c("missense", "nonsense", "splice", "inframe", "frameshift", "upstrea_reg", "nonstop", "mutation")) af[[t]] <- rect_fun(col[t], 0.7, 0.35)
  af
}

body_mm <- 260  # total width of the three panels; each panel is proportional to its patient count
make_op <- function(k, first) {
  m <- mats[[k]]
  oncoPrint(m, get_type = function(x) strsplit(x, ";")[[1]], alter_fun = make_alter_fun(shade[rows, k]), col = col,
            row_order = seq_len(nrow(m)), column_order = seq_len(ncol(m)),
            remove_empty_columns = FALSE, remove_empty_rows = FALSE,
            show_pct = FALSE, show_row_names = FALSE, top_annotation = NULL,
            left_annotation = if (first) rowAnnotation(lab = anno_text(rows, just = "right", location = unit(1, "npc"),
                                gp = gpar(fontsize = 10, fontface = ifelse(rows %in% geneofi_net, "italic", "plain")))) else NULL,
            right_annotation = rowAnnotation(pct = anno_text(sprintf("%d%%", round(100 * pct[rows, k])), gp = gpar(fontsize = 10))),
            column_title = sprintf("%s (n=%d)", cohorts[k], ncol(m)), column_title_gp = gpar(fontsize = 11),
            width = unit(body_mm * ncol(m) / sum(n_pt), "mm"), show_heatmap_legend = FALSE, name = k)
}
ht <- make_op("pancnet", TRUE) + make_op("carcinoid", FALSE) + make_op("ginet", FALSE)

lgd_labels <- c(missense = "missense", nonsense = "nonsense", splice = "splice site", frameshift = "frameshift indel",
                inframe = "inframe indel", upstrea_reg = "5' flank/UTR", nonstop = "nonstop", mutation = "mutation (class not recorded)",
                Del = "deep deletion", Amp = "amplification", sv = "rearrangement")
present <- names(lgd_labels)[names(lgd_labels) %in% unlist(strsplit(unlist(mats), ";"))]
lgd <- packLegend(Legend(labels = lgd_labels[present], legend_gp = gpar(fill = col[present]), title = "Genomic alterations", nrow = 2),
                  Legend(labels = "FDR < 0.1 enriched", legend_gp = gpar(fill = shade_col), title = " "),
                  direction = "horizontal")

pdf(file.path(out_dir, "Figure3A.oncoprint_three_sites.pdf"), height = 5.5, width = 13)
draw(ht, heatmap_legend_list = list(lgd), heatmap_legend_side = "bottom", ht_gap = unit(4, "mm"))
dev.off()

## ---- Figure 3B: PNT172, pancreatic NET
if (has_protected("facets_segments.csv", "facets_fits.csv", "facets_snp_logratio.csv")) {
  options(scipen = 999)
  w <- "PNT172"
  j <- "PNT172-T01"
  genes <- c(CCND1 = 0, CDK4 = 1, MDM2 = 0) # label to the left (1) or right (0) of the line

  snp <- read_protected("facets_snp_logratio.csv")
  probe <- snp[snp$sample_id == j, ]
  probe$chrom <- as.character(probe$chrom)
  probe$chrom[probe$chrom == "23"] <- "X"
  f <- sa$purity[sa$SAMPLE_ID == j]
  p <- sa$ploidy[sa$SAMPLE_ID == j]
  probe$tcn_estimate <- ((f*p + (1-f)*2)*2^probe$cnlr - (1-f)*2)/f

  seg <- read_cncf(j)
  seg$lcn[is.na(seg$lcn)] <- 1
  seg <- seg[,c("chrom", "loc.start", "loc.end", "tcn", "lcn")]
  colnames(seg) <- c("chrom", "start", "end", "tcn", "lcn")
  seg$chrom <- as.character(seg$chrom)
  seg$chrom[seg$chrom == "23"] <- "X"

  pdf(file.path(out_dir, "Figure3B.PNT172_chr11_12.pdf"), height = 3.5, width = 8)
  par(mfrow = c(1, 2), oma = c(0, 0, 1.5, 0), mar = c(3.5, 4.1, 1.5, 1.1))
  for (k in c("11", "12")){
    plot(c(), xlim = c(1, hg19$length[hg19$chr == k]), ylim = c(0, 50), frame = F, xaxt = "n", xlab = "", ylab = "Copy number", las = 1)
    df <- probe[probe$chrom == k,]
    points(df$maploc, df$tcn_estimate, col = "#9FB6CD", pch=20, cex=0.3)
    df <- seg[seg$chrom == k,]
    segments(df$start, df$tcn, df$end, df$tcn, lwd = 2, col = "#DC143C")
    segments(df$start, df$lcn, df$end, df$lcn, lwd = 2, col = "#27408B")
    for (i in names(genes)[names(genes) %in% genedf$gene[genedf$chromosome == k]]){
      abline(v = genedf$start[genedf$gene == i], col = "pink")
      text(genedf$start[genedf$gene == i], 50, labels = i, adj = c(genes[i], 0), font = 3, cex = 0.8, xpd = T)
    }
    rect(cytoband$start[cytoband$chr == k], -5, cytoband$end[cytoband$chr == k], -2.5, col = cytoband$color[cytoband$chr == k], xpd = T, lwd = 0.5)
    mtext(paste0("Chromosome ", k), side = 1, line = 1.5)
  }
  mtext(paste0(j, " (pancreatic NET)"), outer = T, line = 0.5, adj = 0)
  dev.off()
}

## ---- Figure 3B: GNT172, small intestinal NET
if (has_protected("facets_segments.csv", "facets_fits.csv", "facets_snp_logratio.csv")) {
  options(scipen = 999)
  w <- "GNT172"
  j <- "GNT172-T01"
  genes <- c(CCND1 = 1, PAK1 = 0, CDK4 = 1, MDM2 = 0) # label to the left (1) or right (0) of the line

  snp <- read_protected("facets_snp_logratio.csv")
  probe <- snp[snp$sample_id == j, ]
  probe$chrom <- as.character(probe$chrom)
  probe$chrom[probe$chrom == "23"] <- "X"
  f <- sa$purity[sa$SAMPLE_ID == j]
  p <- sa$ploidy[sa$SAMPLE_ID == j]
  probe$tcn_estimate <- ((f*p + (1-f)*2)*2^probe$cnlr - (1-f)*2)/f

  seg <- read_cncf(j)
  seg$lcn[is.na(seg$lcn)] <- 1
  seg <- seg[,c("chrom", "loc.start", "loc.end", "tcn", "lcn")]
  colnames(seg) <- c("chrom", "start", "end", "tcn", "lcn")
  seg$chrom <- as.character(seg$chrom)
  seg$chrom[seg$chrom == "23"] <- "X"

  pdf(file.path(out_dir, "Figure3B.GNT172_chr11_12.pdf"), height = 3.5, width = 8)
  par(mfrow = c(1, 2), oma = c(0, 0, 1.5, 0), mar = c(3.5, 4.1, 1.5, 1.1))
  for (k in c("11", "12")){
    plot(c(), xlim = c(1, hg19$length[hg19$chr == k]), ylim = c(0, 50), frame = F, xaxt = "n", xlab = "", ylab = "Copy number", las = 1)
    df <- probe[probe$chrom == k,]
    points(df$maploc, df$tcn_estimate, col = "#9FB6CD", pch=20, cex=0.3)
    df <- seg[seg$chrom == k,]
    segments(df$start, df$tcn, df$end, df$tcn, lwd = 2, col = "#DC143C")
    segments(df$start, df$lcn, df$end, df$lcn, lwd = 2, col = "#27408B")
    for (i in names(genes)[names(genes) %in% genedf$gene[genedf$chromosome == k]]){
      abline(v = genedf$start[genedf$gene == i], col = "pink")
      text(genedf$start[genedf$gene == i], 50, labels = i, adj = c(genes[i], 0), font = 3, cex = 0.8, xpd = T)
    }
    rect(cytoband$start[cytoband$chr == k], -5, cytoband$end[cytoband$chr == k], -2.5, col = cytoband$color[cytoband$chr == k], xpd = T, lwd = 0.5)
    mtext(paste0("Chromosome ", k), side = 1, line = 1.5)
  }
  mtext(paste0(j, " (GI NET)"), outer = T, line = 0.5, adj = 0)
  dev.off()
}
