# Supplementary Figures 4, 10, 11 and 12
# Run from src/figure_codes: Rscript SupplementaryFigures.R   (PDFs are written to output/)
source("common.R")
suppressPackageStartupMessages({
  library(survival)
  library(survminer)
  library(pROC)
  library(ComplexHeatmap)
  library(circlize)
})

## ---- Supplementary Figure 4: allele-specific copy number of the 38 tumors in Figure 2C
hg19 <- read_reference("hg19.coordinates.csv")
# Reviewed chromothripsis chromosomes; amplified = a segment >= 3x ploidy or an amplified gene on that chromosome
bracket <- function(x) ifelse(is.na(x) | x == "", "", paste0("[", gsub(",", "]-[", x), "]"))
ctx_rv <- read.csv(file.path(data_dir, "chromothripsis_chromosomes.csv"), header = TRUE, as.is = TRUE)
ctx_rv <- ctx_rv[ctx_rv$drawn_in_fig2c == "yes", ]
ctx_rv <- ctx_rv[order(ctx_rv$fig2c_row), ]
ctx_rv$chr_ctx <- bracket(ctx_rv$chromothripsis_chroms)
ctx_rv$amp_union <- bracket(ctx_rv$amplified_chroms)
modcol <- c("#3182BD","#9ECAE1","#F0FFFF","#FDCC8A","#F79763","#F2663D","#E42127","#BB1E3A","#961C46","#6A2539","#412028","#000000")
if (has_protected("facets_segments.csv")) {
  pdf(file.path(out_dir, "SupplementaryFigure4.copy_number_profiles.pdf"), height = 14, width = 14)
  par(mfrow = c(10,4))
  par(mar = c(2, 4.1, 2, 2.1))
  for (i in rev(1:nrow(ctx_rv))){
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

    plot(NULL, xlim = c(hg19$add_values[1], hg19$add_values[nrow(hg19)]+hg19$length[nrow(hg19)]), ylim = c(0, 20), ylab = "Allelic copy number", xlab = "", las=1, xaxt = "n", frame = FALSE, main = ctx_rv$study_id[i], lwd = 2/3)
    axis(side = 1, labels = F, at = hg19$add_values, lwd = 2/3)
    text(x = hg19$text_location[1:24], y = -3, labels = hg19$chr[1:24], xpd=NA)
    abline(v = hg19$add_values, col = "gray", lwd = 2/3)
    segments(x0 = df$plot.start[df$tcn < 20], y0 = df$tcn[df$tcn < 20], x1 = df$plot.end[df$tcn < 20], y1 = df$tcn[df$tcn < 20], col = "red", lwd = 1, lend = 0)
    if (nrow(df[df$tcn >= 20,]) != 0){
      segments(x0 = df$plot.start[df$tcn >= 20], y0 = 20, x1 = df$plot.end[df$tcn >= 20], y1 = 20, col = "navy", lwd = 3)
    }
    segments(x0 = df$plot.start, y0 = df$lcn, x1 = df$plot.end, y1 = df$lcn, col = "blue", lwd = 1, lend = 0)
    for (j in strsplit(ctx_rv$chr_ctx[i], "-", fixed = T)[[1]]){
      if (j %in% strsplit(ctx_rv$amp_union[i], "-", fixed = T)[[1]]){
        j <- str_sub(j, 2, nchar(j)-1)
        polygon(c(hg19$add_values[hg19$chr == j], hg19$add_values[hg19$chr == j] + hg19$length[hg19$chr == j], hg19$add_values[hg19$chr == j] + hg19$length[hg19$chr == j], hg19$add_values[hg19$chr == j]), c(-1,-1,21,21), col = rgb(1,0,1,0.3), border=F)
      } else {
        j <- str_sub(j, 2, nchar(j)-1)
        polygon(c(hg19$add_values[hg19$chr == j], hg19$add_values[hg19$chr == j] + hg19$length[hg19$chr == j], hg19$add_values[hg19$chr == j] + hg19$length[hg19$chr == j], hg19$add_values[hg19$chr == j]), c(-1,-1,21,21), col = rgb(0,1,1,0.3), border=F)
      }
    }
  }
  dev.off()
}

## ---- Supplementary Figure 10A: univariable analyses
if (has_protected("survival.csv")) {
  # Univariate survival analysis for summary figure
  sdf <- ca
  sdf$never_smoking <- "00_other"
  sdf$never_smoking[sdf$SMOKING == "never"] <- "01_never"
  sdf$stage_IV <- "00_other"
  sdf$stage_IV[sdf$stage_simple == "IV"] <- "01_stageIV"
  sdf$typical_carcinoid <- "00_other"
  sdf$typical_carcinoid[sdf$histology == "01_typical_carcinoid"] <- "01_typical_carcinoid"
  sdf$chromothripsis <- "00_other"
  sdf$chromothripsis[sdf$gen_group == "1_chromothripsis"] <- "01_chromothripsis"

  varlist <- c("dic_age_dx", "SEX", "never_smoking", "stage_IV", "typical_carcinoid", "dic_ki67", "dic_fga", "dic_wgd", "chromothripsis")

  pulmnetgenes <- c("EIF1AX", "ARID1A", "ARID1B", "ARID2", "PBRM1", "MEN1", "KMT2A", "KMT2D", "KDM5C", "ATM", "BAP1", "KRAS", "NF1", "PTEN", "AKT3", "TSC1", "CCND1", "CCND2", "CCND3", "CDK4", "MDM2", "MDM4", "MYCL", "CDKN2A", "SMARCA4", "SMARCB1", "TERT", "MGA", "SF3B1", "U2AF1", "CDKN1B", "RB1", "TP53")
  geneofi <- c("EIF1AX", "ARID1A", "ARID1B", "ARID2", "PBRM1", "MEN1", "KMT2A", "KMT2D", "KDM5C", "ATM", "KRAS", "NF1", "CCND1", "CDK4", "MDM4", "MYCL")

  # OS univariate analysis
  osdf <- data.frame(matrix(ncol = 6, nrow = 0))
  colnames(osdf) <- c("variable", "number", "logrank_p", "coxph_hr", "cilower", "ciupper")

  pdf(file.path(out_dir, "SupplementaryFigure10A.univariate_OS.pdf"), height=18, width=12)
  par(mfrow = c(4, 3))
  sdf$var <- ""
  for (i in varlist){
    sdf$var <- sdf[,i]
    if (min(table(sdf$var)) >= 3 & min(table(sdf$var, sdf$os_event2)) > 0){
      plot(survfit(Surv(os_month, os_event2) ~ var, data = sdf), col=c("grey", "darkblue"), las=1, xlab = "Time (months)", ylab = "Fraction of survival (%)", main = paste0(i, " log rank p=", survdiff(Surv(os_month, os_event2) ~ var, data = sdf)$p))
      legend("topright", legend = c(paste0(names(table(sdf$var))[1], " n=", as.vector(table(sdf$var)[1])), paste0(names(table(sdf$var))[2], " n=", as.vector(table(sdf$var)[2]))), fill=c("grey", "darkblue"))
      osdf[nrow(osdf)+1,] <- c("", NA, NA, NA, NA, NA)
      osdf$variable[nrow(osdf)] <- i
      osdf$number[nrow(osdf)] <- length(sdf$var[sdf$var != ""])
      osdf$logrank_p[nrow(osdf)] <- survdiff(Surv(os_month, os_event2) ~ var, data = sdf)$p
      osdf$coxph_hr[nrow(osdf)] <- as.vector(exp(coef(coxph(Surv(os_month, os_event2) ~ var, data = sdf))))
      osdf$cilower[nrow(osdf)] <- as.vector(exp(confint(coxph(Surv(os_month, os_event2) ~ var, data = sdf)))[1])
      osdf$ciupper[nrow(osdf)] <- as.vector(exp(confint(coxph(Surv(os_month, os_event2) ~ var, data = sdf)))[2])
    }
  }
  for (i in geneofi){
    sdf$var <- sdf[,i]
    sdf$var[sdf$var != ""] <- paste0("var_", i)
    sdf$var[sdf$var == ""] <- "reference"
    if (min(table(sdf$var)) >= 3 & min(table(sdf$var, sdf$os_event2)) > 0){
      plot(survfit(Surv(os_month, os_event2) ~ var, data = sdf), col=c("grey", "darkred"), las=1, xlab = "Time (months)", ylab = "Fraction of survival (%)", main = paste0(i, " log rank p=", survdiff(Surv(os_month, os_event2) ~ var, data = sdf)$p))
      legend("topright", legend = c(paste0(names(table(sdf$var))[1], " n=", as.vector(table(sdf$var)[1])), paste0(names(table(sdf$var))[2], " n=", as.vector(table(sdf$var)[2]))), fill=c("grey", "darkred"))
      osdf[nrow(osdf)+1,] <- c("", NA, NA, NA, NA, NA)
      osdf$variable[nrow(osdf)] <- i
      osdf$number[nrow(osdf)] <- length(sdf$var[sdf$var != ""])
      osdf$logrank_p[nrow(osdf)] <- survdiff(Surv(os_month, os_event2) ~ var, data = sdf)$p
      osdf$coxph_hr[nrow(osdf)] <- as.vector(exp(coef(coxph(Surv(os_month, os_event2) ~ var, data = sdf))))
      osdf$cilower[nrow(osdf)] <- as.vector(exp(confint(coxph(Surv(os_month, os_event2) ~ var, data = sdf)))[1])
      osdf$ciupper[nrow(osdf)] <- as.vector(exp(confint(coxph(Surv(os_month, os_event2) ~ var, data = sdf)))[2])
    }
  }
  dev.off()

  osdf$fdr <- p.adjust(osdf$logrank_p, method = "BH")
  osdf[osdf$fdr < 0.05,]

  # DSS univariate analysis
  dssdf <- data.frame(matrix(ncol = 6, nrow = 0))
  colnames(dssdf) <- c("variable", "number", "logrank_p", "coxph_hr", "cilower", "ciupper")

  pdf(file.path(out_dir, "SupplementaryFigure10A.univariate_CSS.pdf"), height=18, width=12)
  par(mfrow = c(4, 3))
  sdf$var <- ""
  for (i in varlist){
    sdf$var <- sdf[,i]
    if (min(table(sdf$var)) >= 3 & min(table(sdf$var, sdf$dss_event)) > 0){
      plot(survfit(Surv(os_month, dss_event) ~ var, data = sdf), col=c("grey", "darkblue"), las=1, xlab = "Time (months)", ylab = "Fraction of survival (%)", main = paste0(i, " log rank p=", survdiff(Surv(os_month, dss_event) ~ var, data = sdf)$p))
      legend("topright", legend = c(paste0(names(table(sdf$var))[1], " n=", as.vector(table(sdf$var)[1])), paste0(names(table(sdf$var))[2], " n=", as.vector(table(sdf$var)[2]))), fill=c("grey", "darkblue"))
      dssdf[nrow(dssdf)+1,] <- c("", NA, NA, NA, NA, NA)
      dssdf$variable[nrow(dssdf)] <- i
      dssdf$number[nrow(dssdf)] <- length(sdf$var[sdf$var != ""])
      dssdf$logrank_p[nrow(dssdf)] <- survdiff(Surv(os_month, dss_event) ~ var, data = sdf)$p
      dssdf$coxph_hr[nrow(dssdf)] <- as.vector(exp(coef(coxph(Surv(os_month, dss_event) ~ var, data = sdf))))
      dssdf$cilower[nrow(dssdf)] <- as.vector(exp(confint(coxph(Surv(os_month, dss_event) ~ var, data = sdf)))[1])
      dssdf$ciupper[nrow(dssdf)] <- as.vector(exp(confint(coxph(Surv(os_month, dss_event) ~ var, data = sdf)))[2])
    }
  }
  for (i in geneofi){
    sdf$var <- sdf[,i]
    sdf$var[sdf$var != ""] <- paste0("var_", i)
    sdf$var[sdf$var == ""] <- "reference"
    if (min(table(sdf$var)) >= 3 & min(table(sdf$var, sdf$dss_event)) > 0){
      plot(survfit(Surv(os_month, dss_event) ~ var, data = sdf), col=c("grey", "darkred"), las=1, xlab = "Time (months)", ylab = "Fraction of survival (%)", main = paste0(i, " log rank p=", survdiff(Surv(os_month, dss_event) ~ var, data = sdf)$p))
      legend("topright", legend = c(paste0(names(table(sdf$var))[1], " n=", as.vector(table(sdf$var)[1])), paste0(names(table(sdf$var))[2], " n=", as.vector(table(sdf$var)[2]))), fill=c("grey", "darkred"))
      dssdf[nrow(dssdf)+1,] <- c("", NA, NA, NA, NA, NA)
      dssdf$variable[nrow(dssdf)] <- i
      dssdf$number[nrow(dssdf)] <- length(sdf$var[sdf$var != ""])
      dssdf$logrank_p[nrow(dssdf)] <- survdiff(Surv(os_month, dss_event) ~ var, data = sdf)$p
      dssdf$coxph_hr[nrow(dssdf)] <- as.vector(exp(coef(coxph(Surv(os_month, dss_event) ~ var, data = sdf))))
      dssdf$cilower[nrow(dssdf)] <- as.vector(exp(confint(coxph(Surv(os_month, dss_event) ~ var, data = sdf)))[1])
      dssdf$ciupper[nrow(dssdf)] <- as.vector(exp(confint(coxph(Surv(os_month, dss_event) ~ var, data = sdf)))[2])
    }
  }
  dev.off()

  dssdf$fdr <- p.adjust(dssdf$logrank_p, method = "BH")
  dssdf[dssdf$fdr < 0.05,]

  # RFS univariate analysis
  rfsdf <- data.frame(matrix(ncol = 6, nrow = 0))
  colnames(rfsdf) <- c("variable", "number", "logrank_p", "coxph_hr", "cilower", "ciupper")

  pdf(file.path(out_dir, "SupplementaryFigure10A.univariate_RFS.pdf"), height=18, width=12)
  par(mfrow = c(4, 3))
  sdf$var <- ""
  for (i in varlist){
    sdf$var <- sdf[,i]
    if (min(table(sdf$var[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection"])) >= 3 & min(table(sdf$var[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection"], sdf$recurrence[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection"])) > 0 & length(table(sdf$var[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection"])) == 2){
      plot(survfit(Surv(rfs_month, recurrence) ~ var, data = sdf[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection",]), col=c("grey", "darkblue"), las=1, xlab = "Time (months)", ylab = "Fraction of recurrence free (%)", main = paste0(i, " log rank p=", survdiff(Surv(rfs_month, recurrence) ~ var, data = sdf[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection",])$p))
      legend("topright", legend = c(paste0(names(table(sdf$var[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection"]))[1], " n=", as.vector(table(sdf$var[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection"])[1])), paste0(names(table(sdf$var[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection"]))[2], " n=", as.vector(table(sdf$var[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection"])[2]))), fill=c("grey", "darkblue"))
      rfsdf[nrow(rfsdf)+1,] <- c("", NA, NA, NA, NA, NA)
      rfsdf$variable[nrow(rfsdf)] <- i
      rfsdf$number[nrow(rfsdf)] <- length(sdf$var[sdf$var != "" & !is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection"])
      rfsdf$logrank_p[nrow(rfsdf)] <- survdiff(Surv(rfs_month, recurrence) ~ var, data = sdf[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection",])$p
      rfsdf$coxph_hr[nrow(rfsdf)] <- as.vector(exp(coef(coxph(Surv(rfs_month, recurrence) ~ var, data = sdf[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection",]))))
      rfsdf$cilower[nrow(rfsdf)] <- as.vector(exp(confint(coxph(Surv(rfs_month, recurrence) ~ var, data = sdf[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection",])))[1])
      rfsdf$ciupper[nrow(rfsdf)] <- as.vector(exp(confint(coxph(Surv(rfs_month, recurrence) ~ var, data = sdf[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection",])))[2])
    }
  }
  for (i in geneofi){
    sdf$var <- sdf[,i]
    sdf$var[sdf$var != ""] <- paste0("var_", i)
    sdf$var[sdf$var == ""] <- "reference"
    if (min(table(sdf$var[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection"])) >= 3 & min(table(sdf$var[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection"], sdf$recurrence[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection"])) > 0 & length(table(sdf$var[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection"])) == 2){
      plot(survfit(Surv(rfs_month, recurrence) ~ var, data = sdf[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection",]), col=c("grey", "darkred"), las=1, xlab = "Time (months)", ylab = "Fraction of recurrence free (%)", main = paste0(i, " log rank p=", survdiff(Surv(rfs_month, recurrence) ~ var, data = sdf[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection",])$p))
      legend("topright", legend = c(paste0(names(table(sdf$var[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection"]))[1], " n=", as.vector(table(sdf$var[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection"])[1])), paste0(names(table(sdf$var[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection"]))[2], " n=", as.vector(table(sdf$var[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection"])[2]))), fill=c("grey", "darkred"))
      rfsdf[nrow(rfsdf)+1,] <- c("", NA, NA, NA, NA, NA)
      rfsdf$variable[nrow(rfsdf)] <- i
      rfsdf$number[nrow(rfsdf)] <- length(sdf$var[sdf$var != "" & !is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection"])
      rfsdf$logrank_p[nrow(rfsdf)] <- survdiff(Surv(rfs_month, recurrence) ~ var, data = sdf[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection",])$p
      rfsdf$coxph_hr[nrow(rfsdf)] <- as.vector(exp(coef(coxph(Surv(rfs_month, recurrence) ~ var, data = sdf[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection",]))))
      rfsdf$cilower[nrow(rfsdf)] <- as.vector(exp(confint(coxph(Surv(rfs_month, recurrence) ~ var, data = sdf[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection",])))[1])
      rfsdf$ciupper[nrow(rfsdf)] <- as.vector(exp(confint(coxph(Surv(rfs_month, recurrence) ~ var, data = sdf[!is.na(sdf$rfs_month) & sdf$stage_simple != "IV" & sdf$histology != "03_no_resection",])))[2])
    }
  }
  dev.off()

  rfsdf$fdr <- p.adjust(rfsdf$logrank_p, method = "BH")
  rfsdf[rfsdf$fdr < 0.05,]

  sigdf <- as.data.frame(c("dic_age_dx", "SEX", "never_smoking", "stage_IV", "typical_carcinoid", "dic_ki67", "dic_fga", "dic_wgd", "chromothripsis", "KRAS", "NF1", "EIF1AX", "MEN1", "ARID1A", "CCND1", "MYCL"))
  colnames(sigdf) <- "variable"
  sigdf$os_fdr <- NA
  sigdf$os_hr <- NA
  sigdf$dss_fdr <- NA
  sigdf$dss_hr <- NA
  sigdf$rfs_fdr <- NA
  sigdf$rfs_hr <- NA
  for (i in 1:nrow(sigdf)){
    sigdf$os_fdr[i] <- ifelse(length(osdf$fdr[osdf$variable == sigdf$variable[i]]) != 0, osdf$fdr[osdf$variable == sigdf$variable[i]], NA)
    sigdf$os_hr[i] <- ifelse(length(osdf$coxph_hr[osdf$variable == sigdf$variable[i]]) != 0, osdf$coxph_hr[osdf$variable == sigdf$variable[i]], NA)
    sigdf$dss_fdr[i] <- ifelse(length(dssdf$fdr[dssdf$variable == sigdf$variable[i]]) != 0, dssdf$fdr[dssdf$variable == sigdf$variable[i]], NA)
    sigdf$dss_hr[i] <- ifelse(length(dssdf$coxph_hr[dssdf$variable == sigdf$variable[i]]) != 0, dssdf$coxph_hr[dssdf$variable == sigdf$variable[i]], NA)
    sigdf$rfs_fdr[i] <- ifelse(length(rfsdf$fdr[rfsdf$variable == sigdf$variable[i]]) != 0, rfsdf$fdr[rfsdf$variable == sigdf$variable[i]], NA)
    sigdf$rfs_hr[i] <- ifelse(length(rfsdf$coxph_hr[rfsdf$variable == sigdf$variable[i]]) != 0, rfsdf$coxph_hr[rfsdf$variable == sigdf$variable[i]], NA)
  }
  sigdf$os_hr <- as.numeric(sigdf$os_hr)
  sigdf$dss_hr <- as.numeric(sigdf$dss_hr)
  sigdf$rfs_hr <- as.numeric(sigdf$rfs_hr)

  # Creating grid heatmap
  mat <- as.matrix(sigdf[,c(2,4,6)]) # FDR -- SIZE
  mat <- -log10(mat)
  colnames(mat) <- c("OS", "DSS", "RFS")
  rownames(mat) <- sigdf$variable

  ## Legends: three extra rows appended at the bottom (RFS column), so no real result is overwritten
  legend_fdr <- c(0.05, 0.0001, 0.000001)
  mat_legend <- matrix(NA, nrow = 3, ncol = 3, dimnames = list(paste0("legend_FDR_", legend_fdr), colnames(mat)))
  mat_legend[,3] <- -log10(legend_fdr)
  mat <- rbind(mat, mat_legend)

  hr <- log10(as.matrix(sigdf[,c(3,5,7)])) # HR -- COLOR
  colnames(hr) <- c("OS", "DSS", "RFS")
  rownames(hr) <- sigdf$variable

  ## Legends: matching rows (log10(HR) = 0, i.e. white)
  hr_legend <- matrix(NA, nrow = 3, ncol = 3, dimnames = dimnames(mat_legend))
  hr_legend[,3] <- 0
  hr <- rbind(hr, hr_legend)

  col_fun <- circlize::colorRamp2(c(-1.5, 0, 1.5), c("blue", "white", "red"))

  # Generate the heatmap
  pdf(file.path(out_dir, "SupplementaryFigure10A.summary.pdf"), height=5, width=4)
  print(Heatmap(mat,
          name = "log10_HR", # no parentheses: "log10(HR)" breaks ComplexHeatmap's viewport lookup in the Jupyter R kernel
          heatmap_legend_param = list(title = "log10(HR)"),
          col = col_fun,
          rect_gp = gpar(type = "none"), # removes background rectangles

          cell_fun = function(j, i, x, y, width, height, fill){

            if (!is.na(mat[i,j]) && mat[i,j] > -log10(0.05)){
              grid.rect(x = x, y = y, width = width, height = height, gp = gpar(col = "grey", fill = NA))
              grid.circle(x = x, y = y, r = sqrt(mat[i,j])/250*sqrt(max(mat, na.rm = TRUE)), gp = gpar(fill = col_fun(hr[i,j]), col = "black", lwd = 1))
            } else {
              grid.rect(x = x, y = y, width = width, height = height, gp = gpar(col = "grey", fill = NA))
              grid.circle(x = x, y = y, r = sqrt(mat[i,j])/250*sqrt(max(mat, na.rm = TRUE)), gp = gpar(fill = col_fun(hr[i,j]), col = NA))
            }


          },

          cluster_rows = FALSE,
          cluster_columns = FALSE,
          row_names_side = "left",
          column_names_side = "top",      # <- move labels to top
          column_names_rot = 0,           # <- make them horizontal
          column_names_gp = gpar(fontsize = 12),
          row_names_gp = gpar(fontsize = 12),
          column_title = "Hazard Ratio Encoded in Color\nCircle Size = -log10(FDR)"))
  dev.off()
}

## ---- Supplementary Figure 10B: carcinoid-specific survival
if (has_protected("survival.csv")) {
  # Carcinoid-specific survival by gen_group, truncated at 10 years (120 months); number at risk every 24 months
  # Log-rank p is from the full follow-up (same test as the untruncated plot); only the display is cut at 120 months.
  km_dat <- ca
  km_fit <- survfit(Surv(os_month, dss_event) ~ gen_group, data = km_dat)
  tp10 <- seq(0, 120, by = 24)
  groups <- levels(as.factor(km_dat$gen_group))
  nr10 <- t(sapply(groups, function(grp) summary(survfit(Surv(os_month, dss_event) ~ 1, data = subset(km_dat, gen_group == grp)), times = tp10, extend = TRUE)$n.risk))
  colnames(nr10) <- tp10
  print(nr10)

  pdf(file.path(out_dir, "SupplementaryFigure10B.CSS.pdf"), height=5.5, width=5)
  par(mar = c(10.1,4.1,2.1,2.1))
  plot(km_fit, col=c("#88A0DC", "#800080", "#EE2C2C", "#008000", "#0000FF", "#e78429", "#8B7D7B"), las=1, xlab = "Time (months)", ylab = "Fraction of survival (%)", main = paste0("Log rank p=", survdiff(Surv(os_month, dss_event) ~ gen_group, data = km_dat)$p), lwd = 1, mark.time = T, xaxt = "n", xlim = c(0, 120))
  axis(1, at = tp10)
  legend("topright", legend = groups, col=c("#88A0DC", "#800080", "#EE2C2C", "#008000", "#0000FF", "#e78429", "#8B7D7B"), lwd=1)

  # Add number at risk below plot
  par(xpd = TRUE)  # allow writing outside margins
  y_base <- -0.35
  y_step <- -0.05

  for (i in 1:length(groups)) {
    text(tp10, y_base + (i - 1) * y_step, labels = nr10[i, ], cex = 0.8)
    text(-3, y_base + (i - 1) * y_step, labels = groups[i], adj = 1)
  }

  dev.off()
}

## ---- Supplementary Figure 10C: recurrence-free survival
if (has_protected("survival.csv")) {
  # Recurrence-free survival (stage I-III, resected) by gen_group, truncated at 10 years (120 months); number at risk every 24 months
  # Log-rank p is from the full follow-up (same test as the untruncated plot); only the display is cut at 120 months.
  km_dat <- ca[!is.na(ca$rfs_month) & ca$stage_simple != "IV" & ca$histology != "03_no_resection",]
  km_fit <- survfit(Surv(rfs_month, recurrence) ~ gen_group, data = km_dat)
  tp10 <- seq(0, 120, by = 24)
  groups <- levels(as.factor(km_dat$gen_group))
  nr10 <- t(sapply(groups, function(grp) summary(survfit(Surv(rfs_month, recurrence) ~ 1, data = subset(km_dat, gen_group == grp)), times = tp10, extend = TRUE)$n.risk))
  colnames(nr10) <- tp10
  print(nr10)

  pdf(file.path(out_dir, "SupplementaryFigure10C.RFS.pdf"), height=5.5, width=5)
  par(mar = c(10.1,4.1,2.1,2.1))
  plot(km_fit, col=c("#88A0DC", "#800080", "#EE2C2C", "#008000", "#0000FF", "#e78429", "#8B7D7B"), las=1, xlab = "Time (months)", ylab = "Fraction of survival (%)", main = paste0("Log rank p=", survdiff(Surv(rfs_month, recurrence) ~ gen_group, data = km_dat)$p), lwd = 1, mark.time = T, xaxt = "n", xlim = c(0, 120))
  axis(1, at = tp10)
  legend("topright", legend = groups, col=c("#88A0DC", "#800080", "#EE2C2C", "#008000", "#0000FF", "#e78429", "#8B7D7B"), lwd=1)

  # Add number at risk below plot
  par(xpd = TRUE)  # allow writing outside margins
  y_base <- -0.35
  y_step <- -0.05

  for (i in 1:length(groups)) {
    text(tp10, y_base + (i - 1) * y_step, labels = nr10[i, ], cex = 0.8)
    text(-3, y_base + (i - 1) * y_step, labels = groups[i], adj = 1)
  }

  dev.off()
}

## ---- Supplementary Figure 10D: mitotic count
# Boxplot of mitotic index by genetic group
pdf(file.path(out_dir, "SupplementaryFigure10D.mitosis.pdf"), height=4, width=4)
boxplot(ca$MITOSIS ~ ca$grouporder, frame = F, las = 2, main = paste0("MITOSIS (n=", nrow(ca), ")"), ylab = "MITOSIS", col=c("#800080", "#EE2C2C", "#008000", "#0000FF", "#e78429", "#88A0DC", "#8B7D7B"), names = c("Chromothripsis", "KRAS/NF1", "EIF1AX", "MEN1", "ARID1A-only", "Silent", "Others"), xlab = "", outline = F, boxlwd = 2/3, medlwd = 2/3)
stripchart(ca$MITOSIS ~ ca$grouporder, pch = 19, col = rgb(0,0,0,.2), method = "jitter", vertical = T, add = T)
dev.off()

print(t.test(ca$MITOSIS[ca$gen_group %in% c("0_silent", "1_chromothripsis")] ~ ca$gen_group[ca$gen_group %in% c("0_silent", "1_chromothripsis")]))
print(t.test(ca$MITOSIS[ca$gen_group %in% c("1_chromothripsis", "2_kras_nf1")] ~ ca$gen_group[ca$gen_group %in% c("1_chromothripsis", "2_kras_nf1")]))
print(t.test(ca$MITOSIS[ca$gen_group %in% c("1_chromothripsis", "3_eif1ax")] ~ ca$gen_group[ca$gen_group %in% c("1_chromothripsis", "3_eif1ax")]))
print(t.test(ca$MITOSIS[ca$gen_group %in% c("1_chromothripsis", "4_men1")] ~ ca$gen_group[ca$gen_group %in% c("1_chromothripsis", "4_men1")]))
print(t.test(ca$MITOSIS[ca$gen_group %in% c("1_chromothripsis", "5_arid1a_only")] ~ ca$gen_group[ca$gen_group %in% c("1_chromothripsis", "5_arid1a_only")]))
print(t.test(ca$MITOSIS[ca$gen_group %in% c("1_chromothripsis", "6_other")] ~ ca$gen_group[ca$gen_group %in% c("1_chromothripsis", "6_other")]))

## ---- Supplementary Figure 11A: Cox model, OS, individual alterations
if (has_protected("survival.csv")) {
  # Forest plot of Cox proportional hazards model for overall survival without histology for individual genetic groups
  pdf(file.path(out_dir, "SupplementaryFigure11A.cox_OS.pdf"), height=10, width=16, onefile=FALSE)
  cox <- coxph(Surv(os_month, os_event2) ~ dic_age_dx + SEX + stage_simple + tri_ki67 + dic_fga + dic_wgd + dic_ctx + dic_kras_nf1 + dic_eif1ax + dic_men1 + dic_arid1a + dic_atm, data = ca)
  print(ggforest(cox, data = ca, main = "Overall Survival, by individual genetic groups"))
  dev.off()
}

## ---- Supplementary Figure 11B: Cox model, carcinoid-specific survival
if (has_protected("survival.csv")) {
  # Forest plot of Cox proportional hazards model for disease-specific survival without histology for genetic group
  pdf(file.path(out_dir, "SupplementaryFigure11B.cox_CSS.pdf"), height=10, width=16, onefile=FALSE)
  cox <- coxph(Surv(os_month, dss_event) ~ dic_age_dx + SEX + stage_simple + tri_ki67 + dic_fga + dic_wgd + gen_group, data = ca)
  print(ggforest(cox, data = ca, main = "Carcinoid-Specific Survival, by general group"))
  dev.off()
}

## ---- Supplementary Figure 11C: Cox model, RFS
if (has_protected("survival.csv")) {
  # Forest plot for Cox proportional hazards model of recurrence-free survival (RFS) without considering histology, for genetic groups
  pdf(file.path(out_dir, "SupplementaryFigure11C.cox_RFS.pdf"), height=10, width=16, onefile=FALSE)
  cox <- coxph(Surv(rfs_month, recurrence) ~ SEX + dic_age_dx + stage_simple + tri_surgki67 + dic_fga + dic_wgd + gen_group, data = ca[!is.na(ca$rfs_month) & ca$stage_simple != "IV" & ca$histology != "03_no_resection",])
  print(ggforest(cox, data = ca[!is.na(ca$rfs_month) & ca$stage_simple != "IV" & ca$histology != "03_no_resection",], main = "Recurrence-Free Survival, by general group"))
  dev.off()
}

## ---- Supplementary Figure 12: ROC curves for Ki-67
# Chromothripsis vs not in surgical specimens
df <- ca[!is.na(ca$KI67SURG) & ca$histology != "03_no_resection",]
df$variable <- ifelse(df$gen_group == "1_chromothripsis", 1, 0)
roc_obj <- roc(df$variable, df$KI67SURG)

# Plot ROC curve with 1 - specificity on x-axis
pdf(file.path(out_dir, "SupplementaryFigure12.chromothripsis_surgical.pdf"), height=4.5, width=5)
plot(roc_obj, print.auc = TRUE, legacy.axes = TRUE, col = "blue", lwd = 2, 
     main = paste0("Ki-67 in Chromothripsis vs Others in RFS-Eligible Surgical Specimens (n=", nrow(df), ")"),
     xlab = "1 - Specificity", ylab = "Sensitivity", las = 1)

# Add point for best cutoff
best_cutoff <- coords(roc_obj, "best", ret = c("threshold", "sensitivity", "specificity"), best.method = "closest.topleft")
points(best_cutoff["specificity"], best_cutoff["sensitivity"], col = "navy", pch = 19, cex = 1.5)
text(best_cutoff["specificity"], best_cutoff["sensitivity"], labels = paste0("By closest topleft: ", round(best_cutoff["threshold"], 1)), pos = 3, col = "navy")

best_cutoff <- coords(roc_obj, "best", ret = c("threshold", "sensitivity", "specificity"), best.method = "youden")
points(best_cutoff["specificity"], best_cutoff["sensitivity"], col = "navy", pch = 19, cex = 1.5)
text(best_cutoff["specificity"], best_cutoff["sensitivity"], labels = paste0("By Youden's: ", round(best_cutoff["threshold"], 1)), pos = 1, col = "navy")

dev.off()

# Chromothripsis in all specimens
df <- ca
df$variable <- ifelse(df$gen_group == "1_chromothripsis", 1, 0)
roc_obj <- roc(df$variable, df$KI67MAX)

# Plot ROC curve with 1 - specificity on x-axis
pdf(file.path(out_dir, "SupplementaryFigure12.chromothripsis_all.pdf"), height=4.5, width=5)
plot(roc_obj, print.auc = TRUE, legacy.axes = TRUE, col = "blue", lwd = 2, 
     main = paste0("Ki-67 in Chromothripsis vs Others in All Specimens (n=", nrow(df), ")"),
     xlab = "1 - Specificity", ylab = "Sensitivity", las = 1)

# Add point for best cutoff
best_cutoff <- coords(roc_obj, "best", ret = c("threshold", "sensitivity", "specificity"), best.method = "closest.topleft")
points(best_cutoff["specificity"], best_cutoff["sensitivity"], col = "navy", pch = 19, cex = 1.5)
text(best_cutoff["specificity"], best_cutoff["sensitivity"], labels = paste0("By closest topleft: ", round(best_cutoff["threshold"], 1)), pos = 3, col = "navy")

best_cutoff <- coords(roc_obj, "best", ret = c("threshold", "sensitivity", "specificity"), best.method = "youden")
points(best_cutoff["specificity"], best_cutoff["sensitivity"], col = "navy", pch = 19, cex = 1.5)
text(best_cutoff["specificity"], best_cutoff["sensitivity"], labels = paste0("By Youden's: ", round(best_cutoff["threshold"], 1)), pos = 1, col = "navy")

dev.off()

# ROC analysis for Ki-67 in S/A vs rest in RFS-eligible surgical specimens
df <- ca[!is.na(ca$KI67SURG) & ca$histology != "03_no_resection",]
df$variable <- ifelse(df$gen_group %in% c("0_silent", "5_arid1a_only"), 0, 1)
roc_obj <- roc(df$variable, df$KI67SURG)

# Plot ROC curve with 1 - specificity on x-axis
pdf(file.path(out_dir, "SupplementaryFigure12.low_risk_surgical.pdf"), height=4.5, width=5)
plot(roc_obj, print.auc = TRUE, legacy.axes = TRUE, col = "blue", lwd = 2, 
     main = paste0("Surgical Ki-67 in S/A vs. Rest in surgical (n=", nrow(df), ")"),
     xlab = "1 - Specificity", ylab = "Sensitivity", las = 1)

# Add point for best cutoff
best_cutoff <- coords(roc_obj, "best", ret = c("threshold", "sensitivity", "specificity"), best.method = "closest.topleft")
points(best_cutoff["specificity"], best_cutoff["sensitivity"], col = "navy", pch = 19, cex = 1.5)
text(best_cutoff["specificity"], best_cutoff["sensitivity"], labels = paste0("By closest topleft: ", round(best_cutoff["threshold"], 1)), pos = 3, col = "navy")

best_cutoff <- coords(roc_obj, "best", ret = c("threshold", "sensitivity", "specificity"), best.method = "youden")
points(best_cutoff["specificity"], best_cutoff["sensitivity"], col = "navy", pch = 19, cex = 1.5)
text(best_cutoff["specificity"], best_cutoff["sensitivity"], labels = paste0("By Youden's: ", round(best_cutoff["threshold"], 1)), pos = 1, col = "navy")

dev.off()

# ROC analysis for Ki-67 in S/A vs rest in RFS-eligible all specimens
df <- ca
df$variable <- ifelse(df$gen_group %in% c("0_silent", "5_arid1a_only"), 0, 1)
roc_obj <- roc(df$variable, df$KI67MAX)

# Plot ROC curve with 1 - specificity on x-axis
pdf(file.path(out_dir, "SupplementaryFigure12.low_risk_all.pdf"), height=4.5, width=5)
plot(roc_obj, print.auc = TRUE, legacy.axes = TRUE, col = "blue", lwd = 2, 
     main = paste0("Ki-67 in S/A vs. Rest in all (n=", nrow(df), ")"),
     xlab = "1 - Specificity", ylab = "Sensitivity", las = 1)

# Add point for best cutoff
best_cutoff <- coords(roc_obj, "best", ret = c("threshold", "sensitivity", "specificity"), best.method = "closest.topleft")
points(best_cutoff["specificity"], best_cutoff["sensitivity"], col = "navy", pch = 19, cex = 1.5)
text(best_cutoff["specificity"], best_cutoff["sensitivity"], labels = paste0("By closest topleft: ", round(best_cutoff["threshold"], 1)), pos = 3, col = "navy")

best_cutoff <- coords(roc_obj, "best", ret = c("threshold", "sensitivity", "specificity"), best.method = "youden")
points(best_cutoff["specificity"], best_cutoff["sensitivity"], col = "navy", pch = 19, cex = 1.5)
text(best_cutoff["specificity"], best_cutoff["sensitivity"], labels = paste0("By Youden's: ", round(best_cutoff["threshold"], 1)), pos = 1, col = "navy")

dev.off()
