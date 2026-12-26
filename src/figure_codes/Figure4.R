# Figure 4: genomic subgroups (panels B-G)
# Run from src/figure_codes: Rscript Figure4.R   (PDFs are written to output/)
source("common.R")
suppressPackageStartupMessages({
  library(survival)
  library(survminer)
  library(ComplexHeatmap)
  library(circlize)
})

## ---- Figure 4B: overall survival
if (has_protected("survival.csv")) {
  # Overall survival by gen_group, truncated at 10 years (120 months); number at risk every 24 months
  # Log-rank p is from the full follow-up (same test as the untruncated plot); only the display is cut at 120 months.
  km_dat <- ca
  km_fit <- survfit(Surv(os_month, os_event2) ~ gen_group, data = km_dat)
  tp10 <- seq(0, 120, by = 24)
  groups <- levels(as.factor(km_dat$gen_group))
  nr10 <- t(sapply(groups, function(grp) summary(survfit(Surv(os_month, os_event2) ~ 1, data = subset(km_dat, gen_group == grp)), times = tp10, extend = TRUE)$n.risk))
  colnames(nr10) <- tp10
  print(nr10)

  pdf(file.path(out_dir, "Figure4B.OS.pdf"), height=5.5, width=5)
  par(mar = c(10.1,4.1,2.1,2.1))
  plot(km_fit, col=c("#88A0DC", "#800080", "#EE2C2C", "#008000", "#0000FF", "#e78429", "#8B7D7B"), las=1, xlab = "Time (months)", ylab = "Fraction of survival (%)", main = paste0("Log rank p=", survdiff(Surv(os_month, os_event2) ~ gen_group, data = km_dat)$p), lwd = 1, mark.time = T, xaxt = "n", xlim = c(0, 120))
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

## ---- Figure 4C: stage
# Circle plot for stage information
df <- as.data.frame(table(ca$stage_simple, ca$gen_group))
df$x <- c(rep(12, 4), rep(2, 4), rep(4, 4), rep(6, 4), rep(8, 4), rep(10, 4), rep(14, 4))
df$y <- c(rep(seq(2, 8, 2), 7))

df$Var1 <- as.character(df$Var1)
df$Var2 <- as.character(df$Var2)
df$Freq <- as.numeric(df$Freq)

k <- 7
df$z <- sqrt(df$Freq)/k
df$color <- rep(c("#88A0DC", "#800080", "#EE2C2C", "#008000", "#0000FF", "#e78429", "#8B7D7B"), each = 4)

# Stage IV enrichment: each subset vs all the rest (Fisher's exact test), BH-adjusted across subsets
fdr <- data.frame(Var2 = unique(df$Var2))
for (i in 1:nrow(fdr)){
  n11 <- df$Freq[df$Var2 == fdr$Var2[i] & df$Var1 == "IV"]
  n12 <- sum(df$Freq[df$Var2 == fdr$Var2[i] & df$Var1 != "IV"])
  n21 <- sum(df$Freq[df$Var2 != fdr$Var2[i] & df$Var1 == "IV"])
  n22 <- sum(df$Freq[df$Var2 != fdr$Var2[i] & df$Var1 != "IV"])
  ft <- fisher.test(matrix(c(n11, n12, n21, n22), nrow = 2))
  fdr$n_stage4[i] <- n11
  fdr$n[i] <- n11 + n12
  fdr$frac_stage4[i] <- n11/(n11 + n12)
  fdr$frac_stage4_rest[i] <- n21/(n21 + n22)
  fdr$odds_ratio[i] <- ft$estimate
  fdr$p[i] <- ft$p.value
}
fdr$fdr <- p.adjust(fdr$p, method = "BH")
fdr$x <- df$x[match(fdr$Var2, df$Var2)]
fdr$star <- ifelse(fdr$fdr < 0.05 & fdr$odds_ratio > 1, "*", "")
print(fdr)

pdf(file.path(out_dir, "Figure4C.stage.pdf"), height=6, width=6)
plot(c(), xlim = c(0,15), ylim = c(0,10), xlab = "", ylab = "Stage", las = 1, frame = F, xaxt = "n", yaxt = "n")
rect(1.2, 7, 14.8, 9, col = "#CFE8F7", border = NA) # stage IV shade
text(fdr$x, 9.6, labels = fdr$star, cex = 1.5, xpd = T)
text(14.8, 10.2, labels = "* FDR < 0.05", adj = c(1, 0.5), xpd = T)
axis(1, at = c(2, 4, 6, 8, 10, 12, 14), labels = c("C", "K", "E", "M", "A", "S", "O"), tick = T)
for (i in 1:nrow(df)){
  symbols(x = df$x[i], y = df$y[i], circles = df$z[i], inches = F, add=T, fg = F, bg = df$color[i])
}
axis(2, at = c(2, 4, 6, 8), labels = c("I", "II", "III", "IV"), tick = T, las=1)
symbols(x = 1, y = 8, circles = sqrt(1)/k, inches = F, add = T, fg = "black")
symbols(x = 1, y = 8, circles = sqrt(10)/k, inches = F, add = T, fg = "black")
symbols(x = 1, y = 8, circles = sqrt(30)/k, inches = F, add = T, fg = "black")
symbols(x = 1, y = 8, circles = sqrt(100)/k, inches = F, add = T, fg = "black")
dev.off()

## ---- Figure 4D: Ki-67
# Boxplot of Ki-67 index by genetic group
pdf(file.path(out_dir, "Figure4D.Ki67.pdf"), height=4, width=4)
boxplot(ca$KI67MAX ~ ca$grouporder, ylim = c(0,60), frame = F, las = 2, main = paste0("Ki-67 index (n=", nrow(ca), ")"), ylab = "Ki-67 index (max %)", col=c("#800080", "#EE2C2C", "#008000", "#0000FF", "#e78429", "#88A0DC", "#8B7D7B"), names = c("Chromothripsis", "KRAS/NF1", "EIF1AX", "MEN1", "ARID1A-only", "Silent", "Others"), xlab = "", outline = F, boxlwd = 2/3, medlwd = 2/3)
stripchart(ca$KI67MAX ~ ca$grouporder, pch = 19, col = rgb(0,0,0,.2), method = "jitter", vertical = T, add = T)
dev.off()

print(t.test(ca$KI67MAX[ca$gen_group %in% c("0_silent", "1_chromothripsis")] ~ ca$gen_group[ca$gen_group %in% c("0_silent", "1_chromothripsis")]))
print(t.test(ca$KI67MAX[ca$gen_group %in% c("1_chromothripsis", "2_kras_nf1")] ~ ca$gen_group[ca$gen_group %in% c("1_chromothripsis", "2_kras_nf1")]))
print(t.test(ca$KI67MAX[ca$gen_group %in% c("1_chromothripsis", "3_eif1ax")] ~ ca$gen_group[ca$gen_group %in% c("1_chromothripsis", "3_eif1ax")]))
print(t.test(ca$KI67MAX[ca$gen_group %in% c("1_chromothripsis", "4_men1")] ~ ca$gen_group[ca$gen_group %in% c("1_chromothripsis", "4_men1")]))
print(t.test(ca$KI67MAX[ca$gen_group %in% c("1_chromothripsis", "5_arid1a_only")] ~ ca$gen_group[ca$gen_group %in% c("1_chromothripsis", "5_arid1a_only")]))
print(t.test(ca$KI67MAX[ca$gen_group %in% c("1_chromothripsis", "6_other")] ~ ca$gen_group[ca$gen_group %in% c("1_chromothripsis", "6_other")]))

## ---- Figure 4E: fraction of genome altered
# Boxplot of FGA by genetic group
pdf(file.path(out_dir, "Figure4E.FGA.pdf"), height=4, width=4)
boxplot(ca$FGA ~ ca$grouporder, ylim = c(0,1), frame = F, las = 2, main = paste0("FGA (n=", nrow(ca), ")"), ylab = "FGA", col=c("#800080", "#EE2C2C", "#008000", "#0000FF", "#e78429", "#88A0DC", "#8B7D7B"), names = c("Chromothripsis", "KRAS/NF1", "EIF1AX", "MEN1", "ARID1A-only", "Silent", "Others"), xlab = "", outline = F, boxlwd = 2/3, medlwd = 2/3)
stripchart(ca$FGA ~ ca$grouporder, pch = 19, col = rgb(0,0,0,.2), method = "jitter", vertical = T, add = T)
dev.off()

print(t.test(ca$FGA[ca$gen_group %in% c("0_silent", "1_chromothripsis")] ~ ca$gen_group[ca$gen_group %in% c("0_silent", "1_chromothripsis")]))
print(t.test(ca$FGA[ca$gen_group %in% c("1_chromothripsis", "2_kras_nf1")] ~ ca$gen_group[ca$gen_group %in% c("1_chromothripsis", "2_kras_nf1")]))
print(t.test(ca$FGA[ca$gen_group %in% c("1_chromothripsis", "3_eif1ax")] ~ ca$gen_group[ca$gen_group %in% c("1_chromothripsis", "3_eif1ax")]))
print(t.test(ca$FGA[ca$gen_group %in% c("1_chromothripsis", "4_men1")] ~ ca$gen_group[ca$gen_group %in% c("1_chromothripsis", "4_men1")]))
print(t.test(ca$FGA[ca$gen_group %in% c("1_chromothripsis", "5_arid1a_only")] ~ ca$gen_group[ca$gen_group %in% c("1_chromothripsis", "5_arid1a_only")]))
print(t.test(ca$FGA[ca$gen_group %in% c("1_chromothripsis", "6_other")] ~ ca$gen_group[ca$gen_group %in% c("1_chromothripsis", "6_other")]))

## ---- Figure 4F: IHC profiles
# H-scores (maximum per patient); above 10 = positive
ca$bin_otp <- ""
ca$bin_ascl1 <- ""
ca$bin_ttf1 <- ""
ca$bin_hnf4a <- ""
ca$bin_dll3 <- ""
ca$bin_sez6 <- ""

ca$bin_otp[!is.na(ca$otp) & ca$otp > 10] <- "positive"
ca$bin_ascl1[!is.na(ca$ascl1) & ca$ascl1 > 10] <- "positive"
ca$bin_ttf1[!is.na(ca$ttf1) & ca$ttf1 > 10] <- "positive"
ca$bin_hnf4a[!is.na(ca$hnf4a) & ca$hnf4a > 10] <- "positive"
ca$bin_dll3[!is.na(ca$dll3) & ca$dll3 > 10] <- "positive"
ca$bin_sez6[!is.na(ca$sez6) & ca$sez6 > 10] <- "positive"

ca$bin_otp[!is.na(ca$otp) & ca$otp <= 10] <- "negative"
ca$bin_ascl1[!is.na(ca$ascl1) & ca$ascl1 <= 10] <- "negative"
ca$bin_ttf1[!is.na(ca$ttf1) & ca$ttf1 <= 10] <- "negative"
ca$bin_hnf4a[!is.na(ca$hnf4a) & ca$hnf4a <= 10] <- "negative"
ca$bin_dll3[!is.na(ca$dll3) & ca$dll3 <= 10] <- "negative"
ca$bin_sez6[!is.na(ca$sez6) & ca$sez6 <= 10] <- "negative"

# Patients with at least one stain
ndf <- ca[ca$bin_ascl1 != "" | ca$bin_otp != "" | ca$bin_hnf4a != "" | ca$bin_ttf1 != "" | ca$bin_dll3 != "" | ca$bin_sez6 != "",]

list1 <- c("SEX", "histology", "bin_sez6", "bin_dll3", "bin_hnf4a", "bin_ttf1", "bin_otp", "bin_ascl1")
for (i in list1){
  ndf <- ndf[order(ndf[,i], decreasing = T),]
}
ndf$gen_group <- factor(ndf$gen_group, levels = c("1_chromothripsis", "2_kras_nf1", "3_eif1ax", "4_men1", "5_arid1a_only", "0_silent", "6_other"))
ndf <- ndf[order(ndf$gen_group, decreasing = F),]


ndf$ihc_group <- "not_available"
ndf$ihc_group[ndf$bin_otp == "positive" & ndf$bin_ascl1 == "positive" & ndf$bin_hnf4a == "negative"] <- "A1"
ndf$ihc_group[ndf$bin_otp == "positive" & ndf$bin_ascl1 == "negative" & ndf$bin_hnf4a == "positive"] <- "A2"
ndf$ihc_group[ndf$bin_otp == "negative" & ndf$bin_ascl1 == "negative" & ndf$bin_hnf4a == "positive"] <- "B"
ndf$ihc_group[ndf$bin_otp != "" & ndf$bin_ascl1 != "" & ndf$bin_hnf4a != "" & ndf$ihc_group == "not_available"] <- "other"

mutix <- ndf[,c(which(colnames(ndf) == "gen_group"),which(colnames(ndf) == "sex"),which(colnames(ndf) == "histology"),which(colnames(ndf) == "bin_otp"),which(colnames(ndf) == "bin_ascl1"),which(colnames(ndf) == "bin_ttf1"),which(colnames(ndf) == "bin_hnf4a"),which(colnames(ndf) == "bin_dll3"),which(colnames(ndf) == "bin_sez6"),which(colnames(ndf) == "ihc_group"))]
mutix <- as.matrix(mutix)
mutix <- t(mutix)
mutix <- gsub("02_atypical_carcinoid", "atypical_carcinoid", mutix)
mutix <- gsub("01_typical_carcinoid", "typical_carcinoid", mutix)
mutix <- gsub("03_no_resection", "", mutix)
mutix <- gsub("1_chromothripsis", "chromothripsis", mutix)
mutix <- gsub("2_kras_nf1", "kras_nf1", mutix)
mutix <- gsub("3_eif1ax", "eif1ax", mutix)
mutix <- gsub("4_men1", "men1", mutix)
mutix <- gsub("5_arid1a_only", "arid1a_only", mutix)
mutix <- gsub("0_silent", "silent", mutix)
mutix <- gsub("6_other", "other", mutix)

col = c(Unknown = "#4169E1", chromothripsis = "#800080", kras_nf1 = "#EE2C2C", eif1ax = "#008000", men1 = "#0000FF", arid1a_only = "#e78429", silent = "#88A0DC", other = "#8B7D7B", atypical_carcinoid = "#FF9912", typical_carcinoid = "#3D59AB", msi = "#6E8B3D", present = "#191970", focalamp = "#EE2C2C", never = "#B0E2FF", former = "#33A1C9", current = "#191970", Male = "#104E8B", Female = "#CD6889", tx_naive = "#F5DEB3", hormone_only = "#8B7E66", chemo_xrt_rrt = "#292421", A1 = "#FFF68F", A2 = "#9ACD32", B = "#1E90FF", not_available = "#E0E0E0", other = "#708090", positive = "#8B4513", negative = "#C6E2FF")


# H-score matrix for the six markers, in the binary plot's column (patient) order
hs_markers <- c(otp = "OTP", ascl1 = "ASCL1", ttf1 = "TTF1", hnf4a = "HNF4A", dll3 = "DLL3", sez6 = "SEZ6")
hsmat <- t(as.matrix(ndf[, names(hs_markers)]))
rownames(hsmat) <- hs_markers
stopifnot(identical(colnames(mutix), colnames(hsmat)))  # same patients, same order as the binary plot
hs_col <- colorRamp2(c(0, 100, 200, 300), c("#FBF3EC", "#E0B48A", "#A0602E", "#5C2E0B"))  # one hue, light to dark
print(apply(hsmat, 1, function(x) c(n = sum(!is.na(x)), above10 = sum(x > 10, na.rm = TRUE), median = median(x, na.rm = TRUE))))

# Same categorical colors and cell shape as a binary oncoprint
alter_fun_hs <- c(list(background = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = "#E0E0E0", col = NA))),
                  lapply(col, function(f) { force(f); function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = f, col = NA)) }))

top_rows <- setdiff(rownames(mutix), c(paste0("bin_", names(hs_markers)), "ihc_group"))  # clinical rows of a binary oncoprint (gen_group, histology)
op_top <- oncoPrint(mutix[top_rows, , drop = FALSE], get_type = function(x) strsplit(x, ";")[[1]],
                    alter_fun = alter_fun_hs, col = col, row_order = seq_along(top_rows), column_order = 1:ncol(mutix),
                    remove_empty_columns = FALSE, remove_empty_rows = FALSE, show_pct = FALSE,
                    top_annotation = HeatmapAnnotation(age_dx = as.matrix(ndf[, "age_dx"]),
                                                       col = list(age_dx = colorRamp2(c(15, 95), c("#000000", "#FFFFFF"))),
                                                       annotation_legend_param = list(age_dx = list(direction = "horizontal", title_position = "leftcenter"))),
                    right_annotation = NULL, name = "clinical",
                    column_title = paste0("Pulmonary Carcinoid IMPACT and IHC (# patient = ", nrow(ndf), "; # tumor = ", nrow(ndf), ")"),
                    heatmap_legend_param = list(title = "Alterations", nrow = 2, title_position = "leftcenter"))

ht_hs <- Heatmap(hsmat, name = "H-score", col = hs_col, na_col = "#E0E0E0", rect_gp = gpar(type = "none"),
                 cell_fun = function(j, i, x, y, w, h, fill) grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = fill, col = NA)),
                 cluster_rows = FALSE, cluster_columns = FALSE, show_column_names = FALSE, row_names_side = "right",
                 row_names_gp = gpar(fontsize = 10),
                 heatmap_legend_param = list(at = c(0, 100, 200, 300), direction = "horizontal", title_position = "leftcenter"))

op_group <- oncoPrint(mutix["ihc_group", , drop = FALSE], get_type = function(x) strsplit(x, ";")[[1]],
                      alter_fun = alter_fun_hs, col = col, row_order = 1, column_order = 1:ncol(mutix),
                      remove_empty_columns = FALSE, remove_empty_rows = FALSE, show_pct = FALSE,
                      top_annotation = NULL, right_annotation = NULL, name = "ihc_group",
                      heatmap_legend_param = list(title = "IHC group", nrow = 1, title_position = "leftcenter"))

ht_list <- op_top %v% ht_hs %v% op_group

pdf(file.path(out_dir, "Figure4F.IHC_H-score.pdf"), height=3.2, width=9.5)
draw(ht_list, heatmap_legend_side = "bottom", merge_legends = TRUE)
dev.off()

## ---- Figure 4G: multivariable Cox model
if (has_protected("survival.csv")) {
  # Forest plot of Cox proportional hazards model for overall survival without histology for genetic group
  pdf(file.path(out_dir, "Figure4G.cox_OS.pdf"), height=10, width=16, onefile=FALSE)
  cox <- coxph(Surv(os_month, os_event2) ~ dic_age_dx + SEX + stage_simple + tri_ki67 + dic_fga + dic_wgd + gen_group, data = ca)
  print(ggforest(cox, data = ca, main = "Overall Survival, by general group"))
  dev.off()
}
