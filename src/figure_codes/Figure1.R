# Figure 1: genomic landscape of lung carcinoids (panels A, C, D)
# Run from src/figure_codes: Rscript Figure1.R   (PDFs are written to output/)
source("common.R")
suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
  library(viridis)
  library(MetBrewer)
  library(Rediscover)
})

## ---- Figure 1A: oncoprint
# Patients ordered by chromothripsis, then by gene in row order
impact <- ca
for (i in rev(c("CTX", geneofi))) impact <- impact[order(impact[, i], decreasing = TRUE), ]
impact$TMB[impact$TMB < 0] <- 0
impact$TMB[impact$TMB > 50] <- 50
impact$HISTOLOGY <- str_sub(impact$histology, 4)

mutix <- t(as.matrix(impact[, c("SEX", "SMOKING", "HISTOLOGY", "NECROSIS", "WGD", "CTX", geneofi)]))

col = c(missense = "#006400", nonsense = "#000000", splice = "#FF34B3", inframe = "#CD0000", frameshift = "#0000CD", mutation = "#8B4513", biallelic = "#BABABA", Amp = "#EE2C2C", Del = "#00688B", sv = "#9ACD32", upstrea_reg = "#00BFFF", nonstop = "#800080", 
        never = "#B0E2FF", former = "#33A1C9", current = "#191970", 
        wgd = "#000000", 
        Female = "#CD6889", Male = "#104E8B", 
        typical_carcinoid = "#3D59AB", no_resection = "#E0E0E0", atypical_carcinoid = "#FF9912",
        tx_naive = "#F5DEB3", hormone_only = "#8B7E66", chemo_xrt_rrt = "#292421", A1 = "#FFF68F", A2 = "#9ACD32", B = "#1E90FF",
        not_available = "#E0E0E0", 
        present = "#292421", absent = "#F5DEB3",
        chromothripsis = "#800080")

stage_id_colors <- setNames(c(met.brewer(name="Tam", n=4)[c(1:4)]), c("I", "II", "III", "IV"))

test.oncoprint = oncoPrint(mutix, get_type = function(x) strsplit(x, ";")[[1]],
                           alter_fun = list(
                             background = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = "#E0E0E0", col = NA)),
                             Amp = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = col["Amp"], col = NA)),
                             Del = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = col["Del"], col = NA)),
                             sv = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.7, gp = gpar(fill = col["sv"], col = NA)),
                             missense = function(x, y, w, h) grid.rect(x, y, w*0.7, h*0.35, gp = gpar(fill = col["missense"], col = NA)),
                             nonsense = function(x, y, w, h) grid.rect(x, y, w*0.7, h*0.35, gp = gpar(fill = col["nonsense"], col = NA)),
                             splice = function(x, y, w, h) grid.rect(x, y, w*0.7, h*0.35, gp = gpar(fill = col["splice"], col = NA)),
                             inframe = function(x, y, w, h) grid.rect(x, y, w*0.7, h*0.35, gp = gpar(fill = col["inframe"], col = NA)),
                             frameshift = function(x, y, w, h) grid.rect(x, y, w*0.7, h*0.35, gp = gpar(fill = col["frameshift"], col = NA)),
                             upstrea_reg = function(x, y, w, h) grid.rect(x, y, w*0.7, h*0.35, gp = gpar(fill = col["upstrea_reg"], col = NA)),
                             nonstop = function(x, y, w, h) grid.rect(x, y, w*0.7, h*0.35, gp = gpar(fill = col["nonstop"], col = NA)),
                             mutation = function(x, y, w, h) grid.rect(x, y, w*0.7, h*0.35, gp = gpar(fill = col["mutation"], col = NA)),
                             wgd = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.7, gp = gpar(fill = col["wgd"], col = NA)),
                             never = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = col["never"], col = NA)),
                             former = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = col["former"], col = NA)),
                             current = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = col["current"], col = NA)),
                             Female = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = col["Female"], col = NA)),
                             Male = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = col["Male"], col = NA)),
                             present = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = col["present"], col = NA)),
                             absent = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = col["absent"], col = NA)),
                             not_available = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = col["not_available"], col = NA)),
                             chromothripsis = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = col["chromothripsis"], col = NA)),
                             typical_carcinoid = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = col["typical_carcinoid"], col = NA)),
                             atypical_carcinoid = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = col["atypical_carcinoid"], col = NA)),
                             no_resection = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = col["no_resection"], col = NA))
                           ),
                           top_annotation = HeatmapAnnotation(
                             column_barplot = anno_oncoprint_barplot(c("sv", "Amp", "Del", "mutation", "missense", "nonsense", "splice", "inframe", "frameshift", "upstrea_reg", "nonstop"), show_fraction = T),
                             age_dx = as.matrix(impact[,"age_dx"]),
                             stage = as.matrix(impact[,"stage_simple"]),
                             tmb = as.matrix(impact[,"TMB"]),
                             fga = as.matrix(impact[,"FGA"]),
                             ploidy = as.matrix(impact[,"PLOIDY"]),
                             purity = as.matrix(impact[,"PURITY"]),
                             ki67max = as.matrix(impact[,"KI67MAX"]),
                             mitosis = as.matrix(impact[,"MITOSIS"]),
                             col = list(age_dx = colorRamp2(c(15,95), c("#000000", "#FFFFFF")), stage = stage_id_colors, mitosis = colorRamp2(c(0,50), c("#FFFFFF", "#B0171F")), tmb = colorRamp2(c(0,50), c("#FFE1FF", "#4B0082")), fga = colorRamp2(c(0, 0.25, 0.5, 0.75, 1), viridis_pal(option = "F", direction = -1)(5)), ki67max = colorRamp2(c(0,3,15,60), c("#FDE725", "#55C667", "#404788", "#440154")), ploidy = colorRamp2(c(1.5, 2, 4, 7), c("#0000FF", "#FFFFFF", "#CD2626", "#FFA500")), purity = colorRamp2(c(0, 0.25, 0.5, 0.75, 1), viridis_pal(option = "G", direction = -1)(5)))
                           ),
                           right_annotation = rowAnnotation(
                             row_barplot = anno_oncoprint_barplot(c("sv", "Amp", "Del", "mutation", "missense", "nonsense", "splice", "inframe", "frameshift", "upstrea_reg", "nonstop"), show_fraction = T)
                           ),
                           col = col, row_order = 1:nrow(mutix), column_order = 1:ncol(mutix), remove_empty_columns = FALSE, column_title = paste0("Lung Carcinoid IMPACT (n = ", nrow(impact), ")")
                           , heatmap_legend_param = list(title = "Alterations", nrow = 2, title_position = "leftcenter"))

# Main oncoprint plot
pdf(file.path(out_dir, "Figure1A.oncoprint.pdf"), height=8, width=10)
draw(test.oncoprint, heatmap_legend_side = "bottom")
dev.off()

## ---- Figure 1C: allelic status of ARID1A, MEN1 and ATM
tsg <- c("ARID1A", "MEN1", "ATM")
loh <- ca[rowSums(ca[, tsg] != "") > 0, ]  # patients with an alteration in at least one of the three genes
for (i in rev(tsg)) loh <- loh[order(loh[, i], decreasing = TRUE), ]
biallelic <- sapply(tsg, function(g) sum(loh[, g] != "" & (loh[, paste0("LOH_", g)] == "yes" | grepl("Del", loh[, g]))))
print(rbind(altered = colSums(loh[, tsg] != ""), biallelic = biallelic))
for (j in tsg) {
  k <- loh[, paste0("LOH_", j)] == "yes"
  loh[k, j] <- ifelse(loh[k, j] == "", "LOH", paste0(loh[k, j], ";LOH"))
}
mutix <- t(as.matrix(loh[, tsg]))

col = c(missense = "#006400", nonsense = "#000000", splice = "#FF34B3", inframe = "#CD0000", frameshift = "#0000CD", mutation = "#8B4513", LOH = "#BABABA", Amp = "#EE2C2C", Del = "#00688B", sv = "#9ACD32", upstrea_reg = "#00BFFF", nonstop = "#800080")

test.oncoprint = oncoPrint(mutix, get_type = function(x) strsplit(x, ";")[[1]],
                           alter_fun = list(
                             background = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = "#E0E0E0", col = NA)),
                             LOH = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = col["LOH"], col = NA)),
                             Del = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = col["Del"], col = NA)),
                             Amp = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = col["Amp"], col = NA)),
                             sv = function(x, y, w, h) grid.rect(x, y, w*0.9, h*0.7, gp = gpar(fill = col["sv"], col = NA)),
                             missense = function(x, y, w, h) grid.rect(x, y, w*0.7, h*0.35, gp = gpar(fill = col["missense"], col = NA)),
                             nonsense = function(x, y, w, h) grid.rect(x, y, w*0.7, h*0.35, gp = gpar(fill = col["nonsense"], col = NA)),
                             splice = function(x, y, w, h) grid.rect(x, y, w*0.7, h*0.35, gp = gpar(fill = col["splice"], col = NA)),
                             inframe = function(x, y, w, h) grid.rect(x, y, w*0.7, h*0.35, gp = gpar(fill = col["inframe"], col = NA)),
                             frameshift = function(x, y, w, h) grid.rect(x, y, w*0.7, h*0.35, gp = gpar(fill = col["frameshift"], col = NA)),
                             upstrea_reg = function(x, y, w, h) grid.rect(x, y, w*0.7, h*0.35, gp = gpar(fill = col["upstrea_reg"], col = NA)),
                             nonstop = function(x, y, w, h) grid.rect(x, y, w*0.7, h*0.35, gp = gpar(fill = col["nonstop"], col = NA)),
                             mutation = function(x, y, w, h) grid.rect(x, y, w*0.7, h*0.35, gp = gpar(fill = col["mutation"], col = NA))
                           ), 
                           right_annotation = rowAnnotation(
                             row_barplot = anno_oncoprint_barplot(c("sv", "Amp", "Del", "mutation", "missense", "nonsense", "splice", "inframe", "frameshift", "upstrea_reg", "nonstop"), show_fraction = T)
                           ),
                           col = col, row_order = 1:nrow(mutix), column_order = 1:ncol(mutix), remove_empty_columns = FALSE, column_title = paste0("Pulmonary Carcinoid IMPACT (# patient = ", nrow(loh), ")")
                           , heatmap_legend_param = list(title = "Alterations", nrow = 2, title_position = "leftcenter"))

pdf(file.path(out_dir, "Figure1C.TSG_allelic_status.pdf"), height=3, width=10)
draw(test.oncoprint, heatmap_legend_side = "bottom")
dev.off()

## ---- Figure 1D: mutual exclusivity and co-occurrence
# Mutual exclusivity and co-occurrence analysis for selected genetic alterations
# KRAS/NF1 is left out: a combined two-gene group, small (11 patients) and not a single alteration like the others
varlist <- c("dic_ctx", "dic_eif1ax", "dic_men1", "dic_arid1a", "dic_atm", "focalamp")
df <- ca[,c("PATIENT_ID", varlist)]
for (i in 2:ncol(df)){
  df[,i] <- grepl("reference", df[,i])
}
df[-1] <- lapply(df[-1], function(x){ifelse(x == TRUE, 0, ifelse(x == FALSE, 1, x))})
rownames(df) <- df[,1]
df <- df[,colnames(df)[colnames(df) != "PATIENT_ID"]]
mat <- t(as.matrix(df))
pma <- getPM(mat)
print(getMutex(A=mat, PM=pma, lower.tail = T)) # Mutual exclusivity
print(getMutex(A=mat, PM=pma, lower.tail = F)) # Co-occurrence

tempdf <- data.frame(matrix(ncol = 8, nrow = 0))
colnames(tempdf) <- c("gene1", "gene2", "fisher_p", "fisher_or", "c00", "c11", "c10", "c01")
for (i in varlist){
  for (j in varlist){
    tempdf[nrow(tempdf)+1,] <- NA
    tempdf$gene1[nrow(tempdf)] <- i
    tempdf$gene2[nrow(tempdf)] <- j
    tempdf$fisher_p[nrow(tempdf)] <- fisher.test(table(df[,i], df[,j]))$p
    tempdf$fisher_or[nrow(tempdf)] <- unname(fisher.test(table(df[,i], df[,j]))$estimate)
    tempdf$c00[nrow(tempdf)] <- table(df[,i], df[,j])[1,1]
    tempdf$c11[nrow(tempdf)] <- table(df[,i], df[,j])[2,2]
    tempdf$c10[nrow(tempdf)] <- table(df[,i], df[,j])[2,1]
    tempdf$c01[nrow(tempdf)] <- table(df[,i], df[,j])[1,2]
  }
}
# BH over the unique pairs only (15 for 6 features): no self-comparisons, each pair counted once; both orderings then share the q-value
uniq <- match(tempdf$gene1, varlist) < match(tempdf$gene2, varlist)
q <- setNames(p.adjust(tempdf$fisher_p[uniq], method = "BH"), paste(tempdf$gene1[uniq], tempdf$gene2[uniq]))
tempdf$bh_q <- ifelse(uniq, q[paste(tempdf$gene1, tempdf$gene2)], q[paste(tempdf$gene2, tempdf$gene1)])
write.table(tempdf[uniq,], file.path(out_dir, "supplementary_table3.mutual_exclusivity_cooccurrence.tsv"), sep = "\t", row.names = FALSE, quote = FALSE) # Supplementary Table 3
print(tempdf[uniq & tempdf$bh_q < 0.1,])

# Visualization of mutual exclusivity and co-occurrence analysis results
nv <- length(varlist) # varlist from the cell above
mat <- matrix(ncol = nv, nrow = nv)
for (k in 1:nrow(tempdf)){
  mat[which(tempdf$gene2[k] == varlist),nv+1-which(tempdf$gene1[k] == varlist)] <- ifelse(tempdf$gene2[k] == tempdf$gene1[k], 0, ifelse(tempdf$fisher_or[k] >= 1, -log10(tempdf$bh_q[k]), log10(tempdf$bh_q[k])))  
}
qcap <- 3 # colour ceiling at |-log10(q)| = 3 (q = 0.001), so the weaker pairs stay visible next to chromothripsis x focal amp
mat[mat > qcap] <- qcap
mat[mat < -qcap] <- -qcap

colnames(mat) <- rev(varlist)
rownames(mat) <- varlist

sigmat <- matrix(ncol = nv, nrow = nv)
for (k in 1:nrow(tempdf)){
  sigmat[which(tempdf$gene2[k] == varlist),nv+1-which(tempdf$gene1[k] == varlist)] <- ifelse(tempdf$gene2[k] == tempdf$gene1[k], 0, ifelse(tempdf$bh_q[k] < 0.1, 1, 0))  
}
colnames(sigmat) <- rev(varlist)
rownames(sigmat) <- varlist

col_fun = colorRamp2(c(-qcap,0,qcap), c("#133E7E", "#F6F1ED", "#6B200C"))

ht <- Heatmap(mat, row_order = 1:nrow(mat), column_order = 1:ncol(mat),
              column_title = "Mutual exclusivity and co-occurrence",
              col = col_fun, name = "qval",
              heatmap_legend_param = list(title = "-log10(Q-value)", at = -qcap:qcap, labels = c(paste0("<=", -qcap), (-qcap+1):(qcap-1), paste0(">=", qcap))),
              rect_gp = gpar(col = "lightgray", lwd = 4/3), row_names_side = "left",
              cell_fun = function(j, i, x, y, width, height, fill){
                if (mat[i, j] > -log10(0.1) || mat[i, j] < log10(0.1))
                  grid.text("*", x = x, y = y, gp = gpar(fontsize = 10))
              })

pdf(file.path(out_dir, "Figure1D.mutual_exclusivity.pdf"), height=4, width=5)
draw(ht)
dev.off()
