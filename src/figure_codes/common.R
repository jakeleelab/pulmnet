# Shared inputs and helpers for the figure scripts (sourced by each of them)
suppressPackageStartupMessages(library(stringr))
data_dir <- "../../data"
out_dir <- "output"
dir.create(out_dir, showWarnings = FALSE)

# Inputs that are not distributed (survival, copy-number segments/probes). Panels that need them are skipped when absent.
protected_dir <- Sys.getenv("PULMNET_PROTECTED")
has_protected <- function(...) {
  files <- c(...)
  ok <- protected_dir != "" && all(file.exists(file.path(protected_dir, files)))
  if (!ok) message("Panel skipped, protected input not available: ", paste(files, collapse = ", "))
  ok
}
read_protected <- function(f) read.csv(file.path(protected_dir, f), header = TRUE, as.is = TRUE)
read_reference <- function(f) read.csv(file.path(data_dir, "reference", f), header = TRUE, as.is = TRUE)
# FACETS segments of one tumor
read_cncf <- function(sample_id) {
  if (!exists("facets_segments")) facets_segments <<- read_protected("facets_segments.csv")
  d <- facets_segments[facets_segments$sample_id == sample_id, -1]
  stopifnot(nrow(d) > 0)
  d
}

# One row per patient.
# DISCLAIMER: this public release does not distinguish germline from somatic variants. A small number of pathogenic germline
# variants are listed and drawn by their variant class (missense, frameshift, ...), as if somatic, so the oncoprints have no
# separate germline category as in the paper. Do not use these tables to infer somatic or germline origin.
ca <- read.csv(file.path(data_dir, "pulmnet.csv"), header = TRUE, as.is = TRUE)
colnames(ca)[1] <- "PATIENT_ID"
geneofi <- c("EIF1AX", "ARID1A", "ARID1B", "ARID2", "PBRM1", "MEN1", "KMT2A", "KMT2D", "KDM5C", "ATM", "BAP1", "KRAS", "NF1", "PTEN", "AKT3", "TSC1", "CCND1", "CCND2", "CCND3", "CDK4", "MDM2", "MDM4", "MYCL", "NTRK3", "CDKN2A", "CDKN1B", "TERT", "MGA", "RB1", "TP53")
for (g in geneofi) ca[[g]][is.na(ca[[g]])] <- ""  # a gene altered in nobody is read as NA

# Two-level variables used by the models and Fig. 1D
ca$dic_ki67 <- ""
ca$dic_ki67[!is.na(ca$KI67MAX) & ca$KI67MAX > 10] <- "02_high"
ca$dic_ki67[!is.na(ca$KI67MAX) & ca$KI67MAX <= 10] <- "01_low"
ca$dic_ki67[is.na(ca$KI67MAX)] <- "03_unknown"
ca$dic_ki67[ca$dic_ki67 == "03_unknown"] <- NA

ca$dic_surgki67 <- ""
ca$dic_surgki67[!is.na(ca$KI67SURG) & ca$KI67SURG > 10] <- "02_high"
ca$dic_surgki67[!is.na(ca$KI67SURG) & ca$KI67SURG <= 10] <- "01_low"
ca$dic_surgki67[is.na(ca$KI67SURG)] <- "03_unknown"
#ca$dic_surgki67[ca$dic_surgki67 == "03_unknown"] <- NA

ca$dic_fga <- "00_low"
ca$dic_fga[!is.na(ca$FGA) & ca$FGA >= 0.3] <- "01_high"

ca$dic_wgd <- "00_no"
ca$dic_wgd[!is.na(ca$WGD) & ca$WGD == "wgd"] <- "01_yes"

ca$dic_ctx <- "00_reference"
ca$dic_ctx[ca$CTX == "chromothripsis"] <- "01_variant"

ca$dic_eif1ax <- "00_reference"
ca$dic_eif1ax[ca$EIF1AX != ""] <- "01_variant"

ca$dic_men1 <- "00_reference"
ca$dic_men1[ca$MEN1 != ""] <- "01_variant"

ca$dic_arid1a <- "00_reference"
ca$dic_arid1a[ca$ARID1A != ""] <- "01_variant"

ca$dic_kras_nf1 <- "00_reference"
ca$dic_kras_nf1[ca$KRAS != "" | ca$NF1 != ""] <- "01_variant"

ca$dic_atm <- "00_reference"
ca$dic_atm[ca$ATM != ""] <- "01_variant"

ca$dic_age_dx <- "00_lessthan70"
ca$dic_age_dx[ca$age_dx >= 70] <- "01_70orolder"

ca$focalamp <- "00_reference"
for (i in c(which(colnames(ca) == "CCND1"):which(colnames(ca) == "MYCL"),which(colnames(ca) == "TERT"))){
  ca$focalamp[grepl("Amp", ca[,i])] <- "01_focalamp"
}

# Ki-67 categories and genomic risk groups
ca$tri_ki67 <- ""
ca$tri_ki67[!is.na(ca$KI67MAX) & ca$KI67MAX > 10] <- "03_morethan10"
ca$tri_ki67[!is.na(ca$KI67MAX) & ca$KI67MAX >= 3 & ca$KI67MAX <= 10] <- "02_between3and10"
ca$tri_ki67[!is.na(ca$KI67MAX) & ca$KI67MAX < 3] <- "01_lessthan3"
ca$tri_ki67[is.na(ca$KI67MAX)] <- "04_unknown"
ca$tri_ki67[ca$tri_ki67 == "04_unknown"] <- NA

ca$tri_surgki67 <- ""
ca$tri_surgki67[!is.na(ca$KI67SURG) & ca$KI67SURG > 10] <- "03_morethan10"
ca$tri_surgki67[!is.na(ca$KI67SURG) & ca$KI67SURG >= 3 & ca$KI67SURG <= 10] <- "02_between3and10"
ca$tri_surgki67[!is.na(ca$KI67SURG) & ca$KI67SURG < 3] <- "01_lessthan3"
ca$tri_surgki67[is.na(ca$KI67SURG)] <- "04_unknown"
ca$tri_surgki67[ca$tri_surgki67 == "04_unknown"] <- NA

ca$grouporder <- factor(ca$gen_group, levels = c("1_chromothripsis", "2_kras_nf1", "3_eif1ax", "4_men1", "5_arid1a_only", "0_silent", "6_other"))

ca$risk_group <- ""
ca$risk_group[ca$gen_group %in% c("0_silent", "5_arid1a_only")] <- "0_low_risk"
ca$risk_group[ca$gen_group %in% c("3_eif1ax", "4_men1", "6_other")] <- "1_intermediate_risk"
ca$risk_group[ca$gen_group %in% c("1_chromothripsis", "2_kras_nf1")] <- "2_high_risk"

ca$minimal_risk <- "0_other"
ca$minimal_risk[ca$gen_group %in% c("0_silent", "5_arid1a_only") & !is.na(ca$KI67SURG) & ca$KI67SURG < 3] <- "1_minimal"

# Survival columns (os_month, os_event2, dss_event, rfs_month, recurrence) are added only where the protected file exists
if (protected_dir != "" && file.exists(file.path(protected_dir, "survival.csv"))) {
  sv <- read_protected("survival.csv")
  ca <- cbind(ca, sv[match(ca$PATIENT_ID, sv$study_id), -1])
}
