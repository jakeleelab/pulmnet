# Figure 5: recurrence-free and carcinoid-specific survival (panels A-E)
# Run from src/figure_codes: Rscript Figure5.R   (PDFs are written to output/)
source("common.R")
suppressPackageStartupMessages({
  library(survival)
})

## ---- Figure 5A: RFS by surgical Ki-67, stage I-III
if (has_protected("survival.csv")) {
  # Plot KM curves for recurrence-free survival by surgical Ki-67 groups
  fit <- survfit(Surv(rfs_month, recurrence) ~ tri_surgki67, data = ca[!is.na(ca$rfs_month) & ca$stage_simple != "IV" & ca$histology != "03_no_resection",]) # Fit KM model
  time_points <- seq(0, 180, by = 60) # Time points for number at risk
  groups <- levels(as.factor(ca$tri_surgki67)) # Unique groups

  # Matrix to store number at risk
  n_risk_mat <- matrix(NA, nrow = length(groups), ncol = length(time_points))
  rownames(n_risk_mat) <- groups
  colnames(n_risk_mat) <- time_points

  # Loop over groups
  for (i in seq_along(groups)) {
    grp <- groups[i]
    # Subset the data for the group
    dat_sub <- subset(ca, tri_surgki67 == grp & !is.na(tri_surgki67) & stage_simple != "IV" & histology != "03_no_resection")
    fit_sub <- survfit(Surv(rfs_month, recurrence) ~ 1, data = dat_sub)
    s <- summary(fit_sub, times = time_points)

    # Initialize vector with NA
    n_risk_vec <- rep(0, length(time_points))
    matched_times <- match(s$time, time_points)
    n_risk_vec[matched_times[!is.na(matched_times)]] <- s$n.risk
    n_risk_mat[i, ] <- n_risk_vec
  }

  pdf(file.path(out_dir, "Figure5A.RFS_Ki67.pdf"), height=5.5, width=5)
  par(mar = c(10.1,4.1,2.1,2.1))
  plot(fit, col=c("darkblue", "darkgreen", "darkred"), las=1, xlab = "Time (months)", ylab = "Fraction of no recurrence (%)", main = paste0("Groups 1 vs 2: p=", signif(survdiff(Surv(rfs_month, recurrence) ~ tri_surgki67, data = ca[!is.na(ca$rfs_month) & ca$stage_simple != "IV" & ca$histology != "03_no_resection" & !is.na(ca$tri_surgki67) & ca$tri_surgki67 %in% c("01_lessthan3", "02_between3and10"),])$p, 2), " 2 vs 3: p=", signif(survdiff(Surv(rfs_month, recurrence) ~ tri_surgki67, data = ca[!is.na(ca$rfs_month) & ca$stage_simple != "IV" & ca$histology != "03_no_resection" & !is.na(ca$tri_surgki67) & ca$tri_surgki67 %in% c("02_between3and10", "03_morethan10"),])$p, 2)), lwd=1, mark.time = T, xaxt = "n")
  axis(1, at = time_points)
  legend("topright", legend = c("surg Ki-67 < 3%", "3-10%", "> 10%"), lwd = 1, col=c("darkblue", "darkgreen", "darkred"))

  # Add number at risk below plot
  par(xpd = TRUE)  # allow writing outside margins
  y_base <- -0.35
  y_step <- -0.05

  for (i in 1:length(groups)) {
    text(time_points, y_base + (i - 1) * y_step, labels = n_risk_mat[i, ])
    text(-10, y_base + (i - 1) * y_step, labels = groups[i], adj = 1)
  }

  dev.off()

  ## Key numbers to mention
  print(survdiff(Surv(rfs_month, recurrence) ~ tri_surgki67, data = ca[!is.na(ca$rfs_month) & ca$stage_simple != "IV" & ca$histology != "03_no_resection" & !is.na(ca$tri_surgki67) & ca$tri_surgki67 %in% c("01_lessthan3", "02_between3and10"),]))
  print(survdiff(Surv(rfs_month, recurrence) ~ tri_surgki67, data = ca[!is.na(ca$rfs_month) & ca$stage_simple != "IV" & ca$histology != "03_no_resection" & !is.na(ca$tri_surgki67) & ca$tri_surgki67 %in% c("02_between3and10", "03_morethan10"),]))
}

## ---- Figure 5B: RFS by genomic risk group, stage I-III
if (has_protected("survival.csv")) {
  # Plot KM curves for recurrence-free survival by genomic risk group
  fit <- survfit(Surv(rfs_month, recurrence) ~ risk_group, data = ca[!is.na(ca$rfs_month) & ca$stage_simple != "IV" & ca$histology != "03_no_resection",]) # Fit KM model
  time_points <- seq(0, 180, by = 60) # Time points for number at risk
  groups <- levels(as.factor(ca$risk_group)) # Unique groups

  # Matrix to store number at risk
  n_risk_mat <- matrix(NA, nrow = length(groups), ncol = length(time_points))
  rownames(n_risk_mat) <- groups
  colnames(n_risk_mat) <- time_points

  # Loop over groups
  for (i in seq_along(groups)) {
    grp <- groups[i]
    # Subset the data for the group
    dat_sub <- subset(ca, risk_group == grp & !is.na(risk_group) & stage_simple != "IV" & histology != "03_no_resection")
    fit_sub <- survfit(Surv(rfs_month, recurrence) ~ 1, data = dat_sub)
    s <- summary(fit_sub, times = time_points)

    # Initialize vector with NA
    n_risk_vec <- rep(0, length(time_points))
    matched_times <- match(s$time, time_points)
    n_risk_vec[matched_times[!is.na(matched_times)]] <- s$n.risk
    n_risk_mat[i, ] <- n_risk_vec
  }

  pdf(file.path(out_dir, "Figure5B.RFS_genomic_risk.pdf"), height=5.5, width=5)
  par(mar = c(10.1,4.1,2.1,2.1))
  plot(fit, col=c("#00BFFF", "#FF9912", "#FF1493"), las=1, xlab = "Time (months)", ylab = "Fraction of no recurrence (%)", main = paste0("Groups 1 vs 2: p=", signif(survdiff(Surv(rfs_month, recurrence) ~ risk_group, data = ca[!is.na(ca$rfs_month) & ca$stage_simple != "IV" & ca$histology != "03_no_resection" & !is.na(ca$risk_group) & ca$risk_group %in% c("0_low_risk", "1_intermediate_risk"),])$p, 2), " 2 vs 3: p=", signif(survdiff(Surv(rfs_month, recurrence) ~ risk_group, data = ca[!is.na(ca$rfs_month) & ca$stage_simple != "IV" & ca$histology != "03_no_resection" & !is.na(ca$risk_group) & ca$risk_group %in% c("1_intermediate_risk", "2_high_risk"),])$p, 2)), lwd=1, mark.time = T, xaxt = "n")
  axis(1, at = time_points)
  legend("topright", legend = c("Low", "Intermediate", "High"), lwd = 1, col=c("#00BFFF", "#FF9912", "#FF1493"))

  # Add number at risk below plot
  par(xpd = TRUE)  # allow writing outside margins
  y_base <- -0.35
  y_step <- -0.05

  for (i in 1:length(groups)) {
    text(time_points, y_base + (i - 1) * y_step, labels = n_risk_mat[i, ])
    text(-10, y_base + (i - 1) * y_step, labels = groups[i], adj = 1)
  }

  dev.off()

  ## Key numbers to mention
  print(survdiff(Surv(rfs_month, recurrence) ~ risk_group, data = ca[!is.na(ca$rfs_month) & ca$stage_simple != "IV" & ca$histology != "03_no_resection" & !is.na(ca$risk_group) & ca$risk_group %in% c("0_low_risk", "1_intermediate_risk"),]))
  print(survdiff(Surv(rfs_month, recurrence) ~ risk_group, data = ca[!is.na(ca$rfs_month) & ca$stage_simple != "IV" & ca$histology != "03_no_resection" & !is.na(ca$risk_group) & ca$risk_group %in% c("1_intermediate_risk", "2_high_risk"),]))
}

## ---- Figure 5C: RFS, minimal-risk group, stage I-III
if (has_protected("survival.csv")) {
  # Plot KM curves for recurrence-free survival by genomic risk group
  fit <- survfit(Surv(rfs_month, recurrence) ~ minimal_risk, data = ca[!is.na(ca$rfs_month) & ca$stage_simple != "IV" & ca$histology != "03_no_resection",]) # Fit KM model
  time_points <- seq(0, 180, by = 60) # Time points for number at risk
  groups <- levels(as.factor(ca$minimal_risk)) # Unique groups

  # Matrix to store number at risk
  n_risk_mat <- matrix(NA, nrow = length(groups), ncol = length(time_points))
  rownames(n_risk_mat) <- groups
  colnames(n_risk_mat) <- time_points

  # Loop over groups
  for (i in seq_along(groups)) {
    grp <- groups[i]
    # Subset the data for the group
    dat_sub <- subset(ca, minimal_risk == grp & !is.na(minimal_risk) & stage_simple != "IV" & histology != "03_no_resection")
    fit_sub <- survfit(Surv(rfs_month, recurrence) ~ 1, data = dat_sub)
    s <- summary(fit_sub, times = time_points)

    # Initialize vector with NA
    n_risk_vec <- rep(0, length(time_points))
    matched_times <- match(s$time, time_points)
    n_risk_vec[matched_times[!is.na(matched_times)]] <- s$n.risk
    n_risk_mat[i, ] <- n_risk_vec
  }

  pdf(file.path(out_dir, "Figure5C.RFS_minimal_risk.pdf"), height=5.5, width=5)
  par(mar = c(10.1,4.1,2.1,2.1))
  plot(fit, col=c("darkblue", "darkred"), las=1, xlab = "Time (months)", ylab = "Fraction of no recurrence (%)", main = paste0("Minimal risk vs others: p=", signif(survdiff(Surv(rfs_month, recurrence) ~ minimal_risk, data = ca[!is.na(ca$rfs_month) & ca$stage_simple != "IV" & ca$histology != "03_no_resection",])$p, 2)), lwd=1, mark.time = T, xaxt = "n")
  axis(1, at = time_points)
  legend("topright", legend = c("0_other", "1_minimal"), lwd = 1, col=c("darkblue", "darkred"))

  # Add number at risk below plot
  par(xpd = TRUE)  # allow writing outside margins
  y_base <- -0.35
  y_step <- -0.05

  for (i in 1:length(groups)) {
    text(time_points, y_base + (i - 1) * y_step, labels = n_risk_mat[i, ])
    text(-10, y_base + (i - 1) * y_step, labels = groups[i], adj = 1)
  }

  dev.off()

  ## Key numbers to mention
  print(survdiff(Surv(rfs_month, recurrence) ~ minimal_risk, data = ca[!is.na(ca$rfs_month) & ca$stage_simple != "IV" & ca$histology != "03_no_resection",]))
}

## ---- Figure 5D: carcinoid-specific survival by Ki-67, stage IV
if (has_protected("survival.csv")) {
  # Plot KM curves for carcinoid-free survival by Ki-67 groups in stage IV patients
  fit <- survfit(Surv(os_month, dss_event) ~ tri_ki67, data = ca[ca$stage_simple == "IV",]) # Fit KM model
  time_points <- seq(0, 180, by = 60) # Time points for number at risk
  groups <- levels(as.factor(ca$tri_ki67)) # Unique groups

  # Matrix to store number at risk
  n_risk_mat <- matrix(NA, nrow = length(groups), ncol = length(time_points))
  rownames(n_risk_mat) <- groups
  colnames(n_risk_mat) <- time_points

  # Loop over groups
  for (i in seq_along(groups)) {
    grp <- groups[i]
    # Subset the data for the group
    dat_sub <- subset(ca, tri_ki67 == grp & stage_simple == "IV")
    fit_sub <- survfit(Surv(os_month, dss_event) ~ 1, data = dat_sub)
    s <- summary(fit_sub, times = time_points)

    # Initialize vector with NA
    n_risk_vec <- rep(0, length(time_points))
    matched_times <- match(s$time, time_points)
    n_risk_vec[matched_times[!is.na(matched_times)]] <- s$n.risk
    n_risk_mat[i, ] <- n_risk_vec
  }

  pdf(file.path(out_dir, "Figure5D.CSS_stageIV_Ki67.pdf"), height=5.5, width=5)
  par(mar = c(10.1,4.1,2.1,2.1))
  plot(fit, col=c("darkblue", "darkgreen", "darkred"), las=1, xlab = "Time (months)", ylab = "Fraction of carcinoid-specific survival (%)", main = paste0("Groups 1 vs 2: p=", round(survdiff(Surv(os_month, dss_event) ~ tri_ki67, data = ca[ca$stage_simple == "IV" & ca$tri_ki67 %in% c("01_lessthan3", "02_between3and10"),])$p, 4), " 2 vs 3: p=", round(survdiff(Surv(os_month, dss_event) ~ tri_ki67, data = ca[ca$stage_simple == "IV" & ca$tri_ki67 %in% c("02_between3and10", "03_morethan10"),])$p, 4)), lwd=1, mark.time = T, xaxt = "n")
  axis(1, at = time_points)
  legend("topright", legend = c("surg Ki-67 < 3%", "3-10%", "> 10%"), lwd = 1, col=c("darkblue", "darkgreen", "darkred"))

  # Add number at risk below plot
  par(xpd = TRUE)  # allow writing outside margins
  y_base <- -0.35
  y_step <- -0.05

  for (i in 1:length(groups)) {
    text(time_points, y_base + (i - 1) * y_step, labels = n_risk_mat[i, ])
    text(-10, y_base + (i - 1) * y_step, labels = groups[i], adj = 1)
  }

  dev.off()

  ## Key numbers to mention
  print(survdiff(Surv(os_month, dss_event) ~ tri_ki67, data = ca[ca$stage_simple == "IV" & ca$tri_ki67 %in% c("01_lessthan3", "02_between3and10"),]))
  print(survdiff(Surv(os_month, dss_event) ~ tri_ki67, data = ca[ca$stage_simple == "IV" & ca$tri_ki67 %in% c("02_between3and10", "03_morethan10"),]))
}

## ---- Figure 5E: carcinoid-specific survival by genomic risk group, stage IV
if (has_protected("survival.csv")) {
  # Plot KM curves for overall survival by genomic risk group in stage IV patients
  fit <- survfit(Surv(os_month, dss_event) ~ risk_group, data = ca[ca$stage_simple == "IV",]) # Fit KM model
  time_points <- seq(0, 180, by = 60) # Time points for number at risk
  groups <- levels(as.factor(ca$risk_group)) # Unique groups

  # Matrix to store number at risk
  n_risk_mat <- matrix(NA, nrow = length(groups), ncol = length(time_points))
  rownames(n_risk_mat) <- groups
  colnames(n_risk_mat) <- time_points

  # Loop over groups
  for (i in seq_along(groups)) {
    grp <- groups[i]
    # Subset the data for the group
    dat_sub <- subset(ca, risk_group == grp & !is.na(risk_group) & stage_simple == "IV")
    fit_sub <- survfit(Surv(os_month, dss_event) ~ 1, data = dat_sub)
    s <- summary(fit_sub, times = time_points)

    # Initialize vector with NA
    n_risk_vec <- rep(0, length(time_points))
    matched_times <- match(s$time, time_points)
    n_risk_vec[matched_times[!is.na(matched_times)]] <- s$n.risk
    n_risk_mat[i, ] <- n_risk_vec
  }

  pdf(file.path(out_dir, "Figure5E.CSS_stageIV_genomic_risk.pdf"), height=5.5, width=5)
  par(mar = c(10.1,4.1,2.1,2.1))
  plot(fit, col=c("#00BFFF", "#FF9912", "#FF1493"), las=1, xlab = "Time (months)", ylab = "Fraction of carcinoid-specific survival (%)", main = paste0("Groups 1 vs 2: p=", round(survdiff(Surv(os_month, dss_event) ~ risk_group, data = ca[ca$stage_simple == "IV" & ca$risk_group %in% c("0_low_risk", "1_intermediate_risk"),])$p, 4), " 2 vs 3: p=", round(survdiff(Surv(os_month, dss_event) ~ risk_group, data = ca[ca$stage_simple == "IV" & ca$risk_group %in% c("1_intermediate_risk", "2_high_risk"),])$p, 4)), lwd=1, mark.time = T, xaxt = "n")
  axis(1, at = time_points)
  legend("topright", legend = c("Low", "Intermediate", "High"), lwd = 1, col=c("#00BFFF", "#FF9912", "#FF1493"))

  # Add number at risk below plot
  par(xpd = TRUE)  # allow writing outside margins
  y_base <- -0.35
  y_step <- -0.05

  for (i in 1:length(groups)) {
    text(time_points, y_base + (i - 1) * y_step, labels = n_risk_mat[i, ])
    text(-10, y_base + (i - 1) * y_step, labels = groups[i], adj = 1)
  }

  dev.off()

  ## Key numbers to mention
  print(survdiff(Surv(os_month, dss_event) ~ risk_group, data = ca[ca$stage_simple == "IV" & !is.na(ca$risk_group) & ca$risk_group %in% c("0_low_risk", "1_intermediate_risk"),]))
  print(survdiff(Surv(os_month, dss_event) ~ risk_group, data = ca[ca$stage_simple == "IV" & !is.na(ca$risk_group) & ca$risk_group %in% c("1_intermediate_risk", "2_high_risk"),]))
}
