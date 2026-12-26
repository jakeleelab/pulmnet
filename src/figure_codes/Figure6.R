# Figure 6: carcinoids versus atypical SCLC with chromothripsis (panels A, B)
# Run from src/figure_codes: Rscript Figure6.R   (PDFs are written to output/)
source("common.R")
suppressPackageStartupMessages({
  library(survival)
})

## ---- Figure 6A: Ki-67
if (has_protected("survival.csv", "asclc.csv")) {
  # Prepare data for boxplot of Ki-67 index comparing lung carcinoid and ASCLC groups
  df <- read_protected("asclc.csv")
  colnames(df)[1] <- "PATIENT_ID"
  tempdf <- ca[ca$gen_group == "1_chromothripsis", c("PATIENT_ID", "os_month", "os_event2", "KI67MAX")]
  tempdf$group <- "01_lung_carcinoid"
  df <- rbind(tempdf, df)

  # Boxplot of Ki-67 index comparing lung carcinoid and ASCLC groups
  pdf(file.path(out_dir, "Figure6A.Ki67.pdf"), height=4, width=3)
  boxplot(df$KI67MAX ~ df$group, ylim = c(0,100), frame = F, las = 1, main = paste0("Ki-67 index (p=", round(t.test(df$KI67MAX ~ df$group)$p.value, 7), ")"), ylab = "Ki-67 index (%)", col = c("#800080", "#FF9912"), names = c(paste0("Low-grade only (n=", nrow(df[df$group == "01_lung_carcinoid",]), ")"), paste0("with high-grade part (n=", nrow(df[df$group == "02_asclc",]), ")")), xlab = "", outline = F)
  stripchart(df$KI67MAX ~ df$group, pch = 19, col = rgb(0,0,0,.2), method = "jitter", vertical = T, add = T)
  dev.off()
}

## ---- Figure 6B: overall survival
if (has_protected("survival.csv", "asclc.csv")) {
  # Kaplan-Meier survival plot comparing low-grade only vs with high-grade part groups
  fit <- survfit(Surv(os_month, os_event2) ~ group, data = df) # Fit KM model
  time_points <- seq(0, 168, by = 12) # Time points for number at risk
  groups <- levels(as.factor(df$group)) # Unique groups

  # Matrix to store number at risk
  n_risk_mat <- matrix(NA, nrow = length(groups), ncol = length(time_points))
  rownames(n_risk_mat) <- groups
  colnames(n_risk_mat) <- time_points

  # Loop over groups
  for (i in seq_along(groups)) {
    grp <- groups[i]
    # Subset the data for the group
    dat_sub <- subset(df, group == grp)
    fit_sub <- survfit(Surv(os_month, os_event2) ~ 1, data = dat_sub)
    s <- summary(fit_sub, times = time_points)

    # Initialize vector with NA
    n_risk_vec <- rep(0, length(time_points))
    matched_times <- match(s$time, time_points)
    n_risk_vec[matched_times[!is.na(matched_times)]] <- s$n.risk
    n_risk_mat[i, ] <- n_risk_vec
  }

  # Plot KM
  pdf(file.path(out_dir, "Figure6B.OS.pdf"), height=5.5, width=5)
  par(mar = c(10.1,4.1,2.1,2.1))
  plot(fit, col=c("#800080", "#FF9912"), las=1, xlab = "Time (months)", ylab = "Fraction of survival (%)", main = paste0("Log rank p=", survdiff(Surv(os_month, os_event2) ~ group, data = df)$p), lwd=1, mark.time = T)
  legend("topright", legend = c("Lung carcinoid with CTX", "Atypical SCLC with CTX"), lwd = 1, col=c("#800080", "#FF9912"))

  # Add number at risk below plot
  par(xpd = TRUE)  # allow writing outside margins
  y_base <- -0.35
  y_step <- -0.05

  for (i in 1:length(groups)) {
    text(time_points, y_base + (i - 1) * y_step, labels = n_risk_mat[i, ])
    text(-10, y_base + (i - 1) * y_step, labels = groups[i], adj = 1)
  }

  dev.off()
}
