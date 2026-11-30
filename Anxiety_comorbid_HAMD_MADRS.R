# ==================== Load packages ====================
library(readxl)
library(lme4)
library(lmerTest)      # Satterthwaite degrees of freedom for ANOVA
library(emmeans)
library(clubSandwich)  # CR2 cluster-robust covariance
library(ggplot2)
library(dplyr)
library(tidyr)
library(openxlsx)

# ==================== Set pathways ====================
file_path <- "C:/Users/10532/Documents/phase3_TMS/Scales_data/HAMD_MADRS/Followupweek4_data.xlsx"
out_dir   <- "C:/Users/10532/Documents/phase3_TMS/Scales_data/HAMD_MADRS/Anxiety_Comorbid_comparisons"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ==================== Read data ====================
hamd17_wide <- read_excel(file_path, sheet = "HAMD_17")
madrs_wide  <- read_excel(file_path, sheet = "MADRS")

# ==================== Long format ====================
long_format <- function(data, scale_name) {
  time_points <- c("Baseline", "TMS_End", "Followup1", "Followup2", "Followup3", "Followup4")
  data <- data %>%
    mutate(Comorbid = factor(Comorbid, levels = c("No", "Yes")),
           across(all_of(time_points), ~ as.numeric(as.character(.))))
  data_long <- data %>%
    pivot_longer(cols = all_of(time_points),
                 names_to = "Time",
                 values_to = "Score") %>%
    mutate(Time = factor(Time, levels = time_points),
           Time_num = as.numeric(Time) - 1,
           Scale = scale_name)
  return(data_long)
}

hamd17_long <- long_format(hamd17_wide, "HAMD-17")
madrs_long  <- long_format(madrs_wide,  "MADRS")

# ==================== Analysis function: LMM + group x time interaction + robust pairwise comparisons ===========
# alpha_bonf = 0.05/6: the six time-point group comparisons are treated as ONE family.
# NOTE: emmeans(~Comorbid | Time) puts Time in the "by" slot, so each time point is its
# own comparison family (size = 1). Therefore contrast(adjust = "bonferroni") would be a
# no-op; we request unadjusted p-values here and apply the 0.05/6 threshold explicitly below.
analyze_group_diff <- function(data_long, scale_name, alpha_bonf = 0.05 / 6) {
  cat("\n========== ", scale_name, " ==========\n")

  # ---- 1. Descriptive statistics: time x group ----
  desc_stats <- data_long %>%
    group_by(Time, Comorbid) %>%
    summarise(
      n      = sum(!is.na(Score)),
      Mean   = mean(Score, na.rm = TRUE),
      SD     = sd(Score,   na.rm = TRUE),
      SE     = SD / sqrt(n),
      Median = median(Score, na.rm = TRUE),
      Min    = min(Score, na.rm = TRUE),
      Max    = max(Score, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(across(c(Mean, SD, SE, Median, Min, Max), ~ round(., 3))) %>%
    arrange(Time, Comorbid)

  # ---- 2. LMM: Time x Group, REML, random intercept by SubjectID ----
  model <- lmer(Score ~ Time * Comorbid + (1 | SubjectID),
                data = data_long, REML = TRUE)

  # ---- 3. Type III ANOVA (Satterthwaite df). Model-based F, as in the main analysis script ----
  anova_res <- anova(model, type = 3, ddf = "Satterthwaite")
  anova_df  <- as.data.frame(anova_res)
  anova_df$Term <- rownames(anova_df)
  anova_df <- anova_df[, c("Term", setdiff(names(anova_df), "Term"))]
  num_cols <- sapply(anova_df, is.numeric)
  anova_df[num_cols] <- lapply(anova_df[num_cols], function(x) round(x, 4))

  print(anova_res)

  inter_p     <- anova_res["Time:Comorbid", "Pr(>F)"]
  time_p      <- anova_res["Time",          "Pr(>F)"]
  comorbid_p  <- anova_res["Comorbid",      "Pr(>F)"]

  # ---- 4. CR2 cluster-robust covariance, clustered by SubjectID ----
  # vcovCR uses the model frame, so rows dropped by lmer (NA scores) cannot cause
  # a cluster-vector length mismatch. CR2 MUST be attached when emmeans() is built:
  # passing vcov. to summary() is silently ignored by summary.emmGrid().
  robust_vcov <- vcovCR(model, type = "CR2")

  # ---- 5. Estimated marginal means at each time point, with CR2 SEs and Satterthwaite df ----
  emm <- emmeans(model, ~ Comorbid | Time, vcov = robust_vcov, mode = "satterthwaite")
  emm_df <- as.data.frame(emm) %>%
    mutate(across(where(is.numeric), ~ round(., 3)))

  # ---- 6. Between-group contrasts at each time point; multiplicity across the 6 time points ----
  pairwise <- contrast(emm, method = "pairwise", adjust = "none")
  pairwise_summary <- as.data.frame(summary(pairwise)) %>%
    mutate(
      P_Bonferroni     = pmin(p.value * 6, 1),
      Significant_raw  = ifelse(p.value < 0.05,       "Yes", "No"),
      Significant_bonf = ifelse(p.value < alpha_bonf, "Yes", "No")
    ) %>%
    mutate(across(where(is.numeric), ~ round(., 4)))

  print(pairwise_summary)

  return(list(
    model         = model,
    anova         = anova_res,
    anova_df      = anova_df,
    emm_df        = emm_df,
    pairwise      = pairwise_summary,
    desc_stats    = desc_stats,
    inter_p       = inter_p,
    time_p        = time_p,
    comorbid_p    = comorbid_p,
    alpha_bonf    = alpha_bonf
  ))
}

# ==================== Run analysis ====================
res_hamd17 <- analyze_group_diff(hamd17_long, "HAMD-17")
res_madrs  <- analyze_group_diff(madrs_long,  "MADRS")

# ==================== Visualization: trajectories by group ====================
plot_group_trajectory <- function(emm_df, scale_name,
                                  rem_line = NULL,
                                  y_breaks = seq(0, 50, by = 5),
                                  y_max = NULL) {
  if (!"lower.CL" %in% names(emm_df)) {
    emm_df$lower.CL <- emm_df$emmean - 1.96 * emm_df$SE
    emm_df$upper.CL <- emm_df$emmean + 1.96 * emm_df$SE
  }

  x_labels <- c("Baseline", "TMS-End", "Followup 1", "Followup 2", "Followup 3", "Followup 4")
  emm_df$Time_num <- as.numeric(emm_df$Time) - 1

  if (is.null(y_max)) y_max <- max(emm_df$upper.CL, na.rm = TRUE) + 2

  p <- ggplot(emm_df, aes(x = Time_num, y = emmean, color = Comorbid, group = Comorbid)) +
    geom_line(linewidth = 1.2) +
    geom_point(size = 3) +
    geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.2, linewidth = 0.8) +
    scale_x_continuous(breaks = 0:5, labels = x_labels, expand = c(0.02, 0)) +
    scale_y_continuous(breaks = y_breaks, limits = c(0, y_max), expand = c(0, 0)) +
    scale_color_manual(values = c("No" = "blue", "Yes" = "red"), name = "Comorbid") +
    labs(x = "Assessment Point", y = paste(scale_name, "Score")) +
    theme_classic(base_size = 14) +
    theme(axis.line = element_line(color = "black"),
          axis.text.x = element_text(size = 10, angle = 0, hjust = 0.5),
          axis.title = element_text(face = "bold"),
          legend.position = "top") +
    coord_cartesian(clip = "off")

  if (!is.null(rem_line)) {
    p <- p + geom_hline(yintercept = rem_line, linetype = "dashed",
                        color = "gray50", linewidth = 0.8)
  }
  return(p)
}

p_hamd17_group <- plot_group_trajectory(res_hamd17$emm_df, "HAMD-17",
                                        rem_line = 7, y_breaks = seq(0, 40, by = 5),
                                        y_max = 35)
print(p_hamd17_group)
ggsave(file.path(out_dir, "HAMD17_Comorbid_trajectory.png"),
       plot = p_hamd17_group, width = 7, height = 5.5, dpi = 300)

p_madrs_group <- plot_group_trajectory(res_madrs$emm_df, "MADRS",
                                       rem_line = 10, y_breaks = seq(0, 50, by = 5),
                                       y_max = 45)
print(p_madrs_group)
ggsave(file.path(out_dir, "MADRS_Comorbid_trajectory.png"),
       plot = p_madrs_group, width = 7, height = 5.5, dpi = 300)

# ==================== Output Excel (multiple sheets) ====================
wb <- createWorkbook()

add_sheet <- function(wb, sheet_name, df, title = NULL) {
  addWorksheet(wb, sheet_name)
  start_row <- 1
  if (!is.null(title)) {
    writeData(wb, sheet_name, title, startCol = 1, startRow = 1)
    addStyle(wb, sheet_name,
             createStyle(textDecoration = "bold", fontSize = 12, fontColour = "#1F4E79"),
             rows = 1, cols = 1)
    start_row <- 3
  }
  writeData(wb, sheet_name, df, startRow = start_row)
  header_style <- createStyle(textDecoration = "bold",
                              fgFill = "#D9E1F2",
                              border = "TopBottomLeftRight",
                              halign = "center")
  addStyle(wb, sheet_name, header_style,
           rows = start_row, cols = 1:ncol(df), gridExpand = TRUE)
  setColWidths(wb, sheet_name, cols = 1:ncol(df), widths = "auto")
}

# ---- HAMD-17 sheets ----
add_sheet(wb, "HAMD17_Descriptive", res_hamd17$desc_stats,
          "HAMD-17: Descriptive statistics by Time x Group")
add_sheet(wb, "HAMD17_ANOVA", res_hamd17$anova_df,
          "HAMD-17: Type III ANOVA (lmerTest, Satterthwaite df; model-based F)")
add_sheet(wb, "HAMD17_EMMeans", res_hamd17$emm_df,
          "HAMD-17: Estimated marginal means (CR2 robust SE, Satterthwaite df)")
add_sheet(wb, "HAMD17_Timewise", res_hamd17$pairwise,
          "HAMD-17: Between-group contrasts at each time point (CR2 SE; Bonferroni alpha = 0.05/6)")

# ---- MADRS sheets ----
add_sheet(wb, "MADRS_Descriptive", res_madrs$desc_stats,
          "MADRS: Descriptive statistics by Time x Group")
add_sheet(wb, "MADRS_ANOVA", res_madrs$anova_df,
          "MADRS: Type III ANOVA (lmerTest, Satterthwaite df; model-based F)")
add_sheet(wb, "MADRS_EMMeans", res_madrs$emm_df,
          "MADRS: Estimated marginal means (CR2 robust SE, Satterthwaite df)")
add_sheet(wb, "MADRS_Timewise", res_madrs$pairwise,
          "MADRS: Between-group contrasts at each time point (CR2 SE; Bonferroni alpha = 0.05/6)")

# ---- Overall table ----
overall <- data.frame(
  Scale        = c("HAMD-17", "MADRS"),
  Time_p       = round(c(res_hamd17$time_p,     res_madrs$time_p),     4),
  Comorbid_p   = round(c(res_hamd17$comorbid_p, res_madrs$comorbid_p), 4),
  Interaction_p= round(c(res_hamd17$inter_p,    res_madrs$inter_p),    4),
  Sig_Interaction = c(ifelse(res_hamd17$inter_p < 0.05, "Yes", "No"),
                      ifelse(res_madrs$inter_p  < 0.05, "Yes", "No"))
)
add_sheet(wb, "Overall_Summary", overall,
          "Overall: Time, Comorbid and Time x Comorbid effects (model-based Satterthwaite F)")

# ---- Methods note ----
methods_note <- data.frame(
  Item = c(
    "Model",
    "Overall F tests",
    "Robust inference",
    "Degrees of freedom",
    "Multiplicity",
    "Missing data"
  ),
  Description = c(
    "lmer(Score ~ Time * Comorbid + (1 | SubjectID), REML = TRUE)",
    "Type III ANOVA from lmerTest with Satterthwaite df; these omnibus F tests are model-based (not CR2), matching the main analysis script.",
    "clubSandwich::vcovCR(model, type = 'CR2') clustered by SubjectID, attached at emmeans() construction; used for all estimated marginal means and between-group contrasts.",
    "Satterthwaite approximation, requested explicitly via mode = 'satterthwaite' in emmeans().",
    "Six time-point group comparisons treated as one family; Bonferroni threshold = 0.05/6 = 0.00833. contrast(adjust='none') is used because emmeans(~Comorbid | Time) makes each time point its own family.",
    "No imputation; lmer uses all available observations under a missing-at-random assumption."
  )
)
add_sheet(wb, "Methods_Note", methods_note, "Methods and conventions")

# ---- Save ----
xlsx_path <- file.path(out_dir, "Comorbid_comparison_results.xlsx")
saveWorkbook(wb, xlsx_path, overwrite = TRUE)
cat("\nExcel results saved to:", xlsx_path, "\n")

# ==================== Summary ====================
cat("\n========== SUMMARY OF GROUP COMPARISONS ==========\n")
cat("HAMD-17: Time effect p =", res_hamd17$time_p,
    "| Comorbid effect p =", res_hamd17$comorbid_p,
    "| Interaction p =",     res_hamd17$inter_p, "\n")
cat("Significant HAMD-17 time-point group differences (Bonferroni threshold 0.05/6 = 0.0083):\n")
print(subset(res_hamd17$pairwise, Significant_bonf == "Yes"))

cat("\nMADRS: Time effect p =", res_madrs$time_p,
    "| Comorbid effect p =", res_madrs$comorbid_p,
    "| Interaction p =",     res_madrs$inter_p, "\n")
cat("Significant MADRS time-point group differences (Bonferroni threshold 0.05/6 = 0.0083):\n")
print(subset(res_madrs$pairwise, Significant_bonf == "Yes"))
