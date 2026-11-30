# ==================== 0. Load packages ====================
library(readxl)
library(lme4)
library(lmerTest)      # For Satterthwaite degrees of freedom
library(emmeans)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(clubSandwich)  # Key package: computes CR2 robust standard errors

# ==================== 1. Read data ====================
file_path <- "C:/Users/10532/Documents/phase3_TMS/Scales_data/HAMD_MADRS/Followupweek4_data.xlsx"

hamd17_wide <- read_excel(file_path, sheet = "HAMD_17")
madrs_wide  <- read_excel(file_path, sheet = "MADRS")
hama_wide   <- read_excel(file_path, sheet = "HAMA")
gaf_wide    <- read_excel(file_path, sheet = "GAF")
hamd6_wide  <- read_excel(file_path, sheet = "HAMD6")
panasneg_wide <- read_excel(file_path, sheet = "PANAS_Neg")
qids_wide   <- read_excel(file_path, sheet = "QIDS_SR16")
phq9_wide   <- read_excel(file_path, sheet = "PHQ_9")

# ==================== 2. Function for wide-to-long conversion ====================
long_format <- function(data, time_cols) {
  data <- data %>% mutate(across(all_of(time_cols), ~ as.numeric(as.character(.))))
  data_long <- data %>%
    pivot_longer(cols = all_of(time_cols), names_to = "Time", values_to = "Score") %>%
    mutate(Time = factor(Time, levels = time_cols),
           Time_num = as.numeric(Time) - 1)
  return(data_long)
}

common_times <- c("Baseline", "TMS_End", "Followup1", "Followup2", "Followup3", "Followup4")
TMS_times    <- c("Day0", "Day1", "Day2", "Day3", "Day4", "Day5")

hamd17_long <- long_format(hamd17_wide, common_times)
madrs_long  <- long_format(madrs_wide,  common_times)
hama_long   <- long_format(hama_wide,   common_times)
gaf_long    <- long_format(gaf_wide,    common_times)
hamd6_long  <- long_format(hamd6_wide,  TMS_times)
panasneg_long <- long_format(panasneg_wide, TMS_times)
qids_long   <- long_format(qids_wide,   common_times)
phq9_long   <- long_format(phq9_wide,   common_times)

# ==================== 3. Plotting function (LMM + CR2 robust standard errors) ====================
plot_trajectory <- function(data_long, scale_name, rem_line = NULL,
                            y_breaks = waiver(),
                            time_labels = NULL, y_min = 0) {

  # ---- 0. Clean data (crucial: drop NA rows so lmer and clubSandwich have consistent dimensions) ----
  data_clean <- data_long %>%
    filter(!is.na(Score), !is.na(SubjectID), !is.na(Time)) %>%
    droplevels()

  # ---- Summary statistics (raw scores, for plotting Mean +/- SD) ----
  stats <- data_clean %>%
    group_by(Time, Time_num) %>%
    summarise(
      mean_score = mean(Score, na.rm = TRUE),
      sd_score   = sd(Score, na.rm = TRUE),
      N          = sum(!is.na(Score)),
      .groups = "drop"
    )

  ref_level <- levels(data_clean$Time)[1]

  # ---- 1. Fit the linear mixed-effects model (LMM, REML) ----
  model <- lmer(Score ~ Time + (1 | SubjectID), data = data_clean, REML = TRUE)

  # ---- 2. Compute the CR2 covariance matrix with clubSandwich ----
  V_CR2 <- clubSandwich::vcovCR(model, cluster = data_clean$SubjectID, type = "CR2")

  # ---- 3. Obtain emmeans, forcing Satterthwaite degrees of freedom ----
  emm <- emmeans(model, ~ Time, vcov = V_CR2, mode = "satterthwaite")

  # ---- 4. Contrasts against baseline with Bonferroni adjustment ----
  contrast_baseline <- contrast(emm, method = "trt.vs.ctrl", ref = ref_level, adjust = "bonferroni")

  # ---- 5. Extract results and significance stars ----
  sig_df <- as.data.frame(contrast_baseline)
  sig_df$Time_point <- gsub(paste0(" - ", ref_level), "", sig_df$contrast)

  # Extract significance stars (strictly matching the p-value thresholds in the figure legend)
  sig_df$signif <- ifelse(sig_df$p.value < 0.0001, "****",
                          ifelse(sig_df$p.value < 0.001, "***",
                                 ifelse(sig_df$p.value < 0.01, "**",
                                        ifelse(sig_df$p.value < 0.05, "*", "ns"))))

  # Match stars to the summary statistics
  stats$signif <- ""
  for (i in 1:nrow(stats)) {
    matched <- sig_df$signif[sig_df$Time_point == stats$Time[i]]
    if (length(matched) > 0 && !is.na(matched)) {
      stats$signif[i] <- matched
    } else {
      stats$signif[i] <- ""
    }
  }

  # ---- 6. Determine y-axis limits ----
  max_star_y <- max(stats$mean_score + stats$sd_score + 0.5, na.rm = TRUE)
  if (!is.null(rem_line)) {
    y_max <- max(max_star_y, rem_line + 2)
  } else {
    y_max <- max(max_star_y)
  }
  if (y_max <= y_min) y_max <- y_min + 1

  # ---- 7. Time-point labels ----
  if (is.null(time_labels)) {
    if (any(grepl("Day", stats$Time))) {
      time_labels <- c("Day0\nBaseline", "Day1", "Day2", "Day3", "Day4", "Day5")
    } else {
      time_labels <- c("Baseline", "Treat end", "Week1", "Week2", "Week3", "Week4")
    }
  }
  if (length(time_labels) != nrow(stats)) {
    warning("Length of time_labels does not match number of time points. Using default.")
    time_labels <- stats$Time
  }

  # ---- 8. Shaded treatment period ----
  if (any(grepl("Day", stats$Time))) {
    shade_xmin <- 0.1
    shade_xmax <- max(stats$Time_num) - 0.1
    shade_label_x <- mean(c(shade_xmin, shade_xmax))
  } else {
    shade_xmin <- 0.1
    shade_xmax <- 0.9
    shade_label_x <- 0.5
  }

  # ---- 9. Base plot ----
  p <- ggplot() +
    annotate("rect", xmin = shade_xmin, xmax = shade_xmax,
             ymin = y_min, ymax = y_max, fill = "lightblue", alpha = 0.3) +
    annotate("text", x = shade_label_x, y = y_min + 0.05 * (y_max - y_min),
             label = "Treatment", size = 6, color = "black", fontface = "bold") +
    geom_line(data = stats, aes(x = Time_num, y = mean_score), color = "orange", size = 1.5) +
    geom_point(data = stats, aes(x = Time_num, y = mean_score), color = "orange", size = 5.0) +
    geom_errorbar(data = stats,
                  aes(x = Time_num, ymin = mean_score - sd_score, ymax = mean_score + sd_score),
                  width = 0.2, color = "orange", size = 0.8) +
    { if (!is.null(rem_line)) geom_hline(yintercept = rem_line, linetype = "dashed", color = "#406A93", size = 1.0) } +
    geom_text(data = stats,
              aes(x = Time_num, y = mean_score + sd_score + 0.4, label = signif),
              size = 6, color = "black", vjust = 0) +
    scale_x_continuous(breaks = stats$Time_num, labels = time_labels, expand = c(0.02, 0)) +
    scale_y_continuous(breaks = y_breaks, expand = c(0, 0)) +
    labs(x = "Assessment Point", y = paste(scale_name, "Score")) +
    theme_classic(base_size = 16) +
    theme(axis.line = element_line(color = "black"),
          axis.ticks = element_line(color = "black"),
          axis.text.x = element_text(size = 13, color = "black", angle = 0, hjust = 0.5),
          axis.text.y = element_text(size = 16, color = "black"),
          axis.title = element_text(face = "bold"),
          axis.title.x = element_text(margin = margin(t = 4, b = 15)),
          plot.margin = margin(5, 15, 32, 5)) +
    coord_cartesian(ylim = c(y_min, y_max), clip = "off")

  # ---- 10. N labels ----
  n_y <- y_min - 0.18 * (y_max - y_min)
  p <- p + annotate("text", x = -0.4, y = n_y, label = "N =", size = 4.0, color = "black", hjust = 1)
  for (i in 1:nrow(stats)) {
    p <- p + annotate("text", x = stats$Time_num[i], y = n_y,
                      label = stats$N[i], size = 4.0, color = "black")
  }

  return(p)
}

# ==================== 4. Generate all individual plots ====================
# Note: the model_family argument was removed; LMM + CR2 is used uniformly.
p_hamd17 <- plot_trajectory(hamd17_long, "HAMD-17", rem_line = 7, y_breaks = seq(0, 25, by = 5))

p_madrs <- plot_trajectory(madrs_long, "MADRS", rem_line = 10, y_breaks = seq(0, 50, by = 5))

p_hama <- plot_trajectory(hama_long, "HAMA", rem_line = NULL, y_breaks = seq(0, 25, by = 5))

p_gaf <- plot_trajectory(gaf_long, "GAF", rem_line = NULL, y_breaks = seq(40, 80, by = 10), y_min = 35)

p_hamd6 <- plot_trajectory(hamd6_long, "HAMD-6", rem_line = 4, y_breaks = seq(0, 18, by = 2),
                           time_labels = c("Day0\nBaseline", "Day1", "Day2", "Day3", "Day4", "Day5"))

p_panasneg <- plot_trajectory(panasneg_long, "PANAS_Negative Affect", rem_line = NULL,
                              y_breaks = seq(10, 40, by = 5), y_min = 5,
                              time_labels = c("Day0\nBaseline", "Day1", "Day2", "Day3", "Day4", "Day5"))

p_qids <- plot_trajectory(qids_long, "QIDS-SR16", rem_line = 5, y_breaks = seq(0, 30, by = 5))

p_phq9 <- plot_trajectory(phq9_long, "PHQ-9", rem_line = 4, y_breaks = seq(0, 30, by = 5))

# ==================== 5. Save individual plots ====================
output_dir <- "C:/Users/10532/Documents/phase3_TMS/manuscript/261125/Fig2_lineplots"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

plots_list <- list(HAMD17 = p_hamd17, MADRS = p_madrs, HAMA = p_hama, GAF = p_gaf,
                   HAMD6 = p_hamd6, PANASneg = p_panasneg, QIDS = p_qids, PHQ9 = p_phq9)
for (name in names(plots_list)) {
  ggsave(filename = file.path(output_dir, paste0(name, "_Trajectory.png")),
         plot = plots_list[[name]], width = 6, height = 5, dpi = 300)
}

# ==================== 6. Pairwise combined plots ====================
pair1 <- (p_hamd17 + p_madrs) + plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 16))
pair2 <- (p_hama + p_gaf) + plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 16))
pair3 <- (p_hamd6 + p_panasneg) + plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 16))
pair4 <- (p_qids + p_phq9) + plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 16))

ggsave(file.path(output_dir, "Pair_HAMD17_MADRS.png"), plot = pair1, width = 12, height = 6, dpi = 300)
ggsave(file.path(output_dir, "Pair_HAMA_GAF.png"),     plot = pair2, width = 12, height = 6, dpi = 300)
ggsave(file.path(output_dir, "Pair_HAMD6_PANASneg.png"), plot = pair3, width = 12, height = 6, dpi = 300)
ggsave(file.path(output_dir, "Pair_QIDS_PHQ9.png"),    plot = pair4, width = 12, height = 6, dpi = 300)

# ==================== 7. Final combined figure ====================
final_plot <- (p_hamd17 + p_madrs) / (p_hama + p_gaf) / (p_hamd6 + p_panasneg) +
  plot_annotation(tag_levels = "A", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(face = "bold", size = 16))

ggsave(file.path(output_dir, "Final_SixScales_Combined.png"),
       plot = final_plot, width = 14, height = 18, dpi = 300)

print(final_plot)
