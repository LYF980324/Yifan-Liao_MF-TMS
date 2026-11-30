# ============================================================
# 1. Load required packages
# ============================================================
library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)
library(effsize)

# ============================================================
# 2. Set input and output paths
# ============================================================
file_path <- "C:/Users/10532/Documents/phase3_TMS/Cognitive_assessments/CognitiveTasks/Phase3_SST/TMS_SST_stat.xlsx"
output_png <- file.path(dirname(file_path), "SST_violinplots.png")

# ============================================================
# 3. Define the four indicators (sheet names and display labels)
# ============================================================
indicators <- list(
  list(sheet = "ACC",                       label = "ACC"),
  list(sheet = "RT_mean_excl0",             label = "Go RT (ms)"),
  list(sheet = "ACC_mean_Stopsignal",       label = "Stop success rate"),
  list(sheet = "SSRT_integration_ms",       label = "SSRT - Integration (ms)")
)

# ============================================================
# 4. Loop through the indicators: collect statistics and long-format data
# ============================================================
results <- list()
long_data_all <- list()

for (ind in indicators) {
  sheet <- ind$sheet
  label <- ind$label
  cat("Processing:", sheet, "\n")

  df <- read_excel(file_path, sheet = sheet)
  col_names <- names(df)
  pre_col <- col_names[grepl("Pre", col_names, ignore.case = TRUE)][1]
  post_col <- col_names[grepl("Post", col_names, ignore.case = TRUE)][1]

  if (is.na(pre_col) || is.na(post_col)) {
    warning(paste("Skipping", sheet, ": missing Pre/Post columns"))
    next
  }

  pre <- as.numeric(df[[pre_col]])
  post <- as.numeric(df[[post_col]])
  valid <- complete.cases(pre, post)
  pre <- pre[valid]
  post <- post[valid]
  n <- length(pre)
  if (n < 3) next

  change <- post - pre

  # Normality test
  shapiro_p <- shapiro.test(change)$p.value
  is_normal <- shapiro_p > 0.05

  # Paired test
  if (is_normal) {
    test_res <- t.test(post, pre, paired = TRUE)
    stat_val <- test_res$statistic
    p_raw <- test_res$p.value
    cohen_dz <- mean(change) / sd(change)
    eff_size <- cohen_dz
    eff_measure <- "Cohen's dz"
    test_method <- "Paired t-test"
  } else {
    test_res <- wilcox.test(post, pre, paired = TRUE, exact = FALSE)
    p_raw <- test_res$p.value
    # Derive Z from the p-value so the reported statistic matches the test
    # (handles ties and zero differences, which the simple rank-sum formula does not)
    Z <- abs(qnorm(p_raw / 2))
    if (mean(change) < 0) Z <- -Z
    stat_val <- Z
    r <- abs(Z) / sqrt(n)
    eff_size <- r
    eff_measure <- "r (Wilcoxon)"
    test_method <- "Wilcoxon signed-rank test"
  }

  results[[sheet]] <- data.frame(
    Scale = sheet,
    Label = label,
    N = n,
    P_raw = p_raw,
    Test_Method = test_method,
    Statistic = stat_val,
    Effect_Size = eff_size,
    Effect_Measure = eff_measure,
    stringsAsFactors = FALSE
  )

  # Long-format data (for plotting)
  d_long <- data.frame(
    ID = factor(seq_len(n)),
    Pre = pre,
    Post = post
  ) %>%
    pivot_longer(cols = c(Pre, Post), names_to = "Time", values_to = "Score") %>%
    mutate(
      Scale = sheet,
      Label = label,
      Time = factor(Time, levels = c("Pre", "Post"))
    )
  long_data_all[[sheet]] <- d_long
}

# ---- Merge results ----
df_results <- bind_rows(results)
long_data <- bind_rows(long_data_all)

# ---- FDR correction (the four indicators treated as one family) ----
df_results$P_FDR <- p.adjust(df_results$P_raw, method = "fdr")
df_results$Signif <- case_when(
  df_results$P_FDR < 0.0001 ~ "****",
  df_results$P_FDR < 0.001  ~ "***",
  df_results$P_FDR < 0.01   ~ "**",
  df_results$P_FDR < 0.05   ~ "*",
  TRUE                       ~ "ns"
)

# ============================================================
# 5. Plotting function (using annotate, with aspect.ratio = 1)
# ============================================================
get_y_breaks <- function(min_val, max_val) {
  range_val <- max_val - min_val
  step_candidates <- c(0.01, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000)
  step <- step_candidates[which.min(abs(range_val / step_candidates - 6))]
  start_break <- floor(min_val / step) * step
  end_break <- ceiling(max_val / step) * step
  seq(start_break, end_break, by = step)
}

plot_single <- function(sheet_name) {
  d <- long_data %>% filter(Scale == sheet_name)
  if (nrow(d) == 0) return(NULL)

  stat <- df_results %>% filter(Scale == sheet_name)
  if (nrow(stat) == 0) return(NULL)
  signif_label <- stat$Signif[1]
  label <- stat$Label[1]

  min_val <- min(d$Score, na.rm = TRUE)
  max_val <- max(d$Score, na.rm = TRUE)
  range_val <- max_val - min_val
  y_min <- min_val - range_val * 0.1
  y_max <- max_val + range_val * 0.2   # Leave more room for the significance asterisks
  y_breaks <- get_y_breaks(min_val, max_val)

  y_line <- max_val + range_val * 0.08
  line_len <- range_val * 0.015
  y_star <- max_val + range_val * 0.12
  xmin <- 1; xmax <- 2; x_mid <- 1.5

  p <- ggplot(d, aes(x = Time, y = Score, fill = Time)) +
    geom_violin(width = 0.9, alpha = 0.7, adjust = 1.2, color = NA) +
    geom_boxplot(width = 0.16, outlier.shape = NA, alpha = 0.9, color = "black") +
    geom_line(aes(group = ID), color = "gray40", alpha = 0.6, linewidth = 0.8) +
    geom_point(shape = 21, size = 3.5, color = "grey30", fill = "white", alpha = 0.8,
               position = position_jitter(width = 0.04)) +
    stat_summary(fun = "mean", geom = "point", shape = 18, size = 8, color = "yellow") +
    scale_x_discrete(labels = c("Pre", "Post")) +
    scale_y_continuous(breaks = y_breaks, limits = c(y_min, y_max),
                       name = NULL, expand = c(0, 0)) +
    scale_fill_manual(values = c("#00BFC4", "#F8766D")) +
    ggtitle(label) +
    theme_classic(base_size = 12) +
    theme(
      legend.position = "none",
      axis.title.x = element_blank(),
      axis.text.x = element_text(size = 22, face = "bold", margin = margin(t = 4)),
      axis.title.y = element_blank(),
      axis.text.y = element_text(size = 22),
      panel.border = element_rect(color = "gray90", fill = NA, linewidth = 0.5),
      plot.margin = unit(c(1.0, 0.5, 0.5, 0.5), "cm"),
      plot.background = element_rect(fill = "white", color = NA),
      plot.title = element_text(hjust = 0.5, size = 24, face = "bold", margin = margin(b = 8)),
      aspect.ratio = 1
    )

  if (signif_label != "ns") {
    p <- p +
      annotate("segment", x = xmin, xend = xmax, y = y_line, yend = y_line, linewidth = 0.6) +
      annotate("segment", x = xmin, xend = xmin, y = y_line, yend = y_line - line_len, linewidth = 0.6) +
      annotate("segment", x = xmax, xend = xmax, y = y_line, yend = y_line - line_len, linewidth = 0.6) +
      annotate("text", x = x_mid, y = y_star, label = signif_label, size = 12, fontface = "bold")
  }
  p + coord_cartesian(clip = "off")
}

# ============================================================
# 6. Generate four subplots and arrange them in a 2x2 grid
# ============================================================
plots <- list()
for (ind in indicators) {
  p <- plot_single(ind$sheet)
  if (!is.null(p)) plots[[ind$sheet]] <- p
}

if (length(plots) == 4) {
  combined <- plot_grid(plotlist = plots, nrow = 2, ncol = 2,
                        labels = c("A", "B", "C", "D"),
                        label_size = 22, label_fontface = "bold",
                        label_x = 0, label_y = 1, hjust = -0.1, vjust = 1.5)
  ggsave(filename = output_png, plot = combined,
         width = 14, height = 16, dpi = 300, bg = "white")
  cat("Violin plot saved to:", output_png, "\n")
} else {
  cat("Fewer than four subplots; cannot assemble the grid.\n")
}
