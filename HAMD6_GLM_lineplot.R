# ========== 0. install and upload packages ==========
pkg_list <- c("readxl", "lme4", "lmerTest", "emmeans", "car", "ggplot2", "dplyr", "tidyr")
for (pkg in pkg_list) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg)
    library(pkg, character.only = TRUE)
  }
}

# ========== 2. Create data（long format） ==========
df_wide <- data.frame(
  SubjectID = c("Sub603","Sub604","Sub605","Sub606","Sub607","Sub608","Sub609",
                "Sub610","Sub612","Sub613","Sub614","Sub617","Sub623","Sub624",
                "Sub626","Sub627","Sub628","Sub629","Sub630","Sub631","Sub632",
                "Sub633","Sub634","Sub635","Sub639","Sub640","Sub641","Sub642",
                "Sub643","Sub644"),
  Day0 = c(6,6,13,12,7,8,13,12,14,14,12,15,6,15,10,16,13,9,13,13,13,10,12,12,15,13,13,12,13,9),
  Day1 = c(5,6,8,5,7,6,13,9,16,11,8,16,5,15,5,13,12,5,11,10,10,9,8,12,11,9,11,7,12,5),
  Day2 = c(4,6,7,1,5,4,11,8,14,7,10,14,5,11,5,12,11,5,8,13,7,7,7,13,11,6,11,6,11,5),
  Day3 = c(4,4,8,0,5,5,10,8,11,6,7,13,5,11,4,10,13,6,3,13,8,8,5,12,9,5,5,6,10,3),
  Day4 = c(2,8,4,0,4,7,10,6,4,3,5,11,3,11,2,14,13,3,1,17,8,5,9,12,6,5,5,6,10,3),
  Day5 = c(3,7,2,0,4,5,10,5,2,3,2,14,5,11,3,15,17,2,3,11,9,4,5,12,6,4,5,5,9,3)
)

time_points <- c("Day0","Day1","Day2","Day3","Day4","Day5")
n_sub <- nrow(df_wide)
n_time <- length(time_points)

# data frame long format
df_long <- data.frame(
  SubjectID = rep(df_wide$SubjectID, each = n_time),
  Time = rep(time_points, times = n_sub),
  Score = as.vector(t(df_wide[, time_points]))
)
df_long$Time <- factor(df_long$Time, levels = time_points)
df_long$Time_num <- as.numeric(df_long$Time) - 1

# ========== 3. Poisson GLMM and calculate significance（for *） ==========
poisson_model <- glmer(Score ~ Time + (1 | SubjectID), 
                       family = poisson, data = df_long)

emm <- emmeans(poisson_model, ~ Time)
contrast_baseline <- contrast(emm, method = "trt.vs.ctrl", ref = "Day0", adjust = "bonferroni")
sig_df <- summary(contrast_baseline)

sig_df$Time_point <- gsub(" - Day0", "", sig_df$contrast)
sig_df$signif <- ifelse(sig_df$p.value < 0.001, "***",
                        ifelse(sig_df$p.value < 0.01, "**",
                               ifelse(sig_df$p.value < 0.05, "*", "")))
# ========== 4. Calculate mean and SE for each time point ==========
mean_vec <- numeric(n_time)
se_vec <- numeric(n_time)
for (i in 1:n_time) {
  scores <- df_long$Score[df_long$Time == time_points[i]]
  mean_vec[i] <- mean(scores)
  se_vec[i] <- sd(scores) / sqrt(length(scores))
}
summary_stats <- data.frame(
  Time = time_points,
  Time_num = 0:(n_time-1),
  mean_score = mean_vec,
  se = se_vec,
  N = rep(n_sub, n_time)   # Sample sizes remain the same for each time point
)

# ========== 4. Calculate means and SD for each time point ==========
mean_vec <- numeric(n_time)
sd_vec <- numeric(n_time)
for (i in 1:n_time) {
  scores <- df_long$Score[df_long$Time == time_points[i]]
  mean_vec[i] <- mean(scores)
  sd_vec[i] <- sd(scores)               # standard deviation，not standard errors
}
summary_stats <- data.frame(
  Time = time_points,
  Time_num = 0:(n_time-1),
  mean_score = mean_vec,
  sd = sd_vec,
  N = rep(n_sub, n_time)
)

# significance labels
summary_stats$signif <- ""
for (i in 1:nrow(summary_stats)) {
  matched <- sig_df$signif[sig_df$Time_point == summary_stats$Time[i]]
  if (length(matched) > 0) summary_stats$signif[i] <- matched
}

# ========== 5. Create X axis label ==========
# Main labels：Day0 presents as: "Day0\nBaseline"，all the other presents: "Day1" ...
main_labels <- c("Day0\nBaseline", "Day1", "Day2", "Day3", "Day4", "Day5")
# Sub-label（N value）：Under each time point: "N=30"


# Calculate the upper for Y
max_star_y <- max(summary_stats$mean_score + summary_stats$sd + 0.2) + 0.5
y_upper <- max(19, max_star_y)   # At least 19，if needed, get larger value

p <- ggplot() +
  geom_line(data = df_long, aes(x = Time_num, y = Score, group = SubjectID),
            color = "grey80",alpha = 0.6, size = 0.5) +
  geom_line(data = summary_stats, aes(x = Time_num, y = mean_score),
            color = "orange", size = 1.5) +
  geom_point(data = summary_stats, aes(x = Time_num, y = mean_score),
             color = "orange", size = 5.0) +
  geom_errorbar(data = summary_stats, 
                aes(x = Time_num, ymin = mean_score - sd, ymax = mean_score + sd),
                width = 0.2, color = "orange", size = 0.8) +
  geom_hline(yintercept = 5, linetype = "dashed", color = "#406A93", size = 1.0) +
  geom_text(data = summary_stats, 
            aes(x = Time_num, y = mean_score + sd + 0.2, label = signif),
            size = 6, color = "black", vjust = 0) +
  scale_x_continuous(breaks = 0:5, labels = main_labels, expand = c(0.02, 0)) +
  # 不要使用 scale_y_continuous 的 limits 参数
  scale_y_continuous(breaks = seq(0, 18, by = 2), expand = c(0, 0)) +
 
  labs(x = "Day of Treatment", y = "6-item HAM-D Score") +
  theme_classic(base_size = 14) +
  theme(axis.line = element_line(color = "black"),
        axis.ticks = element_line(color = "black"),
        axis.text.x = element_text(size = 12, color = "black"),
        axis.text.y = element_text(size = 12, color = "black"),
        axis.title = element_text(face = "bold"),
        axis.title.x = element_text(margin = margin(t = -5, b = 5)),
        plot.margin = margin(5, 5, 35, 5)) +   
  coord_cartesian(ylim = c(0, 19), clip = "off")   

# N labels（y axis -1.5）
n_y <- -3.0
p <- p + annotate("text", x = -0.4, y = n_y, label = "N =", size = 3.5, color = "black")
for (i in 0:5) {
  p <- p + annotate("text", x = i, y = n_y, label = "30", size = 3.5, color = "black")
}

# legend：orange（replace errorbar with segment）
#p <- p + annotate("point", x = 3.2, y = 17.4, color = "orange", size = 3.5) +
  #annotate("segment", x = 3.0, xend = 3.4, y = 17.4, yend = 17.4, 
           #color = "orange", size = 0.8) +
  #annotate("text", x = 3.5, y = 17.4, label = "All participants", 
           #color = "black", size = 5, hjust = 0)

#print(p)
#ggsave("HAMD6_trajectory_Bonferroni_Nlabel_bold.png", plot = p, width = 7, height = 5.5, dpi = 300)

file_path <- "C:/Users/10532/Documents/phase3_TMS/问卷数据/PANAS/PANASforanalysis.xlsx"
output_dir <- dirname(file_path)
ggsave(filename = file.path(output_dir, "HAMD6_trajectory.png"), plot = p, width = 7, height = 5.5, dpi = 300)