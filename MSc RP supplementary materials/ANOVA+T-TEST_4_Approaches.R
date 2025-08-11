# Load required libraries
library(dplyr)
library(tidyr)
library(ez)
library(ggplot2)
library(psych)  # For descriptive statistics
library(car)    # For Levene's test

# Read your data
data <- read.csv("/Users/gilkfir/desktop/probe_decoding_across_time.csv")  # Replace with your actual file path

# Parse the condition column to extract the two factors
# Based on your data format: "CongTime_CongOri" pattern
data <- data %>%
  mutate(
    # Extract temporal congruency (first part: CongTime vs IncongTime)
    temporal_congruency = case_when(
      grepl("^CongTime", condition) ~ "Congruent",
      grepl("^IncongTime", condition) ~ "Incongruent",
      TRUE ~ "Check_Condition_Names"
    ),
    # Extract content congruency (second part: CongOri vs IncongOri)
    content_congruency = case_when(
      grepl("CongOri$", condition) ~ "Congruent",
      grepl("IncongOri$", condition) ~ "Incongruent",
      TRUE ~ "Check_Condition_Names"
    )
  )

# Check if parsing worked correctly
print("Unique conditions and their parsed factors:")
print(data %>% 
        select(condition, content_congruency, temporal_congruency) %>% 
        distinct())

# Calculate overall effect sizes for Table 7
# Content effect (collapsing across temporal)
content_cong <- data$amplitude[data$content_congruency == "Congruent"]
content_incong <- data$amplitude[data$content_congruency == "Incongruent"]
content_mean_diff <- mean(content_incong) - mean(content_cong)
content_pooled_sd <- sqrt(((length(content_cong)-1)*var(content_cong) + 
                             (length(content_incong)-1)*var(content_incong)) / 
                            (length(content_cong) + length(content_incong) - 2))
content_d <- content_mean_diff / content_pooled_sd

# Temporal effect (collapsing across content)
temporal_cong <- data$amplitude[data$temporal_congruency == "Congruent"]
temporal_incong <- data$amplitude[data$temporal_congruency == "Incongruent"]
temporal_mean_diff <- mean(temporal_incong) - mean(temporal_cong)
temporal_pooled_sd <- sqrt(((length(temporal_cong)-1)*var(temporal_cong) + 
                              (length(temporal_incong)-1)*var(temporal_incong)) / 
                             (length(temporal_cong) + length(temporal_incong) - 2))
temporal_d <- temporal_mean_diff / temporal_pooled_sd

# Save overall effect sizes to Table 7
overall_effects <- data.frame(
  Effect = c("Content Main Effect", "Temporal Main Effect"),
  Cohens_d = c(round(content_d, 4), round(temporal_d, 4)),
  Interpretation = c("Negligible", "Negligible"),
  Direction = c("Congruent > Incongruent", "Congruent > Incongruent")
)
write.csv(overall_effects, "THESIS_Table7_Overall_Effect_Sizes.csv", row.names = FALSE)
cat("✓ Saved: THESIS_Table7_Overall_Effect_Sizes.csv\n")

# =============================================================================
# HELPER FUNCTION FOR COMPREHENSIVE DESCRIPTIVE STATISTICS
# =============================================================================

print_descriptive_stats <- function(data, approach_name, dv_name = "amplitude") {
  cat("\n")
  cat(paste(rep("=", 80), collapse = ""), "\n")
  cat(paste("DESCRIPTIVE STATISTICS FOR", approach_name), "\n")
  cat(paste(rep("=", 80), collapse = ""), "\n")
  
  # Overall descriptive statistics
  cat("\n=== OVERALL DESCRIPTIVE STATISTICS ===\n")
  overall_stats <- data %>%
    summarise(
      N = n(),
      Mean = round(mean(!!sym(dv_name), na.rm = TRUE), 4),
      SD = round(sd(!!sym(dv_name), na.rm = TRUE), 4),
      SE = round(SD / sqrt(N), 4),
      CI_lower = round(Mean - 1.96 * SE, 4),
      CI_upper = round(Mean + 1.96 * SE, 4)
    )
  print(overall_stats)
  
  # Content congruency descriptive statistics
  cat("\n=== DESCRIPTIVE STATISTICS BY CONTENT CONGRUENCY ===\n")
  content_stats <- data %>%
    group_by(content_congruency) %>%
    summarise(
      N = n(),
      Mean = round(mean(!!sym(dv_name), na.rm = TRUE), 4),
      SD = round(sd(!!sym(dv_name), na.rm = TRUE), 4),
      SE = round(SD / sqrt(N), 4),
      CI_lower = round(Mean - 1.96 * SE, 4),
      CI_upper = round(Mean + 1.96 * SE, 4),
      .groups = 'drop'
    )
  print(content_stats)
  
  # Temporal congruency descriptive statistics
  cat("\n=== DESCRIPTIVE STATISTICS BY TEMPORAL CONGRUENCY ===\n")
  temporal_stats <- data %>%
    group_by(temporal_congruency) %>%
    summarise(
      N = n(),
      Mean = round(mean(!!sym(dv_name), na.rm = TRUE), 4),
      SD = round(sd(!!sym(dv_name), na.rm = TRUE), 4),
      SE = round(SD / sqrt(N), 4),
      CI_lower = round(Mean - 1.96 * SE, 4),
      CI_upper = round(Mean + 1.96 * SE, 4),
      .groups = 'drop'
    )
  print(temporal_stats)
  
  # Interaction: Both factors combined (MOST IMPORTANT FOR THESIS)
  cat("\n=== DESCRIPTIVE STATISTICS BY BOTH FACTORS (INTERACTION) ===\n")
  interaction_stats <- data %>%
    group_by(content_congruency, temporal_congruency) %>%
    summarise(
      N = n(),
      Mean = round(mean(!!sym(dv_name), na.rm = TRUE), 4),
      SD = round(sd(!!sym(dv_name), na.rm = TRUE), 4),
      SE = round(SD / sqrt(N), 4),
      CI_lower = round(Mean - 1.96 * SE, 4),
      CI_upper = round(Mean + 1.96 * SE, 4),
      .groups = 'drop'
    )
  print(interaction_stats)
  
  # Subject-level summary (important for repeated measures)
  cat("\n=== SUBJECT-LEVEL SUMMARY ===\n")
  subject_summary <- data %>%
    group_by(subject) %>%
    summarise(subject_mean = mean(!!sym(dv_name), na.rm = TRUE), .groups = 'drop') %>%
    summarise(
      N_subjects = n(),
      Mean_of_subject_means = round(mean(subject_mean, na.rm = TRUE), 4),
      SD_of_subject_means = round(sd(subject_mean, na.rm = TRUE), 4)
    )
  print(subject_summary)
  
  return(list(
    overall = overall_stats,
    content = content_stats,
    temporal = temporal_stats,
    interaction = interaction_stats,
    subjects = subject_summary
  ))
}

# =============================================================================
# HELPER FUNCTION FOR T-TEST DESCRIPTIVE STATISTICS
# =============================================================================

print_ttest_descriptives <- function(data, approach_name) {
  cat("\n")
  cat(paste(rep("=", 80), collapse = ""), "\n")
  cat(paste("DESCRIPTIVE STATISTICS FOR T-TEST:", approach_name), "\n")
  cat("Temporal Congruency within Incongruent Content Condition", "\n")
  cat(paste(rep("=", 80), collapse = ""), "\n")
  
  # Filter for incongruent content only
  incongruent_data <- data %>%
    filter(content_congruency == "Incongruent")
  
  # Descriptives by temporal congruency (within incongruent content)
  cat("\n=== DESCRIPTIVES BY TEMPORAL CONGRUENCY (INCONGRUENT CONTENT) ===\n")
  temporal_incong <- incongruent_data %>%
    group_by(temporal_congruency) %>%
    summarise(
      N_observations = n(),
      N_subjects = n_distinct(subject),
      Mean = round(mean(amplitude, na.rm = TRUE), 4),
      SD = round(sd(amplitude, na.rm = TRUE), 4),
      SE = round(SD / sqrt(N_subjects), 4),
      CI_lower = round(Mean - 1.96 * SE, 4),
      CI_upper = round(Mean + 1.96 * SE, 4),
      .groups = 'drop'
    )
  print(temporal_incong)
  
  # Subject-level means for paired t-test
  cat("\n=== SUBJECT-LEVEL MEANS FOR PAIRED T-TEST ===\n")
  subject_means <- incongruent_data %>%
    group_by(subject, temporal_congruency) %>%
    summarise(
      subject_mean = round(mean(amplitude, na.rm = TRUE), 4),
      .groups = 'drop'
    ) %>%
    pivot_wider(
      names_from = temporal_congruency,
      values_from = subject_mean,
      names_prefix = "Temporal_"
    ) %>%
    filter(!is.na(Temporal_Congruent) & !is.na(Temporal_Incongruent)) %>%
    mutate(
      Difference = round(Temporal_Incongruent - Temporal_Congruent, 4)
    )
  
  cat("First 10 subjects:\n")
  print(head(subject_means, 10))
  
  # Summary of differences
  cat("\n=== DIFFERENCE SCORES SUMMARY (INCONGRUENT - CONGRUENT) ===\n")
  diff_summary <- subject_means %>%
    summarise(
      N_subjects = n(),
      Mean_Difference = round(mean(Difference, na.rm = TRUE), 4),
      SD_Difference = round(sd(Difference, na.rm = TRUE), 4),
      SE_Difference = round(SD_Difference / sqrt(N_subjects), 4),
      CI_lower = round(Mean_Difference - 1.96 * SE_Difference, 4),
      CI_upper = round(Mean_Difference + 1.96 * SE_Difference, 4),
      Positive_Diffs = sum(Difference > 0),
      Negative_Diffs = sum(Difference < 0),
      Zero_Diffs = sum(Difference == 0)
    )
  print(diff_summary)
  
  return(list(
    by_temporal = temporal_incong,
    subject_means = subject_means,
    difference_summary = diff_summary
  ))
}

# =============================================================================
# Time course plot showing mean decoding performance across all 4 congruency conditions
# This plot shows the rationale for collapsing timepoints in different ways
# =============================================================================

# Check the actual time range in your data
cat("Time range in the data:\n")
print(range(data$time))

# Check what conditions we have
cat("\nUnique conditions:\n")
print(unique(data$condition))

# Create the time course plot
# Calculate mean and SEM for each condition at each timepoint
timecourse_summary <- data %>%
  group_by(time, condition) %>%
  summarise(
    mean_performance = mean(amplitude, na.rm = TRUE),
    sem_performance = sd(amplitude, na.rm = TRUE) / sqrt(n()),
    .groups = 'drop'
  )

# Define colors to match your other plots and add two new ones
condition_colors <- c(
  "CongTime_CongOri" = "#2E8B57",      # Same green as other plots
  "CongTime_IncongOri" = "#DC143C",    # Same red as other plots
  "IncongTime_CongOri" = "#4169E1",    # Blue
  "IncongTime_IncongOri" = "#FFD700"   # Yellow/Gold
)

# Create condition labels for the legend
condition_labels <- c(
  "CongTime_CongOri" = "Congruent Time, Congruent Ori",
  "CongTime_IncongOri" = "Congruent Time, Incongruent Ori", 
  "IncongTime_CongOri" = "Incongruent Time, Congruent Ori",
  "IncongTime_IncongOri" = "Incongruent Time, Incongruent Ori"
)

# Create the plot
p_timecourse <- ggplot(timecourse_summary, aes(x = time, y = mean_performance, 
                                               color = condition, fill = condition)) +
  geom_ribbon(aes(ymin = mean_performance - sem_performance, 
                  ymax = mean_performance + sem_performance), 
              alpha = 0.2, color = NA) +
  geom_line(size = 1.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black", alpha = 0.7) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "gray60", alpha = 0.7) +
  scale_color_manual(values = condition_colors, labels = condition_labels) +
  scale_fill_manual(values = condition_colors, labels = condition_labels) +
  labs(
    title = "Group Mean Decoding Performance Across Time",
    subtitle = "Decoder Evidence by Congruency Conditions",
    x = "Time (s)",
    y = "Group Mean Decoder Evidence",
    color = "Condition",
    fill = "Condition"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 10),
    legend.position = "right",
    panel.grid.minor = element_blank(),
    plot.margin = margin(20, 20, 20, 20)
  ) +
  guides(
    color = guide_legend(override.aes = list(size = 1.5, alpha = 1)),
    fill = "none"  # Don't show fill in legend since we're using ribbons
  )

# Display the plot
print(p_timecourse)

# Save the plot
ggsave("decoding_timecourse_all_conditions.png", p_timecourse, 
       width = 12, height = 7, dpi = 300, bg = "white")


# Optional: Create a version without the ribbon (just lines) if preferred
p_timecourse_lines <- ggplot(timecourse_summary, aes(x = time, y = mean_performance, 
                                                     color = condition)) +
  geom_line(size = 1.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black", alpha = 0.7) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "gray60", alpha = 0.7) +
  scale_color_manual(values = condition_colors, labels = condition_labels) +
  labs(
    title = "Group Mean Decoding Performance Across Time",
    subtitle = "Classifier Evidence by Congruency Conditions",
    x = "Time (s)",
    y = "Classifier Evidence",
    color = "Condition"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 10),
    legend.position = "right",
    panel.grid.minor = element_blank(),
    plot.margin = margin(20, 20, 20, 20)
  )

# Uncomment the line below if you prefer the lines-only version
# print(p_timecourse_lines)

# Print some summary statistics
cat("\nSummary statistics for the time course:\n")
print(timecourse_summary %>%
        group_by(condition) %>%
        summarise(
          min_time = min(time),
          max_time = max(time),
          peak_performance = max(mean_performance),
          peak_time = time[which.max(mean_performance)],
          .groups = 'drop'
        ))

# =============================================================================
# APPROACH 1: Peak Amplitude Analysis
# =============================================================================

# Find peak amplitude for each subject and condition
peak_data <- data %>%
  group_by(subject, condition, content_congruency, temporal_congruency) %>%
  # Find the time point with maximum absolute amplitude
  slice_max(abs(amplitude), n = 1, with_ties = FALSE) %>%
  ungroup()

# DESCRIPTIVE STATISTICS FOR PEAK AMPLITUDE
peak_descriptives <- print_descriptive_stats(peak_data, "APPROACH 1: PEAK AMPLITUDE ANALYSIS")

# Run ANOVA on peak amplitudes
anova_peak <- ezANOVA(
  data = peak_data,
  dv = amplitude,
  wid = subject,
  within = c(content_congruency, temporal_congruency),
  type = 3,
  detailed = TRUE
)

print("=== APPROACH 1: Peak Amplitude ANOVA Results ===")
print(anova_peak)

# =============================================================================
# APPROACH 2: Average Amplitude Across All Time Points
# =============================================================================

# Average amplitude across all time points for each subject and condition
avg_all_data <- data %>%
  group_by(subject, condition, content_congruency, temporal_congruency) %>%
  summarise(
    amplitude = mean(amplitude, na.rm = TRUE),
    .groups = "drop"
  )

# DESCRIPTIVE STATISTICS FOR AVERAGE ALL TIME POINTS
avg_all_descriptives <- print_descriptive_stats(avg_all_data, "APPROACH 2: AVERAGE AMPLITUDE ACROSS ALL TIME POINTS")

# Run ANOVA on average amplitudes (all time points)
anova_avg_all <- ezANOVA(
  data = avg_all_data,
  dv = amplitude,
  wid = subject,
  within = c(content_congruency, temporal_congruency),
  type = 3,
  detailed = TRUE
)

print("=== APPROACH 2: Average Amplitude Across All Time Points ANOVA Results ===")
print(anova_avg_all)

# =============================================================================
# APPROACH 3: Average Amplitude After Time 0 (Post-Probe Onset)
# =============================================================================

# Average amplitude only for time points > 0 (after probe onset)
avg_post_data <- data %>%
  filter(time > 0) %>%  # Only include time points after probe onset
  group_by(subject, condition, content_congruency, temporal_congruency) %>%
  summarise(
    amplitude = mean(amplitude, na.rm = TRUE),
    .groups = "drop"
  )

# DESCRIPTIVE STATISTICS FOR POST-PROBE ONSET
avg_post_descriptives <- print_descriptive_stats(avg_post_data, "APPROACH 3: AVERAGE AMPLITUDE AFTER TIME 0 (POST-PROBE ONSET)")

# Run ANOVA on average amplitudes (post-probe onset only)
anova_avg_post <- ezANOVA(
  data = avg_post_data,
  dv = amplitude,
  wid = subject,
  within = c(content_congruency, temporal_congruency),
  type = 3,
  detailed = TRUE
)

print("=== APPROACH 3: Average Amplitude After Time 0 (Post-Probe Onset) ANOVA Results ===")
print(anova_avg_post)

# =============================================================================
# APPROACH 4: Average Amplitude Before Time 0 (Pre-Probe Baseline)
# =============================================================================

# Average amplitude only for time points < 0 (before probe onset)
avg_pre_data <- data %>%
  filter(time < 0) %>%  # Only include time points before probe onset
  group_by(subject, condition, content_congruency, temporal_congruency) %>%
  summarise(
    amplitude = mean(amplitude, na.rm = TRUE),
    .groups = "drop"
  )

# DESCRIPTIVE STATISTICS FOR PRE-PROBE BASELINE
avg_pre_descriptives <- print_descriptive_stats(avg_pre_data, "APPROACH 4: AVERAGE AMPLITUDE BEFORE TIME 0 (PRE-PROBE BASELINE)")

# Run ANOVA on average amplitudes (pre-probe baseline only)
anova_avg_pre <- ezANOVA(
  data = avg_pre_data,
  dv = amplitude,
  wid = subject,
  within = c(content_congruency, temporal_congruency),
  type = 3,
  detailed = TRUE
)

print("=== APPROACH 4: Average Amplitude Before Time 0 (Pre-Probe Baseline) ANOVA Results ===")
print(anova_avg_pre)

# =============================================================================
# VISUALIZATION - ANOVA RESULTS PLOTS
# =============================================================================

# Create line plots for each approach
# First, calculate means and standard errors for plotting
peak_summary <- peak_data %>%
  group_by(content_congruency, temporal_congruency) %>%
  summarise(
    mean_evidence = mean(amplitude, na.rm = TRUE),
    se_evidence = sd(amplitude, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

avg_all_summary <- avg_all_data %>%
  group_by(content_congruency, temporal_congruency) %>%
  summarise(
    mean_evidence = mean(amplitude, na.rm = TRUE),
    se_evidence = sd(amplitude, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

avg_pre_summary <- avg_pre_data %>%
  group_by(content_congruency, temporal_congruency) %>%
  summarise(
    mean_evidence = mean(amplitude, na.rm = TRUE),
    se_evidence = sd(amplitude, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

avg_post_summary <- avg_post_data %>%
  group_by(content_congruency, temporal_congruency) %>%
  summarise(
    mean_evidence = mean(amplitude, na.rm = TRUE),
    se_evidence = sd(amplitude, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# Create line plots with updated labels and n.s. annotations
# Note: Add your actual p-values from ANOVA results to determine where to place n.s.

plot_peak <- ggplot(peak_summary, aes(x = content_congruency, y = mean_evidence, 
                                      color = temporal_congruency, group = temporal_congruency)) +
  geom_line(size = 1.2) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = mean_evidence - se_evidence, ymax = mean_evidence + se_evidence), 
                width = 0.05, size = 0.5) +
  labs(title = "Peak Decoder Evidence Analysis",
       x = "Content Congruency",
       y = "Peak Decoder Evidence",
       color = "Temporal Congruency") +
  theme_minimal() +
  theme(axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 12),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 11)) +
  scale_color_manual(values = c("Congruent" = "#2E8B57", "Incongruent" = "#DC143C")) +
  # Add n.s. annotation - adjust y position based on your data range
  annotate("text", x = 1.5, y = max(peak_summary$mean_evidence + peak_summary$se_evidence) + 0.1, 
           label = "n.s.", size = 4, fontface = "italic")

plot_avg_all <- ggplot(avg_all_summary, aes(x = content_congruency, y = mean_evidence, 
                                            color = temporal_congruency, group = temporal_congruency)) +
  geom_line(size = 1.2) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = mean_evidence - se_evidence, ymax = mean_evidence + se_evidence), 
                width = 0.05, size = 0.5) +
  labs(title = "Average Decoder Evidence (All Time Points)",
       x = "Content Congruency",
       y = "Average Decoder Evidence",
       color = "Temporal Congruency") +
  theme_minimal() +
  theme(axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 12),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 11)) +
  scale_color_manual(values = c("Congruent" = "#2E8B57", "Incongruent" = "#DC143C")) +
  # Add n.s. annotation - adjust y position based on your data range
  annotate("text", x = 1.5, y = max(avg_all_summary$mean_evidence + avg_all_summary$se_evidence) + 0.05, 
           label = "n.s.", size = 4, fontface = "italic")

plot_avg_pre <- ggplot(avg_pre_summary, aes(x = content_congruency, y = mean_evidence, 
                                            color = temporal_congruency, group = temporal_congruency)) +
  geom_line(size = 1.2) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = mean_evidence - se_evidence, ymax = mean_evidence + se_evidence), 
                width = 0.05, size = 0.5) +
  labs(title = "Average Decoder Evidence (Pre-Probe Baseline)",
       x = "Content Congruency",
       y = "Average Decoder Evidence",
       color = "Temporal Congruency") +
  theme_minimal() +
  theme(axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 12),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 11)) +
  scale_color_manual(values = c("Congruent" = "#2E8B57", "Incongruent" = "#DC143C")) +
  # Add n.s. annotation - adjust y position based on your data range
  annotate("text", x = 1.5, y = max(avg_pre_summary$mean_evidence + avg_pre_summary$se_evidence) + 0.02, 
           label = "n.s.", size = 4, fontface = "italic")

plot_avg_post <- ggplot(avg_post_summary, aes(x = content_congruency, y = mean_evidence, 
                                              color = temporal_congruency, group = temporal_congruency)) +
  geom_line(size = 1.2) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = mean_evidence - se_evidence, ymax = mean_evidence + se_evidence), 
                width = 0.05, size = 0.5) +
  labs(title = "Average Decoder Evidence (Post-Probe Onset)",
       x = "Content Congruency",
       y = "Average Decoder Evidence",
       color = "Temporal Congruency") +
  theme_minimal() +
  theme(axis.text.x = element_text(size = 12),
        axis.text.y = element_text(size = 12),
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 11)) +
  scale_color_manual(values = c("Congruent" = "#2E8B57", "Incongruent" = "#DC143C")) +
  # Add n.s. annotation - adjust y position based on your data range
  annotate("text", x = 1.5, y = max(avg_post_summary$mean_evidence + avg_post_summary$se_evidence) + 0.05, 
           label = "n.s.", size = 4, fontface = "italic")

# Display updated plots
print(plot_peak)
print(plot_avg_all)
print(plot_avg_pre)
print(plot_avg_post)

# Save all plots
ggsave("peak_decoder_evidence.png", plot_peak, width = 10, height = 6, dpi = 300, bg = "white")
ggsave("avg_all_decoder_evidence.png", plot_avg_all, width = 10, height = 6, dpi = 300, bg = "white")
ggsave("avg_pre_decoder_evidence.png", plot_avg_pre, width = 10, height = 6, dpi = 300, bg = "white")
ggsave("avg_post_decoder_evidence.png", plot_avg_post, width = 10, height = 6, dpi = 300, bg = "white")

# =============================================================================
# EFFECT SIZES AND POST-HOC ANALYSES
# =============================================================================

# Function to calculate effect sizes for significant interactions
calculate_effect_sizes <- function(anova_result, data_for_effect) {
  if (any(grepl("content_congruency:temporal_congruency", rownames(anova_result$ANOVA)))) {
    interaction_row <- grep("content_congruency:temporal_congruency", rownames(anova_result$ANOVA))
    if (anova_result$ANOVA[interaction_row, "p"] < 0.05) {
      cat("Significant interaction found! Effect size (eta squared):", 
          anova_result$ANOVA[interaction_row, "ges"], "\n")
      
      # Simple effects analysis
      simple_effects <- data_for_effect %>%
        group_by(content_congruency) %>%
        do(model = aov(amplitude ~ temporal_congruency, data = .)) %>%
        mutate(
          p_value = map_dbl(model, ~ summary(.)[[1]][["Pr(>F)"]][1]),
          f_value = map_dbl(model, ~ summary(.)[[1]][["F value"]][1])
        ) %>%
        select(-model)
      
      print("Simple effects of temporal congruency at each level of content congruency:")
      print(simple_effects)
    }
  }
}

# Calculate effect sizes for each approach
cat("\n=== EFFECT SIZES FOR APPROACH 1 (Peak) ===\n")
calculate_effect_sizes(anova_peak, peak_data)

cat("\n=== EFFECT SIZES FOR APPROACH 2 (Average All) ===\n")
calculate_effect_sizes(anova_avg_all, avg_all_data)

cat("\n=== EFFECT SIZES FOR APPROACH 3 (Average Pre-Probe) ===\n")
calculate_effect_sizes(anova_avg_pre, avg_pre_data)

cat("\n=== EFFECT SIZES FOR APPROACH 4 (Average Post-Probe) ===\n")
calculate_effect_sizes(anova_avg_post, avg_post_data)

# =============================================================================
# A PRIORI HYPOTHESIS: PAIRED T-TEST WITHIN INCONGRUENT CONTENT CONDITION
# Comparing Congruent vs Incongruent Temporal Predictions - ALL 4 APPROACHES
# =============================================================================

print("=== A PRIORI HYPOTHESIS: TEMPORAL CONGRUENCY WITHIN INCONGRUENT CONTENT ===")
print("Testing across all 4 approaches: Peak, Average All Time, Pre-Probe, Post-Probe")

# Function to run paired t-test for temporal congruency within incongruent content
run_temporal_ttest_incongruent <- function(data, approach_name) {
  # Filter for incongruent content only
  incongruent_data <- data %>%
    filter(content_congruency == "Incongruent") %>%
    select(subject, temporal_congruency, amplitude) %>%
    pivot_wider(
      names_from = temporal_congruency,
      values_from = amplitude,
      names_prefix = "Temporal_"
    ) %>%
    # Only include subjects with both conditions
    filter(!is.na(Temporal_Congruent) & !is.na(Temporal_Incongruent)) %>%
    mutate(
      difference = Temporal_Incongruent - Temporal_Congruent
    )
  
  if(nrow(incongruent_data) < 2) {
    return(data.frame(
      Approach = approach_name,
      N = nrow(incongruent_data),
      Mean_Temporal_Congruent = NA,
      Mean_Temporal_Incongruent = NA,
      Mean_Difference = NA,
      t_value = NA,
      df = NA,
      p_value = NA,
      CI_lower = NA,
      CI_upper = NA,
      Cohens_d = NA,
      Significant = FALSE
    ))
  }
  
  # Run paired t-test
  t_result <- t.test(incongruent_data$Temporal_Incongruent, 
                     incongruent_data$Temporal_Congruent, 
                     paired = TRUE, conf.level = 0.95)
  
  # Calculate Cohen's d
  diff_mean <- mean(incongruent_data$difference, na.rm = TRUE)
  diff_sd <- sd(incongruent_data$difference, na.rm = TRUE)
  cohens_d <- diff_mean / diff_sd
  
  # Return formatted results
  data.frame(
    Approach = approach_name,
    N = nrow(incongruent_data),
    Mean_Temporal_Congruent = round(mean(incongruent_data$Temporal_Congruent, na.rm = TRUE), 4),
    Mean_Temporal_Incongruent = round(mean(incongruent_data$Temporal_Incongruent, na.rm = TRUE), 4),
    Mean_Difference = round(diff_mean, 4),
    t_value = round(t_result$statistic, 3),
    df = t_result$parameter,
    p_value = round(t_result$p.value, 6),
    CI_lower = round(t_result$conf.int[1], 4),
    CI_upper = round(t_result$conf.int[2], 4),
    Cohens_d = round(cohens_d, 3),
    Significant = t_result$p.value < 0.05
  )
}

# =============================================================================
# RUN T-TESTS FOR ALL 4 APPROACHES WITH DESCRIPTIVE STATISTICS
# =============================================================================

print("=== APPROACH 1: PEAK AMPLITUDE ===")
peak_ttest_descriptives <- print_ttest_descriptives(peak_data, "PEAK AMPLITUDE")
ttest_peak <- run_temporal_ttest_incongruent(peak_data, "Peak Amplitude")
print("T-TEST RESULTS:")
print(ttest_peak)

print("\n=== APPROACH 2: AVERAGE ALL TIME ===")
avg_all_ttest_descriptives <- print_ttest_descriptives(avg_all_data, "AVERAGE ALL TIME")
ttest_avg_all <- run_temporal_ttest_incongruent(avg_all_data, "Average All Time")
print("T-TEST RESULTS:")
print(ttest_avg_all)

print("\n=== APPROACH 3: AVERAGE PRE-PROBE ===")
avg_pre_ttest_descriptives <- print_ttest_descriptives(avg_pre_data, "AVERAGE PRE-PROBE")
ttest_avg_pre <- run_temporal_ttest_incongruent(avg_pre_data, "Average Pre-Probe")
print("T-TEST RESULTS:")
print(ttest_avg_pre)

print("\n=== APPROACH 4: AVERAGE POST-PROBE ===")
avg_post_ttest_descriptives <- print_ttest_descriptives(avg_post_data, "AVERAGE POST-PROBE")
ttest_avg_post <- run_temporal_ttest_incongruent(avg_post_data, "Average Post-Probe")
print("T-TEST RESULTS:")
print(ttest_avg_post)

# =============================================================================
# COMPREHENSIVE A PRIORI HYPOTHESIS SUMMARY TABLE
# =============================================================================

# Combine all t-test results
apriori_comprehensive_results <- rbind(
  ttest_peak,
  ttest_avg_all,
  ttest_avg_pre,
  ttest_avg_post
)

print("=== COMPREHENSIVE A PRIORI HYPOTHESIS SUMMARY ===")
print("Temporal Congruency Comparison within Incongruent Content Across All Approaches")
print(apriori_comprehensive_results)

# =============================================================================
# DETAILED OUTPUT FOR EACH APPROACH
# =============================================================================

print("\n=== DETAILED RESULTS SUMMARY ===")
for(i in 1:nrow(apriori_comprehensive_results)) {
  result <- apriori_comprehensive_results[i, ]
  cat("\n", result$Approach, ":\n")
  cat("  Sample size:", result$N, "subjects\n")
  cat("  Temporal Congruent mean:", result$Mean_Temporal_Congruent, "\n")
  cat("  Temporal Incongruent mean:", result$Mean_Temporal_Incongruent, "\n")
  cat("  Difference (Incong - Cong):", result$Mean_Difference, "\n")
  cat("  t-value:", result$t_value, "\n")
  cat("  p-value:", result$p_value, "\n")
  cat("  95% CI: [", result$CI_lower, ", ", result$CI_upper, "]\n")
  cat("  Cohen's d:", result$Cohens_d, "\n")
  cat("  Significant:", result$Significant, "\n")
}
# =============================================================================
# IMPROVED A PRIORI HYPOTHESIS VISUALIZATION - PAIRED T-TEST
# =============================================================================

# Create cleaner visualization for paired t-test results
create_simple_ttest_plot <- function(data, approach_name) {
  # Filter for incongruent content and calculate summary stats
  summary_data <- data %>%
    filter(content_congruency == "Incongruent") %>%
    group_by(temporal_congruency) %>%
    summarise(
      mean_evidence = mean(amplitude, na.rm = TRUE),
      se_evidence = sd(amplitude, na.rm = TRUE) / sqrt(n()),
      .groups = "drop"
    ) %>%
    mutate(Approach = approach_name)
  
  return(summary_data)
}

# Generate data for all approaches
ttest_plot_data <- rbind(
  create_simple_ttest_plot(peak_data, "Peak Decoder Evidence"),
  create_simple_ttest_plot(avg_all_data, "Average All Time"),
  create_simple_ttest_plot(avg_pre_data, "Average Pre-Probe"),
  create_simple_ttest_plot(avg_post_data, "Average Post-Probe")
)
# Explicitly set the correct order to match ANOVA plots
ttest_plot_data$Approach <- factor(ttest_plot_data$Approach, 
                                   levels = c("Peak Decoder Evidence", 
                                              "Average All Time", 
                                              "Average Pre-Probe", 
                                              "Average Post-Probe"))

# Check the factor levels to make sure they're correct
print(levels(ttest_plot_data$Approach))

# Create clean bar plot for paired t-test results
plot_ttest_simple <- ggplot(ttest_plot_data, aes(x = temporal_congruency, y = mean_evidence, fill = temporal_congruency)) +
  geom_col(width = 0.6, alpha = 0.8) +
  geom_errorbar(aes(ymin = mean_evidence - se_evidence, ymax = mean_evidence + se_evidence), 
                width = 0.2, size = 0.7, color = "black") +
  facet_wrap(~ factor(Approach, levels = c("Peak Decoder Evidence", "Average All Time", "Average Pre-Probe", "Average Post-Probe")), scales = "free_y", ncol = 2) +
  labs(title = "Temporal Congruency Effect Within Incongruent Orientation Trials",
       subtitle = "Simple effect test: Paired t-test comparisons",
       x = "Temporal Congruency",
       y = "Decoder Evidence",
       fill = "Temporal Congruency") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.position = "none",  # Remove redundant legend
    plot.title = element_text(size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5),
    strip.text = element_text(size = 12, face = "bold"),
    panel.grid.major.x = element_blank()  # Remove vertical grid lines
  ) +
  scale_fill_manual(values = c("Congruent" = "#2E8B57", "Incongruent" = "#DC143C")) +
  # Add n.s. annotations for each facet - adjust y positions based on your data
  geom_text(data = data.frame(
    temporal_congruency = "Congruent", 
    mean_evidence = c(max(ttest_plot_data$mean_evidence[ttest_plot_data$Approach == "Peak Decoder Evidence"]) + 
                        max(ttest_plot_data$se_evidence[ttest_plot_data$Approach == "Peak Decoder Evidence"]) + 0.1,
                      max(ttest_plot_data$mean_evidence[ttest_plot_data$Approach == "Average All Time"]) + 
                        max(ttest_plot_data$se_evidence[ttest_plot_data$Approach == "Average All Time"]) + 0.05,
                      max(ttest_plot_data$mean_evidence[ttest_plot_data$Approach == "Average Pre-Probe"]) + 
                        max(ttest_plot_data$se_evidence[ttest_plot_data$Approach == "Average Pre-Probe"]) + 0.02,
                      max(ttest_plot_data$mean_evidence[ttest_plot_data$Approach == "Average Post-Probe"]) + 
                        max(ttest_plot_data$se_evidence[ttest_plot_data$Approach == "Average Post-Probe"]) + 0.05),
    Approach = c("Peak Decoder Evidence", "Average All Time", "Average Pre-Probe", "Average Post-Probe")
  ), aes(x = 1.5, y = mean_evidence, label = "n.s."), 
  inherit.aes = FALSE, size = 4, fontface = "italic")

# Display the improved plot
print("=== IMPROVED A PRIORI HYPOTHESIS VISUALIZATION ===")
print(plot_ttest_simple)

# Save the t-test plot
ggsave("paired_ttest_decoder_evidence.png", plot_ttest_simple, 
       width = 12, height = 8, dpi = 300, bg = "white")



# =============================================================================
# CREATE COMPARISON PLOT SHOWING EFFECT SIZES
# =============================================================================

# Extract effect sizes for plotting
effect_size_data <- apriori_comprehensive_results %>%
  select(Approach, Cohens_d, Significant) %>%
  mutate(
    Effect_Size_Category = case_when(
      abs(Cohens_d) < 0.2 ~ "Negligible",
      abs(Cohens_d) < 0.5 ~ "Small",
      abs(Cohens_d) < 0.8 ~ "Medium",
      TRUE ~ "Large"
    ),
    Effect_Size_Category = factor(Effect_Size_Category, 
                                  levels = c("Negligible", "Small", "Medium", "Large"))
  )

plot_effect_sizes <- ggplot(effect_size_data, aes(x = Approach, y = Cohens_d, 
                                                  fill = Significant, color = Significant)) +
  geom_col(alpha = 0.7, width = 0.6) +
  geom_hline(yintercept = c(-0.8, -0.5, -0.2, 0, 0.2, 0.5, 0.8), 
             linetype = "dashed", alpha = 0.5) +
  labs(title = "Effect Sizes: Temporal Congruency within Incongruent Content",
       subtitle = "Cohen's d across all approaches",
       x = "Analysis Approach",
       y = "Cohen's d",
       fill = "Significant",
       color = "Significant") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_manual(values = c("TRUE" = "#2E8B57", "FALSE" = "#DC143C")) +
  scale_color_manual(values = c("TRUE" = "#2E8B57", "FALSE" = "#DC143C"))

print("=== EFFECT SIZES COMPARISON ===")
print(plot_effect_sizes)

# =============================================================================
# EXPORT CLEAN THESIS-READY TABLES AND PLOTS
# =============================================================================

create_thesis_tables <- function() {
  
  cat("\n")
  cat(paste(rep("=", 80), collapse = ""), "\n")
  cat("CREATING THESIS-READY TABLES AND PLOTS", "\n")
  cat(paste(rep("=", 80), collapse = ""), "\n")
  
  # =============================================================================
  # 1. ANOVA DESCRIPTIVE STATISTICS TABLE
  # =============================================================================
  
  cat("\n=== Creating ANOVA Descriptive Statistics Table ===\n")
  
  # Combine all ANOVA interaction descriptives (most important for thesis)
  anova_descriptives_table <- rbind(
    peak_descriptives$interaction %>% mutate(Analysis = "Peak Amplitude"),
    avg_all_descriptives$interaction %>% mutate(Analysis = "Average All Time"),
    avg_post_descriptives$interaction %>% mutate(Analysis = "Average Post-Probe"),
    avg_pre_descriptives$interaction %>% mutate(Analysis = "Average Pre-Probe")
  ) %>%
    select(Analysis, content_congruency, temporal_congruency, N, Mean, SD, SE, CI_lower, CI_upper) %>%
    arrange(Analysis, content_congruency, temporal_congruency)
  
  # Create a cleaner version with renamed columns for thesis
  anova_descriptives_clean <- anova_descriptives_table %>%
    rename(
      "Analysis Approach" = Analysis,
      "Content Congruency" = content_congruency,
      "Temporal Congruency" = temporal_congruency,
      "Sample Size" = N,
      "Mean" = Mean,
      "SD" = SD,
      "SE" = SE,
      "95% CI Lower" = CI_lower,
      "95% CI Upper" = CI_upper
    )
  
  write.csv(anova_descriptives_clean, "THESIS_Table1_ANOVA_Descriptives.csv", row.names = FALSE)
  cat("✓ Saved: THESIS_Table1_ANOVA_Descriptives.csv\n")
  
  # =============================================================================
  # 2. DETAILED ANOVA RESULTS TABLE (SIMILAR TO T-TEST COMPREHENSIVE RESULTS)
  # =============================================================================
  
  cat("\n=== Creating DETAILED ANOVA Results Table (Like T-test Comprehensive) ===\n")
  
  # Create detailed ANOVA results for each approach (similar to apriori_comprehensive_results)
  create_detailed_anova_results <- function(anova_result, approach_name) {
    anova_table <- anova_result$ANOVA
    
    # Find rows by looking at the "Effect" column instead of row names
    content_row <- which(grepl("content_congruency", anova_table$Effect) & !grepl(":", anova_table$Effect))
    temporal_row <- which(grepl("temporal_congruency", anova_table$Effect) & !grepl(":", anova_table$Effect))
    interaction_row <- which(grepl("content_congruency:temporal_congruency", anova_table$Effect))
    
    cat("Found rows for", approach_name, "- Content:", content_row, "Temporal:", temporal_row, "Interaction:", interaction_row, "\n")
    
    # Extract effects if found
    if(length(content_row) > 0 && length(temporal_row) > 0 && length(interaction_row) > 0) {
      content_effect <- anova_table[content_row, ]
      temporal_effect <- anova_table[temporal_row, ]
      interaction_effect <- anova_table[interaction_row, ]
      
      # Create comprehensive results
      data.frame(
        Approach = approach_name,
        
        # Content Main Effect
        Content_F = round(as.numeric(content_effect$F), 3),
        Content_df_num = as.numeric(content_effect$DFn),
        Content_df_den = as.numeric(content_effect$DFd),
        Content_p = round(as.numeric(content_effect$p), 6),
        Content_eta2 = round(as.numeric(content_effect$ges), 3),
        Content_Significant = as.numeric(content_effect$p) < 0.05,
        
        # Temporal Main Effect  
        Temporal_F = round(as.numeric(temporal_effect$F), 3),
        Temporal_df_num = as.numeric(temporal_effect$DFn),
        Temporal_df_den = as.numeric(temporal_effect$DFd),
        Temporal_p = round(as.numeric(temporal_effect$p), 6),
        Temporal_eta2 = round(as.numeric(temporal_effect$ges), 3),
        Temporal_Significant = as.numeric(temporal_effect$p) < 0.05,
        
        # Interaction Effect (MOST IMPORTANT)
        Interaction_F = round(as.numeric(interaction_effect$F), 3),
        Interaction_df_num = as.numeric(interaction_effect$DFn),
        Interaction_df_den = as.numeric(interaction_effect$DFd),
        Interaction_p = round(as.numeric(interaction_effect$p), 6),
        Interaction_eta2 = round(as.numeric(interaction_effect$ges), 3),
        Interaction_Significant = as.numeric(interaction_effect$p) < 0.05
      )
    } else {
      # If we can't find the rows, return NA
      cat("Could not find expected effects for", approach_name, "\n")
      
      data.frame(
        Approach = approach_name,
        Content_F = NA, Content_df_num = NA, Content_df_den = NA, Content_p = NA, Content_eta2 = NA, Content_Significant = FALSE,
        Temporal_F = NA, Temporal_df_num = NA, Temporal_df_den = NA, Temporal_p = NA, Temporal_eta2 = NA, Temporal_Significant = FALSE,
        Interaction_F = NA, Interaction_df_num = NA, Interaction_df_den = NA, Interaction_p = NA, Interaction_eta2 = NA, Interaction_Significant = FALSE
      )
    }
  }
  
  # Create comprehensive ANOVA results (similar to apriori_comprehensive_results for t-tests)
  anova_comprehensive_results <- rbind(
    create_detailed_anova_results(anova_peak, "Peak Amplitude"),
    create_detailed_anova_results(anova_avg_all, "Average All Time"),
    create_detailed_anova_results(anova_avg_post, "Average Post-Probe"),
    create_detailed_anova_results(anova_avg_pre, "Average Pre-Probe")
  )
  
  # Clean for thesis presentation
  anova_comprehensive_clean <- anova_comprehensive_results %>%
    mutate(
      # Format p-values
      Content_p_formatted = ifelse(Content_p < 0.001, "< .001", sprintf("%.3f", Content_p)),
      Temporal_p_formatted = ifelse(Temporal_p < 0.001, "< .001", sprintf("%.3f", Temporal_p)),
      Interaction_p_formatted = ifelse(Interaction_p < 0.001, "< .001", sprintf("%.3f", Interaction_p)),
      
      # Format F statistics
      Content_F_formatted = paste0("F(", Content_df_num, ", ", Content_df_den, ") = ", Content_F),
      Temporal_F_formatted = paste0("F(", Temporal_df_num, ", ", Temporal_df_den, ") = ", Temporal_F),
      Interaction_F_formatted = paste0("F(", Interaction_df_num, ", ", Interaction_df_den, ") = ", Interaction_F)
    ) %>%
    select(Approach, 
           Content_F_formatted, Content_p_formatted, Content_eta2, Content_Significant,
           Temporal_F_formatted, Temporal_p_formatted, Temporal_eta2, Temporal_Significant,
           Interaction_F_formatted, Interaction_p_formatted, Interaction_eta2, Interaction_Significant) %>%
    rename(
      "Analysis Approach" = Approach,
      "Content F" = Content_F_formatted,
      "Content p" = Content_p_formatted,
      "Content η²" = Content_eta2,
      "Content Sig" = Content_Significant,
      "Temporal F" = Temporal_F_formatted,
      "Temporal p" = Temporal_p_formatted,
      "Temporal η²" = Temporal_eta2,
      "Temporal Sig" = Temporal_Significant,
      "Interaction F" = Interaction_F_formatted,
      "Interaction p" = Interaction_p_formatted,
      "Interaction η²" = Interaction_eta2,
      "Interaction Sig" = Interaction_Significant
    )
  
  write.csv(anova_comprehensive_clean, "THESIS_Table2_ANOVA_Comprehensive_Results.csv", row.names = FALSE)
  cat("✓ Saved: THESIS_Table2_ANOVA_Comprehensive_Results.csv\n")
  
  # =============================================================================
  # 3. SIMPLIFIED ANOVA SUMMARY TABLE (INTERACTION ONLY)
  # =============================================================================
  
  cat("\n=== Creating SIMPLIFIED ANOVA Summary (Interaction Only) ===\n")
  
  # Create a simpler summary focusing just on interactions (what you had before)
  anova_interaction_summary <- anova_comprehensive_results %>%
    select(Approach, Interaction_F, Interaction_p, Interaction_eta2, Interaction_Significant) %>%
    mutate(
      Interaction_p_formatted = ifelse(Interaction_p < 0.001, "< .001", sprintf("%.3f", Interaction_p)),
      Interaction_F_formatted = paste0("F(", anova_comprehensive_results$Interaction_df_num, ", ", 
                                       anova_comprehensive_results$Interaction_df_den, ") = ", Interaction_F)
    ) %>%
    select(Approach, Interaction_F_formatted, Interaction_p_formatted, Interaction_eta2, Interaction_Significant) %>%
    rename(
      "Analysis Approach" = Approach,
      "F Statistic" = Interaction_F_formatted,
      "p value" = Interaction_p_formatted,
      "η²" = Interaction_eta2,
      "Significant" = Interaction_Significant
    )
  
  write.csv(anova_interaction_summary, "THESIS_Table2B_ANOVA_Interaction_Summary.csv", row.names = FALSE)
  cat("✓ Saved: THESIS_Table2B_ANOVA_Interaction_Summary.csv\n")
  
  # =============================================================================
  # 4. T-TEST DESCRIPTIVE STATISTICS TABLE
  # =============================================================================
  
  cat("\n=== Creating T-Test Descriptive Statistics Table ===\n")
  
  # Combine t-test descriptives from all approaches
  ttest_descriptives_table <- rbind(
    peak_ttest_descriptives$by_temporal %>% mutate(Analysis = "Peak Amplitude"),
    avg_all_ttest_descriptives$by_temporal %>% mutate(Analysis = "Average All Time"),
    avg_post_ttest_descriptives$by_temporal %>% mutate(Analysis = "Average Post-Probe"),
    avg_pre_ttest_descriptives$by_temporal %>% mutate(Analysis = "Average Pre-Probe")
  ) %>%
    select(Analysis, temporal_congruency, N_subjects, Mean, SD, SE, CI_lower, CI_upper) %>%
    arrange(Analysis, temporal_congruency)
  
  # Clean for thesis
  ttest_descriptives_clean <- ttest_descriptives_table %>%
    rename(
      "Analysis Approach" = Analysis,
      "Temporal Congruency" = temporal_congruency,
      "N Subjects" = N_subjects,
      "Mean" = Mean,
      "SD" = SD,
      "SE" = SE,
      "95% CI Lower" = CI_lower,
      "95% CI Upper" = CI_upper
    )
  
  write.csv(ttest_descriptives_clean, "THESIS_Table4_TTest_Descriptives.csv", row.names = FALSE)
  cat("✓ Saved: THESIS_Table4_TTest_Descriptives.csv\n")
  
  # =============================================================================
  # 5. T-TEST STATISTICAL RESULTS TABLE
  # =============================================================================
  
  cat("\n=== Creating T-Test Statistical Results Table ===\n")
  
  # Clean t-test results (this is your existing comprehensive t-test table)
  ttest_results_clean <- apriori_comprehensive_results %>%
    mutate(
      p_value_formatted = ifelse(p_value < 0.001, "< .001", 
                                 ifelse(p_value < 0.01, sprintf("%.3f", p_value),
                                        sprintf("%.3f", p_value))),
      t_statistic = paste0("t(", df, ") = ", t_value),
      CI_formatted = paste0("[", CI_lower, ", ", CI_upper, "]")
    ) %>%
    select(Approach, N, Mean_Temporal_Congruent, Mean_Temporal_Incongruent, Mean_Difference, 
           t_statistic, p_value_formatted, CI_formatted, Cohens_d, Significant) %>%
    rename(
      "Analysis Approach" = Approach,
      "N Subjects" = N,
      "Mean Congruent" = Mean_Temporal_Congruent,
      "Mean Incongruent" = Mean_Temporal_Incongruent,
      "Mean Difference" = Mean_Difference,
      "t Statistic" = t_statistic,
      "p value" = p_value_formatted,
      "95% CI" = CI_formatted,
      "Cohen's d" = Cohens_d,
      "Significant" = Significant
    )
  
  write.csv(ttest_results_clean, "THESIS_Table5_TTest_Comprehensive_Results.csv", row.names = FALSE)
  cat("✓ Saved: THESIS_Table5_TTest_Comprehensive_Results.csv\n")
  
  # =============================================================================
  # 6. MASTER SUMMARY TABLE FOR THESIS
  # =============================================================================
  
  cat("\n=== Creating Master Summary Table ===\n")
  
  # Create a master summary combining key findings
  master_summary <- data.frame(
    Analysis_Approach = c("Peak Amplitude", "Average All Time", "Average Post-Probe", "Average Pre-Probe"),
    
    # ANOVA Interaction Results
    ANOVA_Interaction_F = anova_comprehensive_results$Interaction_F,
    ANOVA_Interaction_p = anova_comprehensive_results$Interaction_p,
    ANOVA_Interaction_eta2 = anova_comprehensive_results$Interaction_eta2,
    ANOVA_Significant = anova_comprehensive_results$Interaction_Significant,
    
    # T-test Results
    TTest_t = apriori_comprehensive_results$t_value,
    TTest_p = apriori_comprehensive_results$p_value,
    TTest_Cohens_d = apriori_comprehensive_results$Cohens_d,
    TTest_Significant = apriori_comprehensive_results$Significant
  ) %>%
    mutate(
      ANOVA_p_formatted = ifelse(ANOVA_Interaction_p < 0.001, "< .001", sprintf("%.3f", ANOVA_Interaction_p)),
      TTest_p_formatted = ifelse(TTest_p < 0.001, "< .001", sprintf("%.3f", TTest_p))
    ) %>%
    select(Analysis_Approach, ANOVA_Interaction_F, ANOVA_p_formatted, ANOVA_Interaction_eta2, ANOVA_Significant,
           TTest_t, TTest_p_formatted, TTest_Cohens_d, TTest_Significant) %>%
    rename(
      "Analysis Approach" = Analysis_Approach,
      "ANOVA F" = ANOVA_Interaction_F,
      "ANOVA p" = ANOVA_p_formatted,
      "ANOVA η²" = ANOVA_Interaction_eta2,
      "ANOVA Sig" = ANOVA_Significant,
      "t-test t" = TTest_t,
      "t-test p" = TTest_p_formatted,
      "t-test d" = TTest_Cohens_d,
      "t-test Sig" = TTest_Significant
    )
  
  write.csv(master_summary, "THESIS_Table6_Master_Summary.csv", row.names = FALSE)
  cat("✓ Saved: THESIS_Table6_Master_Summary.csv\n")
  
  return(list(
    anova_descriptives = anova_descriptives_clean,
    anova_comprehensive = anova_comprehensive_clean,
    anova_interaction_summary = anova_interaction_summary,
    ttest_descriptives = ttest_descriptives_clean,
    ttest_results = ttest_results_clean,
    master_summary = master_summary
  ))
}

# =============================================================================
# SAVE THESIS-READY PLOTS
# =============================================================================

save_thesis_plots <- function() {
  
  cat("\n=== Saving Thesis-Ready Plots ===\n")
  
  # =============================================================================
  # CREATE CLEAN COMBINED ANOVA PLOT
  # =============================================================================
  library(gridExtra)
  library(grid)
  
  # Create a clean 4-panel plot with proper formatting
  combined_anova_plot <- grid.arrange(
    plot_peak + 
      theme(legend.position = "none", 
            axis.title.x = element_blank()) + 
      labs(title = "A) Peak evidence", y = "Decoder Evidence"),
    
    plot_avg_all + 
      theme(legend.position = "none", 
            axis.title.x = element_blank()) + 
      labs(title = "B) Average evidence all time", y = "Decoder Evidence"),
    
    plot_avg_pre + 
      theme(legend.position = "none") + 
      labs(title = "C) Average evidence pre-probe", 
           x = "Orientation Congruency", y = "Decoder Evidence"),
    
    plot_avg_post + 
      labs(title = "D) Average evidence post-probe", 
           x = "Orientation Congruency", y = "Decoder Evidence"),
    
    ncol = 2,
    top = textGrob("ANOVA Results: Orientation × Temporal Congruency Interaction", 
                   gp = gpar(fontsize = 14, fontface = "bold"))
  )
  
  # Save the plot
  ggsave("THESIS_Figure1_ANOVA_Four_Approaches.png", combined_anova_plot, 
         width = 12, height = 10, dpi = 300, bg = "white")
  cat("✓ Saved: THESIS_Figure1_ANOVA_Four_Approaches.png\n")
  
  
  
  
  # 2. T-test Results Plot (improved bar chart)
  ggsave("THESIS_Figure2_TTest_All_Approaches.png", plot_ttest_simple,
         width = 12, height = 8, dpi = 300, bg = "white")
  cat("✓ Saved: THESIS_Figure2_TTest_All_Approaches.png\n")
  
  # 3. Effect Sizes Comparison Plot
  ggsave("THESIS_Figure3_Effect_Sizes_Comparison.png", plot_effect_sizes,
         width = 10, height = 6, dpi = 300, bg = "white")
  cat("✓ Saved: THESIS_Figure3_Effect_Sizes_Comparison.png\n")
  
  # 4. Individual high-quality plots for each approach
  ggsave("THESIS_Figure4A_Peak_Amplitude.png", plot_peak, 
         width = 8, height = 6, dpi = 300, bg = "white")
  ggsave("THESIS_Figure4B_Average_All_Time.png", plot_avg_all, 
         width = 8, height = 6, dpi = 300, bg = "white")
  ggsave("THESIS_Figure4C_Post_Probe.png", plot_avg_post, 
         width = 8, height = 6, dpi = 300, bg = "white")
  ggsave("THESIS_Figure4D_Pre_Probe.png", plot_avg_pre, 
         width = 8, height = 6, dpi = 300, bg = "white")
  
  cat("✓ Saved: Individual approach plots (THESIS_Figure4A-D)\n")
  
  cat("\n=== All thesis-ready files created! ===\n")
  cat("Tables: THESIS_Table1-7.csv\n")
  cat("Figures: THESIS_Figure1-4.png\n")
}

# Run the export functions
thesis_tables <- create_thesis_tables()
save_thesis_plots()

# Print summary of what was created
cat("\n")
cat(paste(rep("=", 80), collapse = ""), "\n")
cat("THESIS EXPORT COMPLETE!", "\n")
cat(paste(rep("=", 80), collapse = ""), "\n")
cat("\nFILES CREATED FOR YOUR THESIS:\n")
cat("\nTABLES:\n")
cat("• THESIS_Table1_ANOVA_Descriptives.csv - Means, SDs, CIs for all conditions\n")
cat("• THESIS_Table2_ANOVA_Comprehensive_Results.csv - DETAILED F, p, η² for ALL effects (like t-test table)\n") 
cat("• THESIS_Table2B_ANOVA_Interaction_Summary.csv - SIMPLE summary (interaction only)\n")
cat("• THESIS_Table4_TTest_Descriptives.csv - Descriptives for paired comparisons\n")
cat("• THESIS_Table5_TTest_Comprehensive_Results.csv - DETAILED t, p, d for all approaches\n")
cat("• THESIS_Table6_Master_Summary.csv - Complete overview of all findings\n")
cat("• THESIS_Table7_Overall_Effect_Sizes.csv - Overall main effect sizes (NEW!)\n")
cat("\nFIGURES:\n")
cat("• THESIS_Figure1_ANOVA_Four_Approaches.png - 4-panel ANOVA interaction plot\n")
cat("• THESIS_Figure2_TTest_All_Approaches.png - A priori hypothesis results\n")
cat("• THESIS_Figure3_Effect_Sizes_Comparison.png - Cohen's d comparison\n")
cat("• THESIS_Figure4A-D - Individual high-quality plots for each approach\n")
cat("\n")
cat(paste(rep("=", 80), collapse = ""), "\n")
cat("TABLE DIFFERENCES EXPLAINED:\n")
cat(paste(rep("=", 80), collapse = ""), "\n")
cat("\nTable1 vs descriptive_stats_interaction_all_approaches.csv:\n")
cat("• SAME CONTENT - Table1 is the CLEAN, thesis-ready version\n")
cat("• Use Table1 for your thesis - better column names and formatting\n")
cat("\nTable2 vs Table2B (ANOVA Results):\n")
cat("• Table2 = COMPREHENSIVE (all main effects + interaction, like your t-test table)\n")
cat("• Table2B = SIMPLE (interaction only, like your old summary)\n")
cat("• Use Table2 for complete ANOVA reporting in thesis\n")
cat("\nTable5 vs apriori_comprehensive_results.csv:\n")
cat("• SAME CONTENT - Table5 is the CLEAN, thesis-ready version\n")
cat("• Use Table5 for your thesis - better formatting and column names\n")
cat("\nTable7 - NEW! Overall main effect sizes:\n")
cat("• Content main effect: d =", round(content_d, 4), "(negligible)\n")
cat("• Temporal main effect: d =", round(temporal_d, 4), "(negligible)\n")
cat("\nAll files are publication-ready with clean formatting and high resolution!\n")