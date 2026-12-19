# WT peak-time composition and baseline-corrected AUC dependency.
# Descriptive AUC of positive module mean response, not a genotype-by-time statistical test.
# WT peak time analysis

library(tidyverse)

avg_data3 <- read.csv("RPKM_ef_0.3cv_avg_wgcna_1.csv")
stopifnot(ncol(avg_data3) >= 23, all(vapply(avg_data3[2:22], is.numeric, logical(1))))
# FPKM is the variable name in the original script; the input values are RPKM.
avg_data3 %>%
  filter(modules %in% c("M8", "M9", "M11", "M13")) -> avg_data2
avg_data1 <- gather(avg_data2, key="genotype1", value= "FPKM", 2:22)
head(avg_data1)

avg_data <- separate(avg_data1, col=genotype1, into=c('genotype', 'time'), sep='_')
head(avg_data)

avg_data <- avg_data %>%
  mutate(time = as.numeric(gsub("h", "", time)))

time_levels <- c(0, 1, 2, 3, 5, 9, 18)
stopifnot(all(avg_data$time %in% time_levels),
          all(avg_data$genotype %in% c("Col0", "ein2.1", "fls2")))

avg_data <- avg_data %>%
  mutate(
    time = as.numeric(time),
    genotype = factor(genotype, levels = c("Col0", "ein2.1", "fls2")),
    modules = factor(modules)
  )

# 1. Classify genes by WT peak time
# ============================================================

wt_peak_time <- avg_data %>%
  filter(genotype == "Col0") %>%
  group_by(Gene_ID, modules) %>%
  filter(FPKM == max(FPKM, na.rm = TRUE)) %>%
  slice_min(time, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(
    Gene_ID,
    modules,
    WT_peak_time = time,
    WT_peak_FPKM = FPKM,
    peak_class = paste0(time, "h")
  )
write_csv(wt_peak_time, "WT_peak_time_classification.csv")

# 2. Plot temporal composition of each module
# ============================================================

temporal_composition <- wt_peak_time %>%
  count(modules, WT_peak_time, name = "gene_count") %>%
  complete(
    modules,
    WT_peak_time = time_levels,
    fill = list(gene_count = 0)
  ) %>%
  group_by(modules) %>%
  mutate(
    percentage = 100 * gene_count / sum(gene_count)
  ) %>%
  ungroup()

write_csv(
  temporal_composition,
  "module_temporal_composition.csv"
)
# Stacked percentage plot

temporal_composition$module1 <- factor(
  temporal_composition$modules,
  levels = c("M8", "M9", "M11", "M13")
)

p_temporal <- ggplot(
  temporal_composition,
  aes(
    x = module1,
    y = percentage,
    fill = factor(WT_peak_time, levels = time_levels)
  )
) +
  geom_col(width = 0.75) +
  scale_fill_manual(
    values = c(
      "0"  = "#D9D9D9",
      "1"  = "#A3B18A",
      "2"  = "#DAD7B5",
      "3"  = "#D4B896",
      "5"  = "#BF9270",
      "9"  = "#A68A98",
      "18" = "#788896"
    ),
    labels = function(x) paste0(x, "h")
  ) +
  labs(
    x = "Module",
    y = "Genes (%)",
    fill = "WT peak time (h)"
  ) +
  theme_bw() +
  theme(
    axis.title.y = element_text(size = 20),
    axis.title.x = element_text(size = 20),
    axis.text.x = element_text(size = 15, angle = 90, hjust = 1),
    legend.text = element_text(size = 15),
    legend.title = element_text(size = 18),
    axis.text.y = element_text(size = 20),
    legend.position = "bottom",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

#------------------------------------------------------------------------------------------------------
#------------------------------------------------------------------------------------------------------
print(p_temporal)
ggsave("WT_peak_time_composition.pdf", p_temporal, width = 8, height = 7)

# AUC measurements use avg_data from the peak-time analysis above.

#------------------------------------------------------------
# 3. Baseline-correct each gene relative to its own 0-h value
#------------------------------------------------------------

dat_long <- avg_data %>%
  mutate(
    log2_expression = log2(FPKM + 1)
  ) %>%
  group_by(Gene_ID, modules, genotype) %>%
  arrange(time, .by_group = TRUE) %>%
  mutate(
    baseline = log2_expression[match(0, time)],
    baseline_corrected = log2_expression - baseline
  ) %>%
  ungroup()

#------------------------------------------------------------
# 4. Calculate average module response at each time point
#------------------------------------------------------------

module_trajectory <- dat_long %>%
  group_by(modules, genotype, time) %>%
  summarise(
    mean_response = mean(
      baseline_corrected,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  mutate(
    response_for_AUC = pmax(mean_response, 0)
  )

write_csv(module_trajectory, "Module_baseline_corrected_trajectories.csv")

# Check module trajectories
#module_trajectory %>%
#  arrange(module, Genotype, Time)

#------------------------------------------------------------
# 5. Trapezoidal AUC function
#------------------------------------------------------------

calculate_auc <- function(time, response) {

  time <- as.numeric(time)
  response <- as.numeric(response)

  keep <- is.finite(time) & is.finite(response)

  time <- time[keep]
  response <- response[keep]

  if (length(time) < 2) {
    return(NA_real_)
  }

  ord <- order(time)

  time <- time[ord]
  response <- response[ord]

  sum(
    diff(time) *
      (head(response, -1) + tail(response, -1)) / 2
  )
}

#------------------------------------------------------------
# 6. Calculate response AUC for each module and genotype
#------------------------------------------------------------

module_auc <- module_trajectory %>%
  group_by(modules, genotype) %>%
  summarise(
    AUC = calculate_auc(
      time,
      response_for_AUC
    ),
    .groups = "drop"
  )

module_auc

write_csv(module_auc, "Module_AUC.csv")

#------------------------------------------------------------
# 7. Calculate WT-normalized response retention
#    and dependency scores
#------------------------------------------------------------

dependency_table <- module_auc %>%
  pivot_wider(
    names_from = genotype,
    values_from = AUC
  ) %>%
  mutate(

    # Fraction of WT response retained in mutants
    EIN2_response_retention =
      if_else(Col0 > 0, ein2.1 / Col0, NA_real_),

    FLS2_response_retention =
      if_else(Col0 > 0, fls2 / Col0, NA_real_),

    # Percentage of WT response retained
    EIN2_response_retention_percent =
      100 * EIN2_response_retention,

    FLS2_response_retention_percent =
      100 * FLS2_response_retention,

    # Dependency scores
    EIN2_dependency =
      1 - EIN2_response_retention,

    FLS2_dependency =
      1 - FLS2_response_retention
  )

dependency_table

write_csv(
  dependency_table,
  "Module_AUC_dependency_scores.csv"
)

#------------------------------------------------------------
# 8. Convert dependency scores to long format
#------------------------------------------------------------

dependency_long <- dependency_table %>%
  dplyr::select(
    modules,
    EIN2_dependency,
    FLS2_dependency
  ) %>%
  pivot_longer(
    cols = ends_with("_dependency"),
    names_to = "Signaling_component",
    values_to = "Dependency_score"
  ) %>%
  mutate(
    Signaling_component = recode(
      Signaling_component,
      EIN2_dependency = "EIN2 dependency",
      FLS2_dependency = "FLS2 dependency"
    ),

    Signaling_component = factor(
      Signaling_component,
      levels = c("EIN2 dependency", "FLS2 dependency")
    ),

    modules = factor(
      modules,
      levels = c("M13", "M11", "M9", "M8")
    )
  )

#------------------------------------------------------------
# 9. Plot dependency-score heatmap
#------------------------------------------------------------

p_dependency <- ggplot(
  dependency_long,
  aes(
    x = Signaling_component,
    y = modules,
    fill = Dependency_score
  )
) +
  geom_tile(
    color = "white",
    linewidth = 1
  ) +
  geom_text(
    aes(
      label = sprintf("%.2f", Dependency_score)
    ),
    size = 6
  ) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0.5,
    name = "Dependency\nscore"
  ) +
  labs(
    x = NULL,
    y = "Module"
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(
      angle = 30,
      hjust = 1,
      size = 15
    ),
    axis.text.y = element_text(
      face = "bold",
      size = 15
    ),
    axis.ticks = element_blank(),
    axis.title.y = element_text(size = 20),
    legend.title = element_text(
      face = "bold",
      size = 18
    ),
    legend.text = element_text(size = 15),
    legend.position = "right",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  coord_fixed()

#------------------------------------------------------------------------------------------------------
#------------------------------------------------------------------------------------------------------

print(p_dependency)
ggsave("Module_AUC_dependency_heatmap.pdf", p_dependency, width = 7, height = 6)
