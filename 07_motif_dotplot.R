# Known motif enrichment dot plot: up to 10 motifs per TF family per module.
# for motif dotplot
library(tidyverse)
df <- read.csv("motif_dotplot.csv")
stopifnot(all(c("Modules", "family", "Motif", "q_value_Benjamini", "percentage_of_targets") %in% names(df)))
# Convert percentages and q-values without changing the ranking.
df$percentage_of_targets <- as.numeric(sub("%$", "", trimws(df$percentage_of_targets)))
df$q_value_Benjamini <- as.numeric(as.character(df$q_value_Benjamini))
stopifnot(all(is.finite(df$percentage_of_targets)), all(df$percentage_of_targets >= 0 & df$percentage_of_targets <= 100),
          all(is.finite(df$q_value_Benjamini)), all(df$q_value_Benjamini >= 0 & df$q_value_Benjamini <= 1))
# Original figure contains M8, M9 and M13 (not M11).
df <- df %>% filter(Modules %in% c("M8", "M9", "M13"))

# Select top 10 motifs from each family within each module
df <- df %>%
  group_by(Modules, family) %>%
  arrange(q_value_Benjamini,
          desc(percentage_of_targets),
          .by_group = TRUE) %>%
  slice_head(n = 10) %>%
  ungroup()

# Set order of TF families
stopifnot(all(df$family %in% c("WRKY", "bHLH", "MYB", "ERF", "Others")))
df$family <- factor(
  df$family,
  levels = c("WRKY", "bHLH", "MYB", "ERF", "Others"))

# Set order of modules
df$Modules <- factor(
  df$Modules,
  levels = c("M8", "M9", "M13"))

# Arrange motif names numerically
df$Motif <- factor(
  df$Motif,
  levels = rev(str_sort(unique(df$Motif), numeric = TRUE)))

# Generate dot plot
p <- ggplot(df, aes(x = Modules, y = Motif)) +

  geom_point(
    aes(
      size = percentage_of_targets,
      color = -log10(pmax(q_value_Benjamini, 0.0001))
      )) +

  facet_grid(
    family ~ .,
    scales = "free_y",
    space = "free_y") +

  scale_x_discrete(position = "top") +

  scale_color_gradient(
    low = "#7895B2",
    high = "#762A3B")+

  scale_size(range = c(2, 10)) +
  theme_bw() +
   labs(x = NULL,
    y = NULL,
    color = expression(-log[10](q)),
    size = "Target sequences (%)") +
  theme(
    axis.text.x = element_text(
      size = 20,
      face = "bold",
      color = "black"),
     axis.text.y = element_text(
      size = 20,
      color = "black"),
     axis.ticks.x = element_blank(),
     legend.text = element_text(size = 15),
     legend.title = element_text(size = 18),
     strip.text.y = element_text(
      size = 20,
      angle = 0,
      face = "bold" ),
    strip.background = element_rect(fill = "grey95"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.spacing = grid::unit(0.2, "lines")
  )

write.csv(df, "motif_dotplot_top10.csv", row.names = FALSE)
print(p)
ggsave("motif_dotplot.pdf", p, width = 10, height = 16)
