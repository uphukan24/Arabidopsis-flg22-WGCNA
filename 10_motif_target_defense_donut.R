# donut charts of unique motif-target genes

library(ggplot2)

df <- read.csv("M8_M9_M13_circular_plot_input.csv",
               stringsAsFactors = FALSE)

module_order <- c("M8", "M9", "M13")
category_order <- c("Defense/immunity",
                    "Additional defense-associated",
                    "Other assessed genes",
                    "Unassessed genes")

# Sober color palette; dark teal is the direct defense/immunity category.
fill_colors <- c(
  "Defense/immunity"              = "#347C79",
  "Additional defense-associated" = "#D9AA61",
  "Other assessed genes"          = "#D1D5DB",
  "Unassessed genes"              = "#64748B"
)

df$Module <- factor(df$Module, levels = module_order)
df$Category <- factor(df$Category, levels = category_order)
stopifnot(!anyNA(df$Module), !anyNA(df$Category),
          all(is.finite(df$Gene_Count)), all(df$Gene_Count >= 0),
          !anyDuplicated(df[c("Module", "Category")]))

df <- df[order(df$Module, df$Category), ]
# Recalculate totals, proportions and positions directly from counts.
df$Total <- ave(df$Gene_Count, df$Module, FUN = sum)
stopifnot(all(df$Total > 0), all(df$Total == df$Total_Genes))
df$Fraction <- df$Gene_Count / df$Total
df$end <- ave(df$Fraction, df$Module, FUN = cumsum) * 2*pi
df$start <- df$end - df$Fraction * 2*pi
df$mid <- (df$start + df$end) / 2
df$count_label <- formatC(as.integer(df$Gene_Count), format = "d", big.mark = ",")

# Build true annular sectors using ordinary ggplot2 polygons.
# 0 radians is at the top; categories proceed clockwise.
inner_radius <- 0.54
outer_radius <- 1.00
label_radius <- (inner_radius + outer_radius) / 2

polygons <- do.call(rbind, lapply(seq_len(nrow(df)), function(i) {
  d <- df[i, ]
  if (d$Gene_Count == 0) return(NULL)
  theta <- seq(d$start, d$end,
               length.out = max(12, ceiling(d$Fraction * 720)))
  data.frame(
    Module = d$Module,
    Category = d$Category,
    Sector = i,
    x = c(outer_radius * sin(theta),
          inner_radius * sin(rev(theta))),
    y = c(outer_radius * cos(theta),
          inner_radius * cos(rev(theta)))
  )
}))

# Print counts inside all sufficiently wide colored sectors.
# Very small sectors use an outside count with a short leader line
# so that labels remain legible rather than overlapping other sectors.
inside <- subset(df, Gene_Count > 0 & Fraction >= 0.035)
inside$x <- label_radius * sin(inside$mid)
inside$y <- label_radius * cos(inside$mid)
inside$text_color <- ifelse(inside$Category %in%
                              c("Defense/immunity", "Unassessed genes"),
                            "white", "#25313B")

small <- subset(df, Gene_Count > 0 & Fraction < 0.035)
small$x0 <- outer_radius * sin(small$mid)
small$y0 <- outer_radius * cos(small$mid)
small$x1 <- 1.14 * sin(small$mid)
small$y1 <- 1.14 * cos(small$mid)
small$x <- 1.23 * sin(small$mid)
small$y <- 1.23 * cos(small$mid)
small$text_color <- unname(fill_colors[as.character(small$Category)])

# Percentage and total shown at the center of each module donut.
center <- subset(df, Category == "Defense/immunity")
center$percentage <- sprintf("%.1f%%", 100 * center$Fraction)
center$total_label <- paste0(formatC(as.integer(center$Total), format = "d",
                                     big.mark = ","), " total genes")

p <- ggplot() +
  geom_polygon(
    data = polygons,
    aes(x = x, y = y, group = Sector, fill = Category),
    color = "white", linewidth = 0.15
  ) +
  geom_text(
    data = inside,
    aes(x = x, y = y, label = count_label, color = text_color),
    size = 4.1, fontface = "bold", show.legend = FALSE
  ) +
  geom_segment(
    data = small,
    aes(x = x0, y = y0, xend = x1, yend = y1, color = text_color),
    linewidth = 0.55, show.legend = FALSE
  ) +
  geom_text(
    data = small,
    aes(x = x, y = y, label = count_label, color = text_color),
    size = 3.7, fontface = "bold", show.legend = FALSE
  ) +
  geom_text(
    data = center,
    aes(x = 0, y = 0.11, label = percentage),
    size = 6, fontface = "bold", color = "#25313B"
  ) +
  geom_text(
    data = center,
    aes(x = 0, y = -0.06, label = "Defense/immunity"),
    size = 3.3, color = "#25313B"
  ) +
  geom_text(
    data = center,
    aes(x = 0, y = -0.22, label = total_label),
    size = 3.2, color = "#55616D"
  ) +
  facet_wrap(~Module, nrow = 1) +
  scale_fill_manual(values = fill_colors, breaks = category_order,
                    drop = FALSE) +
  scale_color_identity() +
  coord_fixed(xlim = c(-1.28, 1.28), ylim = c(-1.15, 1.34),
              clip = "off") +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  labs(fill = NULL) +
  theme_void(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold", size = 15,
                              color = "#25313B",
                              margin = margin(b = 4)),
    panel.spacing = grid::unit(0.65, "lines"),
    legend.position = "bottom",
    legend.text = element_text(size = 10.5),
    legend.key.size = grid::unit(4, "mm"),
    legend.box.margin = margin(t = 2),
    plot.margin = margin(10, 10, 10, 10),
    plot.background = element_rect(fill = "white", color = NA)
  )

print(p)
ggsave("motif_target_defense_donut.pdf", p, width = 12, height = 5)
