# Mean log2(RPKM + 1) expression trajectories across 21 averaged profiles.
# Original facet formatting and highlighted modules are retained.
# for plotting modules expression

library(tidyverse)
library(ggh4x)
dat2 <- read.csv("RPKM_ef_0.3cv_avg_wgcna_1.csv")
stopifnot(ncol(dat2) >= 23, all(vapply(dat2[2:22], is.numeric, logical(1))))

# to select only numeric columns with rpkm values for log2 transformation
rpkm_columns <- colnames(dat2)[2:22]

# Apply log2+1 transformation to RPKM values
dat2[rpkm_columns] <- log2(dat2[rpkm_columns] + 1)

# to join multiple columns (to make the file in tidy format), use gather function
# key is the new column (stage) that will contain the column names of the rpkm values (such as Col_0h, dde_0h etc)
# value is the new column (expression) with all the rpkm values of the the columns Col_oh, dde_0h etc.
# 2:22 selects the 21 averaged RPKM expression columns.

dat.long <- gather(dat2, key="comp", value= "expression", 2:22)
head(dat.long)

dat.long <- separate(dat.long, col=comp, into=c('Genotype', 'hours'), sep='_')
head(dat.long)

dat.long.avg <- dat.long %>%
  group_by(modules, Genotype, hours) %>%
  summarise(avg = mean(expression), .groups = "drop")

dat.long.avg$hours <- factor((dat.long.avg$hours), levels = c("0h", "1h", "2h", "3h", "5h",
                                                              "9h", "18h"))
dat.long.avg$modules = factor((dat.long.avg$modules), levels = c("M1", "M2", "M3", "M4", "M5",
                                                                 "M6", "M7", "M8", "M9", "M10",
                                                                 "M11", "M12", "M13", "M14", "M15"))
head(dat.long.avg)

dat.long.avg$Genotype = factor((dat.long.avg$Genotype), levels = c("Col0", "dde2.2", "ein2.1", "pad", "sid", "fls2"))

# Modules to highlight
highlight_modules <- c("M8", "M9", "M11", "M12", "M13", "M6", "M7")

module_levels <- levels(dat.long.avg$modules)

# Strip background formatting
strip_backgrounds <- lapply(module_levels, function(x) {
  if (x %in% highlight_modules) {
    element_rect(fill = "#986679", colour = "black", linewidth = 1.2)
  } else {
    element_rect(fill = "grey90", colour = "black", linewidth = 0.5)
  }
})

# Strip text formatting
strip_text <- lapply(module_levels, function(x) {
  if (x %in% highlight_modules) {
    element_text(
      size = 18,
      face = "bold",
      colour = "black"
    )
  } else {
    element_text(
      size = 18,
      face = "plain",
      colour = "black"
    )
  }
})

p <- ggplot(
  data = dat.long.avg,
  aes(
    x = hours,
    y = avg,
    colour = Genotype,
    group = Genotype
  )
) +
  geom_point(size = 2) +
  geom_line(linewidth = 0.8) +

  # Highlight selected module facet labels
  facet_wrap2(
    ~modules,
    ncol = 5,
    strip = strip_themed(
      background_x = strip_backgrounds,
      text_x = strip_text
    )
  ) +

  scale_colour_manual(
    values = c(
      "Col0"   = "pink",
      "dde2.2" = "#986679",
      "ein2.1" = "#E69F00",
      "pad"    = "#56B4E9",
      "sid"    = "#CC79A7",
      "fls2"   = "#006633"
    ),
    labels = c("Col0" = "Col-0",
                "ein2.1" = "ein2-1",
                "fls2" = "fls2")
  ) +

  theme_bw() +

  theme(
    axis.text.x = element_text(
      size = 20,
      angle = 90,
      vjust = 0.5,
      hjust = 1
    ),
    axis.text.y = element_text(size = 20),
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 25),
    legend.text = element_text(size = 20),
    legend.title = element_text(size = 20),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) +

  xlab("Hours after flg22 treatment") +
  ylab("Mean log2(RPKM + 1)")

write.csv(dat.long.avg, "module_expression_trajectories.csv", row.names = FALSE)
print(p)
ggsave("module_expression_trajectories.pdf", p, width = 18, height = 10)
