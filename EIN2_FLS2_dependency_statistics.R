
# ============================================================
# Statistical analysis of FLS2 and EIN2 dependency
# Immune-associated WGCNA modules: M8, M9, M11 and M13
#
# Analysis:
# 1. Bootstrap confidence intervals for dependency scores
# 2. Comparison of FLS2 and EIN2 dependency
# 3. Genotype-by-time interaction within modules
# 4. Overall MANOVA and pairwise comparisons among modules
# ============================================================

# -----------------------------
# 1. Input files and parameters
# -----------------------------

expression_file <- "RPKM_ef_0.3cv_avg.csv"
module_file <- "RPKM_ef_0.3cv_avg_M1-M15.csv"

output_dir <- "EIN2_FLS2_statistical_analysis"

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

modules <- c("M8", "M9", "M11", "M13")

genotypes <- c("Col.0", "ein2.1", "fls2")

time_points <- c(0, 1, 2, 3, 5, 9, 18)

n_boot <- 100000L

alpha <- 0.05

seed <- 20261222L

set.seed(seed)

# FALSE: use the native R random number generator.
# TRUE: reproduce the NumPy bootstrap random draws
# used in the original statistical analysis.
# TRUE requires reticulate and NumPy.

use_numpy_draws <- FALSE


# -----------------------------
# 2. Read expression data
# -----------------------------

expr <- read.csv(
  expression_file,
  header = TRUE,
  check.names = FALSE
)

module_data <- read.csv(
  module_file,
  header = TRUE,
  check.names = FALSE
)

colnames(expr)[1] <- "Gene_ID"

stopifnot(
  all(c("Gene_ID", "modules") %in% names(module_data)),
  !anyDuplicated(expr$Gene_ID),
  !anyDuplicated(module_data$Gene_ID),
  setequal(expr$Gene_ID, module_data$Gene_ID)
)

# Match module assignments to expression matrix

module_data <- module_data[
  match(expr$Gene_ID, module_data$Gene_ID),
]

stopifnot(
  identical(expr$Gene_ID, module_data$Gene_ID)
)

# Define genotype-time groups

groups <- expand.grid(
  Genotype = genotypes,
  Time_h = time_points,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)

# Expected sample column names

sample_names <- unlist(
  lapply(seq_len(nrow(groups)), function(i) {
    paste0(
      groups$Genotype[i], ".",
      groups$Time_h[i], "h.rep", 1:3
    )
  })
)

stopifnot(
  length(sample_names) == 63,
  all(sample_names %in% names(expr))
)

expression_matrix <- as.matrix(
  expr[, sample_names, drop = FALSE]
)

stopifnot(
  is.numeric(expression_matrix),
  all(is.finite(expression_matrix)),
  all(expression_matrix >= 0)
)

# Confirm module sizes

module_counts <- sapply(modules, function(m) {
  sum(module_data$modules == m)
})

print(module_counts)

stopifnot(
  all(module_counts == c(468, 1241, 154, 1447))
)


# -----------------------------
# 3. Prepare bootstrap indices
# -----------------------------

# All 27 possible ordered resampling combinations
# for three biological replicates.

bootstrap_indices <- expand.grid(
  Rep3 = 1:3,
  Rep2 = 1:3,
  Rep1 = 1:3
)

bootstrap_indices <- as.matrix(
  bootstrap_indices[, c("Rep1", "Rep2", "Rep3")]
)

n_groups <- nrow(groups)

if (use_numpy_draws) {
  
  if (!requireNamespace("reticulate", quietly = TRUE)) {
    stop("Install reticulate to reproduce NumPy draws.")
  }
  
  np <- reticulate::import("numpy", convert = TRUE)
  
  rng <- np$random$default_rng(seed)
  
  numpy_array <- rng$integers(
    0L,
    27L,
    size = as.integer(c(
      length(time_points),
      length(genotypes),
      n_boot
    ))
  )
  
  bootstrap_draws <- matrix(
    aperm(numpy_array, c(2, 1, 3)) + 1L,
    nrow = n_groups,
    ncol = n_boot
  )
  
} else {
  
  bootstrap_draws <- matrix(
    sample.int(
      27L,
      n_groups * n_boot,
      replace = TRUE
    ),
    nrow = n_groups,
    ncol = n_boot
  )
  
}

# Identical biological replicate draws are used
# across all modules.


# -----------------------------
# 4. Calculate module expression
# -----------------------------

sample_scores <- matrix(
  NA_real_,
  nrow = length(sample_names),
  ncol = length(modules),
  dimnames = list(sample_names, modules)
)

lookup <- array(
  NA_real_,
  dim = c(length(modules), n_groups, 27L)
)

for (i in seq_along(modules)) {
  
  module_genes <- module_data$modules == modules[i]
  
  x <- expression_matrix[
    module_genes, , drop = FALSE
  ]
  
  # Mean log-transformed expression per sample
  # for genotype-by-time interaction analysis.
  
  sample_scores[, i] <- colMeans(log2(x + 1))
  
  # Precalculate expression for every possible
  # bootstrap resampling combination.
  
  for (j in seq_len(n_groups)) {
    
    cols <- (j - 1L) * 3L + seq_len(3L)
    
    x_rep <- x[, cols, drop = FALSE]
    
    for (k in seq_len(27L)) {
      
      selected <- bootstrap_indices[k, ]
      
      mean_rpkm <- rowMeans(
        x_rep[, selected, drop = FALSE]
      )
      
      lookup[i, j, k] <- mean(
        log2(mean_rpkm + 1)
      )
      
    }
  }
}

# Original, non-resampled replicate combination

original_index <- which(
  apply(
    bootstrap_indices,
    1,
    function(x) all(x == c(1, 2, 3))
  )
)

# -----------------------------
# 5. AUC and dependency functions
# -----------------------------

calculate_auc <- function(y, time) {
  
  # Baseline correction
  
  y <- sweep(y, 2, y[1, ], FUN = "-")
  
  # Retain positive transcriptional responses
  
  y <- pmax(y, 0)
  
  # Trapezoidal integration
  
  colSums(
    (y[-1, , drop = FALSE] +
       y[-nrow(y), , drop = FALSE]) *
      (diff(time) / 2)
  )
}

calculate_dependency <- function(scores) {
  
  auc <- do.call(
    cbind,
    lapply(genotypes, function(g) {
      
      selected <- groups$Genotype == g
      
      calculate_auc(
        scores[selected, , drop = FALSE],
        time_points
      )
      
    })
  )
  
  colnames(auc) <- genotypes
  
  if (any(auc[, "Col.0"] <= 0)) {
    stop("Nonpositive Col-0 AUC encountered.")
  }
  
  list(
    EIN2 = 1 - auc[, "ein2.1"] / auc[, "Col.0"],
    FLS2 = 1 - auc[, "fls2"] / auc[, "Col.0"]
  )
}

bootstrap_ci <- function(x, alpha = 0.05) {
  
  as.numeric(
    quantile(
      x,
      probs = c(alpha / 2, 1 - alpha / 2),
      type = 7,
      names = FALSE
    )
  )
}

ci_significance <- function(ci) {
  
  ifelse(
    ci[1] > 0 || ci[2] < 0,
    "Significant",
    "NS"
  )
}

# Calculate observed and bootstrap dependency

observed_ein2 <- numeric(length(modules))
observed_fls2 <- numeric(length(modules))

boot_ein2 <- matrix(
  NA_real_, length(modules), n_boot
)

boot_fls2 <- matrix(
  NA_real_, length(modules), n_boot
)

for (i in seq_along(modules)) {
  
  observed <- calculate_dependency(
    matrix(
      lookup[i, , original_index],
      ncol = 1
    )
  )
  
  observed_ein2[i] <- observed$EIN2
  observed_fls2[i] <- observed$FLS2
  
  boot_scores <- matrix(
    NA_real_,
    nrow = n_groups,
    ncol = n_boot
  )
  
  for (j in seq_len(n_groups)) {
    
    boot_scores[j, ] <- lookup[
      i, j, bootstrap_draws[j, ]
    ]
    
  }
  
  dep <- calculate_dependency(boot_scores)
  
  boot_ein2[i, ] <- dep$EIN2
  boot_fls2[i, ] <- dep$FLS2
  
}

rownames(boot_ein2) <- modules
rownames(boot_fls2) <- modules


# ============================================================
# Supplementary Table 1
# Bootstrap-based estimation of EIN2 dependency
# ============================================================

ci_ein2 <- t(
  apply(boot_ein2, 1, bootstrap_ci)
)

# Bonferroni-adjusted intervals for four modules

ci_ein2_adjusted <- t(
  apply(
    boot_ein2,
    1,
    bootstrap_ci,
    alpha = alpha / length(modules)
  )
)

table1 <- data.frame(
  
  Module = modules,
  
  EIN2_dependency = observed_ein2,
  
  CI95_lower = ci_ein2[, 1],
  
  CI95_upper = ci_ein2[, 2],
  
  Bonferroni_CI_lower = ci_ein2_adjusted[, 1],
  
  Bonferroni_CI_upper = ci_ein2_adjusted[, 2],
  
  Significance = apply(
    ci_ein2_adjusted,
    1,
    ci_significance
  )
  
)

write.csv(
  table1,
  file.path(
    output_dir,
    "Table1_EIN2_dependency_bootstrap.csv"
  ),
  row.names = FALSE
)

print(table1)


# -----------------------------
# Pairwise comparisons of
# EIN2 dependency among modules
# -----------------------------

module_pairs <- combn(
  seq_along(modules), 2
)

pairwise_ein2 <- do.call(
  rbind,
  
  lapply(seq_len(ncol(module_pairs)), function(k) {
    
    i <- module_pairs[1, k]
    j <- module_pairs[2, k]
    
    difference <- boot_ein2[i, ] - boot_ein2[j, ]
    
    ci <- bootstrap_ci(difference)
    
    adjusted_ci <- bootstrap_ci(
      difference,
      alpha = alpha / ncol(module_pairs)
    )
    
    data.frame(
      
      Comparison = paste(
        modules[i], "-", modules[j]
      ),
      
      Dependency_difference =
        observed_ein2[i] - observed_ein2[j],
      
      CI95_lower = ci[1],
      
      CI95_upper = ci[2],
      
      Bonferroni_CI_lower = adjusted_ci[1],
      
      Bonferroni_CI_upper = adjusted_ci[2],
      
      Significance = ci_significance(adjusted_ci)
      
    )
    
  })
)

write.csv(
  pairwise_ein2,
  file.path(
    output_dir,
    "Table1B_pairwise_EIN2_dependency.csv"
  ),
  row.names = FALSE
)


# ============================================================
# Supplementary Table 2
# Comparison of FLS2 and EIN2 dependency
# ============================================================

boot_difference <- boot_fls2 - boot_ein2

ci_difference <- t(
  apply(
    boot_difference,
    1,
    bootstrap_ci,
    alpha = alpha / length(modules)
  )
)

ci_fls2 <- t(
  apply(boot_fls2, 1, bootstrap_ci)
)

table2 <- data.frame(
  
  Module = modules,
  
  FLS2_dependency = observed_fls2,
  
  FLS2_CI95_lower = ci_fls2[, 1],
  
  FLS2_CI95_upper = ci_fls2[, 2],
  
  EIN2_dependency = observed_ein2,
  
  Difference = observed_fls2 - observed_ein2,
  
  Bonferroni_CI_lower = ci_difference[, 1],
  
  Bonferroni_CI_upper = ci_difference[, 2],
  
  Significance = apply(
    ci_difference,
    1,
    ci_significance
  )
  
)

write.csv(
  table2,
  file.path(
    output_dir,
    "Table2_FLS2_vs_EIN2_dependency.csv"
  ),
  row.names = FALSE
)

print(table2)


# ============================================================
# Supplementary Table 3
# Genotype-by-time interaction within individual modules
# ============================================================

sample_metadata <- groups[
  rep(seq_len(n_groups), each = 3),
]

sample_metadata$Replicate <- rep(
  1:3,
  times = n_groups
)

sample_data <- cbind(
  sample_metadata,
  as.data.frame(sample_scores)
)

write.csv(
  sample_data,
  file.path(
    output_dir,
    "Sample_level_module_expression.csv"
  ),
  row.names = FALSE
)

# Select the 42 Col-0 and ein2-1 samples

dat <- sample_data[
  sample_data$Genotype %in%
    c("Col.0", "ein2.1"),
]

stopifnot(nrow(dat) == 42)

dat$Genotype <- factor(
  dat$Genotype,
  levels = c("Col.0", "ein2.1")
)

dat$Time <- factor(
  dat$Time_h,
  levels = time_points
)

# Compare additive and interaction models

interaction_test <- function(response, data) {
  
  data$Expression <- response
  
  additive_model <- lm(
    Expression ~ Genotype + Time,
    data = data
  )
  
  interaction_model <- lm(
    Expression ~ Genotype * Time,
    data = data
  )
  
  test <- anova(
    additive_model,
    interaction_model
  )
  
  data.frame(
    
    F_statistic = test[2, "F"],
    
    DF1 = test[2, "Df"],
    
    DF2 = test[2, "Res.Df"],
    
    P_value = test[2, "Pr(>F)"]
    
  )
}

table3 <- do.call(
  rbind,
  lapply(modules, function(m) {
    
    cbind(
      Module = m,
      interaction_test(dat[[m]], dat)
    )
    
  })
)

table3$BH_adjusted_P <- p.adjust(
  table3$P_value,
  method = "BH"
)

table3$Significance <- ifelse(
  table3$BH_adjusted_P < alpha,
  "Significant",
  "NS"
)

write.csv(
  table3,
  file.path(
    output_dir,
    "Table3_genotype_time_interaction.csv"
  ),
  row.names = FALSE
)

print(table3)


# ============================================================
# Supplementary Table 4
# Overall and pairwise intermodule comparisons
# ============================================================

# Three linearly independent within-sample
# contrasts among the four module profiles.

dat$M8_M13 <- dat$M8 - dat$M13

dat$M9_M13 <- dat$M9 - dat$M13

dat$M11_M13 <- dat$M11 - dat$M13

# Overall module-by-genotype-by-time interaction

manova_model <- manova(
  cbind(M8_M13, M9_M13, M11_M13) ~
    Genotype * Time,
  data = dat
)

manova_result <- summary(
  manova_model,
  test = "Pillai"
)

print(manova_result)

interaction_result <- manova_result$stats[
  "Genotype:Time", ,
  drop = FALSE
]

overall_table <- data.frame(
  
  Analysis = "Overall Module x Genotype x Time",
  
  Pillai_trace = interaction_result[1, "Pillai"],
  
  F_statistic = interaction_result[1, "approx F"],
  
  DF1 = interaction_result[1, "num Df"],
  
  DF2 = interaction_result[1, "den Df"],
  
  P_value = interaction_result[1, "Pr(>F)"]
  
)

overall_table$Significance <- ifelse(
  overall_table$P_value < alpha,
  "Significant",
  "NS"
)

write.csv(
  overall_table,
  file.path(
    output_dir,
    "Table4A_overall_MANOVA.csv"
  ),
  row.names = FALSE
)


# Pairwise comparisons for all six module pairs

table4b <- do.call(
  rbind,
  
  lapply(seq_len(ncol(module_pairs)), function(k) {
    
    m1 <- modules[module_pairs[1, k]]
    
    m2 <- modules[module_pairs[2, k]]
    
    comparison <- dat[[m1]] - dat[[m2]]
    
    cbind(
      
      Comparison = paste(m1, "vs.", m2),
      
      interaction_test(comparison, dat)
      
    )
    
  })
)

# Correct across all six comparisons

table4b$BH_adjusted_P <- p.adjust(
  table4b$P_value,
  method = "BH"
)

table4b$Significance <- ifelse(
  table4b$BH_adjusted_P < alpha,
  "Significant",
  "NS"
)

write.csv(
  table4b,
  file.path(
    output_dir,
    "Table4B_pairwise_module_interaction.csv"
  ),
  row.names = FALSE
)

print(overall_table)
print(table4b)


# -----------------------------
# Reproducibility information
# -----------------------------

writeLines(
  c(
    paste("Bootstrap iterations:", n_boot),
    paste("Random seed:", seed),
    paste("Use NumPy draws:", use_numpy_draws),
    paste("Confidence level:", 1 - alpha),
    "",
    capture.output(sessionInfo())
  ),
  file.path(output_dir, "Session_information.txt")
)

message("Statistical analysis completed.")
