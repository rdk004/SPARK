# ============================================================================
# SPARK — Multimodal Pathway Filtering
# ============================================================================
# Identifies pathways with multimodal GSVA score distributions using
# Gaussian mixture models and a Delta-BIC threshold.
#
# Input:
#   example_data/GSVA_scores.csv
#
# Outputs (example_output/gmm_filtering/):
#   bic_results.csv
#   bic_distribution.svg
#   retained_pathways.csv
#   filtered_gsva_scores.csv
# ============================================================================

# 1. Load libraries -----------------------------------------------------------
suppressPackageStartupMessages({
  library(mclust)
  library(tidyverse)
  library(BiocParallel)
})

# 2. Paths and output directory -----------------------------------------------
input_file <- "example_data/GSVA_scores.csv"
output_dir <- "example_output/gmm_filtering"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(input_file)) {
  stop("Input file not found: ", input_file)
}

# 3. Load GSVA matrix ---------------------------------------------------------
gsva_scores <- read.csv(
  input_file,
  row.names = 1,
  check.names = FALSE
)

gsva_scores <- as.matrix(gsva_scores)
storage.mode(gsva_scores) <- "numeric"

if (nrow(gsva_scores) == 0L || ncol(gsva_scores) == 0L) {
  stop("The input GSVA matrix has no pathways or samples.")
}

message(sprintf(
  "Loaded GSVA matrix: %d pathways x %d samples",
  nrow(gsva_scores), ncol(gsva_scores)
))

# 4. Fit Gaussian mixture models and calculate Delta-BIC ----------------------
# SnowParam provides a cross-platform parallel backend (Windows/Linux).
available_cores <- parallel::detectCores(logical = TRUE)
if (is.na(available_cores)) available_cores <- 2L
num_cores <- max(1L, available_cores - 1L)

param <- SnowParam(
  workers = num_cores,
  type = "SOCK",
  progressbar = TRUE
)

gmm_results <- bplapply(
  seq_len(nrow(gsva_scores)),
  function(i) {
    pathway_name <- rownames(gsva_scores)[i]
    y <- as.numeric(gsva_scores[i, ])
    y <- y[is.finite(y)]

    if (length(y) < 4L || length(unique(y)) < 4L) {
      return(data.frame(
        Pathway = pathway_name,
        Delta_BIC = NA_real_,
        Components = NA_integer_
      ))
    }

    bic_model <- tryCatch(
      mclustBIC(y, verbose = FALSE),
      error = function(e) NULL
    )

    if (is.null(bic_model)) {
      return(data.frame(
        Pathway = pathway_name,
        Delta_BIC = NA_real_,
        Components = NA_integer_
      ))
    }

    bic_matrix <- as.matrix(bic_model)

    # In mclustBIC, rows are covariance models and columns are
    # component counts. Compare the best multi-component model
    # against the best one-component model.
    if (!("1" %in% colnames(bic_matrix))) {
      return(data.frame(
        Pathway = pathway_name,
        Delta_BIC = NA_real_,
        Components = NA_integer_
      ))
    }

    all_bic <- as.numeric(bic_matrix)
    all_bic <- all_bic[is.finite(all_bic)]

    single_bic <- as.numeric(bic_matrix[, "1"])
    single_bic <- single_bic[is.finite(single_bic)]

    if (length(all_bic) == 0L || length(single_bic) == 0L) {
      return(data.frame(
        Pathway = pathway_name,
        Delta_BIC = NA_real_,
        Components = NA_integer_
      ))
    }

    best_bic <- max(all_bic)
    best_single_bic <- max(single_bic)

    best_position <- which(
      bic_matrix == best_bic,
      arr.ind = TRUE
    )[1, ]

    best_components <- suppressWarnings(
      as.integer(colnames(bic_matrix)[best_position[["col"]]])
    )

    data.frame(
      Pathway = pathway_name,
      Delta_BIC = best_bic - best_single_bic,
      Components = best_components
    )
  },
  BPPARAM = param
)

bpstop(param)

gmm_df <- bind_rows(gmm_results) %>%
  filter(is.finite(Delta_BIC)) %>%
  mutate(
    Evidence = case_when(
      Delta_BIC < 2  ~ "Weak",
      Delta_BIC < 6  ~ "Positive",
      Delta_BIC < 10 ~ "Strong",
      Delta_BIC >= 10 ~ "Very Strong"
    )
  ) %>%
  arrange(desc(Delta_BIC))

if (nrow(gmm_df) == 0L) {
  stop("No pathways produced a valid GMM/BIC result.")
}

# Retain pathways with Delta-BIC > 10.
retained_pathways <- gmm_df %>%
  filter(Delta_BIC > 10) %>%
  pull(Pathway)

message(sprintf(
  "Retained %d of %d pathways with Delta-BIC > 10.",
  length(retained_pathways), nrow(gmm_df)
))

# 5. Export pathway-level BIC results -----------------------------------------
write.csv(
  gmm_df,
  file.path(output_dir, "bic_results.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(Pathway = retained_pathways),
  file.path(output_dir, "retained_pathways.csv"),
  row.names = FALSE
)


# 6. Generate the High-Impact Delta-BIC Distribution Figure -------------------

# Basic statistics
total_pathways <- nrow(gmm_df)

retained_n <- sum(gmm_df$Delta_BIC > 10, na.rm = TRUE)

retained_pct <- round(
  100 * retained_n / total_pathways,
  1
)

# Classify pathways according to the Delta-BIC threshold
gmm_df <- gmm_df %>%
  mutate(
    Group = ifelse(
      Delta_BIC > 10,
      "Retained (ΔBIC > 10)",
      "Not retained"
    )
  )

# Build the high-impact plot
p_bic <- ggplot(
  gmm_df,
  aes(
    x = Delta_BIC,
    fill = Group
  )
) +
  geom_histogram(
    bins = 40,
    color = "white",
    alpha = 0.95
  ) +

  # Threshold line
  geom_vline(
    xintercept = 10,
    linetype = "dashed",
    color = "#D62728",
    linewidth = 1
  ) +

  # Colour scale
  scale_fill_manual(
    values = c(
      "Not retained" = "#9ecae1",
      "Retained (ΔBIC > 10)" = "#1f4e79"
    )
  ) +

  # Theme
  theme_classic(base_size = 14) +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold"),
    axis.title = element_text(face = "bold")
  ) +

  labs(
    title = "Distribution of ΔBIC Across GSVA Pathways",
    x = "ΔBIC (Best GMM vs 1-component model)",
    y = "Number of pathways",
    fill = NULL
  )

# Determine histogram maximum for dynamic annotation placement
max_count <- max(
  ggplot_build(p_bic)$data[[1]]$count,
  na.rm = TRUE
)

# Add threshold annotation
p_bic <- p_bic +
  annotate(
    "text",
    x = 10,
    y = max_count * 0.95,
    label = "ΔBIC = 10\n(Very strong evidence)",
    hjust = -0.1,
    color = "#D62728",
    size = 4.5
  ) +

  # Add retained pathway count and percentage
  annotate(
    "text",
    x = max(gmm_df$Delta_BIC, na.rm = TRUE) * 0.6,
    y = max_count * 0.75,
    label = paste0(
      "Retained: ",
      retained_n,
      " / ",
      total_pathways,
      " (",
      retained_pct,
      "%)"
    ),
    hjust = 0,
    size = 5,
    fontface = "bold"
  )

# Export SVG
ggsave(
  filename = file.path(output_dir, "bic_distribution.svg"),
  plot = p_bic,
  width = 8,
  height = 6,
  bg = "white"
)

# 7. Export the filtered GSVA matrix -------------------------------------------
gsva_filtered <- gsva_scores[
  retained_pathways,
  ,
  drop = FALSE
]

write.csv(
  gsva_filtered,
  file.path(output_dir, "filtered_gsva_scores.csv"),
  quote = TRUE
)

message("SPARK multimodal pathway filtering completed.")
message("Outputs saved to: ", normalizePath(output_dir))
