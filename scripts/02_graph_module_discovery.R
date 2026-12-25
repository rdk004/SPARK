
# ============================================================================
# SPARK — Graph-based Module Discovery
# ============================================================================
#
# Methodology:
#   - Signed WGCNA adjacency network
#   - Leiden community detection
#   - Resolution optimisation (0.5–2.0)
#   - 500 bootstrap iterations
#   - 80% pathway resampling without replacement
#   - 80% sample resampling without replacement
#   - Geometric-mean stability (pathway ARI and sample ARI)
#   - Entropy-weighted composite score
#
# Input:
#   example_output/gmm_filtering/filtered_gsva_scores.csv
#
# Outputs:
#   example_output/module_discovery/
#
# ============================================================================


# 1. Load libraries -----------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(WGCNA)
  library(igraph)
  library(mclust)
  library(purrr)
  library(ComplexHeatmap)
  library(circlize)
})


# 2. Reproducibility and parameters -------------------------------------------

set.seed(123)

n_boot <- 500
bootstrap_fraction <- 0.80

resolution_grid <- seq(
  from = 0.5,
  to = 2.0,
  by = 0.1
)


# 3. Setup --------------------------------------------------------------------

output_dir <- "example_output/module_discovery"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# 4. Load filtered GSVA matrix -------------------------------------------------

gsva_scores <- read.csv(
  "example_output/gmm_filtering/filtered_gsva_scores.csv",
  row.names = 1,
  check.names = FALSE
)

datExpr <- as.data.frame(t(as.matrix(gsva_scores)))

if (nrow(datExpr) < 3 || ncol(datExpr) < 3) {
  stop("The filtered GSVA matrix must contain at least 3 samples and 3 pathways.")
}

if (anyDuplicated(rownames(datExpr)) || anyDuplicated(colnames(datExpr))) {
  stop("Duplicate sample or pathway names were detected.")
}

if (!all(vapply(datExpr, is.numeric, logical(1)))) {
  stop("All GSVA values must be numeric.")
}

if (any(!is.finite(as.matrix(datExpr)))) {
  stop("The filtered GSVA matrix contains non-finite values.")
}

message(
  sprintf(
    "Loaded GSVA matrix: %d pathways x %d samples",
    ncol(datExpr),
    nrow(datExpr)
  )
)


# 5. Soft-threshold selection --------------------------------------------------

powers <- 1:20

sft <- pickSoftThreshold(
  datExpr,
  powerVector = powers,
  verbose = 0,
  networkType = "signed"
)

fit_df <- sft$fitIndices

eligible_powers <- fit_df$Power[
  which(
    is.finite(fit_df$SFT.R.sq) &
      fit_df$SFT.R.sq > 0.8
  )
]

if (length(eligible_powers) > 0) {

  optimal_power <- fit_df$Power[
    which(fit_df$SFT.R.sq > 0.8)[1]
  ]

} else {

  finite_fit <- which(is.finite(fit_df$SFT.R.sq))

  if (length(finite_fit) == 0) {
    stop("Soft-threshold selection failed: no finite scale-free fit values.")
  }

  optimal_power <- fit_df$Power[
    finite_fit[which.max(fit_df$SFT.R.sq[finite_fit])]
  ]

  warning(
    "No power achieved SFT.R.sq > 0.8; using the power with the highest finite fit."
  )
}

message("Selected soft-threshold power: ", optimal_power)


# 6. Adjacency and graph construction -----------------------------------------

adjacency_matrix <- adjacency(
  datExpr,
  power = optimal_power,
  type = "signed"
)

graph <- graph_from_adjacency_matrix(
  adjacency_matrix,
  mode = "undirected",
  weighted = TRUE,
  diag = FALSE
)

V(graph)$name <- colnames(datExpr)

message(
  sprintf(
    "Constructed graph: %d nodes and %d edges",
    vcount(graph),
    ecount(graph)
  )
)


# 7. Helper functions ---------------------------------------------------------

# Leiden clustering with pathway names retained.
run_leiden <- function(graph_object, resolution_value) {

  leiden_result <- cluster_leiden(
    graph_object,
    resolution = resolution_value,
    objective_function = "modularity",
    n_iterations = -1
  )

  membership <- leiden_result$membership
  names(membership) <- V(graph_object)$name

  membership
}


# Mean absolute pairwise correlation within a module.
calculate_mapc <- function(pathways, expression_matrix) {

  if (length(pathways) < 2) {
    return(NA_real_)
  }

  module_cor <- cor(
    expression_matrix[, pathways, drop = FALSE],
    use = "pairwise.complete.obs",
    method = "pearson"
  )

  lower_values <- module_cor[lower.tri(module_cor)]

  if (length(lower_values) == 0 ||
      all(!is.finite(lower_values))) {
    return(NA_real_)
  }

  mean(abs(lower_values), na.rm = TRUE)
}


# Entropy-based weighting, matching the original implementation.
entropy_weights <- function(metric_matrix) {

  row_sums <- rowSums(metric_matrix)

  probs <- sweep(
    metric_matrix,
    1,
    row_sums,
    FUN = "/"
  )

  probs[is.na(probs)] <- 0

  entropy <- -colSums(
    probs * log(probs + 1e-9)
  ) / log(nrow(metric_matrix))

  divergence <- 1 - entropy

  if (sum(divergence) == 0) {
    return(rep(1 / ncol(metric_matrix), ncol(metric_matrix)))
  }

  divergence / sum(divergence)
}


# Min-max normalisation.
rescale_metric <- function(x) {

  metric_range <- range(x, na.rm = TRUE)

  if (diff(metric_range) == 0) {
    return(rep(0.5, length(x)))
  }

  (x - metric_range[1]) / diff(metric_range)
}


# 8. Resolution-wise Leiden clustering and bootstrap stability ---------------

multi_res_results <- map_dfr(
  resolution_grid,
  function(resolution) {

    message("Testing Leiden resolution: ", resolution)

    # 8.1 Original Leiden partition ------------------------------------------

    original_membership <- run_leiden(
      graph,
      resolution
    )

    module_df <- tibble(
      Pathway = names(original_membership),
      Module = paste0("Module_", unname(original_membership))
    ) %>%
      group_by(Module) %>%
      filter(n() >= 2) %>%
      ungroup()

    num_modules <- n_distinct(module_df$Module)

    if (num_modules < 1) {
      stop("No modules containing at least two pathways at resolution ",
           resolution)
    }


    # 8.2 MAPC ----------------------------------------------------------------

    mapc_df <- module_df %>%
      group_by(Module) %>%
      summarise(
        pathways = list(Pathway),
        n_pathways = n(),
        .groups = "drop"
      ) %>%
      mutate(
        MAPC = map_dbl(
          pathways,
          calculate_mapc,
          expression_matrix = datExpr
        )
      )

    weighted_avg_mapc <- weighted.mean(
      mapc_df$MAPC,
      mapc_df$n_pathways,
      na.rm = TRUE
    )


    # 8.3 Bootstrap stability -------------------------------------------------

    ari_path <- rep(NA_real_, n_boot)
    ari_sample <- rep(NA_real_, n_boot)

    for (b in seq_len(n_boot)) {

      # A. Pathway resampling: 80% without replacement -----------------------

      boot_paths <- sample(
        colnames(datExpr),
        size = floor(bootstrap_fraction * ncol(datExpr)),
        replace = FALSE
      )

      graph_boot <- induced_subgraph(
        graph,
        vids = V(graph)[name %in% boot_paths]
      )

      comm_boot <- run_leiden(
        graph_boot,
        resolution
      )

      overlap <- intersect(
        boot_paths,
        module_df$Pathway
      )

      if (length(overlap) > 2) {

        ari_path[b] <- adjustedRandIndex(
          module_df$Module[
            match(overlap, module_df$Pathway)
          ],
          paste0(
            "Module_",
            comm_boot[overlap]
          )
        )
      }


      # B. Sample resampling: 80% without replacement ------------------------

      boot_samples <- sample(
        rownames(datExpr),
        size = floor(bootstrap_fraction * nrow(datExpr)),
        replace = FALSE
      )

      datExpr_boot <- datExpr[
        boot_samples,
        ,
        drop = FALSE
      ]

      adjacency_boot <- adjacency(
        datExpr_boot,
        power = optimal_power,
        type = "signed"
      )

      graph_sample <- graph_from_adjacency_matrix(
        adjacency_boot,
        mode = "undirected",
        weighted = TRUE,
        diag = FALSE
      )

      V(graph_sample)$name <- colnames(datExpr_boot)

      comm_boot_sample <- run_leiden(
        graph_sample,
        resolution
      )

      overlap_sample <- intersect(
        module_df$Pathway,
        names(comm_boot_sample)
      )

      if (length(overlap_sample) > 2) {

        ari_sample[b] <- adjustedRandIndex(
          module_df$Module[
            match(overlap_sample, module_df$Pathway)
          ],
          paste0(
            "Module_",
            comm_boot_sample[overlap_sample]
          )
        )
      }


      if (b %% 100 == 0) {
        message(
          sprintf(
            "Resolution %.1f: completed %d/%d bootstrap iterations",
            resolution,
            b,
            n_boot
          )
        )
      }
    }


    # 8.4 Mean ARI ------------------------------------------------------------

    mean_pathway_ari <- mean(ari_path, na.rm = TRUE)
    mean_sample_ari <- mean(ari_sample, na.rm = TRUE)

    if (!is.finite(mean_pathway_ari) ||
        !is.finite(mean_sample_ari)) {
      stop("Insufficient valid bootstrap ARI values at resolution ",
           resolution)
    }


    # 8.5 Geometric stability -------------------------------------------------

    if (mean_pathway_ari < 0 || mean_sample_ari < 0) {
      stop(
        "Negative mean ARI encountered at resolution ",
        resolution,
        ". The geometric mean cannot be calculated."
      )
    }

    geo_stability <- sqrt(
      mean_pathway_ari * mean_sample_ari
    )


    # 8.6 Return resolution-level metrics ------------------------------------

    tibble(
      Resolution = resolution,
      Num_Modules = num_modules,
      Weighted_Avg_MAPC = weighted_avg_mapc,
      Geo_Stability = geo_stability
    )
  }
)


# 9. Entropy-weighted composite score -----------------------------------------

metric_cols <- c(
  "Weighted_Avg_MAPC",
  "Geo_Stability"
)

metrics_norm <- as.data.frame(
  lapply(
    multi_res_results[, metric_cols],
    rescale_metric
  )
)

weights <- entropy_weights(
  as.matrix(metrics_norm)
)

composite <- as.matrix(metrics_norm) %*% weights

multi_res_results$Composite_Score <- as.numeric(composite)

multi_res_results <- bind_cols(
  multi_res_results,
  metrics_norm %>%
    rename_with(~ paste0(.x, "_Norm"))
)

best_row <- multi_res_results[
  which.max(multi_res_results$Composite_Score),
]

best_resolution <- best_row$Resolution

message("Selected Leiden resolution: ", best_resolution)


# 10. Final Leiden clustering -------------------------------------------------

final_membership <- run_leiden(
  graph,
  best_resolution
)

module_assignments <- tibble(
  Pathway = names(final_membership),
  Module = paste0(
    "Module_",
    unname(final_membership)
  )
) %>%
  group_by(Module) %>%
  filter(n() >= 2) %>%
  ungroup()

module_scores_df <- tibble::rownames_to_column(
  module_scores_df,
  var = "Sample_ID"
)

write.csv(
  module_scores_df,
  file.path(output_dir, "module_scores.csv"),
  row.names = FALSE
)

message(
  "Final number of modules: ",
  n_distinct(module_assignments$Module)
)


# 11. Final module scores and PC1 loadings -------------------------------

module_scores_list <- list()
loadings_list <- list()
means_list <- list()

for (module_name in unique(module_assignments$Module)) {

  module_pathways <- module_assignments$Pathway[
    module_assignments$Module == module_name
  ]

  valid_cols <- datExpr[
    ,
    module_pathways,
    drop = FALSE
  ]

  if (ncol(valid_cols) == 0) {
    next
  }

  if (ncol(valid_cols) == 1) {

    score <- valid_cols[, 1]

    loading_df <- tibble(
      Pathway = module_pathways,
      Module = module_name,
      PC1_Loading = 1
    )

    means_df <- tibble(
      Pathway = module_pathways,
      Module = module_name,
      Pathway_Mean = mean(score)
    )

  } else if (all(apply(valid_cols, 2, var) == 0)) {

    score <- rep(0, nrow(datExpr))

    loading_df <- tibble(
      Pathway = module_pathways,
      Module = module_name,
      PC1_Loading = 0
    )

    means_df <- tibble(
      Pathway = module_pathways,
      Module = module_name,
      Pathway_Mean = 0
    )

  } else {

    pca <- prcomp(
      valid_cols,
      scale. = TRUE
    )

    v1 <- pca$rotation[, 1]

    score <- as.matrix(
      scale(
        valid_cols,
        center = pca$center,
        scale = FALSE
      )
    ) %*% v1

    # Orient PC1 consistently with the mean pathway activity.
    if (
      abs(cor(score, rowMeans(valid_cols))) <
      abs(cor(-score, rowMeans(valid_cols)))
    ) {
      score <- -score
      v1 <- -v1
    }

    loading_df <- tibble(
      Pathway = names(v1),
      Module = module_name,
      PC1_Loading = as.numeric(v1)
    )

    means_df <- tibble(
      Pathway = names(pca$center),
      Module = module_name,
      Pathway_Mean = as.numeric(pca$center)
    )
  }

  module_scores_list[[module_name]] <- as.numeric(score)
  loadings_list[[module_name]] <- loading_df
  means_list[[module_name]] <- means_df
}


module_scores_df <- as.data.frame(
  module_scores_list
)

rownames(module_scores_df) <- rownames(datExpr)

pc1_loadings_df <- bind_rows(loadings_list)
pathway_means_df <- bind_rows(means_list)


# 12. Export final outputs -----------------------------------------------------

write.csv(
  multi_res_results,
  file.path(output_dir, "multi_res_metrics_summary.csv"),
  row.names = FALSE
)

write.csv(
  module_scores_df,
  file.path(output_dir, "module_scores.csv"),
  row.names = TRUE
)

write.csv(
  pc1_loadings_df,
  file.path(output_dir, "module_pc1_loadings.csv"),
  row.names = FALSE
)

write.csv(
  pathway_means_df,
  file.path(output_dir, "module_pathway_means.csv"),
  row.names = FALSE
)


# 13. Final module correlation heatmap ----------------------------------------

if (ncol(module_scores_df) > 1) {

  module_cor <- abs(
    cor(
      module_scores_df,
      use = "pairwise.complete.obs"
    )
  )

  col_fun <- colorRamp2(
    c(0, 0.5, 1),
    c("blue", "white", "red")
  )

  heatmap_plot <- Heatmap(
    module_cor,
    name = "Abs Correlation",
    col = col_fun,
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    column_names_rot = 45,
    show_row_dend = TRUE,
    show_column_dend = TRUE
  )

  svg(
    file.path(
      output_dir,
      "module_correlation_heatmap.svg"
    ),
    width = 7,
    height = 7,
    bg = "white"
  )

  draw(heatmap_plot)
  dev.off()
}


message("SPARK graph-based module discovery completed.")
message("Outputs saved to: ", normalizePath(output_dir))
