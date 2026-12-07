# visualising AUCell scores in relation to cell metadata
#
# usage, from the analysis folder:
#   Rscript aucell/visualise_aucell.R curated
#   Rscript aucell/visualise_aucell.R reactome
#   Rscript aucell/visualise_aucell.R KEGG    (or GO_BP, GO_CC, GO_MF)
#
# required input:
#   scores created by aucell/score_curated_and_reactome.R or aucell/score_pathway_databases.R
#   data/umap_coordinates.csv (optional)
#
# results are written to analysis_outputs/aucell/figures
# curated sets are all plotted; for the other collections, the 20 sets with the
# strongest shift in variance towards each age group are plotted

# loading packages
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
  library(stringr)
  library(ggplot2)
})


# ---- settings ----------------------------------------------------------------

# setting input and output paths
aucell_dir <- file.path("analysis_outputs", "aucell")
umap_file <- file.path("data", "umap_coordinates.csv")

# setting the number of sets plotted for each age group
top_n <- 20L


# ---- helper functions --------------------------------------------------------
source(file.path("aucell", "aucell_plot_functions.R"))

# reading saved scores in long format
read_scores <- function(collection) {
  if (collection == "curated") {
    return(read_csv(file.path(aucell_dir, "curated", "curated_aucell_cell_scores_long.csv"), show_col_types = FALSE))
  }
  if (collection == "reactome") {
    return(read_csv(file.path(aucell_dir, "reactome", "reactome_aucell_cell_scores_long.csv"), show_col_types = FALSE))
  }
  score_dir <- file.path(aucell_dir, "scores")
  saved <- readRDS(file.path(score_dir, paste0("auc_scores_", collection, "_all_ready_comparisons.rds")))
  meta <- read_csv(file.path(score_dir, "cell_metadata_aligned.csv"), show_col_types = FALSE)
  as.data.frame(t(saved$auc_mat)) |>
    rownames_to_column("cell_id") |>
    pivot_longer(cols = -cell_id, names_to = "pathway", values_to = "auc") |>
    inner_join(meta, by = "cell_id")
}

# saving one figure into a named subfolder
save_plot <- function(plot, folder, name, width, height) {
  dir.create(file.path(out_dir, folder), recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(out_dir, folder, paste0(name, ".png")), plot, width = width, height = height, dpi = 300, bg = "white")
}


# ---- analysis ----------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
collection <- if (length(args) > 0) args[[1]] else "curated"
databases <- c("KEGG", "GO_BP", "GO_CC", "GO_MF")
stopifnot(collection %in% c("curated", "reactome", databases))
scores <- prepare_curated_ploidy_df(read_scores(collection))
out_dir <- file.path(aucell_dir, "figures", collection)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# selecting pathways to plot
if (collection == "curated") {
  pathways <- sort(unique(scores$pathway))
} else {
  shifts <- scores |>
    filter(is.finite(auc)) |>
    group_by(pathway) |>
    summarize(
      log2_variance_ratio = log2(var(auc[condition == "old"]) / var(auc[condition == "young"])),
      brown_forsythe_p = brown_forsythe_p(auc, condition),
      ttest_p = safe_ttest_p(auc, condition),
      ks_p = safe_ks_p(auc, condition),
      .groups = "drop"
    ) |>
    mutate(
      brown_forsythe_q = p.adjust(brown_forsythe_p, method = "BH"),
      ttest_q = p.adjust(ttest_p, method = "BH"),
      ks_q = p.adjust(ks_p, method = "BH")
    )
  write_csv(shifts, file.path(out_dir, "heterogeneity_results_young_old.csv"))
  usable <- filter(shifts, is.finite(log2_variance_ratio), !is.na(brown_forsythe_q))
  pathways <- c(
    usable |> filter(log2_variance_ratio < 0) |> arrange(log2_variance_ratio, brown_forsythe_q) |>
      slice_head(n = top_n) |> pull(pathway),
    usable |> filter(log2_variance_ratio > 0) |> arrange(desc(log2_variance_ratio), brown_forsythe_q) |>
      slice_head(n = top_n) |> pull(pathway)
  )
}
selected <- filter(scores, pathway %in% pathways)

# checking whether ploidy classes are available for the ploidy plots
has_ploidy <- any(!is.na(selected$ploidy_class))
if (!has_ploidy) message("No ploidy classes in the score table, skipping ploidy plots")

# plotting each selected pathway
size_spearman_stats <- selected |>
  filter(is.finite(diameter), is.finite(auc)) |>
  group_by(pathway, condition) |>
  group_modify(~ func_spearman(.x)) |>
  ungroup()
write_csv(size_spearman_stats, file.path(out_dir, "size_spearman_correlations.csv"))
mouse_scores <- build_mouse_aware_age_auc(selected)
mouse_results <- mouse_scores |>
  group_by(pathway) |>
  summarize(
    mean_young = mean(mean_auc[condition == "young"]),
    mean_old = mean(mean_auc[condition == "old"]),
    delta_old_minus_young = mean_old - mean_young,
    ttest_p = safe_mouse_ttest_age(mean_auc, condition),
    .groups = "drop"
  ) |>
  mutate(ttest_q = p.adjust(ttest_p, method = "BH"))
write_csv(mouse_scores, file.path(out_dir, "mouse_level_scores.csv"))
write_csv(mouse_results, file.path(out_dir, "mouse_level_results.csv"))

# removing precomputed size categories for functions that calculate their own
unsized <- select(selected, -size_bin_tertile)
for (pw in pathways) {
  stem <- safe_file_stem(pw)
  save_plot(plot_swarm_young_old(unsized, pw), "age_by_cell_size", stem, 7.5, 5)
  save_plot(plot_size_scatter_by_age(selected, pw), "cell_diameter", stem, 8, 5)
  save_plot(plot_zonation_tertile_swarm_age_size(unsized, pw, "bin"), "zonation_bin_age_size", stem, 10.5, 5.8)
  save_plot(plot_zonation_tertile_swarm_age_size(unsized, pw, "group"), "zonation_group_age_size", stem, 8.5, 5.8)
  if (has_ploidy) {
    save_plot(plot_age_auc_colored_by_ploidy(selected, pw), "age_by_ploidy", stem, 7.5, 5)
    save_plot(plot_zonation_bin_age_auc_colored_by_ploidy(selected, pw), "zonation_bin_age_ploidy", stem, 11, 5.8)
    save_plot(plot_zonation_bin_auc_colored_by_ploidy(selected, pw), "zonation_bin_ploidy", stem, 11, 5.8)
    save_plot(plot_zonation_group_auc_colored_by_ploidy(selected, pw), "zonation_group_ploidy", stem, 9, 5.8)
    save_plot(plot_pathway_zonation_age_ploidy_dotmatrix(selected, pw), "zonation_age_ploidy_dotmatrix", stem, 9.6, 5.2)
  }
  save_plot(plot_mouse_aware_age_auc(mouse_scores, pw), "mouse_level", stem, 6.5, 4.8)
}

# plotting summaries across pathways
zonation_age_heatmap_dir <- zonation_age_dotmatrix_dir <- file.path(out_dir, "summaries")
dominant_ploidy_size_dotmatrix_dir <- dominant_ploidy_mouse_dotmatrix_dir <- zonation_age_heatmap_dir
dir.create(zonation_age_heatmap_dir, recursive = TRUE, showWarnings = FALSE)
save_plot(plot_zonation_age_heatmap(selected), "summaries", "zonation_age_heatmap", 10.5, 7)
save_plot(plot_zonation_age_dotmatrix(selected), "summaries", "zonation_age_dotmatrix", 10.5, 4.2)
if (has_ploidy) {
  save_plot(plot_dominant_ploidy_zonation_age_size_dotmatrix(selected), "summaries", "dominant_ploidy_by_cell_size", 8.8, 4.6)
  save_plot(plot_dominant_ploidy_zonation_age_mouse_dotmatrix(selected), "summaries", "dominant_ploidy_by_mouse", 8.8, 4.8)

  # plotting ploidy composition across cell attributes
  cells <- scores |>
    distinct(cell_id, .keep_all = TRUE) |>
    filter(!is.na(ploidy_class)) |>
    mutate(zonation_bin_anchor = factor(zonation_bin_anchor, levels = 1:8))
  for (x_var in c("condition", "sampleType", "zonation_bin_anchor", "zonation_group", "size_bin_tertile")) {
    result <- plot_ploidy_composition(cells, x_var, x_var, paste("Ploidy composition by", x_var))
    save_plot(result$plot, "ploidy_composition", x_var, 7, 5)
  }
}

# plotting scores on the saved UMAP embedding
if (file.exists(umap_file)) {
  umap <- read_csv(umap_file, show_col_types = FALSE) |> select(cell_id, UMAP1, UMAP2)
  for (pw in pathways) {
    d <- selected |> filter(pathway == pw) |> inner_join(umap, by = "cell_id") |> arrange(auc)
    p <- ggplot(d, aes(UMAP1, UMAP2, color = auc)) +
      geom_point(size = 0.9, alpha = 0.85) +
      scale_color_viridis_c(option = "C", na.value = "#BDBDBD") +
      coord_equal() +
      theme_classic(base_size = 12) +
      labs(title = pw, color = "AUCell score")
    save_plot(p, "umap", safe_file_stem(pw), 7.5, 6)
  }
}
message("Saved figures: ", out_dir)
