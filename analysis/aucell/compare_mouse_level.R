# comparing pathway activity between cell groups on mouse-level scores
# code by Maxwell Horton (Sidoli Laboratory, Albert Einstein College of Medicine)
#
# usage, from the analysis folder:
#   Rscript aucell/compare_mouse_level.R
#
# required input:
#   analysis_outputs/comparisons/comparison_specs.csv, created by define_comparisons.R
#   analysis_outputs/aucell/scores, created by aucell/score_pathway_databases.R
#
# results are written to analysis_outputs/aucell

# loading packages
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(limma)
})


# ---- settings ----------------------------------------------------------------

# setting input and output paths
aucell_dir <- file.path("analysis_outputs", "aucell")
specs_path <- file.path("analysis_outputs", "comparisons", "comparison_specs.csv")
meta_path <- file.path(aucell_dir, "scores", "cell_metadata_aligned.csv")

# selecting the gene-set collections
db_labels <- c("Reactome", "KEGG", "GO_BP", "GO_CC", "GO_MF")


# ---- helper functions --------------------------------------------------------

# restricting cells to the subset of a comparison
apply_filters <- function(df, spec_row) {
  out <- df
  if (spec_row$subset_condition != "all") out <- out |> filter(condition == spec_row$subset_condition)
  if (spec_row$subset_zone_bin != "all") out <- out |> filter(as.character(zonation_bin_anchor) == spec_row$subset_zone_bin)
  if (spec_row$subset_zone_edge != "all") out <- out |> filter(zone_edge == spec_row$subset_zone_edge)
  if (spec_row$subset_ploidy != "all") out <- out |> filter(ploidy_class == spec_row$subset_ploidy)
  if (spec_row$subset_size_bin != "all") out <- out |> filter(size_bin == spec_row$subset_size_bin)
  out
}

# testing differences in variability between groups
brown_forsythe_p <- function(values, groups) {
  ok <- is.finite(values) & !is.na(groups)
  values <- values[ok]
  groups <- as.factor(groups[ok])
  if (length(unique(groups)) < 2 || any(table(groups) < 2)) return(NA_real_)
  z <- abs(values - ave(values, groups, FUN = function(x) median(x, na.rm = TRUE)))
  fit <- lm(z ~ groups)
  an <- anova(fit)
  as.numeric(an$`Pr(>F)`[1])
}


# ---- analysis ----------------------------------------------------------------

for (folder in c("results_mouse_level", "summaries")) dir.create(file.path(aucell_dir, folder), recursive = TRUE, showWarnings = FALSE)
if (!file.exists(specs_path)) stop("Missing comparison specs: ", specs_path)
if (!file.exists(meta_path)) stop("Missing aligned metadata: ", meta_path)
specs <- read.csv(specs_path, stringsAsFactors = FALSE) |>
  dplyr::filter(ready)
meta <- read.csv(meta_path, stringsAsFactors = FALSE) |>
  mutate(
    cell_id = as.character(cell_id),
    condition = as.character(condition),
    mouse_id = as.character(mouse_id),
    sampleType = as.character(sampleType),
    ploidy_class = as.character(ploidy_class),
    size_bin = as.character(size_bin),
    zone_edge = as.character(zone_edge),
    zonation_bin_anchor = suppressWarnings(as.integer(as.character(zonation_bin_anchor)))
  )
if (nrow(specs) == 0) stop("No ready comparison specs.")
run_manifest <- list()
for (db in db_labels) {
  auc_path <- file.path(aucell_dir, "scores", paste0("auc_scores_", db, "_all_ready_comparisons.rds"))
  if (!file.exists(auc_path)) {
    run_manifest[[length(run_manifest) + 1L]] <- data.frame(
      database = db, comparison_id = NA_character_, status = "missing_auc_cache", n_pathways = 0,
      stringsAsFactors = FALSE
    )
    next
  }

  auc_obj <- readRDS(auc_path)
  auc_mat <- auc_obj$auc_mat
  if (is.null(auc_mat) || nrow(auc_mat) == 0 || ncol(auc_mat) == 0) next

  for (i in seq_len(nrow(specs))) {
    sp <- specs[i, , drop = FALSE]
    cmp <- sp$comparison_id[[1]]
    group_var <- sp$group_var[[1]]
    g1 <- sp$group1[[1]]
    g2 <- sp$group2[[1]]

    dsub <- apply_filters(meta, sp) |>
      filter(.data[[group_var]] %in% c(g1, g2), cell_id %in% colnames(auc_mat)) |>
      mutate(group = factor(.data[[group_var]], levels = c(g1, g2)))

    if (nrow(dsub) == 0) next

    n1 <- dsub |> filter(group == g1) |> nrow()
    n2 <- dsub |> filter(group == g2) |> nrow()
    m1 <- dsub |> filter(group == g1) |> distinct(mouse_id) |> nrow()
    m2 <- dsub |> filter(group == g2) |> distinct(mouse_id) |> nrow()
    if (n1 < sp$min_cells_per_group || n2 < sp$min_cells_per_group || m1 < sp$min_mice_per_group || m2 < sp$min_mice_per_group) {
      run_manifest[[length(run_manifest) + 1L]] <- data.frame(
        database = db, comparison_id = cmp, status = "failed_thresholds", n_pathways = 0,
        stringsAsFactors = FALSE
      )
      next
    }

    # building pseudobulk scores as means per mouse and group
    sample_meta <- dsub |>
      distinct(mouse_id, group) |>
      arrange(group, mouse_id) |>
      mutate(sample_id = paste(group, mouse_id, sep = "__"))

    if (nrow(sample_meta) < 4 || length(unique(sample_meta$group)) < 2) {
      run_manifest[[length(run_manifest) + 1L]] <- data.frame(
        database = db, comparison_id = cmp, status = "insufficient_pseudobulk_samples", n_pathways = 0,
        stringsAsFactors = FALSE
      )
      next
    }

    pb_mat <- sapply(seq_len(nrow(sample_meta)), function(j) {
      mj <- sample_meta$mouse_id[[j]]
      gj <- sample_meta$group[[j]]
      ids <- dsub |>
        filter(mouse_id == mj, group == gj) |>
        pull(cell_id)
      rowMeans(auc_mat[, ids, drop = FALSE], na.rm = TRUE)
    })
    if (is.null(dim(pb_mat))) {
      pb_mat <- matrix(pb_mat, ncol = 1L)
    }
    colnames(pb_mat) <- sample_meta$sample_id
    rownames(pb_mat) <- rownames(auc_mat)

    sample_meta <- sample_meta |>
      mutate(group_safe = make.names(as.character(group)))
    g1_safe <- make.names(g1)
    g2_safe <- make.names(g2)

    design <- model.matrix(~ 0 + group_safe, data = sample_meta)
    colnames(design) <- gsub("^group_safe", "", colnames(design))
    if (!all(c(g1_safe, g2_safe) %in% colnames(design))) {
      run_manifest[[length(run_manifest) + 1L]] <- data.frame(
        database = db, comparison_id = cmp, status = "design_group_mismatch", n_pathways = 0,
        stringsAsFactors = FALSE
      )
      next
    }

    fit <- lmFit(pb_mat, design)
    cont <- makeContrasts(contrasts = paste0(g2_safe, "-", g1_safe), levels = design)
    fit2 <- eBayes(contrasts.fit(fit, cont))
    tt <- topTable(fit2, number = Inf, sort.by = "none")
    tt <- tt |>
      tibble::rownames_to_column("pathway") |>
      rename(
        logFC_group2_vs_group1 = logFC,
        p_value = P.Value,
        fdr = adj.P.Val,
        t_stat = t,
        b_stat = B
      ) |>
      mutate(
        database = db,
        comparison_id = cmp,
        group_var = group_var,
        group1 = g1,
        group2 = g2
      )

    # summarising heterogeneity across cells and mice
    het <- lapply(seq_len(nrow(auc_mat)), function(k) {
      pw <- rownames(auc_mat)[k]
      v <- as.numeric(auc_mat[pw, dsub$cell_id])
      grp <- dsub$group
      v1 <- v[grp == g1]
      v2 <- v[grp == g2]
      var1 <- stats::var(v1, na.rm = TRUE)
      var2 <- stats::var(v2, na.rm = TRUE)
      vr <- ifelse(is.finite(var1) && var1 > 0, var2 / var1, NA_real_)

      by_mouse <- dsub |>
        mutate(v = v) |>
        group_by(group, mouse_id) |>
        summarize(mouse_mad = mad(v, center = median(v, na.rm = TRUE), constant = 1, na.rm = TRUE), .groups = "drop")
      mm1 <- by_mouse |> filter(group == g1) |> summarize(m = mean(mouse_mad, na.rm = TRUE)) |> pull(m)
      mm2 <- by_mouse |> filter(group == g2) |> summarize(m = mean(mouse_mad, na.rm = TRUE)) |> pull(m)

      data.frame(
        pathway = pw,
        delta_mad_cell_level = mad(v2, center = median(v2, na.rm = TRUE), constant = 1, na.rm = TRUE) -
          mad(v1, center = median(v1, na.rm = TRUE), constant = 1, na.rm = TRUE),
        log2_variance_ratio_cell_level = ifelse(is.finite(vr) && vr > 0, log2(vr), NA_real_),
        brown_forsythe_p = brown_forsythe_p(v, grp),
        mouse_mean_mad_group1 = mm1,
        mouse_mean_mad_group2 = mm2,
        delta_mouse_mean_mad = mm2 - mm1,
        stringsAsFactors = FALSE
      )
    }) |>
      bind_rows() |>
      mutate(
        brown_forsythe_q = p.adjust(brown_forsythe_p, method = "BH"),
        heterogeneity_hit = !is.na(brown_forsythe_q) & brown_forsythe_q < 0.05 &
          !is.na(log2_variance_ratio_cell_level) & abs(log2_variance_ratio_cell_level) >= 0.5
      )

    out_dir <- file.path(aucell_dir, "results_mouse_level", cmp, db)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    write.csv(tt, file.path(out_dir, "mouseaware_results.csv"), row.names = FALSE)
    write.csv(tt |> filter(!is.na(fdr), fdr < 0.05), file.path(out_dir, "mouseaware_sig_results.csv"), row.names = FALSE)

    pb_export <- cbind(data.frame(pathway = rownames(pb_mat), stringsAsFactors = FALSE), as.data.frame(pb_mat, check.names = FALSE))
    write.csv(pb_export, file.path(out_dir, "pseudobulk_matrix.csv"), row.names = FALSE)
    write.csv(sample_meta, file.path(out_dir, "pseudobulk_sample_metadata.csv"), row.names = FALSE)

    diag <- data.frame(
      comparison_id = cmp,
      database = db,
      group_var = group_var,
      group1 = g1,
      group2 = g2,
      n_group1_cells = n1,
      n_group2_cells = n2,
      n_group1_mice = m1,
      n_group2_mice = m2,
      pseudobulk_aggregation = "mean",
      primary_model = "limma",
      primary_significance = "BH FDR < 0.05",
      stringsAsFactors = FALSE
    )
    write.csv(diag, file.path(out_dir, "model_diagnostics_mouseaware.csv"), row.names = FALSE)
    write.csv(het, file.path(out_dir, "heterogeneity_mouseaware.csv"), row.names = FALSE)

    run_manifest[[length(run_manifest) + 1L]] <- data.frame(
      database = db,
      comparison_id = cmp,
      status = "ok",
      n_pathways = nrow(tt),
      n_sig = sum(!is.na(tt$fdr) & tt$fdr < 0.05),
      n_heterogeneity_hits = sum(het$heterogeneity_hit, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }
}
manifest_df <- bind_rows(run_manifest)
write.csv(manifest_df, file.path(aucell_dir, "summaries", "mouseaware_run_manifest.csv"), row.names = FALSE)
summary_lines <- c(
  "# AUCell mouse-aware run summary",
  "",
  paste0("- Date: ", Sys.time()),
  paste0("- Comparisons requested: ", nrow(specs)),
  paste0("- Successful runs: ", sum(manifest_df$status == "ok")),
  paste0("- Failed/skipped runs: ", sum(manifest_df$status != "ok")),
  "",
  "## Per database successful runs",
  paste0(
    "- ",
    manifest_df |>
      filter(status == "ok") |>
      count(database) |>
      mutate(line = paste0(database, ": ", n)) |>
      pull(line)
  )
)
writeLines(summary_lines, file.path(aucell_dir, "summaries", "mouseaware_run_summary.md"))
message("Wrote mouse-aware manifest: ", file.path(aucell_dir, "summaries", "mouseaware_run_manifest.csv"))
