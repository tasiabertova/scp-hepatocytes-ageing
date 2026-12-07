# scoring reactome, kegg and go gene sets and comparing cell groups
# scoring code by Maxwell Horton (Sidoli Laboratory, Albert Einstein College of Medicine)
#
# usage, from the analysis folder:
#   Rscript aucell/score_pathway_databases.R
#
# required input:
#   data/scp_object.rds
#   analysis_outputs/comparisons/comparison_specs.csv, created by define_comparisons.R
#
# results are written to analysis_outputs/aucell

# loading packages
suppressPackageStartupMessages({
  library(QFeatures)
  library(SummarizedExperiment)
  library(AUCell)
  library(msigdbr)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(stringr)
})


# ---- settings ----------------------------------------------------------------

# setting the input object and assay
object_path <- file.path("data", "scp_object.rds")
assay_name <- "proteins_modeled_LC_TMT_med_clean"

# setting input and output paths
specs_path <- file.path("analysis_outputs", "comparisons", "comparison_specs.csv")
aucell_dir <- file.path("analysis_outputs", "aucell")

# selecting the gene-set collections
db_labels <- c("Reactome", "KEGG", "GO_BP", "GO_CC", "GO_MF")

# setting the accepted numbers of measured proteins per gene set
min_set_size <- 8L
max_set_size <- 300L


# ---- helper functions --------------------------------------------------------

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

# testing differences in means between groups
safe_ttest_p <- function(values, groups) {
  ok <- is.finite(values) & !is.na(groups)
  values <- values[ok]
  groups <- as.factor(groups[ok])
  if (length(unique(groups)) != 2) return(NA_real_)
  if (any(table(groups) < 2)) return(NA_real_)
  suppressWarnings(stats::t.test(values ~ groups)$p.value)
}

# testing differences in distributions between groups
safe_ks_p <- function(values, groups) {
  ok <- is.finite(values) & !is.na(groups)
  values <- values[ok]
  groups <- as.factor(groups[ok])
  if (length(unique(groups)) != 2) return(NA_real_)
  g1 <- values[groups == levels(groups)[1]]
  g2 <- values[groups == levels(groups)[2]]
  if (length(g1) < 2 || length(g2) < 2) return(NA_real_)
  suppressWarnings(stats::ks.test(g1, g2)$p.value)
}

# collapsing protein rows to gene-level values
build_gene_matrix <- function(se, gene_col_priority = c("Gene", "gene_symbol", "SYMBOL", "symbol")) {
  expr <- as.matrix(assay(se))
  rd <- as.data.frame(rowData(se))
  gene_col <- gene_col_priority[gene_col_priority %in% colnames(rd)][1]
  if (is.na(gene_col)) {
    genes <- rownames(expr)
  } else {
    genes <- as.character(rd[[gene_col]])
    genes[is.na(genes) | genes == ""] <- rownames(expr)[is.na(genes) | genes == ""]
  }
  keep <- !is.na(genes) & genes != ""
  expr <- expr[keep, , drop = FALSE]
  genes <- genes[keep]
  expr_sum <- rowsum(expr, group = genes, reorder = FALSE)
  counts <- as.numeric(table(genes)[rownames(expr_sum)])
  expr_sum / counts
}

# retrieving mouse gene sets from msigdb
get_term2gene <- function(database_label) {
  if (database_label == "Reactome") {
    df <- msigdbr::msigdbr(species = "Mus musculus", collection = "C2", subcollection = "CP:REACTOME")
  } else if (database_label == "KEGG") {
    subcats <- unique(msigdbr::msigdbr_collections()$gs_subcollection)
    kegg_sub <- subcats[grepl("KEGG", subcats, ignore.case = TRUE)][1]
    if (is.na(kegg_sub)) return(tibble(pathway = character(), gene_symbol = character()))
    df <- msigdbr::msigdbr(species = "Mus musculus", collection = "C2", subcollection = kegg_sub)
  } else if (database_label == "GO_BP") {
    df <- msigdbr::msigdbr(species = "Mus musculus", collection = "C5", subcollection = "GO:BP")
  } else if (database_label == "GO_CC") {
    df <- msigdbr::msigdbr(species = "Mus musculus", collection = "C5", subcollection = "GO:CC")
  } else if (database_label == "GO_MF") {
    df <- msigdbr::msigdbr(species = "Mus musculus", collection = "C5", subcollection = "GO:MF")
  } else {
    stop("Unknown database label: ", database_label)
  }
  df |>
    transmute(pathway = gs_name, gene_symbol = gene_symbol) |>
    distinct()
}

# restricting cells to the subset of a comparison
apply_filters <- function(df, spec_row) {
  out <- df
  if (spec_row$subset_condition != "all") {
    out <- out |> filter(condition == spec_row$subset_condition)
  }
  if (spec_row$subset_zone_bin != "all") {
    out <- out |> filter(as.character(zonation_bin_anchor) == spec_row$subset_zone_bin)
  }
  if (spec_row$subset_zone_edge != "all") {
    out <- out |> filter(zone_edge == spec_row$subset_zone_edge)
  }
  if (spec_row$subset_ploidy != "all") {
    out <- out |> filter(ploidy_class == spec_row$subset_ploidy)
  }
  if (spec_row$subset_size_bin != "all") {
    out <- out |> filter(size_bin == spec_row$subset_size_bin)
  }
  out
}


# ---- analysis ----------------------------------------------------------------

for (folder in c("scores", "results", "summaries")) dir.create(file.path(aucell_dir, folder), recursive = TRUE, showWarnings = FALSE)
if (!file.exists(object_path)) stop("Input object not found: ", object_path)
if (!file.exists(specs_path)) stop("Missing comparison specs: ", specs_path)
obj <- readRDS(object_path)
if (!assay_name %in% names(obj)) stop("Assay missing in object: ", assay_name)
se <- obj[[assay_name]]
meta <- as.data.frame(colData(obj)) |>
  tibble::rownames_to_column("cell_id")
if (!"sampleType" %in% colnames(meta)) meta$sampleType <- NA_character_
if (!"ploidy_class" %in% colnames(meta)) meta$ploidy_class <- NA_character_
meta <- meta |>
  mutate(
    sampleType = as.character(sampleType),
    condition = as.character(condition),
    mouse_id = as.character(sampleType),
    zonation_bin_anchor = suppressWarnings(as.integer(as.character(zonation_bin_anchor))),
    ploidy_class = as.character(ploidy_class),
    diameter = suppressWarnings(as.numeric(diameter))
  ) |>
  filter(condition %in% c("young", "old")) |>
  mutate(
    zone_edge = case_when(
      zonation_bin_anchor %in% c(1L, 2L) ~ "PC",
      zonation_bin_anchor %in% c(7L, 8L) ~ "PP",
      TRUE ~ NA_character_
    )
  ) |>
  group_by(mouse_id) |>
  mutate(size_bin = ifelse(
    is.finite(diameter),
    c("small", "medium", "large")[ntile(diameter, 3)],
    NA_character_
  )) |>
  ungroup()
expr_gene <- build_gene_matrix(se)
cells <- colnames(expr_gene)
meta <- meta |>
  filter(cell_id %in% cells) |>
  distinct(cell_id, .keep_all = TRUE)
meta <- meta[match(cells, meta$cell_id), , drop = FALSE]
stopifnot(identical(meta$cell_id, cells))
write.csv(meta, file.path(aucell_dir, "scores", "cell_metadata_aligned.csv"), row.names = FALSE)
specs <- read.csv(specs_path, stringsAsFactors = FALSE)
specs <- specs |> filter(ready)
if (nrow(specs) == 0) stop("No ready comparisons to run.")
message("Building AUCell rankings once for all comparisons...")
rankings <- AUCell_buildRankings(expr_gene, plotStats = FALSE, verbose = FALSE)
aucMaxRank <- min(500L, max(100L, floor(0.10 * nrow(expr_gene))))
run_manifest <- list()
for (db in db_labels) {
  message("Database: ", db)
  t2g <- get_term2gene(db)
  if (nrow(t2g) == 0) {
    run_manifest[[length(run_manifest) + 1L]] <- data.frame(
      database = db, comparison_id = NA_character_, status = "no_gene_sets",
      n_tested = 0, n_cells = 0, stringsAsFactors = FALSE
    )
    next
  }

  gene_sets <- split(t2g$gene_symbol, t2g$pathway)
  gene_sets <- lapply(gene_sets, function(gs) intersect(unique(gs), rownames(expr_gene)))
  gs_size <- vapply(gene_sets, length, integer(1))
  keep_sets <- gs_size >= min_set_size & gs_size <= max_set_size
  gene_sets <- gene_sets[keep_sets]
  gs_size <- gs_size[keep_sets]
  if (length(gene_sets) == 0) {
    run_manifest[[length(run_manifest) + 1L]] <- data.frame(
      database = db, comparison_id = NA_character_, status = "no_sets_after_filter",
      n_tested = 0, n_cells = 0, stringsAsFactors = FALSE
    )
    next
  }

  auc_obj <- AUCell_calcAUC(gene_sets, rankings, aucMaxRank = aucMaxRank)
  auc_mat <- as.matrix(getAUC(auc_obj))
  auc_mat <- auc_mat[, meta$cell_id, drop = FALSE]

  saveRDS(
    list(
      auc_mat = auc_mat,
      pathways = rownames(auc_mat),
      database = db,
      aucMaxRank = aucMaxRank,
      min_set_size = min_set_size,
      max_set_size = max_set_size
    ),
    file.path(aucell_dir, "scores", paste0("auc_scores_", db, "_all_ready_comparisons.rds"))
  )

  for (i in seq_len(nrow(specs))) {
    sp <- specs[i, , drop = FALSE]
    cmp_id <- sp$comparison_id[[1]]
    group_var <- sp$group_var[[1]]
    g1 <- sp$group1[[1]]
    g2 <- sp$group2[[1]]

    dsub <- apply_filters(meta, sp) |>
      filter(.data[[group_var]] %in% c(g1, g2))
    if (nrow(dsub) == 0) next

    dsub <- dsub |>
      mutate(group = factor(.data[[group_var]], levels = c(g1, g2)))

    idx <- match(dsub$cell_id, colnames(auc_mat))
    auc_sub <- auc_mat[, idx, drop = FALSE]

    gcounts <- table(dsub$group)
    if (!all(c(g1, g2) %in% names(gcounts))) next

    i1 <- which(dsub$group == g1)
    i2 <- which(dsub$group == g2)

    res <- lapply(seq_len(nrow(auc_sub)), function(j) {
      v <- as.numeric(auc_sub[j, ])
      v1 <- v[i1]
      v2 <- v[i2]
      m1 <- mean(v1, na.rm = TRUE)
      m2 <- mean(v2, na.rm = TRUE)
      md1 <- mad(v1, center = median(v1, na.rm = TRUE), constant = 1, na.rm = TRUE)
      md2 <- mad(v2, center = median(v2, na.rm = TRUE), constant = 1, na.rm = TRUE)
      vr <- ifelse(is.finite(stats::var(v1, na.rm = TRUE)) && stats::var(v1, na.rm = TRUE) > 0,
        stats::var(v2, na.rm = TRUE) / stats::var(v1, na.rm = TRUE), NA_real_)
      data.frame(
        pathway = rownames(auc_sub)[j],
        mean_group1 = m1,
        mean_group2 = m2,
        delta_mean_auc = m2 - m1,
        mad_group1 = md1,
        mad_group2 = md2,
        delta_mad_auc = md2 - md1,
        variance_ratio_group2_over_group1 = vr,
        log2_variance_ratio = ifelse(is.finite(vr) && vr > 0, log2(vr), NA_real_),
        brown_forsythe_p = brown_forsythe_p(v, dsub$group),
        ttest_p = safe_ttest_p(v, dsub$group),
        ks_p = safe_ks_p(v, dsub$group),
        n_detected = as.integer(gs_size[rownames(auc_sub)[j]]),
        stringsAsFactors = FALSE
      )
    }) |>
      bind_rows() |>
      mutate(
        brown_forsythe_q = p.adjust(brown_forsythe_p, method = "BH"),
        ttest_q = p.adjust(ttest_p, method = "BH"),
        ks_q = p.adjust(ks_p, method = "BH")
      ) |>
      arrange(brown_forsythe_q, desc(abs(log2_variance_ratio)))

    out_dir <- file.path(aucell_dir, "results", cmp_id, db)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    write.csv(res, file.path(out_dir, "full_results.csv"), row.names = FALSE)
    write.csv(head(res, 200), file.path(out_dir, "top200_results.csv"), row.names = FALSE)

    diag <- data.frame(
      comparison_id = cmp_id,
      database = db,
      group_var = group_var,
      group1 = g1,
      group2 = g2,
      n_group1_cells = as.integer(gcounts[g1]),
      n_group2_cells = as.integer(gcounts[g2]),
      n_group1_mice = dsub |> filter(group == g1) |> distinct(mouse_id) |> nrow(),
      n_group2_mice = dsub |> filter(group == g2) |> distinct(mouse_id) |> nrow(),
      n_pathways_tested = nrow(res),
      aucMaxRank = aucMaxRank,
      min_set_size = min_set_size,
      max_set_size = max_set_size,
      stringsAsFactors = FALSE
    )
    write.csv(diag, file.path(out_dir, "model_diagnostics.csv"), row.names = FALSE)

    run_manifest[[length(run_manifest) + 1L]] <- data.frame(
      database = db,
      comparison_id = cmp_id,
      status = "ok",
      n_tested = nrow(res),
      n_cells = nrow(dsub),
      stringsAsFactors = FALSE
    )
  }
}
manifest_df <- bind_rows(run_manifest)
write.csv(manifest_df, file.path(aucell_dir, "summaries", "run_manifest_models.csv"), row.names = FALSE)
summary_lines <- c(
  "# AUCell run models summary",
  "",
  paste0("- Date: ", Sys.time()),
  paste0("- Input object: ", object_path),
  paste0("- Assay: ", assay_name),
  paste0("- Ready comparisons requested: ", nrow(specs)),
  paste0("- Successful runs: ", sum(manifest_df$status == "ok")),
  "",
  "## Per database counts",
  paste0(
    "- ",
    manifest_df |>
      filter(status == "ok") |>
      count(database) |>
      mutate(line = paste0(database, ": ", n, " comparison runs")) |>
      pull(line)
  )
)
writeLines(summary_lines, file.path(aucell_dir, "summaries", "run_models_summary.md"))
message("Wrote run manifest: ", file.path(aucell_dir, "summaries", "run_manifest_models.csv"))
