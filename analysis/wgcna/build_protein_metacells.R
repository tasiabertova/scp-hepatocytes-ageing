# aggregating similar cells of each mouse into protein metacells
#
# usage, from the analysis folder:
#   Rscript wgcna/build_protein_metacells.R
#
# required input:
#   data/scp_object.rds
#
# results are written to analysis_outputs/wgcna/metacells

# checking and loading packages
required_pkgs <- c(
  "QFeatures",
  "SummarizedExperiment",
  "matrixStats",
  "dplyr",
  "ggplot2"
)
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop(
    "Missing package(s): ",
    paste(missing_pkgs, collapse = ", "),
    ". Install them before running this script."
  )
}
suppressPackageStartupMessages({
  library(QFeatures)
  library(SummarizedExperiment)
  library(matrixStats)
  library(dplyr)
  library(ggplot2)
})


# ---- settings ----------------------------------------------------------------

# setting the input object and assay
input_path <- file.path("data", "scp_object.rds")
assay_name <- "proteins_modeled_LC_TMT_med_clean"

# setting the output folder
out_dir <- file.path("analysis_outputs", "wgcna", "metacells")

# setting the metacell parameters
metacell_seed <- 12345L
k <- 20L
min_metacell_size <- 10L
min_finite_fraction <- 0.05
max_pcs <- 20L
aggregate_fun <- "median"


# ---- helper functions --------------------------------------------------------

# summarising vectors during metacell aggregation
collapse_stat <- function(x, fun = c("median", "mean")) {
  fun <- match.arg(fun)
  if (all(!is.finite(x))) return(NA_real_)
  if (fun == "median") stats::median(x, na.rm = TRUE) else mean(x, na.rm = TRUE)
}

# finding the most frequent label within a metacell
summarize_factor <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0L) return(NA_character_)
  tab <- sort(table(x), decreasing = TRUE)
  names(tab)[[1]]
}

# building nearest-neighbour metacells within one sample group
build_group_metacells <- function(group_cells,
                                  pca_scores,
                                  mat,
                                  meta,
                                  k,
                                  min_metacell_size,
                                  aggregate_fun,
                                  group_id) {
  group_cells <- intersect(group_cells, colnames(mat))
  group_cells <- intersect(group_cells, rownames(pca_scores))
  if (length(group_cells) < min_metacell_size) return(NULL)

  # initialising metacell containers
  unused <- sample(group_cells, length(group_cells))
  profiles <- list()
  meta_rows <- list()
  cell_rows <- list()
  idx <- 1L

  # selecting local cell neighbourhoods and aggregating protein profiles
  while (length(unused) >= min_metacell_size) {
    seed <- unused[[1]]
    coords <- pca_scores[unused, , drop = FALSE]
    seed_coords <- pca_scores[seed, , drop = FALSE]
    d <- rowSums((sweep(coords, 2, seed_coords, "-"))^2)
    take_n <- min(k, length(unused))
    if (length(unused) < k && length(unused) < min_metacell_size) break
    selected <- names(sort(d, decreasing = FALSE))[seq_len(take_n)]

    metacell_id <- paste0(group_id, "_MC", sprintf("%03d", idx))
    vals <- apply(mat[, selected, drop = FALSE], 1, collapse_stat, fun = aggregate_fun)
    profiles[[metacell_id]] <- vals

    # summarising metacell-level metadata
    m <- meta[selected, , drop = FALSE]
    meta_rows[[metacell_id]] <- data.frame(
      metacell_id = metacell_id,
      sampleType = summarize_factor(m$sampleType),
      condition = summarize_factor(m$condition),
      n_cells = length(selected),
      median_diameter = if ("diameter" %in% colnames(m)) stats::median(suppressWarnings(as.numeric(m$diameter)), na.rm = TRUE) else NA_real_,
      mean_diameter = if ("diameter" %in% colnames(m)) mean(suppressWarnings(as.numeric(m$diameter)), na.rm = TRUE) else NA_real_,
      median_zonation_score_anchor = if ("zonation_score_anchor_proj" %in% colnames(m)) stats::median(suppressWarnings(as.numeric(m$zonation_score_anchor_proj)), na.rm = TRUE) else NA_real_,
      median_zonation_contrast = if ("zonation_score_anchor_contrast" %in% colnames(m)) stats::median(suppressWarnings(as.numeric(m$zonation_score_anchor_contrast)), na.rm = TRUE) else NA_real_,
      modal_zonation_bin_anchor = if ("zonation_bin_anchor" %in% colnames(m)) summarize_factor(m$zonation_bin_anchor) else NA_character_,
      modal_ploidy_class = if ("ploidy_class" %in% colnames(m)) summarize_factor(m$ploidy_class) else NA_character_,
      stringsAsFactors = FALSE
    )

    # recording cell-to-metacell membership
    cell_rows[[metacell_id]] <- data.frame(
      metacell_id = metacell_id,
      cell_id = selected,
      sampleType = as.character(m$sampleType),
      condition = as.character(m$condition),
      diameter = if ("diameter" %in% colnames(m)) suppressWarnings(as.numeric(m$diameter)) else NA_real_,
      zonation_score_anchor = if ("zonation_score_anchor_proj" %in% colnames(m)) suppressWarnings(as.numeric(m$zonation_score_anchor_proj)) else NA_real_,
      zonation_contrast = if ("zonation_score_anchor_contrast" %in% colnames(m)) suppressWarnings(as.numeric(m$zonation_score_anchor_contrast)) else NA_real_,
      zonation_bin_anchor = if ("zonation_bin_anchor" %in% colnames(m)) as.character(m$zonation_bin_anchor) else NA_character_,
      ploidy_class = if ("ploidy_class" %in% colnames(m)) as.character(m$ploidy_class) else NA_character_,
      ploidy_cluster_h4 = if ("ploidy_cluster_h4" %in% colnames(m)) as.character(m$ploidy_cluster_h4) else NA_character_,
      h4_log2_amount = if ("h4_log2_amount" %in% colnames(m)) suppressWarnings(as.numeric(m$h4_log2_amount)) else NA_real_,
      total_histone_log2_amount = if ("total_histone_log2_amount" %in% colnames(m)) suppressWarnings(as.numeric(m$total_histone_log2_amount)) else NA_real_,
      stringsAsFactors = FALSE
    )

    unused <- setdiff(unused, selected)
    idx <- idx + 1L
  }

  if (length(profiles) == 0L) return(NULL)
  list(
    mat = do.call(cbind, profiles),
    meta = do.call(rbind, meta_rows),
    cell_map = do.call(rbind, cell_rows)
  )
}


# ---- analysis ----------------------------------------------------------------

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# loading protein assay and cell metadata
if (is.na(input_path) || !file.exists(input_path)) stop("Input object not found: ", input_path)
message("Reading: ", input_path)
qf <- readRDS(input_path)
if (!assay_name %in% names(qf)) stop("Assay not found: ", assay_name)
se <- qf[[assay_name]]
mat <- as.matrix(assay(se, 1))
storage.mode(mat) <- "double"
meta <- as.data.frame(colData(qf), stringsAsFactors = FALSE)
meta$cell_id <- colnames(mat)
rownames(meta) <- meta$cell_id
if (!"sampleType" %in% colnames(meta)) stop("sampleType missing from colData.")
if (!"condition" %in% colnames(meta)) stop("condition missing from colData.")

# filtering cells and proteins for metacell similarity
keep_cells <- !is.na(meta$sampleType) & meta$sampleType != "" & meta$condition %in% c("young", "old")
mat <- mat[, keep_cells, drop = FALSE]
meta <- meta[colnames(mat), , drop = FALSE]
if (ncol(mat) < 2L) stop("Too few cells remain after filtering: ", ncol(mat))
finite_fraction <- rowMeans(is.finite(mat))
row_var <- matrixStats::rowVars(mat, na.rm = TRUE)
keep_features <- finite_fraction >= min_finite_fraction & is.finite(row_var) & row_var > 0
mat_f <- mat[keep_features, , drop = FALSE]
if (nrow(mat_f) < 50L) stop("Too few proteins remain after filtering: ", nrow(mat_f))

# imputing missing protein values before PCA
row_med <- matrixStats::rowMedians(mat_f, na.rm = TRUE)
for (i in seq_len(nrow(mat_f))) {
  miss <- !is.finite(mat_f[i, ])
  if (any(miss)) mat_f[i, miss] <- row_med[[i]]
}
row_mu <- matrixStats::rowMeans2(mat_f)
row_sd <- matrixStats::rowSds(mat_f)
row_sd[!is.finite(row_sd) | row_sd == 0] <- 1
mat_z <- sweep(sweep(mat_f, 1, row_mu, "-"), 1, row_sd, "/")

# deriving PCA coordinates for neighbourhood search
set.seed(metacell_seed)
n_pcs <- min(max_pcs, ncol(mat_z) - 1L, nrow(mat_z) - 1L)
pca <- stats::prcomp(t(mat_z), center = TRUE, scale. = FALSE, rank. = n_pcs)
pca_scores <- pca$x[, seq_len(n_pcs), drop = FALSE]

# constructing metacells within each sample type
groups <- split(meta$cell_id, meta$sampleType)
groups <- groups[order(names(groups))]
group_results <- list()
for (grp in names(groups)) {
  message("Building metacells for ", grp, " (", length(groups[[grp]]), " cells)")
  group_results[[grp]] <- build_group_metacells(
    group_cells = groups[[grp]],
    pca_scores = pca_scores,
    mat = mat,
    meta = meta,
    k = k,
    min_metacell_size = min_metacell_size,
    aggregate_fun = aggregate_fun,
    group_id = grp
  )
}
group_results <- Filter(Negate(is.null), group_results)
if (length(group_results) == 0L) stop("No metacells were built.")

# combining metacell profiles and membership tables
metacell_mat <- do.call(cbind, lapply(group_results, `[[`, "mat"))
metacell_meta <- do.call(rbind, lapply(group_results, `[[`, "meta"))
metacell_cell_map <- do.call(rbind, lapply(group_results, `[[`, "cell_map"))

# adding ploidy and histone summaries
if ("ploidy_class" %in% colnames(metacell_cell_map) && any(!is.na(metacell_cell_map$ploidy_class))) {
  for (ploidy in c("2N", "4N", "8N")) {
    prop <- tapply(
      metacell_cell_map$ploidy_class == ploidy,
      metacell_cell_map$metacell_id,
      function(x) mean(x, na.rm = TRUE)
    )
    metacell_meta[[paste0("prop_ploidy_", ploidy)]] <- as.numeric(prop[metacell_meta$metacell_id])
  }
}
if ("h4_log2_amount" %in% colnames(metacell_cell_map) && any(is.finite(metacell_cell_map$h4_log2_amount))) {
  median_h4 <- tapply(
    metacell_cell_map$h4_log2_amount,
    metacell_cell_map$metacell_id,
    function(x) stats::median(x, na.rm = TRUE)
  )
  metacell_meta$median_h4_log2_amount <- as.numeric(median_h4[metacell_meta$metacell_id])
}
if ("total_histone_log2_amount" %in% colnames(metacell_cell_map) && any(is.finite(metacell_cell_map$total_histone_log2_amount))) {
  median_total_histone <- tapply(
    metacell_cell_map$total_histone_log2_amount,
    metacell_cell_map$metacell_id,
    function(x) stats::median(x, na.rm = TRUE)
  )
  metacell_meta$median_total_histone_log2_amount <- as.numeric(median_total_histone[metacell_meta$metacell_id])
}
rd <- as.data.frame(rowData(se), stringsAsFactors = FALSE)
rd$feature <- rownames(se)
rd <- rd[match(rownames(metacell_mat), rd$feature), , drop = FALSE]

# saving metacell data objects and tables
saveRDS(
  list(
    protein_metacell_mat = metacell_mat,
    metacell_meta = metacell_meta,
    metacell_cell_map = metacell_cell_map,
    protein_row_data = rd,
    source = list(
      input_path = input_path,
      assay_name = assay_name,
      k = k,
      min_metacell_size = min_metacell_size,
      min_finite_fraction = min_finite_fraction,
      max_pcs = max_pcs,
      aggregate_fun = aggregate_fun
    )
  ),
  file.path(out_dir, "protein_metacells.rds")
)
write.csv(metacell_meta, file.path(out_dir, "metacell_metadata.csv"), row.names = FALSE)
write.csv(metacell_cell_map, file.path(out_dir, "metacell_cell_map.csv"), row.names = FALSE)
write.csv(rd, file.path(out_dir, "protein_features.csv"), row.names = FALSE)
summary_df <- metacell_meta |>
  count(sampleType, condition, name = "n_metacells") |>
  arrange(condition, sampleType)
write.csv(summary_df, file.path(out_dir, "metacell_counts_by_sample.csv"), row.names = FALSE)

# plotting metacell size distributions
p <- ggplot(metacell_meta, aes(x = sampleType, y = n_cells, fill = condition)) +
  geom_col(width = 0.75) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.minor = element_blank()) +
  labs(x = "Sample", y = "Cells per metacell", title = "Protein metacells")
ggsave(file.path(out_dir, "metacell_sizes_by_sample.png"), p, width = 7, height = 4.5, dpi = 300)

# plotting zonation composition (if available)
if ("zonation_bin_anchor" %in% colnames(metacell_cell_map) && any(!is.na(metacell_cell_map$zonation_bin_anchor))) {
  zonation_comp <- metacell_cell_map |>
    filter(!is.na(zonation_bin_anchor), zonation_bin_anchor != "") |>
    count(metacell_id, sampleType, condition, zonation_bin_anchor, name = "n_cells") |>
    group_by(metacell_id) |>
    mutate(prop_cells = n_cells / sum(n_cells)) |>
    ungroup() |>
    arrange(sampleType, metacell_id, zonation_bin_anchor)
  write.csv(zonation_comp, file.path(out_dir, "metacell_zonation_bin_composition.csv"), row.names = FALSE)

  p_zon <- ggplot(zonation_comp, aes(x = metacell_id, y = prop_cells, fill = zonation_bin_anchor)) +
    geom_col(width = 0.85) +
    facet_grid(. ~ sampleType, scales = "free_x", space = "free_x") +
    theme_bw(base_size = 10) +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      panel.grid.minor = element_blank()
    ) +
    labs(x = "Metacells", y = "Cell fraction", fill = "Zonation bin", title = "Zonation-bin composition of protein metacells")
  ggsave(file.path(out_dir, "metacell_zonation_bin_composition.png"), p_zon, width = 10, height = 4.8, dpi = 300)
}

# plotting ploidy composition (if available)
if ("ploidy_class" %in% colnames(metacell_cell_map) && any(!is.na(metacell_cell_map$ploidy_class))) {
  ploidy_comp <- metacell_cell_map |>
    filter(!is.na(ploidy_class), ploidy_class != "") |>
    count(metacell_id, sampleType, condition, ploidy_class, name = "n_cells") |>
    group_by(metacell_id) |>
    mutate(prop_cells = n_cells / sum(n_cells)) |>
    ungroup() |>
    arrange(sampleType, metacell_id, ploidy_class)
  write.csv(ploidy_comp, file.path(out_dir, "metacell_ploidy_composition.csv"), row.names = FALSE)

  p_ploidy <- ggplot(ploidy_comp, aes(x = metacell_id, y = prop_cells, fill = ploidy_class)) +
    geom_col(width = 0.85) +
    facet_grid(. ~ sampleType, scales = "free_x", space = "free_x") +
    theme_bw(base_size = 10) +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      panel.grid.minor = element_blank()
    ) +
    labs(x = "Metacells", y = "Cell fraction", fill = "Ploidy", title = "Ploidy composition of protein metacells")
  ggsave(file.path(out_dir, "metacell_ploidy_composition.png"), p_ploidy, width = 10, height = 4.8, dpi = 300)
}

# plotting diameter distributions (if available)
if ("diameter" %in% colnames(metacell_cell_map) && any(is.finite(metacell_cell_map$diameter))) {
  p_diam <- ggplot(metacell_cell_map, aes(x = metacell_id, y = diameter, color = sampleType)) +
    geom_boxplot(outlier.shape = NA, linewidth = 0.35) +
    geom_jitter(width = 0.15, alpha = 0.35, size = 0.7) +
    facet_grid(. ~ sampleType, scales = "free_x", space = "free_x") +
    theme_bw(base_size = 10) +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position = "none"
    ) +
    labs(x = "Metacells", y = "Cell diameter", title = "Cell-size distribution within protein metacells")
  ggsave(file.path(out_dir, "metacell_diameter_distribution.png"), p_diam, width = 10, height = 4.8, dpi = 300)
}

# writing run summary
writeLines(
  c(
    "# Protein metacell construction",
    "",
    paste0("- Input: `", input_path, "`"),
    paste0("- Assay: `", assay_name, "`"),
    paste0("- Proteins retained for PCA/metacell similarity: ", nrow(mat_f)),
    paste0("- Cells retained: ", ncol(mat)),
    paste0("- Metacells built: ", ncol(metacell_mat)),
    paste0("- K nearest-neighbor target size: ", k),
    paste0("- Minimum metacell size: ", min_metacell_size),
    paste0("- Aggregation: ", aggregate_fun),
    "",
    "Metacells were built within `sampleType` only. Zonation, ploidy, and size were summarized as downstream traits."
  ),
  file.path(out_dir, "metacell_summary.md")
)
message("Saved metacells: ", file.path(out_dir, "protein_metacells.rds"))
