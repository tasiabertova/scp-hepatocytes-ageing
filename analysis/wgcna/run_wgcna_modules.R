# identifying protein co-abundance modules with WGCNA
#
# usage, from the analysis folder:
#   Rscript wgcna/run_wgcna_modules.R
#
# required input:
#   analysis_outputs/wgcna/metacells, created by wgcna/build_protein_metacells.R
#
# results are written to analysis_outputs/wgcna/modules

# checking and loading packages
required_pkgs <- c(
  "WGCNA",
  "matrixStats",
  "dplyr",
  "ggplot2",
  "pheatmap"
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
  library(WGCNA)
  library(matrixStats)
  library(dplyr)
  library(ggplot2)
  library(pheatmap)
})

# setting session options
options(stringsAsFactors = FALSE)
WGCNA::allowWGCNAThreads()


# ---- settings ----------------------------------------------------------------

# setting input and output paths
input_path <- file.path("analysis_outputs", "wgcna", "metacells", "protein_metacells.rds")
out_dir <- file.path("analysis_outputs", "wgcna", "modules")

# setting the network parameters
min_metacell_presence <- 0.30
min_module_size <- 20L
merge_cut_height <- 0.25
network_type <- "signed"
cor_type <- "bicor"


# ---- helper functions --------------------------------------------------------

# converting metadata columns to numeric traits
to_numeric_trait <- function(x) {
  if (is.numeric(x)) return(x)
  if (is.integer(x)) return(as.numeric(x))
  if (is.logical(x)) return(as.numeric(x))
  suppressWarnings(as.numeric(as.character(x)))
}

# cleaning labels for file names
safe_filename <- function(x) {
  gsub("[^A-Za-z0-9_+-]+", "_", x)
}

# plotting module dendrogram
plot_module_dendrogram <- function() {
  WGCNA::plotDendroAndColors(
    net$dendrograms[[1]],
    module_colors[net$blockGenes[[1]]],
    "Module",
    dendroLabels = FALSE,
    hang = 0.03,
    addGuide = TRUE,
    guideHang = 0.05,
    main = "Cluster dendrogram"
  )
}


# ---- analysis ----------------------------------------------------------------

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# loading metacell data
if (!file.exists(input_path)) {
  stop(
    "Metacell input not found: ", input_path,
    "\nRun wgcna/build_protein_metacells.R first."
  )
}
obj <- readRDS(input_path)
mat <- obj$protein_metacell_mat
meta <- obj$metacell_meta
rd <- obj$protein_row_data
if (is.null(mat) || is.null(meta) || is.null(rd)) {
  stop("Input RDS must contain protein_metacell_mat, metacell_meta, and protein_row_data.")
}
if (!"metacell_id" %in% colnames(meta)) stop("metacell_id missing from metacell metadata.")
if (!"feature" %in% colnames(rd)) stop("feature missing from protein row data.")
tom_type <- if (network_type == "signed hybrid") "signed" else network_type

# filtering proteins for network construction
finite_fraction <- rowMeans(is.finite(mat))
row_var <- matrixStats::rowVars(mat, na.rm = TRUE)
keep <- finite_fraction >= min_metacell_presence & is.finite(row_var) & row_var > 0
mat <- mat[keep, , drop = FALSE]
rd <- rd[match(rownames(mat), rd$feature), , drop = FALSE]
if (nrow(mat) < 50L) stop("Too few proteins remain after filtering: ", nrow(mat))
if (ncol(mat) < 15L) stop("Too few metacells remain after filtering: ", ncol(mat))

# imputing missing protein values
row_med <- matrixStats::rowMedians(mat, na.rm = TRUE)
for (i in seq_len(nrow(mat))) {
  miss <- !is.finite(mat[i, ])
  if (any(miss)) mat[i, miss] <- row_med[[i]]
}

# checking expression matrix quality
dat_expr <- as.data.frame(t(mat))
gsg <- WGCNA::goodSamplesGenes(dat_expr, verbose = 3)
if (!gsg$allOK) {
  dat_expr <- dat_expr[gsg$goodSamples, gsg$goodGenes, drop = FALSE]
}
if (nrow(dat_expr) < 15L) stop("Too few metacells for WGCNA after filtering/goodSamplesGenes: ", nrow(dat_expr))
if (ncol(dat_expr) < 50L) stop("Too few proteins for WGCNA after filtering/goodSamplesGenes: ", ncol(dat_expr))
meta <- meta[match(rownames(dat_expr), meta$metacell_id), , drop = FALSE]
rd <- rd[match(colnames(dat_expr), rd$feature), , drop = FALSE]

# choosing soft-thresholding power
powers <- c(1:10, seq(12, 30, by = 2))
sft <- WGCNA::pickSoftThreshold(
  dat_expr,
  powerVector = powers,
  networkType = network_type,
  corFnc = cor_type,
  verbose = 5
)
power_table <- as.data.frame(sft$fitIndices)
write.csv(power_table, file.path(out_dir, "soft_power_table.csv"), row.names = FALSE)
candidate <- power_table |>
  filter(SFT.R.sq >= 0.80) |>
  arrange(Power) |>
  slice_head(n = 1)
soft_power <- if (nrow(candidate) > 0) candidate$Power[[1]] else sft$powerEstimate
if (is.na(soft_power) || soft_power <= 0) {
  soft_power <- if (network_type == "signed") 12 else 6
}
png(file.path(out_dir, "soft_power_diagnostics.png"), width = 2200, height = 1000, res = 180)
par(mfrow = c(1, 2))
plot(power_table$Power, power_table$SFT.R.sq, type = "b", xlab = "Soft threshold power", ylab = "Scale-free topology model fit")
abline(h = 0.8, col = "red", lty = 2)
abline(v = soft_power, col = "blue", lty = 2)
plot(power_table$Power, power_table$mean.k., type = "b", xlab = "Soft threshold power", ylab = "Mean connectivity")
abline(v = soft_power, col = "blue", lty = 2)
dev.off()
message("Using soft power: ", soft_power)

# building wgcna modules
net <- WGCNA::blockwiseModules(
  dat_expr,
  power = soft_power,
  networkType = network_type,
  TOMType = tom_type,
  corType = cor_type,
  maxBlockSize = max(5000L, ncol(dat_expr)),
  minModuleSize = min_module_size,
  mergeCutHeight = merge_cut_height,
  numericLabels = FALSE,
  pamRespectsDendro = FALSE,
  saveTOMs = TRUE,
  saveTOMFileBase = file.path(out_dir, "protein_metacell_TOM"),
  verbose = 3
)

# saving module assignments and eigengenes
module_colors <- net$colors
names(module_colors) <- colnames(dat_expr)
module_df <- data.frame(
  feature = names(module_colors),
  module = unname(module_colors),
  stringsAsFactors = FALSE
)
module_df <- module_df[module_df$module != "grey", , drop = FALSE]
gene_info <- rd[match(module_df$feature, rd$feature), , drop = FALSE]
module_df <- cbind(module_df, gene_info[, setdiff(colnames(gene_info), "feature"), drop = FALSE])
MEs <- WGCNA::moduleEigengenes(dat_expr, colors = module_colors)$eigengenes
MEs <- WGCNA::orderMEs(MEs)
write.csv(data.frame(metacell_id = rownames(MEs), MEs, check.names = FALSE), file.path(out_dir, "module_eigengenes.csv"), row.names = FALSE)
kme <- WGCNA::signedKME(dat_expr, MEs, outputColumnName = "kME")
kme_df <- data.frame(feature = rownames(kme), kme, check.names = FALSE)
module_df <- left_join(module_df, kme_df, by = "feature")
kme_cols <- colnames(kme_df)
module_kme <- vapply(seq_len(nrow(module_df)), function(i) {
  module <- module_df$module[[i]]
  possible <- c(
    paste0("kME", module),
    paste0("kME", "ME", module),
    paste0("kME.", module),
    paste0("kME.", "ME", module)
  )
  col <- possible[possible %in% kme_cols][1]
  if (is.na(col)) return(NA_real_)
  as.numeric(module_df[[col]][[i]])
}, numeric(1))
hub_df <- module_df |>
  mutate(module_kME = module_kme) |>
  arrange(module, desc(abs(module_kME)))
write.csv(module_df, file.path(out_dir, "protein_module_assignments.csv"), row.names = FALSE)
write.csv(hub_df, file.path(out_dir, "protein_module_hubs_ranked.csv"), row.names = FALSE)

# correlating modules with metacell traits
trait_df <- meta[match(rownames(MEs), meta$metacell_id), , drop = FALSE]
trait_df$condition_old <- ifelse(trait_df$condition == "old", 1, ifelse(trait_df$condition == "young", 0, NA))
trait_candidates <- c(
  "condition_old",
  "n_cells",
  "median_diameter",
  "median_zonation_score_anchor",
  "prop_ploidy_2N",
  "prop_ploidy_4N",
  "prop_ploidy_8N"
)
trait_candidates <- trait_candidates[trait_candidates %in% colnames(trait_df)]
traits <- as.data.frame(lapply(trait_df[, trait_candidates, drop = FALSE], to_numeric_trait))
rownames(traits) <- trait_df$metacell_id
traits <- traits[, vapply(traits, function(x) sum(is.finite(x)) >= 3 && stats::sd(x, na.rm = TRUE) > 0, logical(1)), drop = FALSE]
if (ncol(traits) > 0) {
  write.csv(
    data.frame(metacell_id = rownames(traits), traits, check.names = FALSE),
    file.path(out_dir, "module_trait_inputs.csv"),
    row.names = FALSE
  )

  cor_mat <- WGCNA::cor(MEs, traits, use = "p")
  p_mat <- WGCNA::corPvalueStudent(cor_mat, nrow(MEs))
  write.csv(cor_mat, file.path(out_dir, "module_trait_correlations.csv"))
  write.csv(p_mat, file.path(out_dir, "module_trait_correlation_pvalues.csv"))

  png(file.path(out_dir, "module_trait_correlation_heatmap.png"), width = 2200, height = 1400, res = 180)
  pheatmap::pheatmap(
    cor_mat,
    color = colorRampPalette(c("#2C7BB6", "white", "#D7191C"))(101),
    breaks = seq(-1, 1, length.out = 102),
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    angle_col = 45,
    main = "WGCNA module-trait correlations"
  )
  dev.off()

  gene_trait_cor <- WGCNA::cor(dat_expr, traits, use = "p")
  gene_trait_p <- WGCNA::corPvalueStudent(gene_trait_cor, nrow(dat_expr))
  gene_significance <- as.data.frame(gene_trait_cor, check.names = FALSE)
  gene_significance[] <- lapply(gene_significance, abs)
  gene_significance <- data.frame(
    feature = rownames(gene_significance),
    module = unname(module_colors[rownames(gene_significance)]),
    gene_significance,
    check.names = FALSE
  )
  gene_significance <- gene_significance[gene_significance$module != "grey", , drop = FALSE]
  write.csv(gene_significance, file.path(out_dir, "gene_significance_by_trait.csv"), row.names = FALSE)
  write.csv(gene_trait_p, file.path(out_dir, "gene_trait_significance_pvalues.csv"))

  # plotting gene significance by module
  unlink(Sys.glob(file.path(out_dir, "gene_significance_across_modules_*")))
  for (trait_name in colnames(traits)) {
    plot_df <- gene_significance[, c("feature", "module", trait_name), drop = FALSE]
    colnames(plot_df)[[3]] <- "gene_significance"
    plot_df <- plot_df[is.finite(plot_df$gene_significance), , drop = FALSE]
    if (nrow(plot_df) == 0) next

    module_stats <- plot_df |>
      group_by(module) |>
      summarize(
        n = dplyr::n(),
        mean_gene_significance = mean(gene_significance),
        se_gene_significance = stats::sd(gene_significance) / sqrt(n),
        .groups = "drop"
      ) |>
      arrange(desc(mean_gene_significance))

    module_stats$module <- factor(module_stats$module, levels = module_stats$module)
    plot_df$module <- factor(plot_df$module, levels = levels(module_stats$module))
    module_p <- if (length(unique(plot_df$module)) > 1) {
      stats::anova(stats::lm(gene_significance ~ module, data = plot_df))[["Pr(>F)"]][[1]]
    } else {
      NA_real_
    }
    p_label <- if (is.finite(module_p)) {
      paste0("ANOVA p = ", format(module_p, digits = 3, scientific = TRUE))
    } else {
      "ANOVA p = NA"
    }

    write.csv(
      module_stats,
      file.path(out_dir, paste0("gene_significance_across_modules_", safe_filename(trait_name), ".csv")),
      row.names = FALSE
    )

    p <- ggplot(module_stats, aes(x = module, y = mean_gene_significance, fill = as.character(module))) +
      geom_col(color = "grey25", linewidth = 0.25, width = 0.72) +
      geom_errorbar(
        aes(
          ymin = pmax(0, mean_gene_significance - se_gene_significance),
          ymax = mean_gene_significance + se_gene_significance
        ),
        width = 0.18,
        linewidth = 0.35
      ) +
      scale_fill_identity() +
      labs(
        title = paste0("Gene significance across modules: ", trait_name),
        subtitle = p_label,
        x = "Module",
        y = "Mean absolute gene significance"
      ) +
      theme_classic(base_size = 12) +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none",
        plot.title = element_text(face = "bold")
      )

    ggsave(
      file.path(out_dir, paste0("gene_significance_across_modules_", safe_filename(trait_name), ".png")),
      p,
      width = 8,
      height = 5,
      dpi = 300
    )
    ggsave(
      file.path(out_dir, paste0("gene_significance_across_modules_", safe_filename(trait_name), ".pdf")),
      p,
      width = 8,
      height = 5,
      useDingbats = FALSE
    )
  }
}
png(file.path(out_dir, "module_dendrogram.png"), width = 4800, height = 2200, res = 300)
plot_module_dendrogram()
dev.off()
pdf(file.path(out_dir, "module_dendrogram.pdf"), width = 22, height = 10, useDingbats = FALSE)
plot_module_dendrogram()
dev.off()

# saving final analysis object and summary
saveRDS(
  list(
    dat_expr = dat_expr,
    metacell_meta = meta,
    module_colors = module_colors,
    module_eigengenes = MEs,
    module_assignments = module_df,
    hubs = hub_df,
    network = net,
    soft_power = soft_power,
    source = obj$source
  ),
  file.path(out_dir, "wgcna_modules.rds")
)
writeLines(
  c(
    "# WGCNA module analysis",
    "",
    paste0("- Input metacells: `", input_path, "`"),
    paste0("- Metacells used: ", nrow(dat_expr)),
    paste0("- Proteins used: ", ncol(dat_expr)),
    paste0("- Network type: ", network_type),
    paste0("- TOM type: ", tom_type),
    paste0("- Correlation type: ", cor_type),
    paste0("- Network-stage protein filter: finite in at least ", min_metacell_presence * 100, "% of metacells and non-zero variance."),
    paste0("- Soft power: ", soft_power),
    paste0("- Minimum module size: ", min_module_size),
    paste0("- Modules detected, excluding grey: ", length(setdiff(unique(module_colors), "grey"))),
    "",
    "Metacells improve correlation stability but are not independent biological replicates."
  ),
  file.path(out_dir, "wgcna_summary.md")
)
message("Saved WGCNA outputs: ", out_dir)
