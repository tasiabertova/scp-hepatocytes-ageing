# scoring curated and reactome gene sets in single cells with AUCell
# scoring code by Maxwell Horton (Sidoli Laboratory, Albert Einstein College of Medicine)
#
# usage, from the analysis folder:
#   Rscript aucell/score_curated_and_reactome.R
#
# required input:
#   data/scp_object.rds
#   gene_sets/curated_gene_sets.csv
#
# results are written to analysis_outputs/aucell/curated and analysis_outputs/aucell/reactome

# loading packages
suppressPackageStartupMessages({
  library(AUCell)
  library(QFeatures)
  library(SummarizedExperiment)
  library(tidyr)
  library(dplyr)
  library(readr)
  library(tibble)
  library(stringr)
})


# ---- settings ----------------------------------------------------------------

# setting the input object and assay
object_file <- file.path("data", "scp_object.rds")
assay_name <- "proteins_modeled_LC_TMT_med_clean"
gene_set_file <- file.path("gene_sets", "curated_gene_sets.csv")

# setting output paths
aucell_dir <- file.path("analysis_outputs", "aucell")
out_dir <- file.path(aucell_dir, "curated")
reactome_out_dir <- file.path(aucell_dir, "reactome")
long_marker_file <- file.path(out_dir, "curated_gene_sets_long.csv")

# setting the accepted numbers of measured proteins per gene set
min_set_size <- 3L
max_set_size <- 300L
reactome_min_set_size <- 8L
reactome_max_set_size <- 300L


# ---- helper functions --------------------------------------------------------

# collapsing proteins to genes and placing missing values at the bottom of the ranking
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
  expr_gene <- expr_sum / counts

  finite_values <- expr_gene[is.finite(expr_gene)]
  if (length(finite_values) > 0) {
    expr_gene[!is.finite(expr_gene)] <- min(finite_values, na.rm = TRUE) - 1
  }

  expr_gene
}


# ---- analysis ----------------------------------------------------------------

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(object_file), file.exists(gene_set_file))

# converting the wide gene-set table to long format
long <- read_csv(gene_set_file, show_col_types = FALSE) |>
  pivot_longer(cols = -pathway, names_to = "gene_column", values_to = "gene_symbol") |>
  select(pathway, gene_symbol) |>
  mutate(
    pathway = str_squish(as.character(pathway)),
    gene_symbol = str_squish(as.character(gene_symbol))
  ) |>
  filter(!is.na(pathway), pathway != "", !is.na(gene_symbol), gene_symbol != "") |>
  distinct()
write_csv(long, long_marker_file)

# loading the modelled protein assay
obj <- readRDS(object_file)
stopifnot(assay_name %in% names(obj))
se <- obj[[assay_name]]
expr_gene <- build_gene_matrix(se)
markers <- read_csv(long_marker_file, show_col_types = FALSE) |>
  transmute(
    pathway = str_squish(as.character(pathway)),
    gene_symbol_original = str_squish(as.character(gene_symbol))
  ) |>
  filter(!is.na(pathway), pathway != "", !is.na(gene_symbol_original), gene_symbol_original != "") |>
  distinct()

# matching gene symbols exactly first, then ignoring case
available_genes <- rownames(expr_gene)
upper_to_available <- setNames(available_genes, toupper(available_genes))
markers <- markers |>
  mutate(
    gene_symbol = case_when(
      gene_symbol_original %in% available_genes ~ gene_symbol_original,
      toupper(gene_symbol_original) %in% names(upper_to_available) ~ upper_to_available[toupper(gene_symbol_original)],
      TRUE ~ NA_character_
    ),
    matched = !is.na(gene_symbol)
  )
match_summary <- markers |>
  group_by(pathway) |>
  summarize(
    n_genes_in_file = n_distinct(gene_symbol_original),
    n_genes_matched = n_distinct(gene_symbol[matched]),
    .groups = "drop"
  ) |>
  mutate(kept_for_aucell = n_genes_matched >= min_set_size & n_genes_matched <= max_set_size) |>
  arrange(pathway)
write_csv(match_summary, file.path(out_dir, "gene_set_match_summary.csv"))
gene_sets <- markers |>
  filter(matched) |>
  distinct(pathway, gene_symbol) |>
  group_by(pathway) |>
  summarize(genes = list(unique(gene_symbol)), .groups = "drop") |>
  mutate(n_genes = lengths(genes)) |>
  filter(n_genes >= min_set_size, n_genes <= max_set_size)
if (nrow(gene_sets) == 0) {
  stop("No curated pathways passed gene matching and size filters. Check gene_set_match_summary.csv in the output folder.")
}
gene_sets_list <- setNames(gene_sets$genes, gene_sets$pathway)

# ranking proteins within each cell
message("Building AUCell rankings...")
rankings <- AUCell_buildRankings(expr_gene, plotStats = FALSE, verbose = FALSE)
aucMaxRank <- min(500L, max(100L, floor(0.10 * nrow(expr_gene))))
message("Calculating AUCell scores for curated pathways...")
auc_obj <- AUCell_calcAUC(gene_sets_list, rankings, aucMaxRank = aucMaxRank)
auc_mat <- as.matrix(getAUC(auc_obj))
saveRDS(
  list(
    auc_mat = auc_mat,
    gene_sets = gene_sets_list,
    match_summary = match_summary,
    assay_name = assay_name,
    object_path = object_file,
    aucMaxRank = aucMaxRank
  ),
  file.path(out_dir, "curated_aucell_scores.rds")
)

# preparing cell metadata
meta <- as.data.frame(colData(obj)) |>
  rownames_to_column("cell_id")
if (!"sampleType" %in% colnames(meta)) meta$sampleType <- NA_character_
if (!"ploidy_class" %in% colnames(meta)) meta$ploidy_class <- NA_character_
if (!"diameter" %in% colnames(meta)) meta$diameter <- NA_real_
if (!"zonation_bin_anchor" %in% colnames(meta)) meta$zonation_bin_anchor <- NA_integer_
meta <- meta |>
  mutate(
    cell_id = as.character(cell_id),
    condition = as.character(condition),
    sampleType = as.character(sampleType),
    mouse_id = sampleType,
    zonation_bin_anchor = suppressWarnings(as.integer(as.character(zonation_bin_anchor))),
    diameter = suppressWarnings(as.numeric(diameter)),
    ploidy_class = as.character(ploidy_class),
    zone_edge = case_when(
      zonation_bin_anchor %in% c(1L, 2L) ~ "PC",
      zonation_bin_anchor %in% c(7L, 8L) ~ "PP",
      TRUE ~ NA_character_
    )
  ) |>
  filter(cell_id %in% colnames(auc_mat), condition %in% c("young", "old")) |>
  distinct(cell_id, .keep_all = TRUE)

# saving scores with cell metadata
auc_long <- as.data.frame(t(auc_mat)) |>
  rownames_to_column("cell_id") |>
  pivot_longer(
    cols = -cell_id,
    names_to = "pathway",
    values_to = "auc"
  ) |>
  left_join(meta, by = "cell_id") |>
  filter(!is.na(condition))
write_csv(auc_long, file.path(out_dir, "curated_aucell_cell_scores_long.csv"))
dir.create(reactome_out_dir, recursive = TRUE, showWarnings = FALSE)
reactome_t2g <- msigdbr::msigdbr(
  species = "Mus musculus",
  collection = "C2",
  subcollection = "CP:REACTOME"
) |>
  transmute(
    pathway = gs_name,
    gene_symbol = gene_symbol
  ) |>
  distinct()
reactome_gene_sets <- split(reactome_t2g$gene_symbol, reactome_t2g$pathway)
reactome_gene_sets <- lapply(
  reactome_gene_sets,
  function(gs) intersect(unique(gs), rownames(expr_gene))
)
reactome_set_size <- vapply(reactome_gene_sets, length, integer(1))
reactome_keep <- reactome_set_size >= reactome_min_set_size & reactome_set_size <= reactome_max_set_size
reactome_gene_sets <- reactome_gene_sets[reactome_keep]
reactome_set_size <- reactome_set_size[reactome_keep]
if (length(reactome_gene_sets) == 0) {
  stop("No Reactome gene sets passed detected-size filters.")
}
write_csv(
  tibble(
    pathway = names(reactome_set_size),
    n_detected = as.integer(reactome_set_size),
    min_set_size = reactome_min_set_size,
    max_set_size = reactome_max_set_size
  ),
  file.path(reactome_out_dir, "reactome_gene_set_manifest.csv")
)
message("Calculating AUCell scores for Reactome gene sets...")
reactome_auc_obj <- AUCell_calcAUC(reactome_gene_sets, rankings, aucMaxRank = aucMaxRank)
reactome_auc_mat <- as.matrix(getAUC(reactome_auc_obj))
saveRDS(
  list(
    auc_mat = reactome_auc_mat,
    gene_sets = reactome_gene_sets,
    assay_name = assay_name,
    object_path = object_file,
    aucMaxRank = aucMaxRank,
    min_set_size = reactome_min_set_size,
    max_set_size = reactome_max_set_size
  ),
  file.path(reactome_out_dir, "reactome_aucell_scores.rds")
)
reactome_auc_long <- as.data.frame(t(reactome_auc_mat)) |>
  rownames_to_column("cell_id") |>
  pivot_longer(
    cols = -cell_id,
    names_to = "pathway",
    values_to = "auc"
  ) |>
  left_join(meta, by = "cell_id") |>
  filter(!is.na(condition))
write_csv(
  reactome_auc_long,
  file.path(reactome_out_dir, "reactome_aucell_cell_scores_long.csv")
)
