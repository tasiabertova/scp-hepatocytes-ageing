# inferring regulator activities from collectri TF-target regulons
#
# usage, from the analysis folder:
#   Rscript regulons/collectri_viper_activity.R
#
# required input:
#   data/scp_object.rds
#   analysis_outputs/comparisons/comparison_specs.csv, created by define_comparisons.R
#   data/collectri_network_mouse.csv (retrieved and saved if absent)
#
# results are written to analysis_outputs/regulons

# loading packages
suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(ggplot2)
  library(SummarizedExperiment)
})
if (!requireNamespace("decoupleR", quietly = TRUE)) {
  stop("Missing package: decoupleR. Install it before running this script.", call. = FALSE)
}
if (!requireNamespace("viper", quietly = TRUE)) {
  stop("Missing package: viper. Install it before running this script.", call. = FALSE)
}


# ---- settings ----------------------------------------------------------------

# setting the input object and assay
object_path <- file.path("data", "scp_object.rds")
assay_name <- "proteins_modeled_LC_TMT_med_clean"

# setting input and output paths
specs_path <- file.path("analysis_outputs", "comparisons", "comparison_specs.csv")
collectri_cache_path <- file.path("data", "collectri_network_mouse.csv")
regulon_dir <- file.path("analysis_outputs", "regulons")

# setting the regulon filters
minsize <- 10L
min_observed_targets <- 30L

# setting the number of regulators shown in each figure
plot_top_n <- 7L


# ---- helper functions --------------------------------------------------------

# collapsing protein rows to gene-level values
build_gene_matrix <- function(
  se,
  gene_col_priority = c(
    "Leading.razor.protein", "protein", "ProteinID", "Protein.IDs",
    "Gene", "gene", "gene_symbol", "SYMBOL", "symbol"
  )
) {
  expr <- as.matrix(SummarizedExperiment::assay(se))
  storage.mode(expr) <- "double"

  rd <- as.data.frame(SummarizedExperiment::rowData(se), stringsAsFactors = FALSE)
  gene_col <- gene_col_priority[gene_col_priority %in% colnames(rd)][1]
  if (is.na(gene_col)) {
    genes <- rownames(expr)
  } else {
    genes <- as.character(rd[[gene_col]])
    missing_gene <- is.na(genes) | genes == ""
    genes[missing_gene] <- rownames(expr)[missing_gene]
  }

  keep <- !is.na(genes) & genes != ""
  expr <- expr[keep, , drop = FALSE]
  genes <- genes[keep]
  expr[!is.finite(expr)] <- NA_real_

  expr_zero <- expr
  expr_zero[is.na(expr_zero)] <- 0
  expr_sum <- rowsum(expr_zero, group = genes, reorder = FALSE)
  counts <- rowsum((!is.na(expr)) * 1, group = genes, reorder = FALSE)
  counts[counts == 0] <- NA_real_
  expr_gene <- expr_sum / counts

  finite_rows <- rowSums(is.finite(expr_gene)) > 0
  expr_gene[finite_rows, , drop = FALSE]
}

# preparing cell metadata for comparison specs
prepare_metadata <- function(obj, cells) {
  meta <- as.data.frame(SummarizedExperiment::colData(obj), stringsAsFactors = FALSE) |>
    tibble::rownames_to_column("cell_id")

  if (!"sampleType" %in% colnames(meta)) meta$sampleType <- NA_character_
  if (!"condition" %in% colnames(meta)) {
    meta$condition <- ifelse(grepl("^old", meta$sampleType), "old", ifelse(grepl("^young", meta$sampleType), "young", NA))
  }
  if (!"ploidy_class" %in% colnames(meta)) meta$ploidy_class <- NA_character_
  if (!"zonation_bin_anchor" %in% colnames(meta)) meta$zonation_bin_anchor <- NA_integer_
  if (!"diameter" %in% colnames(meta)) meta$diameter <- NA_real_

  meta <- meta |>
    mutate(
      sampleType = as.character(sampleType),
      condition = as.character(condition),
      mouse_id = as.character(sampleType),
      zonation_bin_anchor = suppressWarnings(as.integer(as.character(zonation_bin_anchor))),
      ploidy_class = as.character(ploidy_class),
      diameter = suppressWarnings(as.numeric(diameter))
    ) |>
    filter(condition %in% c("young", "old"), cell_id %in% cells) |>
    distinct(cell_id, .keep_all = TRUE) |>
    mutate(
      zone_edge = case_when(
        zonation_bin_anchor %in% c(1L, 2L) ~ "PC",
        zonation_bin_anchor %in% c(7L, 8L) ~ "PP",
        zonation_bin_anchor %in% 3L:6L ~ "transition",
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

  meta <- meta[match(cells, meta$cell_id), , drop = FALSE]
  if (!identical(meta$cell_id, cells)) {
    stop("Could not align object metadata to expression matrix columns.", call. = FALSE)
  }
  meta
}

# imputing missing values before running decoupleR
make_decoupler_matrix <- function(expr_gene, out_dir) {
  mat <- as.matrix(expr_gene)
  storage.mode(mat) <- "double"
  mat[!is.finite(mat)] <- NA_real_

  missing_before <- sum(is.na(mat))
  total_values <- length(mat)
  row_finite <- rowSums(!is.na(mat))
  keep <- row_finite > 0
  dropped <- sum(!keep)
  mat <- mat[keep, , drop = FALSE]

  row_medians <- apply(mat, 1, stats::median, na.rm = TRUE)
  keep_median <- is.finite(row_medians)
  dropped_no_median <- sum(!keep_median)
  mat <- mat[keep_median, , drop = FALSE]
  row_medians <- row_medians[keep_median]

  if (anyNA(mat)) {
    na_idx <- which(is.na(mat), arr.ind = TRUE)
    mat[na_idx] <- row_medians[na_idx[, "row"]]
  }
  if (any(!is.finite(mat))) {
    stop("Internal error: decoupleR matrix still contains NA/Inf after median imputation.", call. = FALSE)
  }

  diag <- tibble(
    metric = c(
      "n_genes_input",
      "n_cells",
      "n_values_input",
      "n_missing_or_nonfinite_input",
      "fraction_missing_or_nonfinite_input",
      "n_genes_dropped_all_missing",
      "n_genes_dropped_nonfinite_median",
      "n_genes_output",
      "imputation_method"
    ),
    value = c(
      as.character(nrow(expr_gene)),
      as.character(ncol(expr_gene)),
      as.character(total_values),
      as.character(missing_before),
      as.character(missing_before / total_values),
      as.character(dropped),
      as.character(dropped_no_median),
      as.character(nrow(mat)),
      "per-gene median across aligned cells"
    )
  )
  write.csv(diag, file.path(out_dir, "viper_matrix_missingness_diagnostics.csv"), row.names = FALSE)

  mat
}

# applying comparison-specific metadata filters
apply_filters <- function(df, spec_row) {
  filtered_meta <- df
  if (spec_row$subset_condition != "all") filtered_meta <- filtered_meta |> filter(condition == spec_row$subset_condition)
  if (spec_row$subset_zone_bin != "all") filtered_meta <- filtered_meta |> filter(as.character(zonation_bin_anchor) == spec_row$subset_zone_bin)
  if (spec_row$subset_zone_edge != "all") filtered_meta <- filtered_meta |> filter(zone_edge == spec_row$subset_zone_edge)
  if (spec_row$subset_ploidy != "all") filtered_meta <- filtered_meta |> filter(ploidy_class == spec_row$subset_ploidy)
  if (spec_row$subset_size_bin != "all") filtered_meta <- filtered_meta |> filter(size_bin == spec_row$subset_size_bin)
  filtered_meta
}

# testing group differences in regulator activity
brown_forsythe_p <- function(values, groups) {
  ok <- is.finite(values) & !is.na(groups)
  values <- values[ok]
  groups <- as.factor(groups[ok])
  if (length(unique(groups)) < 2 || any(table(groups) < 2)) return(NA_real_)
  z <- abs(values - ave(values, groups, FUN = function(x) median(x, na.rm = TRUE)))
  an <- anova(lm(z ~ groups))
  as.numeric(an$`Pr(>F)`[1])
}

# calculating a welch t-test p-value
ttest_p <- function(values, groups) {
  ok <- is.finite(values) & !is.na(groups)
  values <- values[ok]
  groups <- as.factor(groups[ok])
  if (length(unique(groups)) != 2 || any(table(groups) < 2)) return(NA_real_)
  suppressWarnings(stats::t.test(values ~ groups)$p.value)
}

# calculating a wilcoxon rank-sum p-value
wilcoxon_p <- function(values, groups) {
  ok <- is.finite(values) & !is.na(groups)
  values <- values[ok]
  groups <- as.factor(groups[ok])
  if (length(unique(groups)) != 2 || any(table(groups) < 2)) return(NA_real_)
  suppressWarnings(stats::wilcox.test(values ~ groups, exact = FALSE)$p.value)
}

# calculating a kolmogorov-smirnov p-value
ks_p <- function(values, groups) {
  ok <- is.finite(values) & !is.na(groups)
  values <- values[ok]
  groups <- as.factor(groups[ok])
  if (length(unique(groups)) != 2) return(NA_real_)
  g1 <- values[groups == levels(groups)[1]]
  g2 <- values[groups == levels(groups)[2]]
  if (length(g1) < 2 || length(g2) < 2) return(NA_real_)
  suppressWarnings(stats::ks.test(g1, g2)$p.value)
}

# reshaping decoupler output to a regulator-by-cell matrix
score_to_matrix <- function(activity_tbl) {
  activity_tbl |>
    select(source, condition, score) |>
    tidyr::pivot_wider(id_cols = source, names_from = condition, values_from = score) |>
    tibble::column_to_rownames("source") |>
    as.matrix()
}

# choosing columns from collectri tables
pick_column <- function(tbl, choices, label, required = TRUE) {
  hit <- choices[choices %in% colnames(tbl)][1]
  if (is.na(hit)) {
    if (!required) return(NA_character_)
    stop(
      "CollecTRI network is missing a ", label, " column. Available columns: ",
      paste(colnames(tbl), collapse = ", "),
      call. = FALSE
    )
  }
  hit
}

# filling missing labels from fallback values
coalesce_character <- function(primary, fallback) {
  primary <- as.character(primary)
  fallback <- as.character(fallback)
  missing_primary <- is.na(primary) | primary == ""
  primary[missing_primary] <- fallback[missing_primary]
  primary
}

# checking whether labels look like uniprot accessions
looks_like_uniprot_accession <- function(x) {
  x <- as.character(x)
  grepl("^[OPQ][0-9][A-Z0-9]{3}[0-9]$", x) |
    grepl("^[A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9]$", x)
}

# normalising collectri network columns
normalize_collectri <- function(tbl) {
  tbl <- as_tibble(tbl)
  source_col <- pick_column(tbl, c("source", "tf", "transcription_factor", "regulator"), "source/regulator")
  source_symbol_col <- pick_column(tbl, c("source_genesymbol", "source_symbol", "tf_symbol"), "source symbol", required = FALSE)
  target_col <- pick_column(
    tbl,
    c("target", "target_uniprot", "target_protein", "target_genesymbol", "gene", "target_gene", "genesymbol"),
    "target"
  )

  source_values <- as.character(tbl[[source_col]])
  if (!is.na(source_symbol_col)) {
    source_values <- coalesce_character(tbl[[source_symbol_col]], source_values)
  }

  network <- tibble(
    source = source_values,
    target = as.character(tbl[[target_col]])
  )

  if (all(c("is_stimulation", "is_inhibition") %in% colnames(tbl))) {
    stim <- suppressWarnings(as.numeric(tbl$is_stimulation))
    inhib <- suppressWarnings(as.numeric(tbl$is_inhibition))
    network$mor <- dplyr::case_when(
      is.finite(stim) & stim == 1 ~ 1,
      is.finite(inhib) & inhib == 1 ~ -1,
      TRUE ~ NA_real_
    )
  } else {
    mor_col <- pick_column(tbl, c("mor", "weight", "sign", "is_stimulation"), "mode-of-regulation")
    network$mor <- tbl[[mor_col]]
    if (is.logical(network$mor)) {
      network$mor <- ifelse(network$mor, 1, -1)
    }
    network$mor <- suppressWarnings(as.numeric(network$mor))
  }

  if ("resource_origin" %in% colnames(tbl)) {
    network$resource_origin <- as.character(tbl$resource_origin)
  } else {
    network$resource_origin <- NA_character_
  }

  network |>
    filter(!is.na(source), source != "", !is.na(target), target != "", is.finite(mor), mor != 0) |>
    distinct(source, target, .keep_all = TRUE)
}

# reading collectri from the static omnipath export
read_static_collectri_direct <- function(organism = 10090L) {
  urls <- c(
    paste0("http://no-tls.static.omnipathdb.org/resources/interactions_collectri_", organism, ".tsv.gz")
  )

  indexed_url <- tryCatch(
    {
      static_tbls <- OmnipathR::static_tables()
      hit <- static_tbls |>
        filter(
          query == "interactions",
          tolower(resource) == "collectri",
          as.character(.data$organism) == as.character(organism)
        )
      if (nrow(hit) == 0) NA_character_ else hit$url[[1]]
    },
    error = function(e) NA_character_
  )
  urls <- unique(c(urls, indexed_url))
  urls <- urls[!is.na(urls) & nzchar(urls)]

  errors <- character()
  for (u in urls) {
    tbl <- tryCatch(
      {
        download_file <- tempfile(fileext = ".tsv.gz")
        on.exit(unlink(download_file), add = TRUE)
        utils::download.file(u, destfile = download_file, mode = "wb", quiet = TRUE)
        download_connection <- gzfile(download_file, open = "rt")
        on.exit(close(download_connection), add = TRUE)
        utils::read.delim(
          download_connection,
          sep = "\t",
          header = TRUE,
          quote = "",
          comment.char = "",
          check.names = FALSE,
          stringsAsFactors = FALSE
        )
      },
      error = function(e) {
        errors <<- c(errors, paste0(u, ": ", conditionMessage(e)))
        NULL
      }
    )
    if (!is.null(tbl) && nrow(tbl) > 0) return(tbl)
  }

  stop(
    "could not directly read static CollecTRI TSV. Tried:\n",
    paste(errors, collapse = "\n"),
    call. = FALSE
  )
}

# fetching collectri from available sources
fetch_collectri <- function() {
  attempts <- list(
    list(label = "direct read of OmniPath static CollecTRI TSV for mouse", fun = function() {
      read_static_collectri_direct(organism = 10090L)
    }),
    list(label = "OmnipathR::static_table(query = 'interactions', resource = 'collectri', organism = 10090)", fun = function() {
      OmnipathR::static_table(query = "interactions", resource = "collectri", organism = 10090)
    }),
    list(label = "decoupleR::get_collectri(organism = 'mouse')", fun = function() {
      decoupleR::get_collectri(organism = "mouse")
    }),
    list(label = "decoupleR::get_collectri(organism = 'mouse', split_complexes = FALSE)", fun = function() {
      decoupleR::get_collectri(organism = "mouse", split_complexes = FALSE)
    }),
    list(label = "OmnipathR::collectri(organism = 10090)", fun = function() {
      OmnipathR::collectri(organism = 10090)
    })
  )

  errors <- character()
  for (attempt in attempts) {
    message("Trying CollecTRI fetch: ", attempt$label)
    fetch_error <- tryCatch(
      {
        net <- attempt$fun()
        net <- normalize_collectri(net) |>
          mutate(resource_origin = attempt$label)
        if (nrow(net) == 0) stop("returned no signed TF-target edges after column formatting", call. = FALSE)
        message("Fetched CollecTRI network with ", nrow(net), " signed edges.")
        return(net)
      },
      error = function(e) conditionMessage(e)
    )
    errors <- c(errors, paste0("- ", attempt$label, ": ", fetch_error))
  }

  stop(
    "Could not fetch a mouse CollecTRI network with signed TF-target edges.\n",
    paste(errors, collapse = "\n"), "\n",
    "Rerun when OmniPath is reachable, or save a CollecTRI table as the file set in collectri_cache_path.",
    call. = FALSE
  )
}

# loading the collectri network
get_collectri_network <- function(cache_path) {
  if (file.exists(cache_path)) {
    message("Using cached CollecTRI network: ", cache_path)
    cached <- normalize_collectri(read.csv(cache_path, stringsAsFactors = FALSE))
    source_accession_fraction <- mean(looks_like_uniprot_accession(cached$source))
    if (is.finite(source_accession_fraction) && source_accession_fraction < 0.5) {
      cached$resource_origin[is.na(cached$resource_origin) | cached$resource_origin == ""] <- "cached_collectri_network"
      return(cached)
    }
    message("Cached CollecTRI source labels are mostly accessions; refreshing network to recover TF symbols.")
  }

  if (!requireNamespace("OmnipathR", quietly = TRUE)) {
    stop(
      "CollecTRI cache not found and OmnipathR is not installed. ",
      "Install OmnipathR or save a CollecTRI table as the file set in collectri_cache_path.",
      call. = FALSE
    )
  }

  message("Fetching mouse CollecTRI network through decoupleR/OmniPath...")
  fetch_collectri()
}

# plotting top regulator shifts
plot_summary_dot <- function(res, out_png, comparison_id, contrast_label, plot_title, top_n = 7L, q_col = "ttest_q", q_label = "q", q_cutoff = 0.05) {
  contrast_groups <- strsplit(contrast_label, " - ", fixed = TRUE)[[1]]
  x_label <- if (length(contrast_groups) == 2L) {
    paste0(
      "Mean TF activity shift (negative = higher in ", contrast_groups[[2]],
      "; positive = higher in ", contrast_groups[[1]], ")"
    )
  } else {
    paste0("Mean TF activity shift (", contrast_label, ")")
  }
  n_tested <- nrow(res)
  q_values <- res[[q_col]]
  n_significant <- sum(is.finite(q_values) & q_values <= q_cutoff)
  d <- res |>
    filter(is.finite(delta_mean_score), is.finite(.data[[q_col]]), .data[[q_col]] <= q_cutoff) |>
    mutate(direction = ifelse(delta_mean_score >= 0, "higher_group2", "higher_group1")) |>
    group_by(direction) |>
    arrange(.data[[q_col]], desc(abs(delta_mean_score)), .by_group = TRUE) |>
    slice_head(n = top_n) |>
    ungroup() |>
    arrange(desc(delta_mean_score)) |>
    mutate(
      regulator_label = factor(source, levels = source),
      neglog10_q = ifelse(is.finite(.data[[q_col]]) & .data[[q_col]] > 0, -log10(.data[[q_col]]), NA_real_)
    )
  if (nrow(d) == 0) return(invisible(NULL))

  target_range <- range(d$n_targets_observed, na.rm = TRUE)

  target_breaks <- c(
    ceiling(target_range[1] / 10) * 10,
    ceiling(mean(target_range) / 10) * 10,
    floor(target_range[2] / 10) * 10
  )

  target_breaks <- unique(target_breaks)

  p <- ggplot(d, aes(x = delta_mean_score, y = regulator_label)) +
    geom_vline(xintercept = 0, linetype = "dotted", linewidth = 0.45, color = "grey45") +
    geom_point(aes(size = n_targets_observed, fill = neglog10_q), shape = 21, color = "black", stroke = 0.2) +
    scale_fill_viridis_c(name = paste0("-log10 q"), direction = -1, begin = 0.1, end = 0.85, option = "mako", na.value = "grey85") +
    scale_size_area(
      name = "Observed targets",
      max_size = 8.5,
      breaks = target_breaks,
      labels = scales::label_number(accuracy = 1)
    ) +
    labs(
      title = plot_title,
      subtitle = paste0("Top significant regulators (", q_label, " <= ", q_cutoff, ")"),
      x = x_label,
      y = NULL
    ) +
    theme_classic(base_size = 11) +
    theme(
      panel.grid.major.y = element_line(color = "grey85", linewidth = 0.25, linetype="dashed"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(fill = NA, color = "black", linewidth = 0.6),
      plot.title = element_text(face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size=12, hjust=0.5),
      axis.text.y = element_text(size = 10, face="bold"),
      axis.text.x = element_text(size = 10),
      axis.title.x = element_text(margin = margin(t = 10))
    )

  dir.create(dirname(out_png), recursive = TRUE, showWarnings = FALSE)
  height <- max(5.5, min(14, 0.18 * nrow(d) + 1.5))
  ggsave(out_png, p, width = 8.2, height = height, dpi = 300, bg = "white")
}


# ---- analysis ----------------------------------------------------------------


# running the main analysis
# creating output folders
for (folder in c("inputs", "activity_scores", "results", "figures", "summaries")) {
  dir.create(file.path(regulon_dir, folder), recursive = TRUE, showWarnings = FALSE)
}
if (!file.exists(object_path)) stop("Input object not found: ", object_path, call. = FALSE)
if (!file.exists(specs_path)) {
  stop(
    "Missing comparison specs: ", specs_path,
    ". Run define_comparisons.R first.",
    call. = FALSE
  )
}

# building the activity input matrix
obj <- readRDS(object_path)
if (!assay_name %in% names(obj)) stop("Assay missing in object: ", assay_name, call. = FALSE)
se <- obj[[assay_name]]
expr_gene <- build_gene_matrix(se)
meta <- prepare_metadata(obj, colnames(expr_gene))
expr_gene <- expr_gene[, meta$cell_id, drop = FALSE]
expr_decouple <- make_decoupler_matrix(expr_gene, file.path(regulon_dir, "inputs"))
write.csv(meta, file.path(regulon_dir, "activity_scores", "cell_metadata_aligned.csv"), row.names = FALSE)

# checking regulon overlap with observed proteins
message("Loading mouse CollecTRI network...")
collectri <- get_collectri_network(collectri_cache_path)
collectri_resource_origin <- paste(sort(unique(collectri$resource_origin)), collapse = ";")
network_overlap <- collectri |>
  mutate(in_matrix = target %in% rownames(expr_decouple)) |>
  group_by(source) |>
  summarize(
    resource_origin = paste(sort(unique(resource_origin)), collapse = ";"),
    n_targets_total = n_distinct(target),
    n_targets_observed = n_distinct(target[in_matrix]),
    observed_fraction = n_targets_observed / n_targets_total,
    .groups = "drop"
  ) |>
  arrange(desc(n_targets_observed), source)
write.csv(network_overlap, file.path(regulon_dir, "inputs", "collectri_network_overlap.csv"), row.names = FALSE)
write.csv(collectri, collectri_cache_path, row.names = FALSE)
if (all(network_overlap$n_targets_observed < minsize)) {
  stop("No CollecTRI regulator has enough observed targets for minsize=", minsize, ".", call. = FALSE)
}
regulators_keep <- network_overlap |>
  filter(n_targets_observed >= min_observed_targets) |>
  pull(source)
if (length(regulators_keep) == 0) {
  stop(
    "No CollecTRI regulator passed min_observed_targets = ",
    min_observed_targets,
    ". Lower the threshold or inspect analysis_outputs/regulons/inputs/collectri_network_overlap.csv.",
    call. = FALSE
  )
}
collectri <- collectri |>
  filter(source %in% regulators_keep)
network_overlap <- network_overlap |>
  filter(source %in% regulators_keep)
write.csv(network_overlap, file.path(regulon_dir, "inputs", "collectri_network_overlap_filtered.csv"), row.names = FALSE)
write.csv(collectri, file.path(regulon_dir, "inputs", "collectri_network_mouse_filtered.csv"), row.names = FALSE)
message(
  "Keeping ", length(regulators_keep), " CollecTRI regulators with at least ",
  min_observed_targets, " observed targets: ", paste(regulators_keep, collapse = ", ")
)

# scoring cells with viper
message("Running VIPER regulator activity inference...")
acts <- decoupleR::run_viper(
  mat = expr_decouple,
  network = collectri,
  .source = "source",
  .target = "target",
  .mor = "mor",
  minsize = minsize,
  verbose = FALSE
)
acts <- as_tibble(acts)
if (!"p_value" %in% colnames(acts)) acts$p_value <- NA_real_
if (!"statistic" %in% colnames(acts)) acts$statistic <- "viper"
acts <- acts |>
  mutate(
    statistic = as.character(statistic),
    source = as.character(source),
    condition = as.character(condition),
    score = as.numeric(score),
    p_value = suppressWarnings(as.numeric(p_value))
  )
activity_mat <- score_to_matrix(acts)
activity_mat <- activity_mat[, meta$cell_id, drop = FALSE]
saveRDS(
  list(
    activity_mat = activity_mat,
    activity_long = acts,
    network = collectri,
    network_overlap = network_overlap,
    method = "viper",
    resource = "CollecTRI_mouse",
    resource_origin = collectri_resource_origin,
    assay = assay_name,
    object_path = object_path,
    minsize = minsize,
    min_observed_targets = min_observed_targets
  ),
  file.path(regulon_dir, "activity_scores", "collectri_viper_scores.rds")
)

# selecting ready comparisons
specs <- read.csv(specs_path, stringsAsFactors = FALSE) |>
  filter(ready)
if (nrow(specs) == 0) stop("No ready comparisons selected for VIPER.", call. = FALSE)
run_records <- list()

# comparing regulator activities between groups
for (i in seq_len(nrow(specs))) {
  sp <- specs[i, , drop = FALSE]
  cmp_id <- sp$comparison_id[[1]]
  group_var <- sp$group_var[[1]]
  g1 <- sp$group1[[1]]
  g2 <- sp$group2[[1]]

  dsub <- apply_filters(meta, sp) |>
    filter(.data[[group_var]] %in% c(g1, g2)) |>
    mutate(group = factor(.data[[group_var]], levels = c(g1, g2)))
  if (nrow(dsub) == 0) next

  idx <- match(dsub$cell_id, colnames(activity_mat))
  act_sub <- activity_mat[, idx, drop = FALSE]

  gcounts <- table(dsub$group)
  if (!all(c(g1, g2) %in% names(gcounts))) next

  i1 <- which(dsub$group == g1)
  i2 <- which(dsub$group == g2)

  res <- lapply(seq_len(nrow(act_sub)), function(j) {
    v <- as.numeric(act_sub[j, ])
    v1 <- v[i1]
    v2 <- v[i2]
    m1 <- mean(v1, na.rm = TRUE)
    m2 <- mean(v2, na.rm = TRUE)
    med1 <- median(v1, na.rm = TRUE)
    med2 <- median(v2, na.rm = TRUE)
    var1 <- stats::var(v1, na.rm = TRUE)
    var2 <- stats::var(v2, na.rm = TRUE)
    vr <- ifelse(
      is.finite(var1) && var1 > 0,
      var2 / var1,
      NA_real_
    )
    source_id <- rownames(act_sub)[j]
    data.frame(
      source = source_id,
      mean_group1 = m1,
      mean_group2 = m2,
      delta_mean_score = m2 - m1,
      median_group1 = med1,
      median_group2 = med2,
      delta_median_score = med2 - med1,
      variance_ratio_group2_over_group1 = vr,
      log2_variance_ratio = ifelse(is.finite(vr) && vr > 0, log2(vr), NA_real_),
      brown_forsythe_p = brown_forsythe_p(v, dsub$group),
      ttest_p = ttest_p(v, dsub$group),
      wilcoxon_p = wilcoxon_p(v, dsub$group),
      ks_p = ks_p(v, dsub$group),
      resource_origin = network_overlap$resource_origin[match(source_id, network_overlap$source)],
      n_targets_observed = network_overlap$n_targets_observed[match(source_id, network_overlap$source)],
      stringsAsFactors = FALSE
    )
  }) |>
    bind_rows() |>
    mutate(
      brown_forsythe_q = p.adjust(brown_forsythe_p, method = "BH"),
      ttest_q = p.adjust(ttest_p, method = "BH"),
      wilcoxon_q = p.adjust(wilcoxon_p, method = "BH"),
      ks_q = p.adjust(ks_p, method = "BH")
    ) |>
    arrange(ttest_q, desc(abs(delta_mean_score)))

  out_dir <- file.path(regulon_dir, "results", cmp_id)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(res, file.path(out_dir, "full_results.csv"), row.names = FALSE)
  write.csv(head(res, 200), file.path(out_dir, "top200_results.csv"), row.names = FALSE)

  diag <- data.frame(
    comparison_id = cmp_id,
    method = "viper",
    resource = "CollecTRI_mouse",
    resource_origin = collectri_resource_origin,
    group_var = group_var,
    group1 = g1,
    group2 = g2,
    n_group1_cells = as.integer(gcounts[g1]),
    n_group2_cells = as.integer(gcounts[g2]),
    n_group1_mice = dsub |> filter(group == g1) |> distinct(mouse_id) |> nrow(),
    n_group2_mice = dsub |> filter(group == g2) |> distinct(mouse_id) |> nrow(),
    n_regulators_tested = nrow(res),
    minsize = minsize,
    min_observed_targets = min_observed_targets,
    stringsAsFactors = FALSE
  )
  write.csv(diag, file.path(out_dir, "model_diagnostics.csv"), row.names = FALSE)
  plot_title <- dplyr::case_when(
  cmp_id == "age_old_vs_young_global" ~ "CollecTRI/VIPER regulator activity: old vs young",
  grepl("^age_old_vs_young_zonebin_", cmp_id) ~ paste0("CollecTRI/VIPER regulator activity: old vs young, zone bin ", sp$subset_zone_bin[[1]]),
  grepl("^age_old_vs_young_ploidy_", cmp_id) ~ paste0("CollecTRI/VIPER regulator activity: old vs young, ", sp$subset_ploidy[[1]]),
  grepl("^age_old_vs_young_size_", cmp_id) ~ paste0("CollecTRI/VIPER regulator activity: old vs young, ", sp$subset_size_bin[[1]], " cells"),
  grepl("^zonation_PP_vs_PC_", cmp_id) ~ paste0("CollecTRI/VIPER regulator activity: PP vs PC, ", sp$subset_condition[[1]]),
  grepl("^ploidy_", cmp_id) ~ paste0("CollecTRI/VIPER regulator activity: ", g2, " vs ", g1, ", ", sp$subset_condition[[1]]),
  grepl("^size_large_vs_small_", cmp_id) ~ paste0("CollecTRI/VIPER regulator activity: large vs small, ", sp$subset_condition[[1]]),
  TRUE ~ paste0("CollecTRI/VIPER regulator activity: ", g2, " vs ", g1)
  )
  fig_file <- file.path(regulon_dir, "figures", cmp_id, "collectri_viper_top_shift.png")
  plot_summary_dot(res, fig_file, cmp_id, contrast_label = paste0(g2, " - ", g1), plot_title = plot_title, top_n = plot_top_n, q_col = "ttest_q", q_label = "t-test FDR q")
  wilcoxon_fig_file <- file.path(regulon_dir, "figures", cmp_id, "collectri_viper_wilcoxon_top_shift.png")
  plot_summary_dot(res, wilcoxon_fig_file, cmp_id, contrast_label = paste0(g2, " - ", g1), plot_title = plot_title, top_n = plot_top_n, q_col = "wilcoxon_q", q_label = "Wilcoxon FDR q")

  run_records[[length(run_records) + 1L]] <- data.frame(
    method = "viper",
    resource = "CollecTRI_mouse",
    resource_origin = collectri_resource_origin,
    comparison_id = cmp_id,
    status = "ok",
    n_regulators_tested = nrow(res),
    n_cells = nrow(dsub),
    stringsAsFactors = FALSE
  )
}

# writing run summaries
run_summary <- bind_rows(run_records)
write.csv(run_summary, file.path(regulon_dir, "summaries", "run_manifest_viper.csv"), row.names = FALSE)
summary_lines <- c(
  "# decoupleR CollecTRI VIPER activity summary",
  "",
  paste0("- Date: ", Sys.time()),
  paste0("- Input object: ", object_path),
  paste0("- Assay: ", assay_name),
  "- Resource: mouse CollecTRI TF-target regulons",
  paste0("- Resource origin: ", collectri_resource_origin),
  "- Method: VIPER",
  paste0("- VIPER minsize: ", minsize),
  paste0("- Minimum observed targets per regulator retained for scoring: ", min_observed_targets),
  paste0("- Regulators retained: ", paste(regulators_keep, collapse = ", ")),
  paste0("- Cells scored: ", ncol(expr_gene)),
  paste0("- Proteins/genes in expression matrix: ", nrow(expr_gene)),
  paste0("- Proteins/genes used by VIPER after missing-value handling: ", nrow(expr_decouple)),
  paste0("- Regulators scored: ", nrow(activity_mat)),
  paste0("- Ready comparisons requested: ", nrow(specs)),
  paste0("- Successful comparison runs: ", sum(run_summary$status == "ok")),
  "",
  "## Outputs",
  "- inputs/collectri_network_mouse_filtered.csv",
  "- inputs/collectri_network_overlap.csv",
  "- inputs/collectri_network_overlap_filtered.csv",
  "- activity_scores/collectri_viper_scores.rds",
  "- results/<comparison>/full_results.csv",
  "- figures/<comparison>/collectri_viper_top_shift.png",
  "- figures/<comparison>/collectri_viper_wilcoxon_top_shift.png",
  "- summaries/run_manifest_viper.csv",
  "",
  "## Interpretation note",
  "- Positive activity scores indicate inferred regulator activity.",
  "- Contrast deltas are group2 minus group1, matching the comparison spec table.",
  "- VIPER scores on proteomics data are exploratory."
)
writeLines(summary_lines, file.path(regulon_dir, "summaries", "collectri_viper_summary.md"))
message("VIPER outputs written to: ", regulon_dir)
