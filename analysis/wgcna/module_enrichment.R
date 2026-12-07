# testing protein modules for enrichment of GO and reactome terms
#
# usage, from the analysis folder:
#   Rscript wgcna/module_enrichment.R
#
# required input:
#   analysis_outputs/wgcna, created by the two preceding wgcna scripts
#
# results are written to analysis_outputs/wgcna/modules/enrichment

# checking and loading packages
required_pkgs <- c(
  "clusterProfiler",
  "org.Mm.eg.db",
  "msigdbr",
  "dplyr",
  "ggplot2",
  "readr",
  "stringr",
  "forcats",
  "tibble"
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
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(msigdbr)
  library(dplyr)
  library(ggplot2)
  library(readr)
  library(stringr)
  library(forcats)
  library(tibble)
})

# setting session options
options(stringsAsFactors = FALSE)


# ---- settings ----------------------------------------------------------------

# setting input and output paths
module_dir <- file.path("analysis_outputs", "wgcna", "modules")
metacell_dir <- file.path("analysis_outputs", "wgcna", "metacells")
out_dir <- file.path(module_dir, "enrichment")

# setting the enrichment thresholds
min_module_genes <- 5L
fdr_cutoff <- 0.05


# ---- helper functions --------------------------------------------------------

# cleaning labels for file paths
safe_filename <- function(x) {
  gsub("[^A-Za-z0-9_+-]+", "_", x)
}

# normalising gene symbols
normalize_symbol <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "NA", "NaN")] <- NA_character_
  x
}

# reading module assignments and feature annotations
read_module_table <- function(module_dir, metacell_dir) {
  rds_path <- file.path(module_dir, "wgcna_modules.rds")
  feature_path <- file.path(metacell_dir, "protein_features.csv")
  assignment_path <- file.path(module_dir, "protein_module_assignments.csv")

  feature_map <- if (file.exists(feature_path)) {
    raw_features <- readr::read_csv(feature_path, show_col_types = FALSE, name_repair = "unique_quiet")
    feature_cols <- grep("^feature(\\.\\.\\.[0-9]+)?$", colnames(raw_features), value = TRUE)
    if (length(feature_cols) == 0L) stop("feature column not found in: ", feature_path)
    raw_features |>
      rename(feature = all_of(feature_cols[[1]])) |>
      select(any_of(c("feature", "Gene", "Protein", "Leading.razor.protein"))) |>
      distinct(feature, .keep_all = TRUE)
  } else {
    tibble(feature = character(), Gene = character())
  }

  if (file.exists(rds_path)) {
    obj <- readRDS(rds_path)
    module_tbl <- tibble(
      feature = names(obj$module_colors),
      module = unname(obj$module_colors)
    )
    module_tbl <- module_tbl |>
      left_join(feature_map, by = "feature")
    if (!"Gene" %in% colnames(module_tbl) || all(is.na(module_tbl$Gene))) {
      if (!is.null(obj$module_assignments) && "Gene" %in% colnames(obj$module_assignments)) {
        gene_map <- as_tibble(obj$module_assignments) |>
          select(feature, Gene) |>
          distinct(feature, .keep_all = TRUE)
        module_tbl <- module_tbl |>
          select(-any_of("Gene")) |>
          left_join(gene_map, by = "feature")
      }
    }
    return(module_tbl)
  }

  if (!file.exists(assignment_path)) {
    stop("WGCNA module assignments not found: ", assignment_path)
  }
  readr::read_csv(assignment_path, show_col_types = FALSE)
}

# loading Reactome gene sets from msigdb
make_msigdb_reactome <- function() {
  args <- names(formals(msigdbr::msigdbr))
  use_mouse_db <- "db_species" %in% args
  db_species_arg <- if (use_mouse_db) list(db_species = "MM") else list()
  collection_id <- if (use_mouse_db) "M2" else "C2"
  if (all(c("collection", "subcollection") %in% args)) {
    do.call(
      msigdbr::msigdbr,
      c(
        list(species = "Mus musculus", collection = collection_id, subcollection = "CP:REACTOME"),
        db_species_arg
      )
    )
  } else {
    do.call(
      msigdbr::msigdbr,
      c(
        list(species = "Mus musculus", category = collection_id, subcategory = "CP:REACTOME"),
        db_species_arg
      )
    )
  }
}

# standardising enrichment results
as_enrichment_tbl <- function(enrich_result, database, module, module_size) {
  if (is.null(enrich_result)) return(tibble())
  result_df <- as.data.frame(enrich_result)
  if (nrow(result_df) == 0) return(tibble())
  as_tibble(result_df) |>
    mutate(
      database = database,
      module = module,
      module_size = module_size,
      geneID = as.character(geneID)
    ) |>
    relocate(database, module, module_size)
}

# plotting enrichment terms
plot_dotplot <- function(plot_df, out_path, title, max_terms_per_module = 8L) {
  if (nrow(plot_df) == 0) return(invisible(NULL))

  plot_df <- plot_df |>
    group_by(database, module) |>
    slice_min(order_by = p.adjust, n = max_terms_per_module, with_ties = FALSE) |>
    ungroup() |>
    mutate(
      term_label = stringr::str_trunc(Description, 65),
      module = forcats::fct_inorder(module),
      term_label = forcats::fct_reorder(term_label, -log10(p.adjust), .fun = max)
    )

  p <- ggplot(plot_df, aes(x = module, y = term_label)) +
    geom_point(aes(size = Count, color = -log10(p.adjust))) +
    scale_color_viridis_c(option = "magma", direction = 1) +
    facet_grid(database ~ ., scales = "free_y", space = "free_y") +
    labs(
      title = title,
      x = "WGCNA module",
      y = NULL,
      size = "Gene count",
      color = "-log10(FDR)"
    ) +
    theme_bw(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(face = "bold"),
      strip.background = element_rect(fill = "grey92", color = "grey75")
    )

  height <- max(5, min(18, 1.2 + 0.22 * nrow(distinct(plot_df, database, term_label))))
  ggsave(out_path, p, width = 10, height = height, dpi = 300)
  ggsave(sub("\\.png$", ".pdf", out_path), p, width = 10, height = height, useDingbats = FALSE)
  invisible(p)
}


# ---- analysis ----------------------------------------------------------------

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# preparing module gene lists
module_tbl <- read_module_table(module_dir, metacell_dir) |>
  mutate(
    module = as.character(module),
    Gene = normalize_symbol(Gene)
  ) |>
  filter(!is.na(feature), !is.na(module), !is.na(Gene))
if (nrow(module_tbl) == 0) {
  stop("No module proteins with gene symbols were found in: ", module_dir)
}
universe_genes <- module_tbl |>
  pull(Gene) |>
  unique()
module_genes <- module_tbl |>
  filter(module != "grey") |>
  distinct(module, Gene) |>
  group_by(module) |>
  summarize(genes = list(sort(unique(Gene))), n_genes = length(genes[[1]]), .groups = "drop") |>
  filter(n_genes >= min_module_genes)
if (nrow(module_genes) == 0) {
  stop("No non-grey WGCNA modules have at least ", min_module_genes, " mapped gene symbols.")
}
module_tbl |>
  filter(module != "grey") |>
  arrange(module, Gene, feature) |>
  write_csv(file.path(out_dir, "module_protein_gene_map.csv"))
module_gene_lists <- module_genes |>
  transmute(module, n_genes, genes = vapply(genes, paste, character(1), collapse = ";"))
write_csv(module_gene_lists, file.path(out_dir, "module_gene_lists.csv"))

# running GO enrichment
message("Running GO and Reactome enrichment for ", nrow(module_genes), " modules.")
message("Universe: ", length(universe_genes), " detected WGCNA gene symbols.")
go_results <- list()
for (ont in c("BP", "CC", "MF")) {
  for (i in seq_len(nrow(module_genes))) {
    module <- module_genes$module[[i]]
    genes <- module_genes$genes[[i]]
    ego <- tryCatch(
      clusterProfiler::enrichGO(
        gene = genes,
        universe = universe_genes,
        OrgDb = org.Mm.eg.db,
        keyType = "SYMBOL",
        ont = ont,
        pAdjustMethod = "BH",
        pvalueCutoff = 1,
        qvalueCutoff = 1,
        readable = FALSE
      ),
      error = function(e) {
        warning("GO ", ont, " enrichment failed for module ", module, ": ", conditionMessage(e))
        NULL
      }
    )
    go_results[[paste(ont, module, sep = "_")]] <- as_enrichment_tbl(
      ego,
      paste0("GO_", ont),
      module,
      length(genes)
    )
  }
}

# running Reactome enrichment
reactome_sets <- make_msigdb_reactome() |>
  transmute(
    term = gs_name,
    gene = gene_symbol
  ) |>
  filter(!is.na(term), !is.na(gene), gene %in% universe_genes) |>
  distinct()
reactome_results <- list()
if (nrow(reactome_sets) > 0) {
  for (i in seq_len(nrow(module_genes))) {
    module <- module_genes$module[[i]]
    genes <- module_genes$genes[[i]]
    er <- tryCatch(
      clusterProfiler::enricher(
        gene = genes,
        universe = universe_genes,
        TERM2GENE = reactome_sets,
        pAdjustMethod = "BH",
        pvalueCutoff = 1,
        qvalueCutoff = 1
      ),
      error = function(e) {
        warning("Reactome enrichment failed for module ", module, ": ", conditionMessage(e))
        NULL
      }
    )
    reactome_results[[module]] <- as_enrichment_tbl(er, "Reactome", module, length(genes))
  }
} else {
  warning("No Reactome gene sets overlapped the WGCNA universe.")
}

# combining and saving enrichment tables
all_results <- bind_rows(c(go_results, reactome_results))
if (nrow(all_results) == 0L || !"Description" %in% colnames(all_results)) {
  stop("No GO or Reactome enrichment terms were returned for the tested modules.")
}
all_results <- all_results |>
  mutate(
    Description = ifelse(database == "Reactome", str_remove(Description, "^REACTOME_"), Description),
    Description = str_replace_all(Description, "_", " "),
    Description = str_squish(str_to_sentence(Description))
  ) |>
  arrange(database, module, p.adjust, pvalue)
write_csv(all_results, file.path(out_dir, "module_enrichment_all_terms.csv"))
significant_results <- all_results |>
  filter(!is.na(p.adjust), p.adjust <= fdr_cutoff)
write_csv(significant_results, file.path(out_dir, "module_enrichment_fdr_significant.csv"))
top_summary <- all_results |>
  group_by(database, module) |>
  slice_min(order_by = p.adjust, n = 10, with_ties = FALSE) |>
  ungroup() |>
  select(database, module, module_size, ID, Description, GeneRatio, BgRatio, Count, pvalue, p.adjust, qvalue, geneID)
write_csv(top_summary, file.path(out_dir, "module_enrichment_top10_by_database.csv"))

# plotting enrichment summaries
plot_dotplot(
  significant_results,
  file.path(out_dir, "module_enrichment_dotplot_fdr_significant.png"),
  "WGCNA module enrichment"
)
plot_dotplot(
  top_summary,
  file.path(out_dir, "module_enrichment_dotplot_top_terms.png"),
  "Top WGCNA module enrichment terms",
  max_terms_per_module = 5L
)

# writing run summary
module_counts <- module_genes |>
  select(module, n_genes) |>
  arrange(module)
sig_counts <- significant_results |>
  dplyr::count(database, module, name = "n_significant_terms") |>
  arrange(database, module)
writeLines(
  c(
    "# WGCNA module enrichment",
    "",
    paste0("- WGCNA input directory: `", module_dir, "`"),
    paste0("- Metacell feature directory: `", metacell_dir, "`"),
    paste0("- Output directory: `", out_dir, "`"),
    paste0("- Background: ", length(universe_genes), " gene symbols detected in the WGCNA protein universe."),
    paste0("- Modules tested: ", nrow(module_genes), " non-grey modules with at least ", min_module_genes, " gene symbols."),
    paste0("- Multiple-testing threshold for summary outputs: FDR <= ", fdr_cutoff),
    "",
    "The enrichment background is restricted to proteins observed in the WGCNA network.",
    "",
    "## Module sizes",
    "",
    paste0("- ", module_counts$module, ": ", module_counts$n_genes, " genes"),
    "",
    "## Significant term counts",
    "",
    if (nrow(sig_counts) > 0) {
      paste0("- ", sig_counts$database, " / ", sig_counts$module, ": ", sig_counts$n_significant_terms)
    } else {
      "- No terms passed the requested FDR threshold."
    }
  ),
  file.path(out_dir, "module_enrichment_summary.md")
)
message("Saved module enrichment outputs: ", out_dir)
