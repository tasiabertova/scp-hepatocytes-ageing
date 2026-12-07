# defining the cell-group comparisons used for pathway and regulon activity
# code by Maxwell Horton (Sidoli Laboratory, Albert Einstein College of Medicine)
#
# usage, from the analysis folder:
#   Rscript define_comparisons.R
#
# required input:
#   data/scp_object.rds
#
# results are written to analysis_outputs/comparisons

# loading packages
suppressPackageStartupMessages({
  library(QFeatures)
  library(SummarizedExperiment)
  library(dplyr)
  library(tidyr)
  library(stringr)
})


# ---- settings ----------------------------------------------------------------

# setting the input object and assay
object_path <- file.path("data", "scp_object.rds")
assay_name <- "proteins_modeled_LC_TMT_med_clean"

# setting the output file
comparison_file <- file.path("analysis_outputs", "comparisons", "comparison_specs.csv")

# setting the minimum group sizes of a comparison
min_cells_per_group <- 20L
min_mice_per_group <- 2L


# ---- helper functions --------------------------------------------------------

# describing one comparison between two cell groups
make_spec <- function(comparison_id, family, group_var, group1, group2,
                      subset_condition = "all", subset_zone_bin = "all",
                      subset_zone_edge = "all", subset_ploidy = "all",
                      subset_size_bin = "all") {
  data.frame(
    comparison_id = comparison_id,
    family = family,
    group_var = group_var,
    group1 = group1,
    group2 = group2,
    subset_condition = subset_condition,
    subset_zone_bin = subset_zone_bin,
    subset_zone_edge = subset_zone_edge,
    subset_ploidy = subset_ploidy,
    subset_size_bin = subset_size_bin,
    min_cells_per_group = min_cells_per_group,
    min_mice_per_group = min_mice_per_group,
    stringsAsFactors = FALSE
  )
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

dir.create(dirname(comparison_file), recursive = TRUE, showWarnings = FALSE)
if (!file.exists(object_path)) {
  stop("Input object not found: ", object_path)
}
obj <- readRDS(object_path)
if (!assay_name %in% names(obj)) {
  stop("Missing assay in object: ", assay_name)
}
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
  )

# assigning size tertiles within each mouse
meta <- meta |>
  group_by(mouse_id) |>
  mutate(size_bin = ifelse(
    is.finite(diameter),
    c("small", "medium", "large")[ntile(diameter, 3)],
    NA_character_
  )) |>
  ungroup()
specs <- list()

# comparing ages across all cells
specs[[length(specs) + 1L]] <- make_spec(
  comparison_id = "age_old_vs_young_global",
  family = "age_global",
  group_var = "condition",
  group1 = "young",
  group2 = "old"
)

# comparing ages within zonation bins
for (zb in sort(unique(meta$zonation_bin_anchor[!is.na(meta$zonation_bin_anchor)]))) {
  specs[[length(specs) + 1L]] <- make_spec(
    comparison_id = paste0("age_old_vs_young_zonebin_", zb),
    family = "age_within_zonation_bin",
    group_var = "condition",
    group1 = "young",
    group2 = "old",
    subset_zone_bin = as.character(zb)
  )
}

# comparing periportal and pericentral cells within each age
for (age in c("young", "old")) {
  specs[[length(specs) + 1L]] <- make_spec(
    comparison_id = paste0("zonation_PP_vs_PC_", age),
    family = "zonation_within_age",
    group_var = "zone_edge",
    group1 = "PC",
    group2 = "PP",
    subset_condition = age
  )
}

# comparing ages within each ploidy class
for (pl in c("2N", "4N", "8N")) {
  specs[[length(specs) + 1L]] <- make_spec(
    comparison_id = paste0("age_old_vs_young_ploidy_", pl),
    family = "age_within_ploidy",
    group_var = "condition",
    group1 = "young",
    group2 = "old",
    subset_ploidy = pl
  )
}

# comparing ploidy classes pairwise within each age
ploidy_pairs <- list(c("2N", "4N"), c("2N", "8N"), c("4N", "8N"))
for (age in c("young", "old")) {
  for (pp in ploidy_pairs) {
    specs[[length(specs) + 1L]] <- make_spec(
      comparison_id = paste0("ploidy_", pp[2], "_vs_", pp[1], "_", age),
      family = "ploidy_within_age",
      group_var = "ploidy_class",
      group1 = pp[1],
      group2 = pp[2],
      subset_condition = age
    )
  }
}

# comparing ages within size bins
for (sb in c("small", "medium", "large")) {
  specs[[length(specs) + 1L]] <- make_spec(
    comparison_id = paste0("age_old_vs_young_size_", sb),
    family = "age_within_size_bin",
    group_var = "condition",
    group1 = "young",
    group2 = "old",
    subset_size_bin = sb
  )
}

# comparing large and small cells within each age
for (age in c("young", "old")) {
  specs[[length(specs) + 1L]] <- make_spec(
    comparison_id = paste0("size_large_vs_small_", age),
    family = "size_within_age",
    group_var = "size_bin",
    group1 = "small",
    group2 = "large",
    subset_condition = age
  )
}
comparison_specs <- bind_rows(specs)
availability <- lapply(seq_len(nrow(comparison_specs)), function(i) {
  sp <- comparison_specs[i, , drop = FALSE]
  d <- apply_filters(meta, sp)
  gv <- sp$group_var[[1]]
  g1 <- sp$group1[[1]]
  g2 <- sp$group2[[1]]

  d <- d |> filter(.data[[gv]] %in% c(g1, g2))
  d1 <- d |> filter(.data[[gv]] == g1)
  d2 <- d |> filter(.data[[gv]] == g2)

  n1 <- nrow(d1)
  n2 <- nrow(d2)
  m1 <- d1 |> distinct(mouse_id) |> nrow()
  m2 <- d2 |> distinct(mouse_id) |> nrow()

  is_ready <- n1 >= sp$min_cells_per_group && n2 >= sp$min_cells_per_group &&
    m1 >= sp$min_mice_per_group && m2 >= sp$min_mice_per_group

  data.frame(
    n_group1_cells = n1,
    n_group2_cells = n2,
    n_group1_mice = m1,
    n_group2_mice = m2,
    ready = is_ready,
    stringsAsFactors = FALSE
  )
}) |>
  bind_rows()
comparison_specs <- bind_cols(comparison_specs, availability) |>
  arrange(desc(ready), family, comparison_id)
write.csv(comparison_specs, comparison_file, row.names = FALSE)
summary_lines <- c(
  "# Comparison definitions",
  "",
  paste0("- Date: ", Sys.time()),
  paste0("- Input object: ", object_path),
  paste0("- Assay: ", assay_name),
  paste0("- Total planned comparisons: ", nrow(comparison_specs)),
  paste0("- Ready comparisons: ", sum(comparison_specs$ready)),
  paste0("- Not-ready comparisons: ", sum(!comparison_specs$ready)),
  "",
  "## Family counts",
  paste0(
    "- ",
    comparison_specs |>
      count(family, ready) |>
      mutate(line = paste0(family, " | ready=", ready, " | n=", n)) |>
      pull(line)
  )
)
writeLines(summary_lines, file.path(dirname(comparison_file), "comparison_summary.md"))
message("Wrote: ", comparison_file)
