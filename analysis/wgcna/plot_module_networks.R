# plotting topological-overlap networks of the protein modules
# showing top module members by absolute kME and their strongest connections
# colouring edges within modules by module and edges between modules in grey
# scaling node size by absolute kME and labelling the top-ranked proteins
#
# usage, from the analysis folder:
#   Rscript wgcna/plot_module_networks.R
#
# required input:
#   analysis_outputs/wgcna/modules, created by wgcna/run_wgcna_modules.R
#
# results are written to analysis_outputs/wgcna/modules/networks

# checking and loading packages
required_pkgs <- c("dplyr", "ggplot2", "ggrepel", "igraph", "readr", "scales")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop(
    "Missing package(s): ",
    paste(missing_pkgs, collapse = ", "),
    ". Install them before running this script."
  )
}
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(igraph)
  library(readr)
  library(scales)
})

# setting session options
options(stringsAsFactors = FALSE)


# ---- settings ----------------------------------------------------------------

# setting input and output paths
module_dir <- file.path("analysis_outputs", "wgcna", "modules")
out_dir <- file.path(module_dir, "networks")

# selecting modules for the focused network, with the two largest used if empty
modules_to_plot <- character()

# setting the focused network
top_n_per_module <- 50L
label_n_per_module <- 12L
max_edges_per_module <- 300L
include_between_modules <- TRUE
max_between_edges <- 80L
drop_isolated_nodes <- TRUE

# setting the network of all modules
all_max_edges_per_module <- 1200L
all_max_between_edges <- 500L
all_label_n_per_module <- label_n_per_module

# setting the image resolution
png_dpi <- 900L


# ---- helper functions --------------------------------------------------------

# using gene symbols as node labels where available
safe_gene_label <- function(gene, feature) {
  out <- ifelse(is.na(gene) | gene == "", feature, gene)
  out
}

# rescaling values to a plotting range
rescale_or_midpoint <- function(x, to) {
  finite_x <- x[is.finite(x)]
  if (length(unique(finite_x)) < 2L) return(rep(mean(to), length(x)))
  scales::rescale(x, to = to)
}

# selecting the strongest connections within and between modules
extract_selected_edges <- function(
  tom_sub,
  module_nodes,
  max_edges_per_module,
  include_between_modules,
  max_between_edges
) {
  idx <- which(upper.tri(tom_sub), arr.ind = TRUE)
  edges <- tibble(
    from = rownames(tom_sub)[idx[, "row"]],
    to = colnames(tom_sub)[idx[, "col"]],
    TOM = tom_sub[idx]
  ) |>
    filter(is.finite(TOM), TOM > 0) |>
    left_join(module_nodes |> select(feature, module_from = module), by = c("from" = "feature")) |>
    left_join(module_nodes |> select(feature, module_to = module), by = c("to" = "feature")) |>
    mutate(
      edge_type = ifelse(module_from == module_to, "within", "between"),
      module = ifelse(edge_type == "within", module_from, "between")
    ) |>
    select(from, to, module, module_from, module_to, edge_type, TOM)

  if (nrow(edges) == 0) return(edges)

  within_edges <- edges |>
    filter(edge_type == "within") |>
    group_by(module) |>
    arrange(desc(TOM), .by_group = TRUE) |>
    slice_head(n = max_edges_per_module) |>
    ungroup()

  if (include_between_modules) {
    between_edges <- edges |>
      filter(edge_type == "between") |>
      arrange(desc(TOM)) |>
      slice_head(n = max_between_edges)
  } else {
    between_edges <- edges |> filter(FALSE)
  }

  bind_rows(within_edges, between_edges) |>
    mutate(edge_id = paste(pmin(from, to), pmax(from, to), sep = "__")) |>
    arrange(desc(TOM)) |>
    distinct(edge_id, .keep_all = TRUE) |>
    select(-edge_id)
}

# calculating the network layout
layout_selected_graph <- function(nodes, edges) {
  if (nrow(edges) > 0) {
    graph <- graph_from_data_frame(
      edges |> mutate(layout_weight = ifelse(edge_type == "between", TOM * 0.35, TOM)) |> select(from, to, TOM, layout_weight),
      directed = FALSE,
      vertices = nodes |> select(name = feature)
    )
    E(graph)$weight <- E(graph)$layout_weight
    set.seed(42)
    coords <- layout_with_fr(graph, weights = E(graph)$weight, niter = 2000, grid = "nogrid")
    coords <- as.data.frame(coords)
    colnames(coords) <- c("x", "y")
    coords$feature <- V(graph)$name
  } else {
    angle <- seq(0, 2 * pi, length.out = nrow(nodes) + 1)[seq_len(nrow(nodes))]
    coords <- data.frame(
      feature = nodes$feature,
      x = cos(angle),
      y = sin(angle)
    )
  }

  coords |>
    left_join(nodes, by = "feature") |>
    mutate(
      x = scales::rescale(x, to = c(-1, 1)),
      y = scales::rescale(y, to = c(-1, 1))
    )
}


# ---- analysis ----------------------------------------------------------------

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
hubs_path <- file.path(module_dir, "protein_module_hubs_ranked.csv")
trait_cor_path <- file.path(module_dir, "module_trait_correlations.csv")
rds_path <- file.path(module_dir, "wgcna_modules.rds")
tom_path <- file.path(module_dir, "protein_metacell_TOM-block.1.RData")
for (path in c(hubs_path, trait_cor_path, rds_path, tom_path)) {
  if (!file.exists(path)) stop("Required WGCNA output not found: ", path)
}
hubs <- read_csv(hubs_path, show_col_types = FALSE)
trait_cor <- read.csv(trait_cor_path, check.names = FALSE)
colnames(trait_cor)[[1]] <- "module_eigengene"
wgcna <- readRDS(rds_path)

# ordering modules by size and plotting the two largest unless others are set
ordered_modules <- names(sort(table(hubs$module[hubs$module != "grey"]), decreasing = TRUE))
if (length(modules_to_plot) == 0) modules_to_plot <- head(ordered_modules, 2)
if (!"module_kME" %in% colnames(hubs)) stop("protein_module_hubs_ranked.csv must contain module_kME.")
if (is.null(wgcna$dat_expr)) stop("wgcna_modules.rds must contain dat_expr.")
load(tom_path)
if (!exists("TOM")) stop("TOM object not found in ", tom_path)
feature_order <- colnames(wgcna$dat_expr)
if (length(feature_order) != attr(TOM, "Size")) {
  stop("TOM size does not match dat_expr column count. Check that TOM and wgcna_modules.rds come from the same run.")
}
tom_matrix <- as.matrix(TOM)
rownames(tom_matrix) <- feature_order
colnames(tom_matrix) <- feature_order
nodes <- hubs |>
  filter(module %in% modules_to_plot, is.finite(module_kME)) |>
  mutate(
    abs_kME = abs(module_kME),
    label = safe_gene_label(Gene, feature)
  ) |>
  group_by(module) |>
  arrange(desc(abs_kME), .by_group = TRUE) |>
  slice_head(n = top_n_per_module) |>
  ungroup()
if (nrow(nodes) == 0) stop("No nodes selected. Check modules_to_plot and the input files.")
missing_from_tom <- setdiff(nodes$feature, rownames(tom_matrix))
if (length(missing_from_tom) > 0) {
  stop("Selected features missing from TOM: ", paste(missing_from_tom, collapse = ", "))
}
tom_sub <- tom_matrix[nodes$feature, nodes$feature, drop = FALSE]
edges <- extract_selected_edges(
  tom_sub = tom_sub,
  module_nodes = nodes,
  max_edges_per_module = max_edges_per_module,
  include_between_modules = include_between_modules,
  max_between_edges = max_between_edges
)
if (drop_isolated_nodes && nrow(edges) > 0) {
  connected_features <- edges |>
    filter(edge_type == "within") |>
    summarise(feature = list(unique(c(from, to)))) |>
    pull(feature) |>
    unlist(use.names = FALSE)
  nodes <- nodes |>
    filter(feature %in% connected_features)
  retained_features <- nodes$feature
  edges <- edges |>
    filter(from %in% retained_features, to %in% retained_features)
}
node_layout <- layout_selected_graph(nodes, edges)
edge_layout <- edges |>
  left_join(
    node_layout |> select(feature, x_from = x, y_from = y),
    by = c("from" = "feature")
  ) |>
  left_join(
    node_layout |> select(feature, x_to = x, y_to = y),
    by = c("to" = "feature")
  ) |>
  rename(x = x_from, y = y_from, xend = x_to, yend = y_to)
label_nodes <- node_layout |>
  group_by(module) |>
  arrange(desc(abs_kME), .by_group = TRUE) |>
  mutate(
    is_rank_label = row_number() <= label_n_per_module
  ) |>
  ungroup() |>
  filter(is_rank_label)
age_cor_input <- trait_cor |>
  mutate(module = sub("^ME", "", module_eigengene)) |>
  filter(module %in% modules_to_plot)
if ("condition_old" %in% colnames(age_cor_input)) {
  age_cor <- age_cor_input |>
    transmute(module, age_label = paste0("Module eigengene vs old condition r = ", sprintf("%.2f", condition_old)))
} else {
  age_cor <- age_cor_input |>
    transmute(module, age_label = NA_character_)
}

# recording the direction of the age association of each module
age_direction <- setNames(rep(NA_real_, length(modules_to_plot)), modules_to_plot)
if ("condition_old" %in% colnames(age_cor_input)) {
  age_direction[age_cor_input$module] <- sign(age_cor_input$condition_old)
}
panel_labels <- node_layout |>
  group_by(module) |>
  summarise(
    x = mean(range(x)),
    y = max(y) + 0.12,
    .groups = "drop"
  ) |>
  left_join(age_cor, by = "module") |>
  mutate(
    association_label = case_when(
      age_direction[module] > 0 ~ "Old-associated module",
      age_direction[module] < 0 ~ "Young-associated module",
      TRUE ~ module
    ),
    title = ifelse(is.na(age_label), association_label, paste0(association_label, "\n", age_label))
  )

# using the module names as colours, with darker shades for common modules
module_colors <- setNames(ordered_modules, ordered_modules)
preferred <- c(turquoise = "#009E9A", blue = "#2B4EA2", brown = "#8C5A2B", yellow = "#D6A800")
shared <- intersect(names(preferred), ordered_modules)
module_colors[shared] <- preferred[shared]

# colouring modules by the direction of their age association
age_module_colors <- setNames(ifelse(age_direction %in% 1, "#D95F02", "#2C7FB8"), modules_to_plot)
edge_colors <- module_colors
edge_plot <- edge_layout |>
  mutate(
    edge_group = ifelse(edge_type == "between", "between", module)
  ) |>
  group_by(edge_type) |>
  mutate(
    edge_alpha = ifelse(
      edge_type == "between",
      rescale_or_midpoint(TOM, c(0.10, 0.25)),
      rescale_or_midpoint(TOM, c(0.35, 0.70))
    ),
    edge_linewidth = ifelse(edge_type == "between", 0.22, 0.65)
  ) |>
  ungroup()
plot <- ggplot() +
  geom_segment(
    data = edge_plot,
    aes(x = x, y = y, xend = xend, yend = yend, color = edge_group, linewidth = edge_linewidth, alpha = edge_alpha),
    lineend = "round"
  ) +
  geom_point(
    data = node_layout,
    aes(x = x, y = y, fill = module, size = abs_kME),
    shape = 21,
    color = "white",
    stroke = 0.35
  ) +
  geom_label_repel(
    data = label_nodes,
    aes(x = x, y = y, label = label),
    size = 3.1,
    label.size = 0.22,
    label.r = unit(0.08, "lines"),
    label.padding = unit(0.10, "lines"),
    box.padding = 0.22,
    point.padding = 0.12,
    min.segment.length = 0,
    segment.color = "grey35",
    segment.size = 0.25,
    max.overlaps = Inf,
    seed = 42
  ) +
  geom_text(
    data = panel_labels,
    aes(x = x, y = y, label = title),
    fontface = "bold",
    size = 3.25,
    lineheight = 0.95,
    vjust = 0
  ) +
  scale_fill_manual(values = module_colors[modules_to_plot], guide = "none") +
  scale_color_manual(values = c(edge_colors[modules_to_plot], between = "#6F7782"), guide = "none") +
  scale_alpha_identity() +
  scale_size_continuous(
    range = c(2.2, 7.2),
    limits = c(min(node_layout$abs_kME), max(node_layout$abs_kME)),
    guide = "none"
  ) +
  scale_linewidth_identity() +
  coord_equal(
    xlim = range(node_layout$x) + c(-0.35, 0.35),
    ylim = c(-1.18, 1.33),
    clip = "off"
  ) +
  theme_void(base_size = 11) +
  theme(
    legend.position = "none",
    plot.margin = margin(18, 18, 18, 18),
    plot.background = element_rect(fill = "white", color = NA)
  )
pdf_path <- file.path(out_dir, "module_network.pdf")
png_path <- file.path(out_dir, "module_network.png")
tiff_path <- file.path(out_dir, "module_network.tiff")
nodes_path <- file.path(out_dir, "module_network_nodes.csv")
edges_path <- file.path(out_dir, "module_network_edges.csv")
ggsave(pdf_path, plot, width = 10, height = 7, units = "in", device = cairo_pdf)
ggsave(png_path, plot, width = 10, height = 7, units = "in", dpi = png_dpi)
ggsave(tiff_path, plot, width = 10, height = 7, units = "in", dpi = png_dpi, compression = "lzw")
plot_age_colors <- plot +
  scale_fill_manual(values = age_module_colors[modules_to_plot], guide = "none") +
  scale_color_manual(values = c(age_module_colors[modules_to_plot], between = "#6F7782"), guide = "none")
age_pdf_path <- file.path(out_dir, "module_network_age_colours.pdf")
age_png_path <- file.path(out_dir, "module_network_age_colours.png")
ggsave(age_pdf_path, plot_age_colors, width = 10, height = 7, units = "in", device = cairo_pdf)
ggsave(age_png_path, plot_age_colors, width = 10, height = 7, units = "in", dpi = png_dpi)
write_csv(
  node_layout |>
    arrange(module, desc(abs_kME)) |>
    select(feature, Gene, label, module, module_kME, abs_kME, x, y),
  nodes_path
)
write_csv(edges |> arrange(edge_type, module, desc(TOM)), edges_path)
message("Wrote: ", pdf_path)
message("Wrote: ", png_path)
message("Wrote: ", tiff_path)
message("Wrote: ", age_pdf_path)
message("Wrote: ", age_png_path)
message("Wrote: ", nodes_path)
message("Wrote: ", edges_path)

# plotting all non-grey proteins as an overview of the complete result
# keeping only the strongest connections for readability
all_modules <- ordered_modules
all_nodes <- hubs |>
  filter(module %in% all_modules, is.finite(module_kME)) |>
  mutate(
    abs_kME = abs(module_kME),
    label = safe_gene_label(Gene, feature)
  ) |>
  arrange(match(module, all_modules), desc(abs_kME))
missing_all_from_tom <- setdiff(all_nodes$feature, rownames(tom_matrix))
if (length(missing_all_from_tom) > 0) {
  stop("Selected all-module features missing from TOM: ", paste(missing_all_from_tom, collapse = ", "))
}
all_tom_sub <- tom_matrix[all_nodes$feature, all_nodes$feature, drop = FALSE]
all_edges <- extract_selected_edges(
  tom_sub = all_tom_sub,
  module_nodes = all_nodes,
  max_edges_per_module = all_max_edges_per_module,
  include_between_modules = TRUE,
  max_between_edges = all_max_between_edges
)
all_retained_features <- unique(c(all_edges$from, all_edges$to))
all_nodes <- all_nodes |>
  filter(feature %in% all_retained_features)
all_node_layout <- layout_selected_graph(all_nodes, all_edges)
all_edge_layout <- all_edges |>
  left_join(
    all_node_layout |> select(feature, x_from = x, y_from = y),
    by = c("from" = "feature")
  ) |>
  left_join(
    all_node_layout |> select(feature, x_to = x, y_to = y),
    by = c("to" = "feature")
  ) |>
  rename(x = x_from, y = y_from, xend = x_to, yend = y_to)
all_label_nodes <- all_node_layout |>
  group_by(module) |>
  arrange(desc(abs_kME), .by_group = TRUE) |>
  mutate(
    is_rank_label = row_number() <= all_label_n_per_module
  ) |>
  ungroup() |>
  filter(is_rank_label)
all_edge_plot <- all_edge_layout |>
  mutate(
    edge_group = ifelse(edge_type == "between", "between", module)
  ) |>
  group_by(edge_type) |>
  mutate(
    edge_alpha = ifelse(
      edge_type == "between",
      rescale_or_midpoint(TOM, c(0.04, 0.14)),
      rescale_or_midpoint(TOM, c(0.12, 0.45))
    ),
    edge_linewidth = ifelse(edge_type == "between", 0.12, 0.35)
  ) |>
  ungroup()
all_plot <- ggplot() +
  geom_segment(
    data = all_edge_plot,
    aes(x = x, y = y, xend = xend, yend = yend, color = edge_group, linewidth = edge_linewidth, alpha = edge_alpha),
    lineend = "round"
  ) +
  geom_point(
    data = all_node_layout,
    aes(x = x, y = y, fill = module, size = abs_kME),
    shape = 21,
    color = "white",
    stroke = 0.18
  ) +
  geom_label_repel(
    data = all_label_nodes,
    aes(x = x, y = y, label = label),
    size = 2.35,
    label.size = 0.18,
    label.r = unit(0.06, "lines"),
    label.padding = unit(0.08, "lines"),
    box.padding = 0.14,
    point.padding = 0.10,
    min.segment.length = 0,
    segment.color = "grey35",
    segment.size = 0.20,
    max.overlaps = Inf,
    seed = 42
  ) +
  scale_fill_manual(values = module_colors[all_modules], guide = "none") +
  scale_color_manual(values = c(module_colors[all_modules], between = "#7A828C"), guide = "none") +
  scale_alpha_identity() +
  scale_size_continuous(
    range = c(0.9, 4.6),
    limits = c(min(all_node_layout$abs_kME), max(all_node_layout$abs_kME)),
    guide = "none"
  ) +
  scale_linewidth_identity() +
  coord_equal(
    xlim = range(all_node_layout$x) + c(-0.08, 0.08),
    ylim = range(all_node_layout$y) + c(-0.08, 0.08),
    clip = "off"
  ) +
  theme_void(base_size = 10) +
  theme(
    legend.position = "none",
    plot.margin = margin(18, 18, 18, 18),
    plot.background = element_rect(fill = "white", color = NA)
  )
all_pdf_path <- file.path(out_dir, "all_modules_network.pdf")
all_png_path <- file.path(out_dir, "all_modules_network.png")
all_nodes_path <- file.path(out_dir, "all_modules_network_nodes.csv")
all_edges_path <- file.path(out_dir, "all_modules_network_edges.csv")
ggsave(all_pdf_path, all_plot, width = 10, height = 8, units = "in", device = cairo_pdf)
ggsave(all_png_path, all_plot, width = 10, height = 8, units = "in", dpi = png_dpi)
write_csv(
  all_node_layout |>
    arrange(module, desc(abs_kME)) |>
    select(feature, Gene, label, module, module_kME, abs_kME, x, y),
  all_nodes_path
)
write_csv(all_edges |> arrange(edge_type, module, desc(TOM)), all_edges_path)
message("Wrote: ", all_pdf_path)
message("Wrote: ", all_png_path)
message("Wrote: ", all_nodes_path)
message("Wrote: ", all_edges_path)
