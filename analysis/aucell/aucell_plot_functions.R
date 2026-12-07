# defining plot functions for AUCell scores in relation to cell metadata

# defining shared colours and point sizes
ploidy_colors <- c(
  "2N" = "#2A9D8F",
  "4N" = "#4E79A7",
  "8N" = "#C44536"
)

age_colors <- c(
  young = "#2C7FB8",
  old = "#D95F02"
)

size_tertile_values <- c(
  small = 0.6,
  medium = 1.2,
  large = 1.9
)

# converting pathway names to file names
safe_file_stem <- function(x, max_len = 60L) {
  stem <- x |>
    str_to_lower() |>
    str_replace_all("[^a-z0-9]+", "_") |>
    str_replace_all("^_|_$", "")
  substr(stem, 1L, max_len)
}

# adding cell-size tertiles calculated within each mouse
add_size_tertiles <- function(df) {
  size_lookup <- df |>
    distinct(cell_id, .keep_all = TRUE) |>
    mutate(
      mouse_id = if ("mouse_id" %in% colnames(df)) as.character(mouse_id) else as.character(sampleType),
      diameter = suppressWarnings(as.numeric(diameter))
    ) |>
    filter(is.finite(diameter)) |>
    group_by(mouse_id) |>
    mutate(size_bin_tertile = c("small", "medium", "large")[ntile(diameter, 3)]) |>
    ungroup() |>
    transmute(
      cell_id,
      size_bin_tertile = factor(size_bin_tertile, levels = c("small", "medium", "large"))
    )

  df |>
    left_join(size_lookup, by = "cell_id")
}

# preparing metadata columns for plotting
prepare_curated_ploidy_df <- function(df) {
  df |>
    mutate(
      condition = factor(as.character(condition), levels = c("young", "old")),
      sampleType = as.character(sampleType),
      mouse_id = if ("mouse_id" %in% colnames(df)) as.character(mouse_id) else as.character(sampleType),
      ploidy_class = factor(as.character(ploidy_class), levels = c("2N", "4N", "8N")),
      diameter = suppressWarnings(as.numeric(diameter)),
      zonation_bin_anchor = suppressWarnings(as.integer(as.character(zonation_bin_anchor))),
      zonation_group = case_when(
        zonation_bin_anchor %in% c(1L, 2L) ~ "pericentral",
        zonation_bin_anchor %in% 3:6 ~ "transition",
        zonation_bin_anchor %in% c(7L, 8L) ~ "periportal",
        TRUE ~ NA_character_
      ),
      zonation_group = factor(
        zonation_group,
        levels = c("pericentral", "transition", "periportal")
      )
    ) |>
    add_size_tertiles()
}

# adding swarm points with a jitter fallback
add_quasirandom_or_jitter <- function(p, mapping, width = 0.22, alpha = 0.6, show.legend = TRUE) {
  if (requireNamespace("ggbeeswarm", quietly = TRUE)) {
    p +
      ggbeeswarm::geom_quasirandom(
        mapping = mapping,
        width = width,
        alpha = alpha,
        show.legend = show.legend
      )
  } else {
    message("Package 'ggbeeswarm' is not installed; using geom_jitter fallback.")
    p +
      geom_jitter(
        mapping = mapping,
        width = 0.18,
        height = 0,
        alpha = alpha,
        show.legend = show.legend
      )
  }
}

# plotting young and old cells with point size by cell size
plot_swarm_young_old <- function(df, pathway_name) {
  size_lookup <- df |>
    distinct(cell_id, .keep_all = TRUE) |>
    mutate(
      mouse_id = if ("mouse_id" %in% colnames(df)) as.character(mouse_id) else "all",
      diameter = suppressWarnings(as.numeric(diameter))
    ) |>
    filter(is.finite(diameter)) |>
    group_by(mouse_id) |>
    mutate(
      size_bin_tertile = c("small", "medium", "large")[ntile(diameter, 3)]
    ) |>
    ungroup() |>
    transmute(
      cell_id,
      size_bin_tertile = factor(size_bin_tertile, levels = c("small", "medium", "large"))
    )

  df_one <- df |>
    filter(pathway == pathway_name, is.finite(diameter)) |>
    mutate(condition = factor(condition, levels = c("young", "old"))) |>
    left_join(size_lookup, by = "cell_id")

  p <- ggplot(df_one, aes(x = condition, y = auc, color = condition)) +
    geom_boxplot(
      width = 0.16,
      outlier.shape = NA,
      fill = "white",
      color = "grey25",
      alpha = 0.8,
      linewidth = 0.25,
      show.legend = FALSE
    ) +
    scale_color_manual(values = c(young = "#2C7FB8", old = "#D95F02")) +
    scale_size_manual(
      name = "Cell size",
      values = c(small = 0.6, medium = 1.2, large = 1.9),
      labels = c(
        small = "small",
        medium = "medium",
        large = "large"
      )
    ) +
    labs(
      title = pathway_name,
      x = NULL,
      y = "AUCell score",
      color = "Age"
    ) +
    theme_classic(base_size = 12) +
    theme(
      legend.position = "right",
      plot.title = element_text(face = "bold", size = 12)
    )

  if (requireNamespace("ggbeeswarm", quietly = TRUE)) {
    p +
      ggbeeswarm::geom_quasirandom(
        aes(size = size_bin_tertile),
        width = 0.22,
        alpha = 0.6,
        show.legend = TRUE
      )
  } else {
    message("Package 'ggbeeswarm' is not installed; using geom_jitter fallback.")
    p +
      geom_jitter(
        aes(size = size_bin_tertile),
        width = 0.18,
        height = 0,
        alpha = 0.6,
        show.legend = TRUE
      )
  }
}

# testing the association between cell size and score
func_spearman <- function(df) {
  ok <- is.finite(df$diameter) & is.finite(df$auc)
  df <- df[ok, , drop = FALSE]

  if (nrow(df) < 3 || dplyr::n_distinct(df$diameter) < 2 || dplyr::n_distinct(df$auc) < 2) {
    return(tibble(n_cells = nrow(df), spearman_rho = NA_real_, p_value = NA_real_))
  }

  test <- suppressWarnings(cor.test(df$diameter, df$auc, method = "spearman", exact = FALSE))
  tibble(
    n_cells = nrow(df),
    spearman_rho = unname(test$estimate),
    p_value = test$p.value
  )
}

# formatting p-values for plot labels
format_p_value <- function(p) {
  ifelse(
    is.na(p),
    "NA",
    ifelse(p < 0.001, formatC(p, format = "e", digits = 2), sprintf("%.3f", p))
  )
}

# plotting score against cell diameter by age
plot_size_scatter_by_age <- function(df, pathway_name) {
  df_one <- df |>
    filter(pathway == pathway_name, is.finite(diameter), is.finite(auc)) |>
    mutate(condition = factor(condition, levels = c("young", "old")))

  if (nrow(df_one) == 0) {
    return(
      ggplot() +
        annotate("text", x = 0, y = 0, label = "No finite diameter/AUCell values") +
        theme_void() +
        labs(title = pathway_name)
      )
  }

  corr_labels <- size_spearman_stats |>
    filter(pathway == pathway_name) |>
    mutate(
      condition = factor(condition, levels = c("young", "old")),
      x_label = -Inf,
      y_label = Inf,
      label = paste0(
        "r (Spearman) = ", ifelse(is.na(spearman_rho), "NA", sprintf("%.2f", spearman_rho)),
        ", ",
        "p = ", format_p_value(p_value)
      )
    )

  ggplot(df_one, aes(x = diameter, y = auc, color = condition)) +
    geom_point(alpha = 0.45, size = 1.1) +
    geom_smooth(method = "lm", se = TRUE, linewidth = 0.8) +
    geom_text(
      data = corr_labels,
      aes(x = x_label, y = y_label, label = label),
      inherit.aes = FALSE,
      hjust = -0.05,
      vjust = 1.15,
      size = 3.2,
      color = "black"
    ) +
    facet_wrap(~ condition, nrow = 1) +
    scale_color_manual(values = c(young = "#2C7FB8", old = "#D95F02")) +
    labs(
      title = pathway_name,
      x = "Cell size",
      y = "AUCell score"
    ) +
    theme_classic(base_size = 12) +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold", size = 12),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold")
    )
}

# plotting scores by zonation bin or group, age and cell size
plot_zonation_tertile_swarm_age_size <- function(df, pathway_name, x_mode = c("bin", "group"), add_lines = TRUE) {
  x_mode <- match.arg(x_mode)

  size_lookup <- df |>
    distinct(cell_id, .keep_all = TRUE) |>
    mutate(
      mouse_id = if ("mouse_id" %in% colnames(df)) as.character(mouse_id) else "all",
      diameter = suppressWarnings(as.numeric(diameter))
    ) |>
    filter(is.finite(diameter)) |>
    group_by(mouse_id) |>
    mutate(
      size_bin_tertile = c("small", "medium", "large")[ntile(diameter, 3)]
    ) |>
    ungroup() |>
    transmute(
      cell_id,
      size_bin_tertile = factor(size_bin_tertile, levels = c("small", "medium", "large"))
    )

  df_one <- df |>
    filter(
      pathway == pathway_name,
      !is.na(zonation_bin_anchor),
      zonation_bin_anchor %in% 1:8,
      is.finite(auc),
      is.finite(diameter)
    ) |>
    mutate(
      condition = factor(condition, levels = c("young", "old")),
      mouse_id = if ("mouse_id" %in% colnames(df)) as.character(mouse_id) else "all"
    ) |>
    left_join(size_lookup, by = "cell_id")

  if (x_mode == "bin") {
    df_one <- df_one |>
      mutate(
        zonation_x = as.integer(zonation_bin_anchor),
        zonation_label = factor(zonation_x, levels = 1:8)
      )
    x_breaks <- 1:8
    x_labels <- as.character(1:8)
    x_lab <- "Zonation bin anchor"
  } else {
    df_one <- df_one |>
      mutate(
        zonation_group = case_when(
          zonation_bin_anchor %in% c(1L, 2L) ~ "pericentral",
          zonation_bin_anchor %in% 3:6 ~ "transition",
          zonation_bin_anchor %in% c(7L, 8L) ~ "periportal",
          TRUE ~ NA_character_
        ),
        zonation_group = factor(
          zonation_group,
          levels = c("pericentral", "transition", "periportal")
        ),
        zonation_x = as.integer(zonation_group),
        zonation_label = zonation_group
      ) |>
      filter(!is.na(zonation_group))
    x_breaks <- 1:3
    x_labels <- c("pericentral", "transition", "periportal")
    x_lab <- "Zonation group"
  }

  if (nrow(df_one) == 0) {
    return(
      ggplot() +
        annotate("text", x = 0, y = 0, label = "No zonation/diameter values available") +
        theme_void() +
        labs(title = pathway_name)
    )
  }

  median_summary <- df_one |>
    group_by(zonation_x, condition) |>
    summarize(median_auc = median(auc, na.rm = TRUE), .groups = "drop") |>
    mutate(median_x = zonation_x + ifelse(condition == "young", -0.1625, 0.1625))

  p <- ggplot(df_one, aes(x = zonation_x, y = auc, color = condition)) +
    geom_boxplot(
      aes(group = interaction(zonation_x, condition)),
      position = position_dodge(width = 0.65),
      width = 0.14,
      outlier.shape = NA,
      fill = "white",
      color = "grey25",
      alpha = 0.75,
      linewidth = 0.25,
      show.legend = FALSE
    ) +
    scale_x_continuous(breaks = x_breaks, labels = x_labels) +
    scale_color_manual(values = c(young = "#2C7FB8", old = "#D95F02")) +
    scale_size_manual(
      name = "Cell size",
      values = c(small = 0.6, medium = 1.2, large = 1.9),
      labels = c(
        small = "small",
        medium = "medium",
        large = "large"
      )
    ) +
    labs(
      title = pathway_name,
      x = x_lab,
      y = "AUCell score",
      color = "Age"
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      legend.position = "right"
    )

  median_layers <- if (add_lines) {
    list(
      geom_line(
        data = filter(median_summary, condition == "young"),
        aes(x = median_x, y = median_auc, group = condition),
        color = "#0B3D91",
        linewidth = 0.4,
        show.legend = FALSE
      ),
      geom_line(
        data = filter(median_summary, condition == "old"),
        aes(x = median_x, y = median_auc, group = condition),
        color = "#9A3D00",
        linewidth = 0.4,
        show.legend = FALSE
      ),
      geom_point(
        data = filter(median_summary, condition == "young"),
        aes(x = median_x, y = median_auc),
        color = "#0B3D91",
        size = 1.2,
        show.legend = FALSE
      ),
      geom_point(
        data = filter(median_summary, condition == "old"),
        aes(x = median_x, y = median_auc),
        color = "#9A3D00",
        size = 1.2,
        show.legend = FALSE
      )
    )
  } else {
    list()
  }

  if (requireNamespace("ggbeeswarm", quietly = TRUE)) {
    p +
      ggbeeswarm::geom_quasirandom(
        aes(
          group = interaction(zonation_x, condition),
          size = size_bin_tertile
        ),
        dodge.width = 0.65,
        width = 0.18,
        alpha = 0.55,
        show.legend = TRUE
      ) +
      median_layers
  } else {
    message("Package 'ggbeeswarm' is not installed; using geom_jitter fallback.")
    p +
      geom_jitter(
        aes(
          group = condition,
          size = size_bin_tertile
        ),
        position = position_jitterdodge(
          jitter.width = 0.15,
          jitter.height = 0,
          dodge.width = 0.65
        ),
        alpha = 0.55,
        show.legend = TRUE
      ) +
      median_layers
  }
}

# plotting ploidy composition
plot_ploidy_composition <- function(df, x_var, x_label, title, angle_x = 0) {
  df_sum <- df |>
    filter(!is.na(.data[[x_var]]), !is.na(ploidy_class)) |>
    count(.data[[x_var]], ploidy_class, name = "n_cells") |>
    group_by(.data[[x_var]]) |>
    mutate(proportion = n_cells / sum(n_cells)) |>
    ungroup()

  p <- ggplot(df_sum, aes(x = .data[[x_var]], y = proportion, fill = ploidy_class)) +
    geom_col(width = 0.75, color = "white", linewidth = 0.35) +
    scale_fill_manual(values = ploidy_colors, drop = FALSE) +
    scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.2),
      labels = function(x) paste0(round(100 * x), "%")
    ) +
    theme_classic(base_size = 12) +
    theme(
      legend.position = "right",
      axis.text.x = element_text(angle = angle_x, hjust = ifelse(angle_x == 0, 0.5, 1))
    ) +
    labs(
      title = title,
      x = x_label,
      y = "Proportion of cells",
      fill = "Ploidy"
    )

  list(plot = p, table = df_sum)
}

# plotting scores by age, coloured by ploidy
plot_age_auc_colored_by_ploidy <- function(df, pathway_name) {
  df_one <- df |>
    filter(
      pathway == pathway_name,
      is.finite(auc),
      !is.na(condition),
      !is.na(ploidy_class),
      !is.na(size_bin_tertile)
    )

  p <- ggplot(df_one, aes(x = condition, y = auc)) +
    geom_boxplot(
      aes(group = condition),
      width = 0.16,
      outlier.shape = NA,
      fill = "white",
      color = "grey25",
      alpha = 0.8,
      linewidth = 0.25,
      show.legend = FALSE
    ) +
    scale_color_manual(name = "Ploidy", values = ploidy_colors, drop = FALSE) +
    scale_size_manual(
      name = "Cell size",
      values = size_tertile_values,
      labels = c(small = "small", medium = "medium", large = "large")
    ) +
    labs(
      title = pathway_name,
      x = NULL,
      y = "AUCell score"
    ) +
    theme_classic(base_size = 12) +
    theme(
      legend.position = "right",
      plot.title = element_text(face = "bold", size = 12)
    )

  add_quasirandom_or_jitter(
    p,
    aes(color = ploidy_class, size = size_bin_tertile, group = condition),
    width = 0.22,
    alpha = 0.6,
    show.legend = TRUE
  )
}

# averaging scores within mice and testing age differences
build_mouse_aware_age_auc <- function(df) {
  df |>
    filter(
      is.finite(auc),
      !is.na(pathway),
      !is.na(condition),
      condition %in% c("young", "old"),
      !is.na(mouse_id)
    ) |>
    mutate(
      condition = factor(as.character(condition), levels = c("young", "old")),
      mouse_id = as.character(mouse_id)
    ) |>
    group_by(pathway, condition, mouse_id) |>
    summarize(
      mean_auc = mean(auc, na.rm = TRUE),
      median_auc = median(auc, na.rm = TRUE),
      n_cells = n(),
      .groups = "drop"
    )
}

# testing age differences between mouse means
safe_mouse_ttest_age <- function(values, groups) {
  ok <- is.finite(values) & !is.na(groups)
  values <- values[ok]
  groups <- droplevels(factor(groups[ok], levels = c("young", "old")))
  if (length(unique(groups)) != 2 || any(table(groups) < 2)) return(NA_real_)
  tryCatch(
    suppressWarnings(t.test(values ~ groups)$p.value),
    error = function(e) NA_real_
  )
}

# plotting mouse-level mean scores
plot_mouse_aware_age_auc <- function(df, pathway_name) {
  df_one <- df |>
    filter(pathway == pathway_name, is.finite(mean_auc), !is.na(condition))

  if (nrow(df_one) == 0) {
    return(
      ggplot() +
        annotate("text", x = 0, y = 0, label = "No mouse-level AUCell values available") +
        theme_void() +
        labs(title = pathway_name) +
        theme(plot.title = element_text(hjust = 0.5))
    )
  }

  group_summary <- df_one |>
    group_by(condition) |>
    summarize(group_mean_auc = mean(mean_auc, na.rm = TRUE), .groups = "drop")

  ggplot(df_one, aes(x = condition, y = mean_auc)) +
    geom_point(
      aes(color = condition),
      position = position_jitter(width = 0.07, height = 0),
      size = 3.2,
      alpha = 0.9,
      show.legend = FALSE
    ) +
    geom_crossbar(
      data = group_summary,
      aes(
        x = condition,
        y = group_mean_auc,
        ymin = group_mean_auc,
        ymax = group_mean_auc
      ),
      width = 0.34,
      linewidth = 0.45,
      color = "grey20",
      inherit.aes = FALSE
    ) +
    scale_color_manual(values = age_colors, drop = FALSE) +
    labs(
      title = pathway_name,
      x = NULL,
      y = "Mean AUCell per mouse"
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
      legend.position = "none"
    )
}

# plotting scores by zonation bin and age, coloured by ploidy
plot_zonation_bin_age_auc_colored_by_ploidy <- function(df, pathway_name) {
  age_offset <- 0.1625

  df_one <- df |>
    filter(
      pathway == pathway_name,
      is.finite(auc),
      !is.na(condition),
      !is.na(ploidy_class),
      !is.na(zonation_bin_anchor),
      zonation_bin_anchor %in% 1:8
    ) |>
    mutate(
      condition = factor(condition, levels = c("young", "old")),
      zonation_bin_anchor = as.integer(zonation_bin_anchor),
      zonation_age_x = zonation_bin_anchor + ifelse(condition == "young", -age_offset, age_offset)
    )

  if (nrow(df_one) == 0) {
    return(
      ggplot() +
        annotate("text", x = 0, y = 0, label = "No zonation-bin/ploidy values available") +
        theme_void() +
        labs(title = pathway_name)
    )
  }

  age_breaks <- as.vector(rbind(1:8 - age_offset, 1:8 + age_offset))
  age_labels <- rep(c("young", "old"), 8)
  age_line_colors <- c(young = "#2C7FB8", old = "#D95F02")

  median_summary <- df_one |>
    group_by(zonation_bin_anchor, condition) |>
    summarize(median_auc = median(auc, na.rm = TRUE), .groups = "drop") |>
    mutate(median_x = zonation_bin_anchor + ifelse(condition == "young", -age_offset, age_offset))

  p <- ggplot(df_one, aes(x = zonation_age_x, y = auc)) +
    geom_boxplot(
      aes(group = interaction(zonation_bin_anchor, condition)),
      width = 0.13,
      outlier.shape = NA,
      fill = "white",
      color = "grey25",
      alpha = 0.75,
      linewidth = 0.25,
      show.legend = FALSE
    ) +
    scale_x_continuous(
      breaks = age_breaks,
      labels = age_labels,
      limits = c(0.55, 8.45),
      sec.axis = dup_axis(
        breaks = 1:8,
        labels = as.character(1:8),
        name = "Zonation bin anchor"
      )
    ) +
    scale_color_manual(name = "Ploidy", values = ploidy_colors, drop = FALSE) +
    labs(
      title = pathway_name,
      x = "Age within zonation bin",
      y = "AUCell score"
    ) +
    theme_classic(base_size = 12) +
    theme(
      legend.position = "right",
      plot.title = element_text(face = "bold", size = 12),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.title.x.top = element_text(margin = margin(b = 6)),
      axis.text.x.top = element_text(size = 10, face = "bold")
    )

  median_layers <- list(
    geom_line(
      data = filter(median_summary, condition == "young"),
      aes(x = median_x, y = median_auc, group = condition),
      color = age_line_colors[["young"]],
      linewidth = 0.9,
      show.legend = FALSE
    ),
    geom_line(
      data = filter(median_summary, condition == "old"),
      aes(x = median_x, y = median_auc, group = condition),
      color = age_line_colors[["old"]],
      linewidth = 0.9,
      show.legend = FALSE
    ),
    geom_point(
      data = filter(median_summary, condition == "young"),
      aes(x = median_x, y = median_auc),
      color = age_line_colors[["young"]],
      fill = "white",
      shape = 21,
      stroke = 0.7,
      size = 2.4,
      show.legend = FALSE
    ),
    geom_point(
      data = filter(median_summary, condition == "old"),
      aes(x = median_x, y = median_auc),
      color = age_line_colors[["old"]],
      fill = "white",
      shape = 21,
      stroke = 0.7,
      size = 2.4,
      show.legend = FALSE
    )
  )

  add_quasirandom_or_jitter(
    p,
    aes(color = ploidy_class, group = interaction(zonation_bin_anchor, condition)),
    width = 0.14,
    alpha = 0.58,
    show.legend = TRUE
  ) +
    median_layers
}

# plotting scores by zonation bin, coloured by ploidy
plot_zonation_bin_auc_colored_by_ploidy <- function(df, pathway_name) {
  age_offset <- 0.1625

  df_one <- df |>
    filter(
      pathway == pathway_name,
      is.finite(auc),
      !is.na(condition),
      !is.na(ploidy_class),
      !is.na(zonation_bin_anchor),
      zonation_bin_anchor %in% 1:8
    ) |>
    mutate(
      condition = factor(condition, levels = c("young", "old")),
      zonation_bin_anchor = as.integer(zonation_bin_anchor),
      zonation_age_x = zonation_bin_anchor + ifelse(condition == "young", -age_offset, age_offset)
    )

  if (nrow(df_one) == 0) {
    return(
      ggplot() +
        annotate("text", x = 0, y = 0, label = "No zonation-bin/ploidy values available") +
        theme_void() +
        labs(title = pathway_name)
    )
  }

  age_breaks <- as.vector(rbind(1:8 - age_offset, 1:8 + age_offset))
  age_labels <- rep(c("young", "old"), 8)
  age_line_colors <- c(young = "#2C7FB8", old = "#D95F02")

  median_summary <- df_one |>
    group_by(zonation_bin_anchor, condition) |>
    summarize(median_auc = median(auc, na.rm = TRUE), .groups = "drop") |>
    mutate(median_x = zonation_bin_anchor + ifelse(condition == "young", -age_offset, age_offset))

  p <- ggplot(df_one, aes(x = zonation_age_x, y = auc)) +
    geom_boxplot(
      aes(group = interaction(zonation_bin_anchor, condition)),
      width = 0.13,
      outlier.shape = NA,
      fill = "white",
      color = "grey25",
      alpha = 0.75,
      linewidth = 0.25,
      show.legend = FALSE
    ) +
    scale_x_continuous(
      breaks = age_breaks,
      labels = age_labels,
      limits = c(0.55, 8.45),
      sec.axis = dup_axis(
        breaks = 1:8,
        labels = as.character(1:8),
        name = "Zonation bin anchor"
      )
    ) +
    scale_color_manual(name = "Ploidy", values = ploidy_colors, drop = FALSE) +
    labs(
      title = pathway_name,
      x = "Age within zonation bin",
      y = "AUCell score"
    ) +
    theme_classic(base_size = 12) +
    theme(
      legend.position = "right",
      plot.title = element_text(face = "bold", size = 12),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.title.x.top = element_text(margin = margin(b = 6)),
      axis.text.x.top = element_text(size = 10, face = "bold")
    )

  median_layers <- list(
    geom_line(
      data = filter(median_summary, condition == "young"),
      aes(x = median_x, y = median_auc, group = condition),
      color = age_line_colors[["young"]],
      linewidth = 0.9,
      show.legend = FALSE
    ),
    geom_line(
      data = filter(median_summary, condition == "old"),
      aes(x = median_x, y = median_auc, group = condition),
      color = age_line_colors[["old"]],
      linewidth = 0.9,
      show.legend = FALSE
    ),
    geom_point(
      data = filter(median_summary, condition == "young"),
      aes(x = median_x, y = median_auc),
      color = age_line_colors[["young"]],
      fill = "white",
      shape = 21,
      stroke = 0.7,
      size = 2.4,
      show.legend = FALSE
    ),
    geom_point(
      data = filter(median_summary, condition == "old"),
      aes(x = median_x, y = median_auc),
      color = age_line_colors[["old"]],
      fill = "white",
      shape = 21,
      stroke = 0.7,
      size = 2.4,
      show.legend = FALSE
    )
  )

  add_quasirandom_or_jitter(
    p,
    aes(color = ploidy_class, group = interaction(zonation_bin_anchor, condition)),
    width = 0.14,
    alpha = 0.58,
    show.legend = TRUE
  ) +
    median_layers
}

# plotting scores by zonation group, coloured by ploidy
plot_zonation_group_auc_colored_by_ploidy <- function(df, pathway_name) {
  age_offset <- 0.1625

  df_one <- df |>
    filter(
      pathway == pathway_name,
      is.finite(auc),
      !is.na(condition),
      !is.na(ploidy_class),
      !is.na(zonation_group)
    ) |>
    mutate(
      condition = factor(condition, levels = c("young", "old")),
      zonation_group = factor(
        zonation_group,
        levels = c("pericentral", "transition", "periportal")
      ),
      zonation_group_x = as.integer(zonation_group),
      zonation_age_x = zonation_group_x + ifelse(condition == "young", -age_offset, age_offset)
    )

  if (nrow(df_one) == 0) {
    return(
      ggplot() +
        annotate("text", x = 0, y = 0, label = "No zonation-group/ploidy values available") +
        theme_void() +
        labs(title = pathway_name)
    )
  }

  group_breaks <- 1:3
  group_labels <- c("pericentral", "transition", "periportal")
  age_breaks <- as.vector(rbind(group_breaks - age_offset, group_breaks + age_offset))
  grouped_age_labels <- as.vector(rbind(
    paste(group_labels, "young", sep = "\n"),
    paste(group_labels, "old", sep = "\n")
  ))
  age_line_colors <- c(young = "#2C7FB8", old = "#D95F02")

  median_summary <- df_one |>
    group_by(zonation_group_x, condition) |>
    summarize(median_auc = median(auc, na.rm = TRUE), .groups = "drop") |>
    mutate(median_x = zonation_group_x + ifelse(condition == "young", -age_offset, age_offset))

  p <- ggplot(df_one, aes(x = zonation_age_x, y = auc)) +
    geom_boxplot(
      aes(group = interaction(zonation_group_x, condition)),
      width = 0.13,
      outlier.shape = NA,
      fill = "white",
      color = "grey25",
      alpha = 0.75,
      linewidth = 0.25,
      show.legend = FALSE
    ) +
    scale_x_continuous(
      breaks = age_breaks,
      labels = grouped_age_labels,
      limits = c(0.55, 3.45),
      sec.axis = dup_axis(
        breaks = group_breaks,
        labels = group_labels,
        name = "Zonation group"
      )
    ) +
    scale_color_manual(name = "Ploidy", values = ploidy_colors, drop = FALSE) +
    labs(
      title = pathway_name,
      x = "Zonation group and age",
      y = "AUCell score"
    ) +
    theme_classic(base_size = 12) +
    theme(
      legend.position = "right",
      plot.title = element_text(face = "bold", size = 12),
      axis.text.x = element_text(size = 8),
      axis.title.x.top = element_text(margin = margin(b = 6)),
      axis.text.x.top = element_text(size = 10, face = "bold")
    )

  line_layers <- list(
    geom_line(
      data = filter(median_summary, condition == "young"),
      aes(x = median_x, y = median_auc, group = condition),
      color = age_line_colors[["young"]],
      linewidth = 1,
      show.legend = FALSE
    ),
    geom_line(
      data = filter(median_summary, condition == "old"),
      aes(x = median_x, y = median_auc, group = condition),
      color = age_line_colors[["old"]],
      linewidth = 1,
      show.legend = FALSE
    ),
    geom_point(
      data = filter(median_summary, condition == "young"),
      aes(x = median_x, y = median_auc),
      color = age_line_colors[["young"]],
      fill = "white",
      shape = 21,
      stroke = 0.7,
      size = 2.4,
      show.legend = FALSE
    ),
    geom_point(
      data = filter(median_summary, condition == "old"),
      aes(x = median_x, y = median_auc),
      color = age_line_colors[["old"]],
      fill = "white",
      shape = 21,
      stroke = 0.7,
      size = 2.4,
      show.legend = FALSE
    )
  )

  add_quasirandom_or_jitter(
    p,
    aes(color = ploidy_class, group = interaction(zonation_group_x, condition)),
    width = 0.14,
    alpha = 0.58,
    show.legend = TRUE
  ) +
    line_layers
}

# plotting a heatmap of median scores by zonation bin and age
plot_zonation_age_heatmap <- function(df) {
  heatmap_df <- df |>
    filter(
      is.finite(auc),
      !is.na(pathway),
      !is.na(condition),
      condition %in% c("young", "old"),
      !is.na(zonation_bin_anchor),
      zonation_bin_anchor %in% 1:8
    ) |>
    mutate(
      condition = factor(condition, levels = c("young", "old")),
      zonation_bin_anchor = as.integer(zonation_bin_anchor)
    ) |>
    group_by(pathway, condition, zonation_bin_anchor) |>
    summarize(
      median_auc = median(auc, na.rm = TRUE),
      n_cells = n(),
      .groups = "drop"
    ) |>
    group_by(pathway) |>
    mutate(
      pathway_mean_auc = mean(median_auc, na.rm = TRUE),
      pathway_sd_auc = sd(median_auc, na.rm = TRUE),
      scaled_median_auc = ifelse(
        is.na(pathway_sd_auc) | pathway_sd_auc == 0,
        0,
        (median_auc - pathway_mean_auc) / pathway_sd_auc
      )
    ) |>
    ungroup() |>
    mutate(
      column_x = zonation_bin_anchor + ifelse(condition == "young", 0L, 8L),
      column_group = paste(condition, zonation_bin_anchor, sep = "_")
    )

  if (nrow(heatmap_df) == 0) {
    return(
      ggplot() +
        annotate("text", x = 0, y = 0, label = "No zonation-bin AUCell values available") +
        theme_void()
    )
  }

  pathway_levels <- heatmap_df |>
    group_by(pathway) |>
    summarize(mean_auc = mean(median_auc, na.rm = TRUE), .groups = "drop") |>
    arrange(desc(mean_auc), pathway) |>
    pull(pathway)

  heatmap_df <- heatmap_df |>
    mutate(pathway_y = match(pathway, rev(pathway_levels)))

  write_csv(
    heatmap_df,
    file.path(zonation_age_heatmap_dir, "zonation_age_median_auc_heatmap_values.csv")
  )

  ggplot(heatmap_df, aes(x = column_x, y = pathway_y, fill = scaled_median_auc)) +
    geom_tile(color = "white", linewidth = 0.25) +
    geom_vline(xintercept = 8.5, color = "grey70", linewidth = 0.6) +
    scale_x_continuous(
      breaks = 1:16,
      labels = rep(as.character(1:8), 2),
      expand = c(0, 0),
      sec.axis = dup_axis(
        breaks = c(4.5, 12.5),
        labels = c("young", "old"),
        name = NULL
      )
    ) +
    scale_y_continuous(
      breaks = seq_along(pathway_levels),
      labels = rev(pathway_levels),
      expand = c(0, 0)
    ) +
    scale_fill_gradientn(
      name = "Row-scaled\nmedian AUCell",
      colors = c("#000004", "#3B0F70", "#8C2981", "#DE4968", "#FE9F6D", "#FCFDBF"),
      na.value = "grey90"
    ) +
    labs(
      title = "Pathway AUCell scores across zonation and age",
      x = "Zonation bin",
      y = NULL
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      axis.text.x = element_text(size = 8),
      axis.text.x.top = element_text(face = "bold", size = 10, margin = margin(b = 4)),
      axis.text.y = element_text(size = 8),
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      legend.position = "right"
    )
}

# plotting a dot matrix of median scores by zonation bin and age
plot_zonation_age_dotmatrix <- function(df) {
  size_summary <- df |>
    filter(
      !is.na(condition),
      condition %in% c("young", "old"),
      !is.na(zonation_bin_anchor),
      zonation_bin_anchor %in% 1:8,
      is.finite(diameter)
    ) |>
    mutate(
      condition = factor(condition, levels = c("young", "old")),
      zonation_bin_anchor = as.integer(zonation_bin_anchor)
    ) |>
    distinct(cell_id, condition, zonation_bin_anchor, diameter) |>
    group_by(condition, zonation_bin_anchor) |>
    summarize(median_diameter = median(diameter, na.rm = TRUE), .groups = "drop")

  dotmatrix_df <- df |>
    filter(
      is.finite(auc),
      !is.na(pathway),
      !is.na(condition),
      condition %in% c("young", "old"),
      !is.na(zonation_bin_anchor),
      zonation_bin_anchor %in% 1:8
    ) |>
    mutate(
      condition = factor(condition, levels = c("young", "old")),
      zonation_bin_anchor = as.integer(zonation_bin_anchor)
    ) |>
    group_by(pathway, condition, zonation_bin_anchor) |>
    summarize(
      median_auc = median(auc, na.rm = TRUE),
      n_cells = n(),
      .groups = "drop"
    ) |>
    left_join(size_summary, by = c("condition", "zonation_bin_anchor")) |>
    group_by(pathway) |>
    mutate(
      pathway_mean_auc = mean(median_auc, na.rm = TRUE),
      pathway_sd_auc = sd(median_auc, na.rm = TRUE),
      scaled_median_auc = ifelse(
        is.na(pathway_sd_auc) | pathway_sd_auc == 0,
        0,
        (median_auc - pathway_mean_auc) / pathway_sd_auc
      )
    ) |>
    ungroup() |>
    mutate(
      column_x = zonation_bin_anchor + ifelse(condition == "young", 0L, 8L),
      column_group = paste(condition, zonation_bin_anchor, sep = "_")
    )

  if (nrow(dotmatrix_df) == 0) {
    return(
      ggplot() +
        annotate("text", x = 0, y = 0, label = "No zonation-bin AUCell values available") +
        theme_void()
    )
  }

  pathway_levels <- dotmatrix_df |>
    group_by(pathway) |>
    summarize(mean_auc = mean(median_auc, na.rm = TRUE), .groups = "drop") |>
    arrange(desc(mean_auc), pathway) |>
    pull(pathway)

  dotmatrix_df <- dotmatrix_df |>
    mutate(pathway_y = match(pathway, rev(pathway_levels)))

  write_csv(
    dotmatrix_df,
    file.path(zonation_age_dotmatrix_dir, "zonation_age_dotmatrix_values.csv")
  )

  ggplot(dotmatrix_df, aes(x = column_x, y = pathway_y)) +
    geom_point(
      aes(color = scaled_median_auc, size = median_diameter),
      alpha = 0.95
    ) +
    geom_vline(xintercept = 8.5, color = "grey70", linewidth = 0.6) +
    scale_x_continuous(
      breaks = 1:16,
      labels = rep(as.character(1:8), 2),
      expand = expansion(add = 0.25),
      sec.axis = dup_axis(
        breaks = c(4.5, 12.5),
        labels = c("young", "old"),
        name = NULL
      )
    ) +
    scale_y_continuous(
      breaks = seq_along(pathway_levels),
      labels = rev(pathway_levels),
      expand = expansion(add = 0.45)
    ) +
    scale_color_gradientn(
      name = "Row-scaled\nmedian AUCell",
      colors = c("#000004", "#3B0F70", "#8C2981", "#DE4968", "#FE9F6D", "#FCFDBF"),
      na.value = "grey90"
    ) +
    scale_size_continuous(
      name = "Median cell\ndiameter",
      range = c(2.4, 7.2)
    ) +
    labs(
      title = "Pathway AUCell dot matrix across zonation and age",
      x = "Zonation bin",
      y = NULL
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      axis.text.x = element_text(size = 8),
      axis.text.x.top = element_text(face = "bold", size = 10, margin = margin(b = 4)),
      axis.text.y = element_text(size = 8),
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      legend.position = "right"
    )
}

# summarising scores by zonation bin, age and ploidy
get_diameter_tertile_breaks <- function(df) {
  diameters <- df |>
    distinct(cell_id, .keep_all = TRUE) |>
    transmute(diameter = suppressWarnings(as.numeric(diameter))) |>
    filter(is.finite(diameter)) |>
    pull(diameter)

  as.numeric(quantile(diameters, probs = c(0, 1 / 3, 2 / 3, 1), na.rm = TRUE))
}

# formatting cell-diameter tertile labels
format_diameter_tertile_labels <- function(breaks) {
  as.character(round((head(breaks, -1) + tail(breaks, -1)) / 2))
}

# summarising scores by zonation bin, age and ploidy
build_pathway_zonation_age_ploidy_dotmatrix_df <- function(df, pathway_name) {
  diameter_breaks <- get_diameter_tertile_breaks(df)

  df |>
    filter(
      pathway == pathway_name,
      is.finite(auc),
      !is.na(condition),
      condition %in% c("young", "old"),
      !is.na(zonation_bin_anchor),
      zonation_bin_anchor %in% 1:8,
      !is.na(ploidy_class),
      is.finite(diameter)
    ) |>
    mutate(
      condition = factor(condition, levels = c("young", "old")),
      ploidy_class = factor(ploidy_class, levels = c("2N", "4N", "8N")),
      zonation_bin_anchor = as.integer(zonation_bin_anchor)
    ) |>
    filter(!is.na(ploidy_class)) |>
    group_by(pathway, condition, ploidy_class, zonation_bin_anchor) |>
    summarize(
      n_cells = n(),
      median_auc = median(auc, na.rm = TRUE),
      median_diameter = median(diameter, na.rm = TRUE),
      .groups = "drop"
    ) |>
    mutate(
      column_x = as.integer(ploidy_class) + ifelse(condition == "young", 0L, 3L),
      zonation_y = 9L - zonation_bin_anchor,
      diameter_tertile = cut(
        median_diameter,
        breaks = diameter_breaks,
        include.lowest = TRUE,
        labels = c("small", "medium", "large")
      ),
      diameter_tertile = factor(diameter_tertile, levels = c("small", "medium", "large"))
    )
}

# plotting a dot matrix by zonation bin, age and ploidy
plot_pathway_zonation_age_ploidy_dotmatrix <- function(df, pathway_name) {
  dotmatrix_df <- build_pathway_zonation_age_ploidy_dotmatrix_df(df, pathway_name)
  diameter_tertile_labels <- format_diameter_tertile_labels(get_diameter_tertile_breaks(df))

  if (nrow(dotmatrix_df) == 0) {
    return(
      ggplot() +
        annotate("text", x = 0, y = 0, label = "No zonation/ploidy/AUCell values available") +
        theme_void() +
        labs(title = pathway_name)
    )
  }

  ggplot(dotmatrix_df, aes(x = column_x, y = zonation_y)) +
    geom_point(
      aes(size = diameter_tertile, color = median_auc),
      alpha = 0.95
    ) +
    geom_vline(xintercept = 3.5, color = "grey70", linewidth = 0.6) +
    scale_x_continuous(
      breaks = 1:6,
      labels = rep(c("2N", "4N", "8N"), 2),
      expand = expansion(add = 0.35),
      sec.axis = dup_axis(
        breaks = c(2, 5),
        labels = c("young", "old"),
        name = NULL
      )
    ) +
    scale_y_continuous(
      breaks = 1:8,
      labels = rev(as.character(1:8)),
      expand = expansion(add = 0.45)
    ) +
    scale_color_gradientn(
      name = "Median\nAUCell",
      colors = c("#000004", "#3B0F70", "#8C2981", "#DE4968", "#FE9F6D", "#FCFDBF"),
      na.value = "grey90"
    ) +
    scale_size_manual(
      name = "Median cell\ndiameter",
      values = c(small = 3.2, medium = 5.1, large = 7.0),
      labels = diameter_tertile_labels,
      drop = FALSE
    ) +
    labs(
      title = pathway_name,
      x = "Ploidy class",
      y = "Zonation bin"
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      axis.text.x = element_text(size = 8),
      axis.text.x.top = element_text(face = "bold", size = 10, margin = margin(b = 4)),
      axis.text.y = element_text(size = 8),
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      legend.position = "right",
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 8),
      legend.key.height = unit(0.42, "cm"),
      legend.key.width = unit(0.5, "cm"),
      plot.margin = margin(t = 8, r = 24, b = 14, l = 18)
    )
}

# plotting dominant ploidy by zonation bin, age and cell size
plot_dominant_ploidy_zonation_age_size_dotmatrix <- function(df) {
  cell_df <- df |>
    distinct(cell_id, .keep_all = TRUE) |>
    filter(
      !is.na(condition),
      condition %in% c("young", "old"),
      !is.na(zonation_bin_anchor),
      zonation_bin_anchor %in% 1:8,
      !is.na(size_bin_tertile),
      !is.na(ploidy_class)
    ) |>
    mutate(
      condition = factor(condition, levels = c("young", "old")),
      size_bin_tertile = factor(size_bin_tertile, levels = c("small", "medium", "large")),
      ploidy_class = factor(ploidy_class, levels = c("2N", "4N", "8N")),
      zonation_bin_anchor = as.integer(zonation_bin_anchor)
    ) |>
    filter(!is.na(size_bin_tertile), !is.na(ploidy_class))

  if (nrow(cell_df) == 0) {
    return(
      ggplot() +
        annotate("text", x = 0, y = 0, label = "No zonation/size/ploidy values available") +
        theme_void()
    )
  }

  dotmatrix_df <- cell_df |>
    count(condition, size_bin_tertile, zonation_bin_anchor, ploidy_class, name = "n_ploidy") |>
    group_by(condition, size_bin_tertile, zonation_bin_anchor) |>
    mutate(
      n_cells = sum(n_ploidy),
      ploidy_fraction = n_ploidy / n_cells
    ) |>
    arrange(condition, size_bin_tertile, zonation_bin_anchor, desc(n_ploidy), ploidy_class) |>
    slice_head(n = 1) |>
    ungroup() |>
    mutate(
      column_x = as.integer(size_bin_tertile) + ifelse(condition == "young", 0L, 3L),
      zonation_y = 9L - zonation_bin_anchor
    )

  cell_count_legend_breaks <- c(10, 50, 100)

  write_csv(
    dotmatrix_df,
    file.path(dominant_ploidy_size_dotmatrix_dir, "dominant_ploidy_zonation_age_size_dotmatrix_values.csv")
  )

  ggplot(dotmatrix_df, aes(x = column_x, y = zonation_y)) +
    geom_point(
      aes(size = n_cells, color = ploidy_class),
      alpha = 0.95
    ) +
    geom_vline(xintercept = 3.5, color = "grey70", linewidth = 0.6) +
    scale_x_continuous(
      breaks = 1:6,
      labels = rep(c("small", "medium", "large"), 2),
      expand = expansion(add = 0.35),
      sec.axis = dup_axis(
        breaks = c(2, 5),
        labels = c("young", "old"),
        name = NULL
      )
    ) +
    scale_y_continuous(
      breaks = 1:8,
      labels = rev(as.character(1:8)),
      expand = expansion(add = 0.45)
    ) +
    scale_color_manual(name = "Dominant ploidy", values = ploidy_colors, drop = FALSE) +
    scale_size_continuous(
      name = "Cells",
      range = c(2.4, 8.0),
      breaks = cell_count_legend_breaks
    ) +
    labs(
      title = "Dominant ploidy across zonation, age, and cell size",
      x = "Cell size groups",
      y = "Zonation bin"
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      axis.text.x = element_text(size = 8),
      axis.text.x.top = element_text(face = "bold", size = 10, margin = margin(b = 4)),
      axis.text.y = element_text(size = 8),
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      legend.position = "right",
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 8),
      plot.margin = margin(t = 8, r = 18, b = 14, l = 18)
    )
}

# plotting dominant ploidy by zonation bin, age and mouse
plot_dominant_ploidy_zonation_age_mouse_dotmatrix <- function(df) {
  cell_df <- df |>
    distinct(cell_id, .keep_all = TRUE) |>
    filter(
      !is.na(condition),
      condition %in% c("young", "old"),
      !is.na(mouse_id),
      !is.na(zonation_bin_anchor),
      zonation_bin_anchor %in% 1:8,
      is.finite(diameter),
      !is.na(ploidy_class)
    ) |>
    mutate(
      condition = factor(condition, levels = c("young", "old")),
      mouse_id = as.character(mouse_id),
      ploidy_class = factor(ploidy_class, levels = c("2N", "4N", "8N")),
      zonation_bin_anchor = as.integer(zonation_bin_anchor)
    ) |>
    filter(!is.na(ploidy_class))

  if (nrow(cell_df) == 0) {
    return(
      ggplot() +
        annotate("text", x = 0, y = 0, label = "No zonation/mouse/ploidy values available") +
        theme_void()
    )
  }

  mouse_layout <- cell_df |>
    distinct(condition, mouse_id) |>
    arrange(condition, mouse_id) |>
    group_by(condition) |>
    mutate(mouse_index = row_number()) |>
    ungroup() |>
    mutate(
      column_x = mouse_index + ifelse(condition == "young", 0L, max(mouse_index[condition == "young"], na.rm = TRUE)),
      mouse_label = paste("mouse", column_x),
      age_center_x = ave(column_x, condition, FUN = mean)
    )

  separator_x <- max(mouse_layout$column_x[mouse_layout$condition == "young"], na.rm = TRUE) + 0.5

  dotmatrix_df <- cell_df |>
    count(condition, mouse_id, zonation_bin_anchor, ploidy_class, name = "n_ploidy") |>
    group_by(condition, mouse_id, zonation_bin_anchor) |>
    mutate(
      n_cells = sum(n_ploidy),
      ploidy_fraction = n_ploidy / n_cells
    ) |>
    arrange(condition, mouse_id, zonation_bin_anchor, desc(n_ploidy), ploidy_class) |>
    slice_head(n = 1) |>
    ungroup() |>
    left_join(
      cell_df |>
        group_by(condition, mouse_id, zonation_bin_anchor) |>
        summarize(median_diameter = median(diameter, na.rm = TRUE), .groups = "drop"),
      by = c("condition", "mouse_id", "zonation_bin_anchor")
    ) |>
    left_join(mouse_layout |> select(condition, mouse_id, column_x), by = c("condition", "mouse_id")) |>
    mutate(zonation_y = 9L - zonation_bin_anchor)

  diameter_legend_breaks <- c(38, 45, 50)

  write_csv(
    dotmatrix_df,
    file.path(dominant_ploidy_mouse_dotmatrix_dir, "dominant_ploidy_zonation_age_mouse_dotmatrix_values.csv")
  )

  ggplot(dotmatrix_df, aes(x = column_x, y = zonation_y)) +
    geom_point(
      aes(size = median_diameter, color = ploidy_class),
      alpha = 0.95
    ) +
    geom_vline(xintercept = separator_x, color = "grey70", linewidth = 0.6) +
    scale_x_continuous(
      breaks = mouse_layout$column_x,
      labels = mouse_layout$mouse_label,
      expand = expansion(add = 0.45),
      sec.axis = dup_axis(
        breaks = unique(mouse_layout$age_center_x),
        labels = levels(cell_df$condition),
        name = NULL
      )
    ) +
    scale_y_continuous(
      breaks = 1:8,
      labels = rev(as.character(1:8)),
      expand = expansion(add = 0.45)
    ) +
    scale_color_manual(name = "Dominant ploidy", values = ploidy_colors, drop = FALSE) +
    scale_size_continuous(
      name = "Median cell\ndiameter",
      range = c(2.8, 8.0),
      breaks = diameter_legend_breaks,
      labels = function(x) formatC(x, format = "f", digits = 0)
    ) +
    labs(
      title = "Dominant ploidy across zonation, age, and mouse",
      x = "Mouse",
      y = "Zonation bin"
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      axis.text.x = element_text(size = 8, angle = 0, hjust = 0.5),
      axis.text.x.top = element_text(face = "bold", size = 10, margin = margin(b = 4)),
      axis.text.y = element_text(size = 8),
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      legend.position = "right",
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 8),
      plot.margin = margin(t = 8, r = 18, b = 18, l = 18)
    )
}

# testing differences in variability between groups
brown_forsythe_p <- function(values, groups) {
  ok <- is.finite(values) & !is.na(groups)
  values <- values[ok]
  groups <- as.factor(groups[ok])
  if (length(unique(groups)) < 2 || any(table(groups) < 2)) {
    return(NA_real_)
  }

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
  if (length(unique(groups)) != 2 || any(table(groups) < 2)) {
    return(NA_real_)
  }

  suppressWarnings(stats::t.test(values ~ groups)$p.value)
}

# testing differences in distributions between groups
safe_ks_p <- function(values, groups) {
  ok <- is.finite(values) & !is.na(groups)
  values <- values[ok]
  groups <- as.factor(groups[ok])
  if (length(unique(groups)) != 2 || any(table(groups) < 2)) {
    return(NA_real_)
  }

  groups <- droplevels(groups)
  suppressWarnings(stats::ks.test(values[groups == levels(groups)[1]], values[groups == levels(groups)[2]])$p.value)
}
