build_umap_cell_type_plot <- function(input_to_process) {
  umap_coords <- input_to_process$umap_coords
  cell_ids <- input_to_process$cell_ids
  
  df_umap_cell_type <- data.frame(
    x = umap_coords[, 1],
    y = umap_coords[, 2],
    group = cell_ids[, 2]
  ) %>%
    mutate(group_pretty = label_map[group]) %>%
    filter(!is.na(group_pretty))
  
  df_umap_labels <- df_umap_cell_type %>%
    group_by(group_pretty) %>%
    summarize(x = mean(x), y = mean(y), .groups = "drop")
  
  pretty_colors <- setNames(color_map[names(label_map)], label_map)
  
  ggplot(df_umap_cell_type, aes(x, y)) +
    geom_point(aes(color = group_pretty), size = 2, alpha = 0.8) +
    scale_color_manual(values = pretty_colors) +
    geom_text(data = df_umap_labels, aes(label = group_pretty), vjust = -1, size = 8, fontface = "bold") +
    theme_void() +
    ggtitle("UMAP with Cell Types") +
    labs(color = " ") +
    theme(
      text = element_text(size = 24, face = "bold"),
      plot.title = element_text(hjust = 0.5),
      legend.position = "none"
    )
}

build_boxplot_plot <- function(input_to_process, selected_topic) {
  documents_topics <- input_to_process$documents_topics
  cell_ids <- input_to_process$cell_ids
  
  df_box_plot <- data.frame(
    values = as.numeric(documents_topics[selected_topic, ]),
    group = cell_ids[, 2]
  ) %>%
    mutate(group_pretty = label_map[group]) %>%
    filter(!is.na(group_pretty))
  
  dynamic_title <- paste("Topic", selected_topic, "Distribution")
  pretty_colors <- setNames(color_map[names(label_map)], label_map)
  
  ggplot(df_box_plot, aes(x = group_pretty, y = values, fill = group_pretty)) +
    geom_boxplot() +
    scale_fill_manual(values = pretty_colors) +
    scale_x_discrete(drop = FALSE) +
    labs(title = dynamic_title, x = "", y = "Topic Values") +
    theme_classic() +
    guides(fill = guide_legend(title = " ")) +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1),
      plot.title = element_text(hjust = 0.5),
      legend.position = "none",
      text = element_text(size = 24, face = "bold")
    )
}

build_umap_topic_plot <- function(input_to_process, selected_topic) {
  umap_coords <- input_to_process$umap_coords
  documents_topics <- input_to_process$documents_topics
  
  df_umap_topic <- data.frame(
    x = umap_coords[, 1],
    y = umap_coords[, 2],
    topic_score = documents_topics[selected_topic, rownames(umap_coords)]
  )
  df_umap_topic$Col <- colorRampPalette(c("gray", "#7b3294"))(100)[as.numeric(cut(df_umap_topic$topic_score, breaks = 100))]
  dynamic_title <- paste("Topic ", selected_topic, " Distribution", sep = "")
  
  ggplot(df_umap_topic, aes(x, y)) +
    geom_point(aes(color = topic_score), size = 2, alpha = 0.8) +
    theme_void() +
    ggtitle(dynamic_title) +
    labs(color = " ") + 
    theme(text = element_text(size = 24, face = "bold"), plot.title = element_text(hjust = 0.5)) +
    scale_colour_gradient2()
}

build_ccre_overlap_plot <- function(input_to_process, selected_topic) {
  data_matrix <- t(input_to_process$ccre_overlap)
  data_df <- as.data.frame(data_matrix)
  data_df["Cell Types"] <- rownames(data_matrix)
  
  data_melted <- reshape2::melt(data_df, id.vars = "Cell Types")
  
  data_melted <- data_melted %>%
    group_by(variable) %>%
    mutate(total = sum(value, na.rm = TRUE),
           percentage = if_else(total > 0, (value / total) * 100, 0)) %>%
    ungroup() %>%
    filter(is.finite(percentage))
  
  dynamic_title <- paste("Topic ", selected_topic, " cCRE Annotation Overlap", sep = "")
  
  ggplot(data_melted, aes(x = variable, y = percentage, fill = `Cell Types`)) +
    geom_bar(stat = "identity") +
    geom_text(aes(label = ifelse(percentage >= 10, paste0(round(percentage), "%"), "")),
              angle = 90,
              position = position_stack(vjust = 0.5),
              size = 12) +
    scale_fill_manual(values = color_map, labels = ccre_label_map) +
    scale_y_continuous(labels = scales::percent_format(scale = 1)) +
    labs(x = "", y = "", title = dynamic_title) +
    theme_minimal() +
    theme(
      text = element_text(size = 14, face = "bold", color = "black"),
      axis.title = element_text(size = 14, face = "bold", color = "black"),
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, face = "bold", color = "black"),
      plot.title = element_text(size = 14, face = "bold", color = "black")
    )
}

build_topic_heatmap <- function(input_to_process, use_raster = TRUE) {
  topic_matrix <- t(input_to_process$documents_topics)
  cell_ids <- input_to_process$cell_ids
  
  colnames(topic_matrix) <- paste0("Topic ", 1:ncol(topic_matrix))
  rownames(topic_matrix) <- cell_ids$id
  
  cell_ids <- cell_ids[cell_ids[, 1] %in% rownames(topic_matrix), ]
  annotation_row <- data.frame(CellType = cell_ids$cell_type)
  rownames(annotation_row) <- cell_ids$id
  annotation_row <- annotation_row[rownames(topic_matrix), , drop = FALSE]
  
  valid_rows <- !is.na(annotation_row$CellType)
  topic_matrix <- topic_matrix[valid_rows, , drop = FALSE]
  annotation_row <- annotation_row[valid_rows, , drop = FALSE]
  
  sorted_index <- order(annotation_row$CellType)
  topic_matrix <- topic_matrix[sorted_index, , drop = FALSE]
  annotation_row <- annotation_row[sorted_index, , drop = FALSE]
  
  unique_cell_types <- unique(annotation_row$CellType)
  cell_type_colors <- color_map[unique_cell_types]
  names(cell_type_colors) <- unique_cell_types
  
  missing_types <- setdiff(unique_cell_types, names(color_map))
  if (length(missing_types) > 0) {
    warning("Missing color codes for: ", paste(missing_types, collapse = ", "))
  }
  annotation_row$CellType_pretty <- label_map[annotation_row$CellType]
  
  valid_rows <- !is.na(annotation_row$CellType_pretty)
  annotation_row <- annotation_row[valid_rows, , drop = FALSE]
  topic_matrix <- topic_matrix[valid_rows, , drop = FALSE]
  
  cell_type_pretty_colors <- setNames(cell_type_colors[annotation_row$CellType], annotation_row$CellType_pretty)
  
  ha <- rowAnnotation(
    CellType = annotation_row$CellType_pretty,
    col = list(CellType = cell_type_pretty_colors),
    show_annotation_name = TRUE,
    annotation_name_gp = grid::gpar(fontsize = 12, fontface = "bold"),
    annotation_legend_param = list(
      title_gp = grid::gpar(fontsize = 12, fontface = "bold"),
      labels_gp = grid::gpar(fontsize = 12, fontface = "bold")
    )
  )
  Heatmap(
    topic_matrix,
    name = "Score",
    use_raster = use_raster,
    show_row_names = FALSE,
    show_column_names = TRUE,
    cluster_rows = FALSE,
    cluster_columns = TRUE,
    row_title = NULL,
    column_title = NULL,
    right_annotation = ha,
    col = colorRamp2(seq(min(topic_matrix), max(topic_matrix), length.out = 100),
                     rev(hcl.colors(100, "Rocket"))),
    column_names_gp = grid::gpar(fontsize = 14, fontface = "bold"),
    heatmap_legend_param = list(
      title = "Topic Weight",
      title_gp = grid::gpar(fontsize = 12, fontface = "bold"),
      labels_gp = grid::gpar(fontsize = 12, fontface = "bold")
    )
  )
}

build_scatter_plot <- function(df_scatter_plot, selected_topic, compared_topic) {
  df_scatter_plot$cell_groups <- factor(df_scatter_plot$cell_groups,
                                        levels = names(label_map),
                                        labels = label_map[names(label_map)])
  
  df_scatter_plot$color_group <- color_map[df_scatter_plot$cell_groups]
  
  x_limits <- range(df_scatter_plot$topic_compared, na.rm = TRUE)
  y_limits <- range(df_scatter_plot$topic_selected, na.rm = TRUE)
  axis_limits <- c(min(x_limits[1], y_limits[1]), max(x_limits[2], y_limits[2]))
  
  myStripStyle <- function(which.panel, factor.levels, ...) {
    panel.rect(0, 0, 1, 1,
               col = color_map[which.panel],
               border = 1)
    panel.text(x = 0.5, y = 0.5,
               font = 2,
               lab = factor.levels[which.panel],
               col = "white")
  }
  
  font.settings <- list(
    font = 1.5,
    cex = 1.5)
  
  my.theme <- list(
    par.xlab.text = font.settings,
    par.ylab.text = font.settings,
    axis.text = font.settings,
    sub.text = font.settings,
    add.text = font.settings)
  
  xyplot(topic_selected ~ topic_compared | cell_groups,
         data = df_scatter_plot,
         type = c("p", "r"),
         pch = 16,
         cex = 1.5,
         alpha = 0.6,
         col = "darkblue",
         col.line = "red",
         lwd = 2,
         xlab = list(label = paste0("Topic ", compared_topic)),
         ylab = list(label = paste0("Topic ", selected_topic)),
         scales = list(
           x = list(cex = 1.5, col = "black", limits = axis_limits),
           y = list(cex = 1.5, col = "black", limits = axis_limits)
         ),
         par.settings = my.theme,
         strip = myStripStyle
  )
}

build_great_dotplot <- function(input_to_process, selected_topic) {
  table_data <- data.frame(
    TermName = input_to_process$great[, "name"],
    BinomRaw = as.numeric(unlist(input_to_process$great[, "Binom_Raw_PValue"]))
  )
  table_data$Log10Binom <- -log10(table_data$BinomRaw)
  table_data <- table_data %>%
    arrange(desc(Log10Binom)) %>%
    head(10)
  dynamic_title <- paste("GREAT - Topic ", selected_topic, sep = "")
  
  ggplot(table_data, aes(x = Log10Binom, y = reorder(TermName, Log10Binom))) +
    geom_point(size = 12, color = "#0571b0") +
    theme_minimal() +
    labs(x = "-log10(p)", y = " ", title = dynamic_title) +
    theme(
      text = element_text(size = 28),
      axis.text = element_text(size = 28),
      plot.title = element_text(size = 28, face = "bold"),
      axis.title.x = element_text(size = 28)
    )
}

build_go_dotplot <- function(input_to_process, selected_topic) {
  table_data <- data.frame(
    GOTerm = input_to_process$go[["Term"]],
    ClassicFisher = as.numeric(unlist(input_to_process$go[["classicFisher"]]))
  )
  table_data$Log10Fisher <- -log10(table_data$ClassicFisher)
  table_data <- table_data %>%
    arrange(desc(Log10Fisher)) %>%
    head(10)
  dynamic_title <- paste("GO - Topic ", selected_topic, sep = "")
  
  ggplot(table_data, aes(x = Log10Fisher, y = reorder(GOTerm, Log10Fisher))) +
    geom_point(size = 12, color = "#ca0020") +
    theme_minimal() +
    labs(x = "-log10(p)", y = " ", title = dynamic_title) +
    theme(
      text = element_text(size = 28),
      axis.text = element_text(size = 28),
      plot.title = element_text(size = 28, face = "bold"),
      axis.title.x = element_text(size = 28)
    )
}

build_hybrid_umap_plot <- function(input_to_process, selected_word) {
  umap_coords <- input_to_process$umap_coords
  gpPal <- colorRampPalette(c("gray", "purple"))
  hybrid_expression <- input_to_process$hybrid_expression
  df_hybrid <- as.data.frame(as.matrix(hybrid_expression))
  df_umap_hybrid <- data.frame(
    x = umap_coords[, 1],
    y = umap_coords[, 2],
    binary_score = ifelse(df_hybrid[selected_word, rownames(umap_coords), drop = TRUE] > 0, 1, 0)
  )
  df_umap_hybrid$Col <- gpPal(2)[df_umap_hybrid$binary_score + 1]
  dynamic_title <- paste(selected_word, sep = "")
  
  ggplot(df_umap_hybrid, aes(x, y)) +
    geom_point(aes(color = factor(binary_score)), size = 1.5, alpha = 0.8) +
    scale_color_manual(values = gpPal(2)) +
    theme_void() +
    ggtitle(dynamic_title) +
    labs(color = "Presence") +
    theme(text = element_text(size = 16, face = "bold"), plot.title = element_text(hjust = 0.5))
}

build_top_words_barplot <- function(input_to_process) {
  weights <- unlist(input_to_process$top_words)
  df <- data.frame(
    TopWord = rownames(input_to_process$top_words),
    Weight = weights
  )
  df <- head(df[order(-df$Weight), ], 10)
  
  ggplot(df, aes(x = reorder(TopWord, Weight), y = Weight)) +
    geom_bar(stat = "identity", fill = "#6fd1d4") +
    coord_flip() +
    theme_minimal() +
    labs(title = "Top Words",
         x = "",
         y = "Probability") +
    theme(
      plot.margin = margin(t = 20, r = 30, b = 10, l = 10),
      text = element_text(size = 22),
      axis.text = element_text(size = 10),
      plot.title = element_text(size = 22, face = "bold", hjust = 0.5)
    )
}

build_pieplot <- function(input_to_process, selected_topic) {
  df <- data.frame(cbind(names(input_to_process$topic_composition),
                         input_to_process$topic_composition))
  colnames(df) <- c("group", "value")
  df$value <- as.numeric(df$value)
  df$group <- factor(df$group, levels = c("RNA", "ATAC", "HYBRID"))
  
  ymax <- max(df$value)
  dynamic_title <- paste("Topic ", selected_topic, " Total Vocabulary Representation", sep = "")
  
  ggplot(df, aes(x = group, y = value, fill = forcats::fct_inorder(group))) +
    geom_col(show.legend = FALSE) +
    ggtitle(dynamic_title) +
    xlab("Modality") +
    coord_flip() +
    geom_label(
      aes(label = scales::percent(value, accuracy = 0.1),
          y = value + ymax * 0.05),
      show.legend = FALSE,
      size = 8, label.padding = unit(0.1, "lines")
    ) +
    scale_y_continuous(limits = c(0, ymax * 1.1),
                       labels = scales::percent_format(accuracy = 0.1)) +
    theme_classic() +
    theme(text = element_text(size = 22, face = "bold"),
          plot.title = element_text(hjust = 0.5),
          axis.title.x = element_blank()) +
    scale_fill_manual(values = c("#ca0020", "#0571b0", "#7b3294"))
}

build_pieplot_download <- function(input_to_process, selected_topic) {
  df <- data.frame(cbind(names(input_to_process$topic_composition),
                         input_to_process$topic_composition))
  colnames(df) <- c("group", "value")
  df$value <- as.numeric(df$value)
  df$group <- factor(df$group, levels = c("RNA", "ATAC", "HYBRID"))
  dynamic_title <- paste("Topic", selected_topic, "Vocabulary Composition")
  
  ymax <- max(df$value)
  
  ggplot(df, aes(x = group, y = value, fill = forcats::fct_inorder(group))) +
    geom_col(show.legend = FALSE) +
    coord_flip() +
    ggtitle(dynamic_title) +
    geom_text(aes(label = scales::percent(value, accuracy = 0.1),
                  y = value + ymax * 0.02),
              size = 4, fontface = "bold", hjust = 0) +
    scale_y_continuous(limits = c(0, ymax * 1.1),
                       labels = scales::percent_format(accuracy = 0.1)) +
    theme_classic(base_size = 13) +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
          axis.title.x = element_blank(),
          axis.title.y = element_blank(),
          axis.text = element_text(size = 12)) +
    scale_fill_manual(values = c("#ca0020", "#0571b0", "#7b3294"))
}
