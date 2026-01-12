# Default: plots from the 'data' slot (log-normalized, natural log)

# desired_order <- c("geneA", "geneB", "geneC", ...)  # Your complete ordered list
# Subset to only include genes that are in your dataset
desired_order <- desired_order[desired_order %in% rownames(integrated_seurat)]
# Then use this ordered vector
features <- desired_order


# Create basic heat map
integrated_seurat$group <- paste(integrated_seurat$Group ,integrated_seurat$Group, sep = "_")
pdf("heatmap.pdf", width=the.width, height=the.heigth) 
# KAM <-   
    create_single_cell_complex_heatmap(
    seurat_object = integrated_seurat,
    features = features,
    group_by = "Group",
    percentage_legend_title = "Expression %",
    percentage_legend_labels = c("0%", "25%", "50%", "75%", "100%"),
    # NEW: Using ggsci color vectors
    cell_type_title = "Species",
    gene_color_palette = pal_npg()(3),
    time_color_palette = pal_lancet()(3),
    celltype_color_palette = pal_npg()(4),
    show_cell_borders = cell.borders,
    show_column_annotation = TRUE,
    split_by = "none",
    row_dend_reorder = FALSE, 
    cluster_cells = the.cluster_cells,
    show_time_annotation = FALSE,
    show_celltype_annotation = TRUE,
    # Custom expression heatmap colors
    color_range = c(-2, 0, 2),
    color_palette = c("#2166AC", "#F7F7F7", "#B2182B"),
    gene_name_mapping=gene_mapping,
    max_circle_size = the.max.circle,
    save_plot = NULL,
    #@ clustering_method_rows = the.clustering,
    #@ clustering_method_cols = the.clustering
    )
   dev.off()