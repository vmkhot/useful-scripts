## ------------------------------------------------------------------------
## Heatmap of downregulated genes, faceted (row-split) by "system"
## rows = genes, columns = time series, diverging PRGn colour scale
## ------------------------------------------------------------------------

library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)

# ---- 1. Load data ---------------------------------------------------------
# Update the path to point at your tab-separated file
df <- read.csv("differential_expression_for_plotting.csv",header = TRUE)

df <- df %>%
  rename_with(~str_remove(.x, "X"))

# ---- 2. Define the time-point columns, in the order they should appear ---
# These are numeric-looking column names, so they need backticks/quoting
time_cols <- c("12","24","30","36","40","44","48","52","56","60",
               "66","68","72","78","84")

# ---- 3. Filter to downregulated genes -------------------------------------
df_down <- df %>%
  filter(regulation_group == "Mid-Upregulated") %>%
  filter(plot == "main") #%>%
  # filter(abi == "effector")

# ---- 4. Build the numeric matrix (genes x time points) --------------------
# short_name is used as the row label - swap for `gene` if you prefer the
# full gene ID, or make a unique label if short_name has duplicates
mat <- df_down %>%
  select(short_name, all_of(time_cols)) %>%
  distinct(short_name, .keep_all = TRUE) %>%
  column_to_rownames("short_name") %>%
  as.matrix()
  

#r faceting by "system" and labelling cluster ----
  row_anno_df <- df_down %>%
  select(short_name, system, cluster_number) %>%
  distinct(short_name, .keep_all = TRUE)

# make sure annotation order matches the matrix row order exactly
row_anno_df <- row_anno_df[match(rownames(mat), row_anno_df$short_name), ]

# text annotation showing cluster_number, to sit on the right of the heatmap
# (short_name row labels stay on the left, set in the Heatmap() call below)
cluster_anno <- rowAnnotation(
  cluster = anno_text(
    as.character(row_anno_df$cluster_number),
    gp = gpar(fontsize = 11,col="#21c292",fontface = "bold"),
    just = "left"
  ),
  annotation_name_side = "top",
  annotation_name_gp = gpar(fontsize = 12, fontface = "bold"),
  annotation_label = "Cluster"
)

# ---- 6. Diverging colour scale (PRGn), centred on 0 ------------------------
max_abs <- max(abs(mat), na.rm = TRUE)
col_fun <- colorRamp2(
  seq(-max_abs, max_abs, length.out = 11),
  brewer.pal(11, "PRGn")
)

# ---- 7. Build the heatmap ---------------------------------------------------
library(gridtext)  # for gt_render(), lets us use HTML-style markup (e.g. <sub>) in titles

ht <- Heatmap(
  mat,
  name              = "log2FC",
  col               = col_fun,
  show_heatmap_legend = FALSE,   # suppress the default legend - we're drawing our own custom one below
  
  # keep the time series in its natural chronological order (no clustering
  # on columns, since this is a time course, not exploratory data)
  cluster_columns   = FALSE,
  column_order      = time_cols,
  column_labels     = str_remove(time_cols, "^X"),   # show 12, 24, ... not X12, X24
  column_title      = "Time (hours)",
  column_names_rot  = 0,
  column_title_side = "bottom",
  column_names_centered = TRUE,
  
  # cluster genes within each system, but you can set to FALSE to keep the
  # original row order instead
  cluster_rows      = FALSE,
  show_row_dend     = FALSE,
  
  # facet ("split") rows by system
  row_split         = row_anno_df$system,
  row_title_rot     = 0,
  row_title_gp      = gpar(fontface = "bold", fontsize = 13),  # bold facet labels
  row_gap           = unit(2, "mm"),
  
  # genes on the y-axis, labelled on the left
  row_names_side    = "right",
  row_names_gp      = gpar(fontsize = 11),
  
  # cluster_number labelled on the right
  right_annotation  = cluster_anno,
  border            = TRUE,
  rect_gp           = gpar(col = "white", lwd = 0.5))

lgd <- Legend(
  col_fun      = col_fun,
  title        = gt_render("Log<sub>2</sub> FC"),
  direction    = "vertical",
  legend_height = unit(4, "cm"),
  title_gp     = gpar(fontsize = 12, fontface = "bold"),
  labels_gp    = gpar(fontsize = 11)   # legend axis text size
)

draw(ht,
     heatmap_legend_list = list(lgd),
     heatmap_legend_side = "right")
