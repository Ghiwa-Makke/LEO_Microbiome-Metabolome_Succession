##### LEO paper - Advanced Science (Wiley)
##### LEO - surface samples - LC-MS/MS metabolites (RP + HILIC) - Figure S7
##### a) compound superclass heatmap, b) differentially abundant RP features by superclass, c) KEGG pathway class heatmap
##### Run Fig6.R first (it saves the plot used in panel b)


# 1. Setup ----------------------------------------------------------------

# Load Libraries --
suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(RColorBrewer)
  library(pheatmap)
  library(gridExtra)
  library(grid)
})

## Directories -------------------------------------------------------------

input_dir <- 'Metabolomics_input/'
figures_dir <- 'Outputs/output_figures_final/'

dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

## Colors ------------------------------------------------------------------

map_cols <- rev(colorRampPalette(brewer.pal(11, 'RdYlBu'))(100))
annot_cols <- list(Type = c(Bare = '#3d1d0a', Biocrust = '#a8581b', Moss = '#116311'))

## Functions ---------------------------------------------------------------

# Read a normalized table (samples x features) and standardize each sample
read_norm <- function(f) {
  read.csv(paste0(input_dir, f), row.names = 1, check.names = FALSE) %>%
    t() %>%
    scale() %>%
    t() %>%
    as.data.frame() %>%
    rownames_to_column(var = 'SampleName')
}

# Average the intensities of each group per sample (groups x samples, samples ordered by stage)
average_by_group <- function(annotation, group) {
  norm_long %>%
    left_join(annotation, by = 'FeatureID', relationship = 'many-to-many') %>%
    mutate(Group = replace_na(.data[[group]], ifelse(group == 'Superclass', 'Other', 'No Kegg annotation'))) %>%
    group_by(SampleName, Group) %>%
    summarise(avg_intensity = mean(intensities), .groups = 'drop') %>%
    pivot_wider(names_from = SampleName, values_from = avg_intensity) %>%
    column_to_rownames(var = 'Group') %>%
    select(all_of(metadata$SampleName))
}

# Heatmap scaled by row, with gaps between stages
heatmap_plot <- function(mat, title) {
  pheatmap(mat,
           clustering_distance_rows = 'correlation',
           cluster_cols = FALSE,
           scale = 'row',
           border_color = NA,
           annotation_col = metadata %>% column_to_rownames(var = 'SampleName'),
           annotation_colors = annot_cols,
           color = map_cols,
           gaps_col = cumsum(table(metadata$Type))[1:2],
           show_colnames = FALSE,
           main = title,
           fontsize = 8)
}

# Panel letter
tag <- function(x) textGrob(x, x = 0.01, hjust = 0, gp = gpar(fontsize = 9, fontface = 'bold'))


# 2. Data Reformatting ----------------------------------------------------

# Import normalized RP and HILIC tables and combine them (samples present in both)
norm_long <- inner_join(read_norm('RP_norm_pareto.csv'),
                        read_norm('HILIC_norm_pareto.csv'), by = 'SampleName') %>%
  pivot_longer(-SampleName, names_to = 'FeatureID', values_to = 'intensities')

# Import metadata, ordered by stage
metadata <- read.csv(paste0(input_dir, 'fixed_metadata.csv')) %>%
  arrange(Type, SampleName) %>%
  select(SampleName, Type)

# Import compound superclasses
classification <- bind_rows(
  read.csv(paste0(input_dir, 'RP_Compound_Inchikey_classifications.csv')) %>%
    select(FeatureID, Superclass = Final_Superclass),
  read.csv(paste0(input_dir, 'HILIC_Compound_Inchikey_classifications.csv')) %>%
    select(FeatureID, Superclass = Final_Superclass)
) %>%
  mutate(Superclass = na_if(Superclass, '')) %>%
  distinct()

# Import KEGG pathways and their classes
KEGG_db <- read_xlsx(paste0(input_dir, 'KEGG_patheway_Classes_all.xlsx'))

Kegg_pathways <- bind_rows(
  read.csv(paste0(input_dir, 'RP_Compound_Kegg_pathways.csv')) %>%
    select(FeatureID, KEGG_pathway),
  read.csv(paste0(input_dir, 'HILIC_Compound_Kegg_pathways.csv')) %>%
    select(FeatureID, KEGG_pathway)
) %>%
  left_join(KEGG_db, by = 'KEGG_pathway')


# 3. Compound superclass heatmap (Figure S7a) -----------------------------

class_matrix <- average_by_group(classification, 'Superclass')

class_heatmap <- heatmap_plot(class_matrix, 'Compound Superclass - Heatmap')


# 4. Differentially abundant features (Figure S7b) ------------------------

# Bar plot of RP features by superclass, saved by Fig6.R
class_plot <- readRDS(paste0(figures_dir, 'Additional/FigS8B_class_plot.rds'))

class_plot


# 5. KEGG pathway class heatmap (Figure S7c) ------------------------------

pathway_matrix <- average_by_group(Kegg_pathways, 'Pathway_Subclass')

kegg_heatmap <- heatmap_plot(pathway_matrix, 'KEGG Pathway Classes - Heatmap')


# 6. Figure S7 ------------------------------------------------------------

final_plot <- arrangeGrob(
  arrangeGrob(class_heatmap$gtable, top = tag('a')),
  arrangeGrob(ggplotGrob(class_plot), top = tag('b')),
  arrangeGrob(kegg_heatmap$gtable, top = tag('c')),
  ncol = 1, heights = c(1, 1, 1))

# Display the combined plot
grid.newpage()
grid.draw(final_plot)

ggsave(paste0(figures_dir, 'SupFigS7.pdf'), final_plot, width = 180, height = 250, units = 'mm', device = cairo_pdf, bg = 'white')
ggsave(paste0(figures_dir, 'SupFigS7.tiff'), final_plot, width = 180, height = 250, units = 'mm', dpi = 600, compression = 'lzw', bg = 'white')