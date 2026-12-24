##### LEO paper - Advanced Science (Wiley)
##### LEO - surface samples - LC-MS/MS RP metabolites - Figure 6
##### a) NMDS, b) Shannon diversity, c) network topology, d) microbe-metabolite networks (added in Illustrator)
##### Also makes the superclass bar plot used in Figure S8b


# 1. Setup ----------------------------------------------------------------

# Load Libraries --
suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(vegan)
  library(ggpubr)
  library(rstatix)
  library(cowplot)
  source('Custom_functions.R')
})

## Directories -------------------------------------------------------------

input_dir <- 'Metabolomics_input/'
figures_dir <- 'Outputs/output_figures_final/'
tables_dir <- 'Outputs/output_tables_final/FigureTables/'

dir.create(paste0(figures_dir, 'Additional'), recursive = TRUE, showWarnings = FALSE)
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)

## Themes and colors -------------------------------------------------------

theme_fig <- theme(plot.title = element_text(face = 'bold', hjust = 0.5, size = 8),
                   axis.text.x = element_text(size = 8, colour = 'black'),
                   axis.text.y = element_text(size = 8),
                   axis.title.x = element_text(size = 8),
                   axis.title.y = element_text(size = 8),
                   legend.text = element_text(size = 8),
                   legend.title = element_text(size = 8))

# Stage order and colors
stage_levels <- c('Bare', 'Biocrust', 'Moss')
stage_cols <- c(Bare = '#3d1d0a', Biocrust = '#a8581b', Moss = '#116311')

## Functions ---------------------------------------------------------------

# Clean sample names in the Compound Discoverer columns
clean_sample <- function(x) {
  x %>%
    str_remove('Area: |Gap Status: |Gap Fill Status: ') %>%
    str_remove('.raw.*') %>%
    str_remove('RP_')
}

# Significant features for one comparison (adjusted p < 0.05 and |log2FC| > 2)
# A positive log2FC means the feature is higher in the later stage
get_sig <- function(padj_col, l2fc_col, comparison) {
  lmer_RP_contra_adj %>%
    left_join(RP_fold, by = 'ft') %>%
    select(ft, L2FC = all_of(l2fc_col), padj = all_of(padj_col)) %>%
    filter(padj < 0.05, abs(L2FC) > 2) %>%
    mutate(Comparison = comparison,
           Abundance = ifelse(L2FC > 0, 'Increasing', 'Decreasing')) %>%
    left_join(Compound_Classification, by = c('ft' = 'FeatureID'))
}

# Smooth curve through three points
smooth_line <- function(y) {
  f <- splinefun(1:3, y, method = 'monoH.FC')
  tibble(x = seq(1, 3, length.out = 100), y = f(x))
}


# 2. Data Reformatting ----------------------------------------------------

## Compounds and metadata --------------------------------------------------

# Import compound table
cd_results_table <- read_xlsx(paste0(input_dir, 'LEO_RP_Compound_Annotation_Table.xlsx')) %>%
  arrange(desc(`Calc. MW`)) %>%
  mutate(Feature_ID = paste0('Feature', formatC(n():0001, width = 4, flag = '0'))) %>%
  select(FeatureID, Feature_ID, Final_name, Final_formula, `Calc. MW`, contains('Annotation source'),
         contains('Results'), contains('Area:'), contains('Gap Status:'), contains('Gap Fill Status:'),
         Annotation_Confidence) %>%
  group_by(Final_name) %>%
  add_count(Final_name) %>%
  mutate(name4plot = ifelse(is.na(Final_name), FeatureID,
                            ifelse(n == 1, Final_name, paste0(Final_name, '-isomer', n():1)))) %>%
  select(-n) %>%
  ungroup() %>%
  rename(Name = Final_name)

# Split formula into elemental counts, calculate ratios, thermodynamic indices and classes
cd_results_table$Formula <- sapply(cd_results_table$Final_formula, add_spaces_to_formula)
cd_results_table <- separate_formula(cd_results_table)
cd_results_table <- calc_ratios_n_idxs(cd_results_table)
cd_results_table <- calc_classes(cd_results_table)

# Import metadata and fix names
metadata <- read_csv(paste0(input_dir, 'LEO_RP_metadata.csv')) %>%
  mutate(across(c(SampleID, SampleName),
                ~ .x %>%
                  str_remove_all('^RP_Neg_|\\.raw \\(F\\d{1,3}\\)$') %>%
                  str_remove('Area: ') %>%
                  str_remove('.raw') %>%
                  str_remove('RP_'))) %>%
  filter(!grepl('Blank|Pooled|Not', SampleName, ignore.case = TRUE))

write_csv(metadata, paste0(tables_dir, 'fixed_metadata.csv'))

# Gather area under the curve (AUC) values per sample (gap-filled)
compounds_table <- cd_results_table %>%
  select(-contains('Gap Status:'), -contains('Gap Fill Status:')) %>%
  pivot_longer(contains('Area:'), names_to = 'SampleID', values_to = 'AUC') %>%
  filter(AUC > 0) %>%
  mutate(SampleID = clean_sample(SampleID)) %>%
  filter(!grepl('Blank|Pooled|S55', SampleID, ignore.case = TRUE)) %>%
  left_join(metadata, by = 'SampleID')

write_csv(compounds_table, paste0(tables_dir, 'gap_filled_compounds_table.csv'))

## Remove real gaps (used for diversity) -----------------------------------

gap_status <- cd_results_table %>%
  select(FeatureID, contains('Gap Status:')) %>%
  pivot_longer(contains('Gap Status:'), names_to = 'SampleID', values_to = 'gap_status') %>%
  mutate(SampleID = clean_sample(SampleID))

gap_fill_status <- cd_results_table %>%
  select(FeatureID, contains('Gap Fill Status:')) %>%
  pivot_longer(contains('Gap Fill Status:'), names_to = 'SampleID', values_to = 'gap_fill') %>%
  mutate(SampleID = clean_sample(SampleID))

# Kept: 0 = no gap, 16 = simulated peak, 64 = matching ion, 128 = re-detected peak
# Removed: full gaps, and gaps filled by trace area (8) or spectrum noise (32)
compounds_table_non_gap <- compounds_table %>%
  left_join(gap_status, by = c('FeatureID', 'SampleID')) %>%
  left_join(gap_fill_status, by = c('FeatureID', 'SampleID')) %>%
  filter(gap_status != 'Full gap',
         gap_fill %in% c(0, 16, 64, 128))

## Normalization -----------------------------------------------------------
# AUC per sample (rows) and feature (columns)
RP_raw <- compounds_table %>%
  select(FeatureID, SampleName, AUC) %>%
  pivot_wider(names_from = 'SampleName', values_from = 'AUC') %>%
  column_to_rownames(var = 'FeatureID') %>%
  t() %>%
  as.data.frame()

# Log transformation and Pareto scaling
RP_clean <- RP_raw %>%
  log_transform() %>%
  pareto_scale()

# Remove the "X" in front of column names if they exist
colnames(RP_clean) <- gsub('^X', '', colnames(RP_clean))

# Add metadata
RP_full <- RP_clean %>%
  as.data.frame() %>%
  rownames_to_column('SampleName') %>%
  left_join(metadata, by = 'SampleName') %>%
  select(-SampleID)

write_csv(RP_full, paste0(tables_dir, 'LMM_norm_auc.csv'))


# 3. Ordination (Figure 6a) -----------------------------------------------

# Calculating distance matrix
dm <- RP_full %>%
  column_to_rownames(var = 'SampleName') %>%
  select(-Type, -Location, -Slope) %>%
  vegdist(method = 'euclidean')

# Performing NMDS analysis 
set.seed(2026)
nmds_res <- metaMDS(dm,
                    k = 2,
                    maxit = 999,
                    trymax = 500,
                    wascores = TRUE)

nmds_res$stress
stressplot(nmds_res)

# Extracting NMDS scores and plotting
nmds_scores <- as.data.frame(scores(nmds_res, display = 'sites')) %>%
  rownames_to_column(var = 'SampleName') %>%
  left_join(metadata, by = 'SampleName')

nmds_plot <- ggplot(nmds_scores, aes(x = NMDS1, y = NMDS2, color = Type)) +
  geom_point(size = 1.5) +
  stat_ellipse(aes(fill = Type),
               geom = 'polygon', level = 0.95, alpha = 0.1,
               linetype = 1, linewidth = 1) +
  scale_color_manual(values = stage_cols) +
  scale_fill_manual(values = stage_cols) +
  labs(title = 'NMDS plot') +
  theme_fig +
  theme(legend.position = 'right')

nmds_plot


# 4. Diversity (Figure 6b) ------------------------------------------------

# Get intensity matrix (samples x compounds)
intensity_matrix <- compounds_table_non_gap %>%
  filter(SampleName %in% metadata$SampleName) %>%
  select(SampleName, name4plot, AUC) %>%
  pivot_wider(names_from = 'name4plot', values_from = 'AUC', values_fill = 0) %>%
  column_to_rownames(var = 'SampleName')

# Sum normalize intensities
norm_intensity_matrix <- intensity_matrix / rowSums(intensity_matrix)

# Shannon Diversity Index
Shannon_table <- tibble(SampleName = rownames(norm_intensity_matrix),
                        Shannon = vegan::diversity(norm_intensity_matrix, index = 'shannon')) %>%
  left_join(metadata, by = 'SampleName') %>%
  filter(!is.na(Type))

# Get significance
stat_table <- Shannon_table %>%
  wilcox_test(Shannon ~ Type) %>%
  add_xy_position(step.increase = 0.3) %>%
  add_significance()

stat_table

Shannon_plot <- ggplot(Shannon_table) +
  geom_boxplot(aes(x = Type, y = Shannon, fill = Type)) +
  scale_fill_manual(values = stage_cols, guide = 'none') +
  stat_pvalue_manual(data = stat_table, inherit.aes = FALSE, hide.ns = TRUE) +
  labs(title = 'Metabolite Diversity',
       x = NULL,
       y = 'Shannon diversity') +
  theme_fig +
  theme(axis.text.x = element_text(face = 'bold', size = 8, colour = 'black'))

Shannon_plot


# 5. Differential Analysis (Figure S8b) -----------------------------------

## Linear mixed model ------------------------------------------------------

# One model per feature: Type is a fixed effect, Slope and Location are random effects
lmer_RP <- RP_full %>%
  pivot_longer(cols = ends_with('RP'), names_to = 'ft', values_to = 'area') %>%
  mutate(Type = factor(Type, levels = stage_levels),
         Slope = factor(Slope, levels = c('West', 'Center', 'East')),
         Location = factor(Location)) %>%
  group_by(ft) %>%
  nest() %>%
  mutate(mod = map(data, function(x) lmerTest::lmer(area ~ Type + (1|Slope/Location), data = x)))

# p-values for each comparison and feature
lmer_RP_contra <- lmer_RP %>%
  mutate(Bare_Biocrust = map_dbl(mod, function(x) lmerTest::contest(x, L = c(0, 1, 0))$`Pr(>F)`),
         Bare_Moss = map_dbl(mod, function(x) lmerTest::contest(x, L = c(0, 0, 1))$`Pr(>F)`),
         Biocrust_Moss = map_dbl(mod, function(x) lmerTest::contest(x, L = c(0, -1, 1))$`Pr(>F)`)) %>%
  ungroup() %>%
  select(-data, -mod)

# Adjusted p-values (Bonferroni, over all features and comparisons)
lmer_RP_contra_adj <- lmer_RP_contra %>%
  pivot_longer(-ft, names_to = 'test', values_to = 'p') %>%
  mutate(padj = p.adjust(p, method = 'bonferroni')) %>%
  select(-p) %>%
  pivot_wider(names_from = 'test', values_from = 'padj')

# Number of significant features based on adjusted p-values only
lmer_RP_contra_adj %>%
  summarise(across(-ft, ~ sum(.x < 0.05)))

## Log2 fold change --------------------------------------------------------

RP_fold <- RP_raw %>%
  rownames_to_column('SampleName') %>%
  left_join(metadata, by = 'SampleName') %>%
  pivot_longer(cols = ends_with('RP'), names_to = 'ft', values_to = 'area') %>%
  group_by(ft) %>%
  nest() %>%
  mutate(B_C_l2fc = map_dbl(data, function(x) calc_log2fc(x, factor = 'Type', groups = c('Bare', 'Biocrust'))),
         B_M_l2fc = map_dbl(data, function(x) calc_log2fc(x, factor = 'Type', groups = c('Bare', 'Moss'))),
         C_M_l2fc = map_dbl(data, function(x) calc_log2fc(x, factor = 'Type', groups = c('Biocrust', 'Moss')))) %>%
  ungroup() %>%
  select(-data)

## Significant features ----------------------------------------------------

Compound_Classification <- read.csv(paste0(input_dir, 'RP_Compound_Inchikey_classifications.csv'))

sig_features <- bind_rows(
  get_sig('Bare_Biocrust', 'B_C_l2fc', 'Biocrust compared to Bare'),
  get_sig('Biocrust_Moss', 'C_M_l2fc', 'Moss compared to Biocrust'),
  get_sig('Bare_Moss', 'B_M_l2fc', 'Moss compared to Bare')
) %>%
  mutate(Comparison = fct_inorder(Comparison),
         Final_Superclass = replace_na(na_if(Final_Superclass, ''), 'Unclassified'))

# Number of significant features per comparison
sig_features %>%
  count(Comparison)

write_csv(sig_features, paste0(tables_dir, 'Pareto_LMM_sig_RP.csv'))

## Superclass bar plot -----------------------------------------------------

class_plot <- sig_features %>%
  count(Comparison, Superclass = Final_Superclass, Abundance) %>%
  mutate(n = ifelse(Abundance == 'Decreasing', -n, n)) %>%
  ggplot() +
  geom_col(aes(y = Superclass, x = n, fill = Abundance), alpha = 0.7) +
  facet_wrap(~Comparison) +
  scale_fill_manual(values = c('Decreasing' = 'lightsteelblue', 'Increasing' = 'tomato2')) +
  labs(title = 'Superclass ranks',
       x = 'Number of Features',
       y = 'Superclass') +
  theme_classic() +
  theme_fig +
  theme(plot.title = element_text(face = 'plain', hjust = 0.5, size = 8),
        strip.text = element_text(color = 'black', size = 6.5),
        legend.position = 'bottom')

class_plot

# Keep the plot for the Figure S8 script
saveRDS(class_plot, paste0(figures_dir, 'Additional/FigS8B_class_plot.rds'))


# 6. Network topology (Figure 6c) -----------------------------------------

# Microbe-metabolite network values from Cytoscape (Table S3)
topology <- tibble(Type = factor(stage_levels, levels = stage_levels),
                   clustering = c(0.674, 0.744, 0.752),
                   heterogeneity = c(0.849, 0.835, 0.735))

# Right axis (heterogeneity, 0.70-0.90) is drawn on the left-axis scale (0.65-0.80)
to_left <- function(y) (y - 0.70) * 0.75 + 0.65
to_right <- function(y) (y - 0.65) / 0.75 + 0.70

topology_plot <- ggplot(topology) +
  geom_rect(aes(xmin = as.numeric(Type) - 0.5, xmax = as.numeric(Type) + 0.5, fill = Type),
            ymin = -Inf, ymax = Inf, alpha = 0.2) +
  geom_line(data = smooth_line(topology$clustering), aes(x, y),
            colour = 'black', linewidth = 0.6) +
  geom_line(data = smooth_line(to_left(topology$heterogeneity)), aes(x, y),
            colour = '#4a90c8', linewidth = 0.6) +
  geom_point(aes(as.numeric(Type), clustering), colour = 'black', size = 2) +
  geom_point(aes(as.numeric(Type), to_left(heterogeneity)), colour = '#4a90c8', size = 2) +
  scale_fill_manual(values = stage_cols, guide = 'none') +
  scale_x_continuous(breaks = 1:3, labels = stage_levels, limits = c(0.5, 3.5), expand = c(0, 0)) +
  scale_y_continuous(name = 'Clustering coefficient',
                     limits = c(0.65, 0.80), breaks = seq(0.65, 0.80, 0.05),
                     sec.axis = sec_axis(~ to_right(.), name = 'Network heterogeneity',
                                         breaks = seq(0.70, 0.90, 0.10))) +
  labs(x = NULL,
       title = 'Network topology') +
  theme_bw() +
  theme_fig +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(face = 'bold', size = 8, colour = 'black'),
        axis.title.y.right = element_text(size = 8, colour = '#4a90c8'),
        axis.text.y.right = element_text(size = 8, colour = '#4a90c8'),
        axis.ticks.y.right = element_line(colour = '#4a90c8'))

topology_plot


# 7. Figure 6 -------------------------------------------------------------

# Top row: A, B, C
top_row <- plot_grid(nmds_plot, Shannon_plot, topology_plot, labels = c('A', 'B', 'C'),
                     label_size = 9, label_fontface = 'bold', align = 'h', axis = 'tb', ncol = 3,
                     rel_widths = c(1.3, 0.9, 1))

# Bottom row: empty space for D (networks, added in Illustrator)
bottom_row <- plot_grid(ggplot() + theme_void(), labels = 'D', label_size = 9, label_fontface = 'bold')

final_plot <- plot_grid(top_row, bottom_row, ncol = 1, rel_heights = c(70, 100))

# Display the combined plot
print(final_plot)

# Save (180 mm = double column; open the PDF in Illustrator to add panel D)
ggsave(paste0(figures_dir, 'Fig6.pdf'), final_plot, width = 180, height = 170, units = 'mm', device = cairo_pdf, bg = 'white')
ggsave(paste0(figures_dir, 'Fig6.tiff'), final_plot, width = 180, height = 170, units = 'mm', dpi = 600, compression = 'lzw', bg = 'white')