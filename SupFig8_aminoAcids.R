##### LEO paper - Advanced Science (Wiley)
##### LEO - surface samples - LC-MS/MS metabolites - Figure S8
##### Amino acids across stages: a) RP, b) HILIC (log-transformed, Pareto-scaled)


# 1. Setup ----------------------------------------------------------------

# Load Libraries --
suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(lmerTest)
  library(patchwork)
})

## Directories -------------------------------------------------------------

input_dir <- 'Metabolomics_input/'
figures_dir <- 'Outputs/output_figures_final/'
tables_dir <- 'Outputs/output_tables_final/FigureTables/'

dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)

## Themes and colors -------------------------------------------------------

theme_fig <- theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(),
        panel.spacing.x = unit(1.5, 'mm'),
        panel.spacing.y = unit(1, 'mm'),
        strip.text = element_text(size = 9, face = 'bold', margin = margin(1.2, 0, 1.2, 0, 'mm')),
        strip.background = element_rect(fill = 'grey93'),
        axis.text.x = element_text(size = 8.5, colour = 'black'),
        axis.text.y = element_text(size = 8, colour = 'black'),
        axis.title.y = element_text(size = 10),
        plot.title = element_text(size = 10, face = 'bold', hjust = 0.5, margin = margin(0, 0, 1, 0, 'mm')),
        plot.tag = element_text(size = 12, face = 'bold'),
        plot.margin = margin(1, 1, 1, 1, 'mm'))

# Stage order and colors
stage_levels <- c('Bare', 'Biocrust', 'Moss')
stage_cols <- c(Bare = '#3d1d0a', Biocrust = '#a8581b', Moss = '#116311')

## Functions ---------------------------------------------------------------

# Peak areas of all features, with name, annotation level and stage
read_features <- function(platform, feature_file, metadata_file) {
  clean_sample <- function(x) {
    x %>%
      str_remove(paste0('^', platform, '_Neg_')) %>%
      str_remove('Area: ') %>%
      str_remove('\\.raw.*') %>%
      str_remove(paste0(platform, '_'))
  }
  
  metadata <- read_csv(paste0(input_dir, metadata_file), show_col_types = FALSE) %>%
    mutate(SampleID = clean_sample(SampleID)) %>%
    select(SampleID, Type, Slope, Location)
  
  read_xlsx(paste0(input_dir, feature_file)) %>%
    select(FeatureID, Name = Final_name, Annotation_Confidence, contains('Area:')) %>%
    pivot_longer(contains('Area:'), names_to = 'SampleID', values_to = 'area') %>%
    filter(area > 0) %>%
    mutate(platform = platform,
           SampleID = clean_sample(SampleID),
           Annotation_Confidence = as.character(Annotation_Confidence)) %>%
    inner_join(metadata, by = 'SampleID') %>%
    filter(Type %in% stage_levels) %>%
    mutate(Type = factor(Type, levels = stage_levels))
}

# Linear mixed model and contrasts between stages (same model as the main analysis)
# A positive difference means higher in the later stage
test_stages <- function(df, value) {
  df$y <- df[[value]]
  mod <- lmer(y ~ Type + (1 | Slope/Location), data = df)
  contrasts <- list(Bare_Biocrust = c(0, 1, 0),
                    Biocrust_Moss = c(0, -1, 1),
                    Bare_Moss = c(0, 0, 1))
  imap_dfr(contrasts, ~ tibble(comparison = .y,
                               difference = sum(.x * fixef(mod)),
                               p = contest(mod, L = .x)$`Pr(>F)`))
}

# Boxplots of all amino acids of one dataset
amino_plot <- function(dataset) {
  df <- amino_table %>%
    filter(platform == dataset) %>%
    mutate(compound = fct_relevel(compound, 'Total amino acids'))
  
  # Significance brackets: neighbouring stages share the first line, Bare vs Moss goes above
  brackets <- stat_table %>%
    filter(data == 'pareto', platform == dataset, p_adj < 0.05) %>%
    left_join(df %>%
                group_by(compound) %>%
                summarise(top = max(pareto), range = diff(range(pareto))), by = 'compound') %>%
    group_by(compound) %>%
    mutate(x1 = c(Bare_Biocrust = 1.04, Biocrust_Moss = 2.04, Bare_Moss = 1.04)[comparison],
           x2 = c(Bare_Biocrust = 1.96, Biocrust_Moss = 2.96, Bare_Moss = 2.96)[comparison],
           line = ifelse(comparison == 'Bare_Moss' & n() > 1, 2, 1),
           y = top + range * (0.08 + 0.17 * (line - 1))) %>%
    ungroup() %>%
    mutate(compound = factor(compound, levels = levels(df$compound)))
  
  ggplot(df, aes(x = Type, y = pareto)) +
    geom_boxplot(aes(fill = Type),
                 alpha = 0.75, width = 0.65, linewidth = 0.35, outlier.shape = NA) +
    geom_point(position = position_jitter(width = 0.13, height = 0, seed = 1), size = 0.6) +
    geom_segment(data = brackets, aes(x = x1, xend = x2, y = y, yend = y), linewidth = 0.35) +
    geom_text(data = brackets, aes(x = (x1 + x2) / 2, y = y, label = stars), size = 4, vjust = 0.25) +
    scale_fill_manual(values = stage_cols, guide = 'none') +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 3), expand = expansion(mult = c(0.05, 0.14))) +
    facet_wrap(~compound, scales = 'free_y', ncol = 4) +
    labs(x = NULL,
         y = 'Normalized abundance',
         title = dataset) +
    theme_fig
}


# 2. Data Reformatting ----------------------------------------------------

# Import RP and HILIC features
all_features <- bind_rows(
  read_features('RP', 'LEO_RP_Compound_Annotation_Table.xlsx', 'LEO_RP_metadata.csv'),
  read_features('HILIC', 'HILIC_Compounds_Table_final.xlsx', 'HILIC_Matadata.csv')
)

duplicates <- all_features %>%
  filter(!is.na(Name)) %>%
  arrange(SampleID) %>%
  group_by(platform, Name, FeatureID) %>%
  summarise(areas = paste(SampleID, area, collapse = ' '), .groups = 'drop') %>%
  group_by(platform, Name, areas) %>%
  filter(row_number() > 1) %>%
  ungroup() %>%
  select(platform, Name, FeatureID)

print(duplicates, n = Inf)

all_features <- all_features %>%
  anti_join(duplicates, by = c('platform', 'FeatureID')) %>%
  group_by(platform, SampleID) %>%
  mutate(norm_area = 100 * area / sum(area)) %>%
  group_by(platform) %>%
  mutate(m = min(area) / 10) %>%
  ungroup()

# Select amino acids annotated at Levels 1-2 (urea and polyamines were not found at these levels)
amino_features <- all_features %>%
  filter(str_extract(Annotation_Confidence, '\\d') %in% c('1', '2')) %>%
  mutate(compound = str_to_lower(Name) %>%
           str_remove_all('\\([^)]*\\)-?') %>%
           str_remove('^(dl|l|d)-') %>%
           str_trim() %>%
           recode(aspartate = 'aspartic acid', glutamate = 'glutamic acid')) %>%
  filter(compound %in% c('alanine', 'arginine', 'asparagine', 'aspartic acid', 'cysteine', 'glutamine',
                         'glutamic acid', 'glycine', 'histidine', 'isoleucine', 'leucine', 'lysine',
                         'methionine', 'phenylalanine', 'proline', 'serine', 'threonine', 'tryptophan',
                         'tyrosine', 'valine', 'ornithine', 'citrulline')) %>%
  mutate(compound = str_to_sentence(compound))

amino_table <- bind_rows(amino_features,
                         amino_features %>% mutate(compound = 'Total amino acids')) %>%
  group_by(platform, m, compound, SampleID, Type, Slope, Location) %>%
  summarise(area = sum(area), norm_area = sum(norm_area), .groups = 'drop') %>%
  mutate(log_area = log2((area + sqrt(area^2 + m^2)) / 2),
         log_norm = log2(norm_area)) %>%
  group_by(platform, compound) %>%
  mutate(pareto = (log_area - mean(log_area)) / sqrt(sd(log_area))) %>%
  ungroup()


# 3. Compare stages -------------------------------------------------------

stat_table <- map_dfr(c(pareto = 'pareto', percent_of_total = 'log_norm'), function(value) {
  amino_table %>%
    group_by(platform, compound) %>%
    group_modify(~ test_stages(.x, value)) %>%
    ungroup() %>%
    mutate(p_adj = p.adjust(p, method = 'BH'))
}, .id = 'data') %>%
  # The share of total signal is reported for total amino acids only
  filter(data == 'pareto' | compound == 'Total amino acids') %>%
  mutate(stars = case_when(p_adj < 0.001 ~ '***',
                           p_adj < 0.01 ~ '**',
                           p_adj < 0.05 ~ '*',
                           TRUE ~ 'ns'))

print(stat_table, n = Inf, width = Inf)

write_csv(stat_table, paste0(tables_dir, 'SupFigS8_amino_acids_stats.csv'))


# 4. Amino acid plots -----------------------------------------------------

RP_plot <- amino_plot('RP') + labs(tag = 'a')
RP_plot

HILIC_plot <- amino_plot('HILIC') + labs(tag = 'b')
HILIC_plot


# 5. Figure S8 ------------------------------------------------------------

# Panel heights follow the number of rows (4 compounds per row)
n_rows <- amino_table %>%
  group_by(platform) %>%
  summarise(n = ceiling(n_distinct(compound) / 4)) %>%
  deframe()

final_plot <- RP_plot / HILIC_plot +
  plot_layout(heights = n_rows[c('RP', 'HILIC')])

# Display the combined plot
print(final_plot)

# Save (full page: 180 x 235 mm)
ggsave(paste0(figures_dir, 'SupFigS8.pdf'), final_plot, width = 180, height = 235, units = 'mm', device = cairo_pdf, bg = 'white')
ggsave(paste0(figures_dir, 'SupFigS8.tiff'), final_plot, width = 180, height = 235, units = 'mm', dpi = 600, compression = 'lzw', bg = 'white')