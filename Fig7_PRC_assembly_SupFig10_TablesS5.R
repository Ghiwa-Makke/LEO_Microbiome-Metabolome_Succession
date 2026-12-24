##### LEO paper - Advanced Science (Wiley)
##### LEO - surface samples - Community and metabolite assembly - Figure 7, Figure S10, Table S5
##### Figure 7: a) principal response curves (PRC), b) assembly processes, c) Mantel tests of betaNTI
##### Figure S10: betaNTI within each stage, a) microbes, b) metabolites


# 1. Setup ----------------------------------------------------------------

# Load Libraries --
suppressPackageStartupMessages({
  library(tidyverse)
  library(reshape2)
  library(vegan)
  library(rstatix)
  library(ggpubr)
  library(patchwork)
})

## Directories -------------------------------------------------------------

met_dir <- 'Metabolomics_input/Metabolite_Assembly/'
mic_dir <- 'Microbial_input/Microbial_Assembly/'
figures_dir <- 'Outputs/output_figures_final/'
tables_dir <- 'Outputs/output_tables_final/'

dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(paste0(tables_dir, 'FigureTables'), recursive = TRUE, showWarnings = FALSE)

## Themes and colors -------------------------------------------------------

theme_fig <- theme_bw() +
  theme(plot.title = element_text(face = 'bold', hjust = 0.5, size = 8),
        axis.title = element_text(size = 8),
        axis.text = element_text(size = 8, colour = 'black'),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 7),
        panel.grid = element_blank(),
        strip.text = element_text(size = 8, face = 'bold'))

# Stage order and colors
stage_levels <- c('Bare', 'Biocrust', 'Moss')
stage_cols <- c(Bare = '#3d1d0a', Biocrust = '#a8581b', Moss = '#116311')

# Dataset colors (PRC)
prc_cols <- c(Metabolite = 'black', Microbe = '#4a7fa8', Fungi = '#f0a830')

# Assembly process colors
process_cols <- c('Homogeneous selection' = '#ED553B',
                  'Variable selection' = '#F9A95A',
                  'Undominated' = '#3CAEA3',
                  'Homogenizing dispersal' = '#5894C1',
                  'Dispersal limitation' = '#89C6F5')

# Environmental variables used in the Mantel tests
env_labels <- c(water_content = 'Water content',
                MossCoverage = 'Moss cover',
                Biocrust_Coverage = 'Biocrust cover',
                C_N = 'C:N',
                TN = 'Total N',
                pH = 'pH',
                OC = 'Organic C')

## Functions ---------------------------------------------------------------
# Principal response curve: absolute coefficients relative to bare basalt
run_prc <- function(file) {
  auc <- read.csv(file, check.names = FALSE)
  prc_obj <- prc(auc[, -c(1, 2, 3, 4)], as.factor(auc$Treatment), as.factor(auc$Time))
  prc_sum <- summary(prc_obj)
  print(prc_sum)
  tibble(Type = factor(stage_levels, levels = stage_levels),
         value = abs(as.numeric(prc_sum$coefficients[1, ])))
}

# Read a betaNTI or RCBC matrix
read_mat <- function(f, id = '...1') {
  read_csv(f, show_col_types = FALSE) %>%
    column_to_rownames(var = id)
}

# Average a metabolite matrix across the three slopes
average_slopes <- function(name) {
  west <- read_mat(paste0(met_dir, 'West/output/LEO_West_', name, '.csv'))
  center <- read_mat(paste0(met_dir, 'Center/output/LEO_Center_', name, '.csv'))
  east <- read_mat(paste0(met_dir, 'East/output/LEO_East_', name, '.csv'))
  avg <- (west + center + east) / 3
  avg[upper.tri(avg)] <- t(avg)[upper.tri(avg)]
  diag(avg) <- NA
  avg
}

# betaNTI and RCBC of each sample pair, for pairs within the same stage
within_stage <- function(bnti_mat, rcbc_mat, stage_ids) {
  bnti_long <- melt(as.matrix(bnti_mat)) %>% filter(!is.na(value)) %>% rename(BNTI = value)
  rcbc_long <- melt(as.matrix(rcbc_mat)) %>% filter(!is.na(value)) %>% rename(RCBC = value)
  
  pairs <- full_join(bnti_long, rcbc_long, by = c('Var1', 'Var2')) %>%
    mutate(across(c(Var1, Var2), as.character),
           comb = paste(pmin(Var1, Var2), pmax(Var1, Var2), sep = ';')) %>%
    group_by(comb) %>%
    summarise(BNTI = mean(BNTI), RCBC = mean(RCBC, na.rm = TRUE), .groups = 'drop') %>%
    separate(comb, into = c('Var1', 'Var2'), sep = ';')
  
  imap_dfr(stage_ids, ~ pairs %>% filter(Var1 %in% .x & Var2 %in% .x) %>% mutate(Type = .y)) %>%
    mutate(Type = factor(Type, levels = stage_levels))
}

# Percentage of each assembly process per stage
assembly_by_stage <- function(within_pairs) {
  within_pairs %>%
    mutate(ecological = case_when(BNTI <= -2 ~ 'Homogeneous selection',
                                  BNTI >= 2 ~ 'Variable selection',
                                  abs(BNTI) < 2 & RCBC < -0.95 ~ 'Homogenizing dispersal',
                                  abs(BNTI) < 2 & RCBC > 0.95 ~ 'Dispersal limitation',
                                  abs(BNTI) < 2 & abs(RCBC) <= 0.95 ~ 'Undominated')) %>%
    filter(!is.na(ecological)) %>%
    count(Type, ecological) %>%
    group_by(Type) %>%
    mutate(percentage = n / sum(n) * 100) %>%
    ungroup()
}

# Mantel tests of betaNTI vs environmental differences, for each stage and variable
# (Bonferroni-adjusted within each stage)
run_mantel <- function(bnti_mat, env, id_col, stage_patterns) {
  set.seed(123)
  imap_dfr(stage_patterns, function(pattern, stage) {
    map_dfr(names(env_labels), function(v) {
      env_stage <- env %>%
        filter(str_detect(.data[[id_col]], pattern),
               !is.na(.data[[v]]),
               .data[[id_col]] %in% rownames(bnti_mat))
      ids <- env_stage[[id_col]]
      
      # Both matrices are in the same sample order
      fit <- mantel(as.dist(as.matrix(bnti_mat[ids, ids])),
                    dist(env_stage[[v]]),
                    method = 'pearson', permutations = 9999)
      tibble(Type = stage, Variable = v, Mantel_r = fit$statistic, p = fit$signif, n = length(ids))
    }) %>%
      mutate(p_adj = p.adjust(p, method = 'bonferroni'))
  })
}

# betaNTI violin plot (Wilcoxon tests between stages, Bonferroni-adjusted)
bnti_violin <- function(within_pairs) {
  stat_table <- within_pairs %>%
    wilcox_test(BNTI ~ Type) %>%
    adjust_pvalue(method = 'bonferroni') %>%
    add_significance() %>%
    add_xy_position(x = 'Type', step.increase = 0.11)
  
  ggplot(within_pairs, aes(x = Type, y = BNTI, fill = Type)) +
    geom_violin(alpha = 0.5, show.legend = FALSE) +
    geom_boxplot(width = 0.05, outlier.shape = NA, show.legend = FALSE) +
    geom_hline(yintercept = c(-2, 2), colour = 'red', lty = 2) +
    stat_pvalue_manual(stat_table, label = 'p.adj.signif', inherit.aes = FALSE,
                       hide.ns = TRUE, size = 3) +
    scale_fill_manual(values = stage_cols) +
    theme_fig
}


# 2. Data Reformatting ----------------------------------------------------

## Metabolites -------------------------------------------------------------

# Average betaNTI and RCBC across the three slopes
met_bnti <- average_slopes('TWCD_bNTI_999')
met_rcbc <- average_slopes('TWCD_RCBC_9999')
met_rcbc[abs(met_bnti) > 2] <- NA     # RCBC only where betaNTI is not significant

# Samples in each stage
met_meta <- read_csv(paste0(met_dir, 'West/input/metadata_West.csv'), show_col_types = FALSE) %>%
  mutate(Type = recode(Type, Crust = 'Biocrust'))
met_stage_ids <- split(met_meta$SampleID, met_meta$Type)[stage_levels]

# Environmental data
met_env <- read_csv(paste0(met_dir, 'env_data.csv'), show_col_types = FALSE) %>%
  filter(grepl('^S_\\d+W[a-zA-Z]+$', SampleID))

## Microbes ----------------------------------------------------------------

mic_bnti_raw <- read_mat(paste0(mic_dir, 'output/weighted_BNTI_ASV_leo_rel_abundance.csv'))
mic_rcbc <- read_mat(paste0(mic_dir, 'output/RCBC_ASV_leo_rel_abundance.csv'), id = 'sampleid')
mic_meta <- read_csv(paste0(mic_dir, 'input/metadata_samples.csv'), show_col_types = FALSE)

# Rename samples and fill the upper triangle
sample_names <- setNames(mic_meta$sample_name, mic_meta$sampleid)

mic_bnti <- mic_bnti_raw
dimnames(mic_bnti) <- list(sample_names[rownames(mic_bnti)], sample_names[colnames(mic_bnti)])
dimnames(mic_rcbc) <- list(sample_names[rownames(mic_rcbc)], sample_names[colnames(mic_rcbc)])

mic_rcbc <- mic_rcbc[rownames(mic_bnti), colnames(mic_bnti)]
diag(mic_rcbc) <- NA
mic_bnti[upper.tri(mic_bnti)] <- t(mic_bnti)[upper.tri(mic_bnti)]
mic_rcbc[upper.tri(mic_rcbc)] <- t(mic_rcbc)[upper.tri(mic_rcbc)]
mic_rcbc[abs(mic_bnti) > 2] <- NA     # RCBC only where betaNTI is not significant

# Samples in each stage
mic_stage_ids <- split(mic_meta$sample_name, mic_meta$Type)[stage_levels]

# Environmental data, and betaNTI with the sample names used there
mic_env <- read_csv(paste0(mic_dir, 'input/env_data.csv'), show_col_types = FALSE)

env_names <- setNames(mic_env$Sample_name, mic_env$sampleid)
mic_bnti_env <- mic_bnti_raw[colnames(mic_bnti_raw), ]
dimnames(mic_bnti_env) <- list(env_names[rownames(mic_bnti_env)], env_names[colnames(mic_bnti_env)])
mic_bnti_env[upper.tri(mic_bnti_env)] <- t(mic_bnti_env)[upper.tri(mic_bnti_env)]


# 3. Principal response curves (Figure 7a) --------------------------------
prc_table <- bind_rows(
  Metabolite = run_prc('Metabolomics_input/RP_PRC_input.csv'),
  Microbe = run_prc('Microbial_input/16S_data/ASV_PRC_input.csv'),
  Fungi = run_prc('Microbial_input/ITS_data/ITS_PRC_input.csv'),
  .id = 'Dataset'
) %>%
  mutate(Dataset = fct_inorder(Dataset))

prc_table

# Smooth curve through the three points
prc_smooth <- prc_table %>%
  group_by(Dataset) %>%
  reframe(as_tibble(spline(1:3, value, n = 100, method = 'natural')))

stage_bg <- tibble(Type = stage_levels, xmin = c(0.5, 1.5, 2.5), xmax = c(1.5, 2.5, 3.5))

prc_plot <- ggplot() +
  geom_rect(data = stage_bg, aes(xmin = xmin, xmax = xmax, fill = Type),
            ymin = -Inf, ymax = Inf, alpha = 0.2) +
  geom_line(data = prc_smooth, aes(x, y, colour = Dataset), linewidth = 0.8) +
  geom_point(data = prc_table, aes(as.numeric(Type), value, colour = Dataset), size = 2) +
  geom_text(data = prc_table %>% filter(Type == 'Moss'),
            aes(x = 3.6, y = value, label = Dataset, colour = Dataset),
            hjust = 0, size = 2.8, fontface = 'bold') +
  scale_fill_manual(values = stage_cols, guide = 'none') +
  scale_colour_manual(values = prc_cols, guide = 'none') +
  scale_x_continuous(breaks = 1:3, labels = stage_levels, limits = c(0.5, 3.5),
                     expand = c(0, 0), oob = scales::oob_keep) +  
  coord_cartesian(clip = 'off') +
  labs(x = NULL,
       y = 'PRC coefficient\n(divergence from bare basalt)',
       title = 'Principal response curves') +
  theme_fig +
  theme(plot.margin = margin(5.5, 45, 5.5, 5.5))

prc_plot


# 4. Assembly processes (Figure 7b) ---------------------------------------

mic_within <- within_stage(mic_bnti, mic_rcbc, mic_stage_ids)
met_within <- within_stage(met_bnti, met_rcbc, met_stage_ids)

assembly_table <- bind_rows(Microbes = assembly_by_stage(mic_within),
                            Metabolites = assembly_by_stage(met_within),
                            .id = 'Dataset') %>%
  mutate(Dataset = fct_inorder(Dataset),
         ecological = factor(ecological, levels = names(process_cols)))

write_csv(assembly_table, paste0(tables_dir, 'FigureTables/Fig7b_assembly_processes.csv'))

assembly_plot <- ggplot(assembly_table, aes(x = Type, y = percentage, fill = ecological)) +
  geom_col(width = 0.92) +
  facet_wrap(~Dataset) +
  scale_fill_manual(values = process_cols) +
  scale_x_discrete(expand = expansion(add = 0.5)) +
  scale_y_continuous(limits = c(0, 100.01), expand = c(0, 0)) +
  guides(fill = guide_legend(ncol = 3)) +
  labs(x = NULL,
       y = 'Assembly process (%)',
       title = 'Assembly processes') +
  theme_fig +
  theme(legend.position = 'bottom',
        legend.box.spacing = unit(2, 'pt'),
        legend.key.size = unit(0.35, 'lines'),
        panel.spacing = unit(0.3, 'lines'))

assembly_plot


# 5. Mantel tests (Figure 7c, Table S5) -----------------------------------

mantel_table <- bind_rows(
  Microbes = run_mantel(mic_bnti_env, mic_env, 'Sample_name',
                        stage_patterns = c(Bare = 'B', Biocrust = 'C', Moss = 'M')),
  Metabolites = run_mantel(met_bnti, met_env, 'SampleID',
                           stage_patterns = c(Bare = 'B', Biocrust = 'C$', Moss = 'M$')),
  .id = 'Dataset'
) %>%
  mutate(Dataset = fct_inorder(Dataset),
         Type = factor(Type, levels = stage_levels),
         Variable = factor(env_labels[Variable], levels = rev(env_labels)),
         Signif = case_when(p_adj <= 0.0001 ~ '****',
                            p_adj <= 0.001 ~ '***',
                            p_adj <= 0.01 ~ '**',
                            p_adj <= 0.05 ~ '*'))

print(mantel_table, n = Inf)

write_csv(mantel_table, paste0(tables_dir, 'Table_S5_Mantel_bNTI_environment.csv'), na = '')

mantel_plot <- ggplot(mantel_table, aes(x = Type, y = Variable, fill = Mantel_r)) +
  geom_tile(colour = 'white') +
  geom_text(aes(label = Signif), size = 3, vjust = 0.75, na.rm = TRUE) +
  facet_wrap(~Dataset) +
  scale_fill_distiller(palette = 'RdBu',
                       limits = c(-1, 1) * max(abs(mantel_table$Mantel_r), na.rm = TRUE),
                       na.value = 'grey80', name = 'Mantel r') +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL,
       y = NULL,
       title = '\u03B2NTI vs environmental differences') +
  theme_fig +
  theme(legend.position = 'right',
        legend.box.spacing = unit(2, 'pt'),
        legend.key.height = unit(0.6, 'lines'))

mantel_plot


# 6. betaNTI within stages (Figure S10) -----------------------------------

mic_violin <- bnti_violin(mic_within) +
  labs(x = NULL,
       y = expression(beta * 'NTI'),
       title = 'Microbes')

mic_violin

met_violin <- bnti_violin(met_within) +
  labs(x = NULL,
       y = expression(beta * 'NTI'),
       title = 'Metabolites')

met_violin


# 7. Figure 7 -------------------------------------------------------------

final_plot <- free(prc_plot, type = 'label') / free(assembly_plot, type = 'label') / mantel_plot +
  plot_layout(heights = c(0.8, 1, 0.8)) +
  plot_annotation(tag_levels = 'a') &
  theme(plot.tag = element_text(size = 9, face = 'bold'),
        plot.margin = margin(2, 2, 2, 2))

# Display the combined plot
print(final_plot)

ggsave(paste0(figures_dir, 'Fig7.pdf'), final_plot, width = 140, height = 200, units = 'mm', device = cairo_pdf, bg = 'white')
ggsave(paste0(figures_dir, 'Fig7.tiff'), final_plot, width = 140, height = 200, units = 'mm', dpi = 600, compression = 'lzw', bg = 'white')


# 8. Figure S10 -----------------------------------------------------------

figS10 <- (mic_violin | met_violin) +
  plot_annotation(tag_levels = 'a') &
  theme(plot.tag = element_text(size = 9, face = 'bold'))

# Display the combined plot
print(figS10)

ggsave(paste0(figures_dir, 'SupFigS10_bNTI.pdf'), figS10, width = 180, height = 90, units = 'mm', device = cairo_pdf, bg = 'white')
ggsave(paste0(figures_dir, 'SupFigS10_bNTI.tiff'), figS10, width = 180, height = 90, units = 'mm', dpi = 600, compression = 'lzw', bg = 'white')