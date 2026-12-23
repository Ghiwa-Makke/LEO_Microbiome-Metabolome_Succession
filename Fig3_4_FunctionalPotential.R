##### LEO paper - Advanced Science (Wiley)
##### LEO - surface samples - MAG functional potential - Figures 3 and 4
##### Figure 3: a) PCA of pathway completeness + PERMANOVA, b) stress tolerance traits
##### Figure 4: a) nitrogen cycling and substrate stabilization, b) infiltration, c) biocrust cover
##### Run 0_Build_Kegg_Definitions.R first (it writes the pathway presence tables used here)


# 1. Setup ----------------------------------------------------------------

# Load Libraries --
suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(vegan)
  library(ggrepel)
  library(patchwork)
})

## Directories -------------------------------------------------------------

input_mag <- 'Microbial_input/Metagenomic_data/'
input_meta <- 'Metadata_input/'
figures_dir <- 'Outputs/output_figures_final/'
tables_dir <- 'Outputs/output_tables_final/FigureTables/'

dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)

## Themes and colors -------------------------------------------------------

# Main theme (text sizes in pt at final print size)
theme_fig <- theme_bw(base_size = 9, base_family = "sans") +
  theme(axis.title = element_text(size = 10, colour = "black"),
        axis.text = element_text(size = 9, colour = "black"),
        axis.ticks = element_line(linewidth = 0.3, colour = "black"),
        panel.border = element_rect(linewidth = 0.4, colour = "black", fill = NA),
        panel.grid = element_blank(),
        legend.title = element_text(size = 8, face = "bold"),
        legend.text = element_text(size = 8),
        plot.title = element_text(size = 9, face = "bold", hjust = 0.5),
        plot.title.position = "plot",
        plot.tag = element_text(size = 12, face = "bold", family = "sans"),
        plot.tag.position = "topleft",
        plot.margin = margin(1, 1, 1, 1, "mm"))

# Extra theme for the heatmaps
theme_heat <- theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
                    axis.text.y = element_text(size = 7),
                    axis.title.y = element_text(size = 8, face = "bold"),
                    strip.text.y.left = element_text(angle = 0, hjust = 1, size = 7),
                    strip.text.x = element_text(size = 8, face = "bold"),
                    strip.background = element_rect(fill = "grey93", colour = "black", linewidth = 0.3),
                    strip.placement = "outside",
                    panel.spacing.x = unit(1, "mm"),
                    panel.spacing.y = unit(0.6, "mm"))

# Extra theme for the boxplots 
theme_box <- theme(panel.border = element_blank(),
                   axis.line.x = element_line(linewidth = 0.4, colour = "black"),
                   plot.margin = margin(1, 2, 1, 1, "mm"))

# Stage order and colors
stage_levels <- c("Bare", "Biocrust", "Moss")
stage_cols <- c(Bare = "#3d1d0a", Biocrust = "#a8581b", Moss = "#116311")

# Heatmap colors
heat_cols <- c("#FFFFFF", "#FBD3E2", "#F0A6CE", "#CE7BD2", "#9A63D8", "#4C5FD7")

## Functions ---------------------------------------------------------------

# Format p-values for plot labels
fmt_p <- function(p) ifelse(p < 0.001, "< 0.001", sprintf("= %.3f", p))

# Convert presence columns (TRUE/FALSE, counts or text) to TRUE/FALSE
as_flag <- function(x) {
  if (is.logical(x)) x
  else if (is.numeric(x)) x > 0
  else toupper(as.character(x)) %in% c("TRUE", "T", "1", "YES")
}

# Match stage names in the field data 
to_stage <- function(x) {
  x <- str_to_title(str_remove(x, "\\d+$"))
  factor(recode(x, Crust = "Biocrust"), levels = stage_levels)
}

# Read GTDB-Tk taxonomy and keep MAGs only
read_gtdb <- function(f) {
  read_tsv(f, col_names = c("bin", "taxonomy"), show_col_types = FALSE) %>%
    filter(str_detect(bin, "bin")) %>%
    separate_wider_delim(taxonomy, delim = "; ",
                         names = c("Domain", "Phylum", "Class", "Order",
                                   "Family", "Genus", "Species"),
                         too_few = "align_start") %>%
    mutate(across(Domain:Species, ~ str_remove(.x, "^[a-z]__")))
}

# Relative abundance of the MAGs carrying each feature, per sample and phylum:
# summed abundance of carrying MAGs / total community abundance of the sample
weighted_presence <- function(feat) {
  abund %>%
    inner_join(feat, by = "bin", relationship = "many-to-many") %>%
    inner_join(mag_tax, by = "bin") %>%
    left_join(samp_total, by = "Sample") %>%
    group_by(Sample, Type, Phylum, strip, feature, ord) %>%
    summarise(value = sum(abund[present %in% TRUE]) / first(total), .groups = "drop") %>%
    # a phylum absent from one replicate counts as 0 there
    complete(nesting(Sample, Type), Phylum, nesting(strip, feature, ord),
             fill = list(value = 0))
}

# Kruskal-Wallis test across stages on the community-wide value (summed over phyla, BH-adjusted)
stage_stats <- function(per_sample) {
  comm <- per_sample %>%
    group_by(Sample, Type, strip, feature) %>%
    summarise(value = sum(value), .groups = "drop")
  
  means <- comm %>%
    group_by(feature, Type) %>%
    summarise(m = mean(value), .groups = "drop") %>%
    pivot_wider(names_from = Type, values_from = m, names_prefix = "mean_")
  
  comm %>%
    group_by(strip, feature) %>%
    summarise(p = if (var(value) == 0) NA_real_ else kruskal.test(value, droplevels(Type))$p.value,
              .groups = "drop") %>%
    mutate(p_adj = p.adjust(p, method = "BH"),
           stars = case_when(is.na(p_adj) ~ "",
                             p_adj < 0.001 ~ " ***",
                             p_adj < 0.01 ~ " **",
                             p_adj < 0.05 ~ " *",
                             TRUE ~ "")) %>%
    left_join(means, by = "feature")
}

# Heatmap: phylum x stage columns, grouped rows (scale_rows = TRUE scales each row to its maximum)
heat_panel <- function(per_sample, stats, scale_rows = FALSE, wrap_width = 16) {
  df <- per_sample %>%
    group_by(Type, Phylum, strip, feature, ord) %>%
    summarise(value = mean(value), .groups = "drop") %>%
    group_by(feature) %>%
    filter(max(value) > 0) %>%                       # drop features carried by no MAG
    mutate(value = if (scale_rows) value / max(value) else value) %>%
    ungroup() %>%
    left_join(select(stats, feature, stars), by = "feature") %>%
    mutate(row = paste0(feature, stars),
           value = na_if(value, 0)) %>%              # grey = no carrying MAG
    arrange(strip, ord, row) %>%
    mutate(row = fct_rev(fct_inorder(row)))
  
  ggplot(df, aes(Phylum, row, fill = value)) +
    geom_tile(colour = "white", linewidth = 0.25) +
    facet_grid(rows = vars(strip), cols = vars(Type), scales = "free_y",
               space = "free_y", switch = "y",
               labeller = labeller(strip = label_wrap_gen(wrap_width))) +
    scale_fill_gradientn(colours = heat_cols, na.value = "grey93",
                         limits = if (scale_rows) c(0, 1) else NULL,
                         labels = scales::label_percent(accuracy = 1),
                         name = "Mean % of\ncommunity") +
    guides(fill = guide_colourbar(theme = theme(legend.key.width = unit(3, "mm"),
                                                legend.key.height = unit(20, "mm")))) +
    theme_fig +
    theme_heat
}

# Pairwise Wilcoxon tests between stages (BH-adjusted)
pairwise_stage <- function(df, value, paired = FALSE) {
  combos <- combn(stage_levels, 2, simplify = FALSE)
  map_dfr(combos, function(pr) {
    if (paired) {
      w <- df %>%
        filter(Stage %in% pr) %>%
        select(all_of(c("plot", "Stage", value))) %>%
        pivot_wider(names_from = Stage, values_from = all_of(value)) %>%
        drop_na()
      x <- w[[pr[1]]]
      y <- w[[pr[2]]]
    } else {
      x <- df[[value]][df$Stage == pr[1]]
      y <- df[[value]][df$Stage == pr[2]]
    }
    fit <- suppressWarnings(wilcox.test(x, y, paired = paired, exact = !paired))
    tibble(group1 = pr[1], group2 = pr[2], n1 = length(x), n2 = length(y), p = fit$p.value)
  }) %>%
    mutate(p_adj = p.adjust(p, method = "BH"),
           stars = case_when(p_adj < 0.001 ~ "***",
                             p_adj < 0.01 ~ "**",
                             p_adj < 0.05 ~ "*",
                             TRUE ~ "ns"))
}

# Significance brackets 
add_brackets <- function(stats, y0, step, log = FALSE) {
  b <- stats %>%
    mutate(x1 = match(group1, stage_levels),
           x2 = match(group2, stage_levels)) %>%
    arrange(x2 - x1, x1) %>%
    mutate(k = row_number() - 1,
           y = if (log) y0 * step^k else y0 + step * k,
           y_tip = if (log) y / step^0.15 else y - step * 0.15,
           y_text = if (log) y * step^0.12 else y + step * 0.12)
  
  list(geom_segment(data = b, aes(x = x1, xend = x2, y = y, yend = y),
                    linewidth = 0.3, inherit.aes = FALSE),
       geom_segment(data = b, aes(x = x1, xend = x1, y = y, yend = y_tip),
                    linewidth = 0.3, inherit.aes = FALSE),
       geom_segment(data = b, aes(x = x2, xend = x2, y = y, yend = y_tip),
                    linewidth = 0.3, inherit.aes = FALSE),
       geom_text(data = b, aes(x = (x1 + x2) / 2, y = y_text, label = stars),
                 size = 8 / .pt, vjust = 0, inherit.aes = FALSE))
}


# 2. Data Reformatting ----------------------------------------------------

## MAG abundance and taxonomy ----------------------------------------------

# Import metadata
meta <- read_csv(paste0(input_mag, 'Metadata.csv'), show_col_types = FALSE) %>%
  mutate(Type = recode(Type, Crust = "Biocrust"),
         Type = factor(Type, levels = stage_levels)) %>%
  filter(!is.na(Type))

# Import MAG abundance (CoverM trimmed means)
abund <- read_tsv(paste0(input_mag, 'trimmed_means_coverm_aln.tsv'), show_col_types = FALSE) %>%
  pivot_longer(-Genome, names_to = "Sample", values_to = "abund") %>%
  mutate(Sample = paste0("S", str_remove(Sample, "_raw.fastq.gz Trimmed Mean*"))) %>%
  group_by(Sample, Genome) %>%
  summarise(abund = mean(abund), .groups = "drop") %>%
  rename(bin = Genome) %>%
  inner_join(meta, by = "Sample") %>%
  filter(abund > 0)

# Total community abundance per sample
samp_total <- abund %>%
  group_by(Sample) %>%
  summarise(total = sum(abund), .groups = "drop")

# Import MAG taxonomy
mag_tax <- bind_rows(
  read_gtdb(paste0(input_mag, 'gtdbtk.bac120.decorated.tree-taxonomy')),
  read_gtdb(paste0(input_mag, 'gtdbtk.ar53.decorated.tree-taxonomy'))
) %>%
  distinct(bin, .keep_all = TRUE) %>%
  select(bin, Phylum_raw = Phylum, Genus)

# Order phyla by abundance; keep the 10 most abundant and group the rest as "Other"
phylum_rank <- abund %>%
  inner_join(mag_tax, by = "bin") %>%
  count(Phylum_raw, wt = abund, sort = TRUE) %>%
  pull(Phylum_raw)

mag_tax <- mag_tax %>%
  mutate(Phylum = factor(Phylum_raw, levels = phylum_rank),
         Phylum = fct_other(Phylum, keep = head(phylum_rank, 10), other_level = "Other"),
         Phylum = fct_relevel(Phylum, "Other", after = Inf))

## Pathway completeness ----------------------------------------------------

compl <- read_csv(paste0(input_mag, 'presence_by_bin_auto_completeness.csv'), show_col_types = FALSE) %>%
  mutate(pathway_present = as_flag(pathway_present))

## Stress tolerance traits (microTrait) ------------------------------------

trait_defs <- read_csv(paste0(input_mag, 'microtrait_trait_definitions.csv'), show_col_types = FALSE)

stress_feat <- read_tsv(paste0(input_mag, 'traits_hmm_hits.tsv'), show_col_types = FALSE) %>%
  pivot_longer(-id, names_to = "trait", values_to = "present") %>%
  left_join(trait_defs, by = c("trait" = "microtrait_rule-name")) %>%
  filter(!is.na(`microtrait_trait-name3`)) %>%
  separate(`microtrait_trait-name3`, into = c("C1", "C2", "C3", "Trait"),
           sep = ":", fill = "right") %>%
  filter(C1 == "Stress Tolerance") %>%
  mutate(strip = str_replace(coalesce(C3, C2), "scavenging of reactive oxygen species", "ROS scavenging"),
         strip = if_else(str_detect(strip, "^pH"), strip, str_replace(strip, "^.", toupper))) %>%
  transmute(bin = id, feature = trait, strip, ord = 0, present = as_flag(present))

## Nitrogen cycling and substrate stabilization processes -------------------

# Pathway (from 0_Build_Kegg_Definitions.R) and the Figure 4a row it feeds, top to bottom.
# A MAG carries a process if it has any of the pathways in that row.
fig4_rows <- tribble(
  ~heatmap_label,          ~feature,                          ~strip,
  "Nitrogen fixation",     "Nitrogen fixation",               "Nitrogen cycling",
  "Ammonia oxidation",     "Ammonia oxidation",               "Nitrogen cycling",
  "Nitrite oxidation",     "Nitrite oxidation",               "Nitrogen cycling",
  "Comammox",              "Comammox",                        "Nitrogen cycling",
  "Denitrification",       "Denitrification",                 "Nitrogen cycling",
  "DNRA",                  "Dissimilatory nitrate reduction", "Nitrogen cycling",
  "Anammox",               "Anammox",                         "Nitrogen cycling",
  "Nitrate assimilation",  "Assimilation",                    "Nitrogen cycling",
  "Urea hydrolysis",       "Mineralization",                  "Nitrogen cycling",
  "EPS export (Wza-Wzc)",  "EPS export",                      "Substrate stabilization",
  "Capsule export (Kps)",  "Capsule export",                  "Substrate stabilization",
  "Cellulose synthesis",   "Synthase dependent",              "Substrate stabilization",
  "Alginate synthesis",    "Synthase dependent",              "Substrate stabilization",
  "Curli",                 "Adhesion and biofilm",            "Substrate stabilization",
  "Type IV pili",          "Adhesion and biofilm",            "Substrate stabilization"
) %>%
  mutate(ord = match(feature, unique(feature)))

# Nitrite oxidation: KEGG gives nxrAB and narGH the same orthologs (K00370 + K00371), so a MAG
# is counted only if it carries them AND belongs to a known nitrite-oxidizing lineage
nxr_step <- read_csv(paste0(input_mag, 'definitions_auto.csv'), show_col_types = FALSE) %>%
  filter(str_detect(Definition, "^\\(?K00370\\+K00371\\)?$")) %>%
  pull(Module_id) %>%
  head(1)

nitrite_ox <- read_csv(paste0(input_mag, 'presence_by_bin_auto.csv'), show_col_types = FALSE) %>%
  filter(Module_id %in% nxr_step) %>%
  left_join(mag_tax, by = "bin") %>%
  mutate(heatmap_label = "Nitrite oxidation",
         nob_lineage = Phylum_raw %in% c("Nitrospirota", "Nitrospinota") |
           str_detect(coalesce(Genus, ""),
                      "^(Nitrobacter|Nitrococcus|Nitrospina|Nitrospira|Nitrolancea|Nitrotoga)"),
         pathway_present = as_flag(present) & nob_lineage)

process_feat <- bind_rows(select(compl, bin, heatmap_label, pathway_present),
                          select(nitrite_ox, bin, heatmap_label, pathway_present)) %>%
  inner_join(fig4_rows, by = "heatmap_label") %>%
  group_by(bin, strip, feature, ord) %>%
  summarise(present = any(pathway_present), .groups = "drop")

## Infiltration and biocrust cover -----------------------------------------

# Dry and wet readings are pooled per stage
infil <- read_excel(paste0(input_meta, 'infiltration_results.xlsx')) %>%
  rename(Location = 1, Dry = 2, Wet = 3) %>%
  pivot_longer(c(Dry, Wet), names_to = "Condition", values_to = "rate") %>%
  mutate(Stage = to_stage(Location))

# Each slope x location plot was scored for all three stages
cover <- read_excel(paste0(input_meta, 'Biocrust-Coverage-Data.xlsx'), skip = 2) %>%
  rename(Slope = 1, Condition = 2, Location = 3, cover = 4) %>%
  filter(!is.na(cover)) %>%
  mutate(Stage = to_stage(Condition),
         plot = paste(Slope, Location))

stopifnot(!anyNA(infil$Stage), !anyNA(cover$Stage))


# 3. Ordination (Figure 3a) -----------------------------------------------

# Category completeness per MAG: reactions present / reactions total, pooled over its pathways
cat_compl <- compl %>%
  filter(Category_2 %in% c("Carbon fixation", "Nitrogen metabolism",
                           "Sulfur metabolism", "Phosphorus metabolism")) %>%
  group_by(bin, Category_2) %>%
  summarise(completeness = sum(rx_present) / sum(rx_total), .groups = "drop")

# Abundance-weighted mean completeness per sample
func_matrix <- abund %>%
  inner_join(cat_compl, by = "bin", relationship = "many-to-many") %>%
  group_by(Sample, Category_2) %>%
  summarise(score = weighted.mean(completeness, w = abund), .groups = "drop") %>%
  pivot_wider(names_from = Category_2, values_from = score, values_fill = 0) %>%
  column_to_rownames("Sample") %>%
  as.matrix()

# Standardize to zero mean and unit variance
func_std <- decostand(func_matrix, method = "standardize")

# Get metadata in the same sample order as the matrix
meta_ord <- meta[match(rownames(func_std), meta$Sample), ]

## PERMANOVA and homogeneity of dispersion
set.seed(2026)
permanova <- adonis2(func_std ~ Type, data = meta_ord, method = "euclidean", permutations = 9999)
permanova

disp_test <- permutest(betadisper(dist(func_std), meta_ord$Type), permutations = 9999)
disp_test

## Performing PCA analysis
pca <- rda(func_std)

# Variance explained by each axis
eig <- eigenvals(pca)
ax_lab <- sprintf("PC%d (%.1f%%)", 1:2, 100 * eig[1:2] / sum(eig))

# Extracting PCA scores and plotting
pca_df <- scores(pca, display = "sites", scaling = 2) %>%
  as.data.frame() %>%
  rownames_to_column("Sample") %>%
  left_join(meta_ord, by = "Sample")

arrow_df <- scores(pca, display = "species", scaling = 2) %>%
  as.data.frame() %>%
  rownames_to_column("Category")

permanova_label <- sprintf("PERMANOVA:~italic(R)^2 == '%.2f'*','~~italic(p)~'%s'",
                           permanova$R2[1], fmt_p(permanova$`Pr(>F)`[1]))

#elipses
  list(stat_ellipse(aes(fill = Type),
                    geom = "polygon", level = 0.95, alpha = 0.15,
                    colour = NA, show.legend = FALSE),
       stat_ellipse(aes(colour = Type),
                    level = 0.95, linewidth = 0.35, show.legend = FALSE))
} else {
  geom_polygon(data = pca_df %>% group_by(Type) %>% slice(chull(PC1, PC2)),
               aes(fill = Type, colour = Type),
               alpha = 0.15, linewidth = 0.35, show.legend = FALSE)
}

pca_plot <- ggplot(pca_df, aes(PC1, PC2)) +
  geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey75") +
  geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey75") +
  group_layer +
  geom_point(aes(colour = Type), shape = 16, size = 1.8) +
  geom_segment(data = arrow_df, aes(x = 0, y = 0, xend = PC1, yend = PC2),
               arrow = arrow(length = unit(1.6, "mm")), linewidth = 0.3, colour = "grey20") +
  geom_text_repel(data = arrow_df, aes(PC1, PC2, label = Category),
                  size = 8 / .pt, family = "sans", min.segment.length = 0, seed = 1) +
  annotate("text", x = -Inf, y = Inf, label = permanova_label, parse = TRUE,
           hjust = -0.04, vjust = 1.4, size = 8 / .pt, family = "sans") +
  scale_colour_manual(values = stage_cols, name = "Stage") +
  scale_fill_manual(values = stage_cols, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  guides(colour = guide_legend(override.aes = list(size = 2.5))) +
  labs(x = ax_lab[1],
       y = ax_lab[2],
       tag = "a",
       title = "Functional potential of MAGs") +
  theme_fig +
  theme(legend.position = "right")

pca_plot


# 4. Stress tolerance traits (Figure 3b) ----------------------------------

stress_table <- weighted_presence(stress_feat)
stress_stats <- stage_stats(stress_table)

write_csv(stress_stats %>% mutate(stars = str_trim(stars)),
          paste0(tables_dir, 'Fig3b_stress_stats.csv'))

stress_plot <- heat_panel(stress_table, stress_stats, wrap_width = 18) +
  labs(x = NULL,
       y = "Stress trait",
       tag = "b",
       title = "Stress tolerance traits")

stress_plot


# 5. Nitrogen cycling and substrate stabilization (Figure 4a) -------------

process_table <- weighted_presence(process_feat)
process_stats <- stage_stats(process_table)

write_csv(process_stats %>% mutate(stars = str_trim(stars)),
          paste0(tables_dir, 'Fig4a_process_stats.csv'))

# Each row is scaled to its own maximum 
process_plot <- heat_panel(process_table, process_stats, scale_rows = TRUE, wrap_width = 14) +
  labs(x = NULL,
       y = "Process",
       tag = "a",
       title = "Nitrogen cycling and substrate stabilization")

process_plot


# 6. Infiltration and biocrust cover (Figure 4b, c) -----------------------

## Infiltration 
infil_stats <- pairwise_stage(infil, "rate")
infil_stats

infil_low <- min(infil$rate) * 0.8      # bottom of the log axis

infil_plot <- ggplot(infil, aes(Stage, rate)) +
  geom_boxplot(aes(fill = Stage),
               colour = "black", alpha = 0.75, width = 0.55,
               linewidth = 0.35, outlier.shape = NA) +
  geom_point(position = position_jitter(width = 0.12, height = 0, seed = 1),
             size = 1.3, shape = 21, fill = "white", colour = "grey15", stroke = 0.35) +
  add_brackets(infil_stats, y0 = max(infil$rate) * 1.3, step = 1.6, log = TRUE) +
  annotate("segment", x = -Inf, xend = -Inf, y = infil_low, yend = 1000, linewidth = 0.4) +
  scale_fill_manual(values = stage_cols, guide = "none") +
  scale_y_log10(labels = scales::label_comma(), breaks = c(10, 30, 100, 300, 1000),
                limits = c(infil_low, NA), expand = expansion(mult = c(0, 0.04))) +
  labs(x = NULL,
       y = expression("Infiltration rate (mm h"^-1*")"),
       tag = "b",
       title = "Infiltration") +
  theme_fig +
  theme_box

infil_plot

## Biocrust cover
cover_stats <- pairwise_stage(cover, "cover", paired = TRUE)
cover_stats

cover_plot <- ggplot(cover, aes(Stage, cover)) +
  geom_boxplot(aes(fill = Stage),
               colour = "black", alpha = 0.75, width = 0.55,
               linewidth = 0.35, outlier.shape = NA) +
  geom_point(position = position_jitter(width = 0.12, height = 0, seed = 1),
             size = 1.3, shape = 21, fill = "white", colour = "grey15", stroke = 0.35) +
  add_brackets(cover_stats, y0 = 105, step = 8) +
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = 100, linewidth = 0.4) +
  scale_fill_manual(values = stage_cols, guide = "none") +
  scale_y_continuous(breaks = seq(0, 100, 25),
                     expand = expansion(mult = c(0.02, 0.08))) +
  labs(x = NULL,
       y = "Biological soil crust cover (%)",
       tag = "c",
       title = "Unbroken biocrust cover") +
  theme_fig +
  theme_box

cover_plot


# 7. Figure 3 -------------------------------------------------------------
n_stress <- n_distinct(stress_plot$data$row)
fig3_h <- 85 + 42 + n_stress * min(3.2, max(2.4, (235 - 85 - 42) / n_stress))

fig3 <- wrap_elements(full = pca_plot) / wrap_elements(full = stress_plot) +
  plot_layout(heights = c(0.9, 1.15))

# Display the combined plot
print(fig3)

# Save (178 mm = Advanced Science two-column width)
ggsave(paste0(figures_dir, 'Fig3_FunctionalPotential.pdf'), fig3, width = 178, height = fig3_h, units = "mm", device = cairo_pdf)
ggsave(paste0(figures_dir, 'Fig3_FunctionalPotential.tiff'), fig3, width = 178, height = fig3_h, units = "mm", dpi = 600, device = "tiff", compression = "lzw", bg = "white")


# 8. Figure 4 -------------------------------------------------------------
heat_h <- 42 + n_distinct(process_plot$data$row) * 5

fig4 <- wrap_elements(full = process_plot) / wrap_elements(full = infil_plot + cover_plot) +
  plot_layout(heights = c(heat_h, 75))

# Display the combined plot
print(fig4)

ggsave(paste0(figures_dir, 'Fig4_N_Substrate.pdf'), fig4, width = 178, height = heat_h + 75, units = "mm", device = cairo_pdf)
ggsave(paste0(figures_dir, 'Fig4_N_Substrate.tiff'), fig4, width = 178, height = heat_h + 75, units = "mm", dpi = 600, device = "tiff", compression = "lzw", bg = "white")