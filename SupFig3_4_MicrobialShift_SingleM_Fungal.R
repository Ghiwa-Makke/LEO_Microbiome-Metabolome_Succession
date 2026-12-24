##### LEO paper - Advanced Science (Wiley)
##### LEO - surface samples - Figures S3 (SingleM, metagenomes) and S4 (fungal ITS)
##### a) PCoA + PERMANOVA, b) Shannon diversity, c) phylum composition


# 1. Setup ----------------------------------------------------------------

# Load Libraries --
suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(ape)
  library(patchwork)
})

## Directories -------------------------------------------------------------

input_mag <- 'Microbial_input/Metagenomic_data/'
input_its <- 'Microbial_input/ITS_data/'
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
        legend.background = element_blank(),
        plot.title = element_text(size = 9, face = "bold", hjust = 0.5),
        plot.tag = element_text(size = 12, face = "bold", family = "sans"),
        plot.tag.position = "topleft",
        plot.margin = margin(2, 2, 2, 2, "mm"))

# Stage order and colors
stage_levels <- c("Bare", "Biocrust", "Moss")
stage_cols <- c(Bare = "#3d1d0a", Biocrust = "#a8581b", Moss = "#116311")

# Bacterial and archaeal phylum colors (same as Figure 2)
bac_cols <- c(
  Acidobacteriota = "#1B9E77",
  Actinomycetota = "#D95F02",
  Armatimonadota = "#7570B3",
  Bacteroidota = "#E7298A",
  Chloroflexota = "#E6AB02",
  Cyanobacteriota = "#66A61E",
  Pseudomonadota = "#386CB0",
  Planctomycetota = "#BEAED4",
  Thermoproteota = "#FDC086",
  Verrucomicrobiota = "#CCEBC5",
  Gemmatimonadota = "#8DD3C7",
  Patescibacteriota = "#FFED6F",
  Deinococcota = "#A6761D",
  Bacillota = "#FB8072",
  Myxococcota = "#B15928",
  Nitrospirota = "#80B1D3",
  Eremiobacterota = "#BC80BD",
  Euryarchaeota = "#FCCDE5",
  Unclassified = "#F0F0F0",
  Other = "#BDBDBD"
)

# Fungal phylum colors
fungal_cols <- c(
  Ascomycota = "#386CB0",
  Basidiomycota = "#D95F02",
  Mortierellomycota = "#1B9E77",
  Chytridiomycota = "#E6AB02",
  Glomeromycota = "#66A61E",
  Mucoromycota = "#E7298A",
  Rozellomycota = "#7570B3",
  Blastocladiomycota = "#A6761D",
  Olpidiomycota = "#80B1D3",
  Zoopagomycota = "#FB8072",
  Kickxellomycota = "#BEAED4",
  Basidiobolomycota = "#FDC086",
  Aphelidiomycota = "#CCEBC5",
  Monoblepharomycota = "#BC80BD",
  Unclassified = "#F0F0F0",
  Other = "#BDBDBD"
)

# Colors for any phylum not listed above
extra_cols <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#A65628",
                "#F781BF", "#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3", "#525252")

# Phylum names: older names are mapped to current names (same as Figure 2)
phylum_map <- c(
  Proteobacteria = "Pseudomonadota",
  Actinobacteria = "Actinomycetota",
  Actinobacteriota = "Actinomycetota",
  Firmicutes = "Bacillota",
  Cyanobacteria = "Cyanobacteriota",
  Acidobacteria = "Acidobacteriota",
  Bacteroidetes = "Bacteroidota",
  Chloroflexi = "Chloroflexota",
  Planctomycetes = "Planctomycetota",
  Verrucomicrobia = "Verrucomicrobiota",
  Gemmatimonadetes = "Gemmatimonadota",
  Armatimonadetes = "Armatimonadota",
  Crenarchaeota = "Thermoproteota",
  Thaumarchaeota = "Thermoproteota",
  `Deinococcus-Thermus` = "Deinococcota",
  `[Thermi]` = "Deinococcota",
  Nitrospirae = "Nitrospirota",
  Patescibacteria = "Patescibacteriota"
)

## Functions ---------------------------------------------------------------

# Format p-values for plot labels
fmt_p <- function(p) ifelse(p < 0.001, "< 0.001", sprintf("= %.3f", p))

# Pull the legend out of a plot
get_leg <- function(p) {
  g <- ggplotGrob(p)
  boxes <- g$grobs[grepl("^guide-box", g$layout$name)]
  boxes <- boxes[!vapply(boxes, inherits, logical(1), "zeroGrob")]
  boxes[[1]]
}

# Clean phylum names
harmonize_phylum <- function(x) {
  x <- as.character(x) %>%
    str_remove("^[a-z]__") %>%
    str_remove("_[A-Z]+$") %>%
    str_trim()
  x[x == ""] <- NA
  dplyr::recode(x, !!!phylum_map)
}

# Assign a color to each phylum
build_palette <- function(levels, base_cols) {
  pal <- base_cols[intersect(levels, names(base_cols))]
  missing <- setdiff(levels, names(pal))
  if (length(missing) > 0) {
    pal <- c(pal, setNames(rep_len(extra_cols, length(missing)), missing))
  }
  pal[levels]
}

# Sample x OTU count matrix from a SingleM table
otu_matrix <- function(df) {
  df %>%
    group_by(sample, sequence) %>%
    summarise(value = sum(num_hits), .groups = "drop") %>%
    pivot_wider(names_from = sequence, values_from = value, values_fill = 0) %>%
    column_to_rownames("sample") %>%
    as.matrix()
}

# PERMANOVA: overall and pairwise between stages (BH-adjusted)
run_permanova <- function(d, meta) {
  meta <- meta[match(labels(d), meta$sample), , drop = FALSE]
  blocks <- "Slope" %in% names(meta) && !anyNA(meta$Slope)
  
  fit_stage <- function(keep) {
    m <- droplevels(meta[keep, , drop = FALSE])
    d_sub <- as.dist(as.matrix(d)[keep, keep])
    perm <- if (blocks) how(blocks = factor(m$Slope), nperm = 9999) else how(nperm = 9999)
    fit <- adonis2(d_sub ~ Type, data = m, permutations = perm)
    tibble(comparison = paste(levels(m$Type), collapse = " vs "),
           n = nrow(m),
           df = fit$Df[1],
           F = fit$F[1],
           R2 = fit$R2[1],
           p = fit$`Pr(>F)`[1])
  }
  
  set.seed(2026)
  overall <- fit_stage(rep(TRUE, nrow(meta)))
  pairs <- map_dfr(combn(stage_levels, 2, simplify = FALSE), ~ fit_stage(meta$Type %in% .x)) %>%
    mutate(p_adj = p.adjust(p, method = "BH"))
  disp <- permutest(betadisper(d, meta$Type), permutations = 9999)
  
  bind_rows(overall %>% mutate(betadisper_p = disp$tab$`Pr(>F)`[1]), pairs) %>%
    mutate(blocked_by_slope = blocks)
}

# PCoA plot with the overall PERMANOVA result
pcoa_plot <- function(d, meta, permanova) {
  ord <- ape::pcoa(d)
  eig_rel <- if (!is.null(ord$values$Rel_corr_eig)) ord$values$Rel_corr_eig else ord$values$Relative_eig
  
  ord_df <- tibble(sample = rownames(ord$vectors),
                   Axis.1 = ord$vectors[, 1],
                   Axis.2 = ord$vectors[, 2]) %>%
    left_join(meta, by = "sample")
  
  permanova_label <- sprintf("PERMANOVA:~italic(R)^2 == '%.2f'*','~~italic(p)~'%s'",
                             permanova$R2[1], fmt_p(permanova$p[1]))
  
  ggplot(ord_df, aes(Axis.1, Axis.2)) +
    geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey75") +
    geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey75") +
    stat_ellipse(aes(fill = Type),
                 geom = "polygon", level = 0.95, alpha = 0.15,
                 colour = NA, show.legend = FALSE) +
    stat_ellipse(aes(colour = Type),
                 level = 0.95, linewidth = 0.35, show.legend = FALSE) +
    geom_point(aes(colour = Type), shape = 16, size = 1.6) +
    annotate("text", x = -Inf, y = Inf, label = permanova_label, parse = TRUE,
             hjust = -0.04, vjust = 1.4, size = 8 / .pt, family = "sans") +
    scale_colour_manual(values = stage_cols, name = "Stage", drop = FALSE) +
    scale_fill_manual(values = stage_cols, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
    guides(colour = guide_legend(ncol = 1, override.aes = list(size = 2.5))) +
    labs(x = sprintf("PCo1 (%.1f%%)", 100 * eig_rel[1]),
         y = sprintf("PCo2 (%.1f%%)", 100 * eig_rel[2]),
         tag = "a") +
    theme_fig
}

# Shannon plot (ANOVA with Tukey HSD; only significant comparisons are shown)
Shannon_plot <- function(df) {
  stat_table <- df %>%
    rstatix::tukey_hsd(Shannon ~ Type) %>%
    rstatix::add_xy_position(x = "Type", step.increase = 0.08)
  print(stat_table)
  
  stat_table_sig <- stat_table %>%
    filter(p.adj < 0.05)
  
  ggplot(df, aes(Type, Shannon)) +
    geom_boxplot(aes(fill = Type),
                 width = 0.6, outlier.shape = NA, linewidth = 0.3,
                 alpha = 0.55, show.legend = FALSE) +
    geom_point(position = position_jitter(width = 0.12, height = 0, seed = 1),
               shape = 16, size = 0.9, colour = "grey10", alpha = 0.8) +
    { if (nrow(stat_table_sig) > 0)
      ggpubr::stat_pvalue_manual(stat_table_sig, label = "p.adj.signif", inherit.aes = FALSE,
                                 size = 9 / .pt, bracket.size = 0.3,
                                 tip.length = 0.01) } +
    scale_fill_manual(values = stage_cols) +
    labs(x = NULL,
         tag = "b") +
    theme_fig
}

# Mean phylum relative abundance per stage: top 10 phyla per stage, the rest summed as "Other"
# (summed within sample first, so each stage totals 100%)
phylum_composition <- function(long) {
  long <- long %>%
    group_by(sample, Type, Phylum) %>%
    summarise(value = sum(value), .groups = "drop") %>%
    group_by(sample) %>%
    mutate(ra = value / sum(value)) %>%
    ungroup() %>%
    complete(nesting(sample, Type), Phylum, fill = list(value = 0, ra = 0))
  
  top_phyla <- long %>%
    group_by(Type, Phylum) %>%
    summarise(m = mean(ra), .groups = "drop") %>%
    group_by(Type) %>%
    slice_max(m, n = 10, with_ties = FALSE) %>%
    pull(Phylum) %>%
    unique()
  
  phylum_table <- long %>%
    mutate(Phylum_glom = if_else(Phylum %in% c(top_phyla, "Unclassified"), Phylum, "Other")) %>%
    group_by(sample, Type, Phylum_glom) %>%
    summarise(ra = sum(ra), .groups = "drop") %>%
    group_by(Type, Phylum_glom) %>%
    summarise(r_abundance = mean(ra), .groups = "drop")
  
  # Order phyla from most to least abundant, with Unclassified and Other last
  phylum_order <- phylum_table %>%
    group_by(Phylum_glom) %>%
    summarise(m = mean(r_abundance), .groups = "drop") %>%
    arrange(Phylum_glom == "Other", Phylum_glom == "Unclassified", desc(m)) %>%
    pull(Phylum_glom)
  
  phylum_table %>%
    mutate(Phylum_glom = factor(Phylum_glom, levels = phylum_order))
}

# Phylum composition plot
phylum_plot <- function(phylum_table, base_cols) {
  phylum_levels <- levels(phylum_table$Phylum_glom)
  
  ggplot(phylum_table, aes(Type, r_abundance, fill = Phylum_glom)) +
    geom_col(width = 0.7, colour = "black", linewidth = 0.15) +
    scale_fill_manual(values = build_palette(phylum_levels, base_cols),
                      limits = phylum_levels, name = "Phylum") +
    scale_y_continuous(labels = scales::label_percent(), expand = expansion(mult = c(0, 0.01))) +
    guides(fill = guide_legend(ncol = 1)) +
    labs(x = NULL,
         y = "Relative abundance",
         tag = "c") +
    theme_fig +
    theme(legend.title.position = "top",
          legend.key.size = unit(3, "mm"),
          legend.key.spacing.x = unit(1.5, "mm"),
          legend.key.spacing.y = unit(0.4, "mm"))
}

# Combine panels. Row 1: a | b | Stage legend, Row 2: c | Phylum legend
combine_panels <- function(p_a, p_b, p_c) {
  design <- "
AAAABBBBSS
CCCCCCCCPP
"
  wrap_plots(
    A = p_a + theme(legend.position = "none"),
    S = wrap_elements(full = get_leg(p_a)),
    B = p_b,
    C = p_c + theme(legend.position = "none"),
    P = wrap_elements(full = get_leg(p_c)),
    design = design
  )
}


# 2. Data Reformatting ----------------------------------------------------

## SingleM -----------------------------------------------------------------

# Import SingleM OTU table (sample name: 2nd character = slope, 3rd character = stage)
singlem <- read_tsv(paste0(input_mag, 'singlem.otu_table.tsv'), show_col_types = FALSE) %>%
  mutate(sample = substr(sample, 1, 3),
         Type = recode(str_sub(sample, 3, 3), B = "Bare", C = "Biocrust", M = "Moss",
                       .default = NA_character_),
         Type = factor(Type, levels = stage_levels),
         Slope = recode(str_sub(sample, 2, 2), W = "West", C = "Center", E = "East",
                        .default = NA_character_)) %>%
  filter(!is.na(Type))

meta_sm <- singlem %>%
  distinct(sample, Type, Slope)

# Ordination input: rplK marker gene
rplK <- singlem %>%
  filter(gene == "S3.40.ribosomal_protein_L11_rplK", !str_detect(taxonomy, "Eukaryota")) %>%
  otu_matrix()

# Samples below the rarefaction depth are removed
rownames(rplK)[rowSums(rplK) < 200]
rplK <- rplK[rowSums(rplK) >= 200, ]

# Rarefy to 200 hits per sample and keep OTUs present in >= 4 samples
set.seed(123)
rplK <- rrarefy(rplK, 200)
rplK <- rplK[, colSums(rplK > 0) >= 4]
rplK <- rplK[rowSums(rplK) > 0, ]

# Phylum coverage 
tax_sm <- singlem %>%
  group_by(sample, Type, taxonomy) %>%
  summarise(value = sum(coverage), .groups = "drop") %>%
  separate(taxonomy, into = c("Root", "Domain", "Phylum"), sep = "; ", fill = "right", extra = "drop") %>%
  filter(!is.na(Phylum), Domain != "d__Eukaryota") %>%
  mutate(Phylum = replace_na(harmonize_phylum(Phylum), "Unclassified"))

## Fungal ITS --------------------------------------------------------------

# Import ASV table (ASV x sample), metadata and taxonomy
its_table <- read.csv(paste0(input_its, 'Clean_DADA2_ITS.csv'), row.names = 1)
its_taxa <- read.csv(paste0(input_its, 'Clean_DADA2_ITS_taxa.csv'))

meta_its <- read.csv(paste0(input_its, 'metadata_its.csv'), fileEncoding = "UTF-8-BOM") %>%
  rename(sample = Sample) %>%
  mutate(Type = factor(recode(Type, Crust = "Biocrust"), levels = stage_levels)) %>%
  filter(!is.na(Type), sample %in% colnames(its_table))

# Raw counts (sample x ASV), without empty samples and ASVs
counts_its <- t(as.matrix(its_table[, meta_its$sample]))
counts_its <- counts_its[rowSums(counts_its) > 0, colSums(counts_its) > 0]
meta_its <- meta_its %>%
  filter(sample %in% rownames(counts_its))

dim(counts_its)     # number of samples and ASVs

# Phylum counts
tax_its <- as.data.frame(t(counts_its)) %>%
  rownames_to_column("OTU") %>%
  pivot_longer(-OTU, names_to = "sample", values_to = "value") %>%
  left_join(its_taxa %>% select(OTU, Phyla), by = "OTU") %>%
  mutate(Phylum = replace_na(na_if(str_remove(Phyla, "^p__"), ""), "Unclassified")) %>%
  inner_join(meta_its %>% select(sample, Type), by = "sample")


# 3. Ordination -----------------------------------------------------------

## SingleM (Figure S3a) ----------------------------------------------------

d_sm <- vegdist(rplK, method = "bray")
permanova_sm <- run_permanova(d_sm, meta_sm)

pcoa_sm <- pcoa_plot(d_sm, meta_sm, permanova_sm) +
  labs(title = "PCoA Ordination - SingleM")

pcoa_sm

## Fungal ITS (Figure S4a) -------------------------------------------------

# Bray-Curtis on Hellinger-transformed counts
d_its <- vegdist(decostand(counts_its, method = "hellinger"), method = "bray")
permanova_its <- run_permanova(d_its, meta_its)

pcoa_its <- pcoa_plot(d_its, meta_its, permanova_its) +
  labs(title = "PCoA Ordination - Fungal ITS")

pcoa_its

# Combine and save PERMANOVA results
permanova_table <- bind_rows(SingleM = permanova_sm, ITS = permanova_its, .id = "dataset")

print(permanova_table, width = Inf)

write_csv(permanova_table, paste0(tables_dir, 'SupFigS3a_S4a_PERMANOVA.csv'))


# 4. Diversity ------------------------------------------------------------

## SingleM (Figure S3b) ----------------------------------------------------

# Shannon index per marker gene (rarefied to its minimum depth), averaged across genes
set.seed(123)
Shannon_sm <- singlem %>%
  split(.$gene) %>%
  map_dfr(function(df) {
    counts <- otu_matrix(df)
    depth <- min(rowSums(counts))
    if (nrow(counts) < 2 || depth < 10) return(NULL)
    tibble(sample = rownames(counts),
           Shannon = vegan::diversity(rrarefy(counts, depth), index = "shannon"))
  }) %>%
  group_by(sample) %>%
  summarise(Shannon = mean(Shannon), .groups = "drop") %>%
  left_join(meta_sm, by = "sample")

Shannon_plot_sm <- Shannon_plot(Shannon_sm) +
  labs(y = "Mean Shannon index",
       title = "Shannon Diversity - SingleM")

Shannon_plot_sm

## Fungal ITS (Figure S4b) -------------------------------------------------

# Shannon index on counts rarefied to the minimum depth
min(rowSums(counts_its))

set.seed(123)
counts_its_rare <- rrarefy(counts_its, min(rowSums(counts_its)))

Shannon_its <- tibble(sample = rownames(counts_its_rare),
                      Shannon = vegan::diversity(counts_its_rare, index = "shannon")) %>%
  left_join(meta_its, by = "sample")

Shannon_plot_its <- Shannon_plot(Shannon_its) +
  labs(y = "Shannon index",
       title = "Shannon Diversity - Fungal ITS")

Shannon_plot_its


# 5. Taxonomic composition ------------------------------------------------

## SingleM (Figure S3c) ----------------------------------------------------

phylum_table_sm <- phylum_composition(tax_sm)

phylum_plot_sm <- phylum_plot(phylum_table_sm, bac_cols) +
  labs(title = "Taxonomy profile - SingleM")

phylum_plot_sm

## Fungal ITS (Figure S4c) -------------------------------------------------

phylum_table_its <- phylum_composition(tax_its)

phylum_plot_its <- phylum_plot(phylum_table_its, fungal_cols) +
  labs(title = "Taxonomy profile - Fungal ITS")

phylum_plot_its

# Save phylum relative abundance
write_csv(bind_rows(SingleM = phylum_table_sm, ITS = phylum_table_its, .id = "dataset"),
          paste0(tables_dir, 'SupFigS3c_S4c_phylum_relabund.csv'))


# 6. Figure S3 ------------------------------------------------------------

figS3 <- combine_panels(pcoa_sm, Shannon_plot_sm, phylum_plot_sm)

# Display the combined plot
print(figS3)

ggsave(paste0(figures_dir, 'SupFigS3.pdf'), figS3, width = 178, height = 150, units = "mm", device = cairo_pdf)
ggsave(paste0(figures_dir, 'SupFigS3.tiff'), figS3, width = 178, height = 150, units = "mm", dpi = 600, device = "tiff", compression = "lzw", bg = "white")


# 7. Figure S4 ------------------------------------------------------------

figS4 <- combine_panels(pcoa_its, Shannon_plot_its, phylum_plot_its)

# Display the combined plot
print(figS4)

ggsave(paste0(figures_dir, 'SupFigS4.pdf'), figS4, width = 178, height = 150, units = "mm", device = cairo_pdf)
ggsave(paste0(figures_dir, 'SupFigS4.tiff'), figS4, width = 178, height = 150, units = "mm", dpi = 600, device = "tiff", compression = "lzw", bg = "white")