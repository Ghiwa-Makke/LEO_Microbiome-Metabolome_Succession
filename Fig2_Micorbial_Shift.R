##### LEO paper - Advanced Science (Wiley)
##### LEO - surface samples - 16S rRNA and MAGs - Figure 2
##### a) 16S PCoA + PERMANOVA, b) 16S Shannon diversity, c) 16S phylum composition, d) MAG phylogeny


# 1. Setup ----------------------------------------------------------------

# Load Libraries --
suppressPackageStartupMessages({
  library(tidyverse)
  library(phyloseq)
  library(vegan)
  library(patchwork)
  library(ape)
  library(tidytree)
  library(treeio)
  library(ggtree)
  library(ggtreeExtra)
  library(ggnewscale)
})

## Directories -------------------------------------------------------------

input_16S <- 'Microbial_input/16S_data/'
input_mag <- 'Microbial_input/Metagenomic_data/'
figures_dir <- 'Outputs/output_figures_final/'
tables_dir <- 'Outputs/output_tables_final/FigureTables/'

dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)

## Themes and colors -------------------------------------------------------

# Panel letters
tag_theme <- theme(plot.tag = element_text(size = 12, face = "bold", family = "sans"),
                   plot.tag.position = "topleft")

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
        plot.title.position = "plot",   # centre titles over the whole panel
        plot.margin = margin(2, 2, 2, 2, "mm")) +
  tag_theme

# Stage order and colors
stage_levels <- c("Bare", "Biocrust", "Moss")
stage_cols <- c(Bare = "#3d1d0a", Biocrust = "#a8581b", Moss = "#116311")

# Phylum colors (panels c and d use the same colors)
phylum_base_cols <- c(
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
  Other = "#BDBDBD"
)

# Colors for any phylum not listed above
extra_cols <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#A65628",
                "#F781BF", "#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3", "#525252")

# Phylum names: 16S (SILVA-style) and GTDB names are mapped to current names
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

# Pairwise PERMANOVA between stages (permutations within hillslope, BH-adjusted)
pairwise_permanova <- function(d, meta) {
  combos <- combn(levels(meta$Type), 2, simplify = FALSE)
  map_dfr(combos, function(pr) {
    keep <- meta$Type %in% pr
    d_sub <- as.dist(as.matrix(d)[keep, keep])
    m_sub <- droplevels(meta[keep, , drop = FALSE])
    fit <- adonis2(d_sub ~ Type, data = m_sub,
                   permutations = how(blocks = factor(m_sub$Slope), nperm = 9999))
    tibble(test = "Stage (pairwise)",
           comparison = paste(pr, collapse = " vs "),
           n = nrow(m_sub),
           df = fit$Df[1],
           F = fit$F[1],
           R2 = fit$R2[1],
           p = fit$`Pr(>F)`[1])
  }) %>%
    mutate(p_adj = p.adjust(p, method = "BH"))
}

# Clean phylum names
harmonize_phylum <- function(x) {
  x <- as.character(x) %>%
    str_remove("^[a-z]__") %>%     # strip rank prefixes (p__)
    str_remove("_[A-Z]+$") %>%     # merge GTDB splits (Firmicutes_A -> Firmicutes)
    str_trim()
  x[x == ""] <- NA
  dplyr::recode(x, !!!phylum_map)
}

# Assign a color to each phylum
build_palette <- function(levels) {
  pal <- phylum_base_cols[intersect(levels, names(phylum_base_cols))]
  missing <- setdiff(levels, names(pal))
  if (length(missing) > 0) {
    pal <- c(pal, setNames(rep_len(extra_cols, length(missing)), missing))
  }
  pal[levels]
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

# Prune GTDB-Tk reference tree to MAGs only
prune_to_bins <- function(f) {
  tr <- read.tree(f)
  drop.tip(tr, tr$tip.label[!str_detect(tr$tip.label, "bin")])
}


# 2. Data Reformatting ----------------------------------------------------

## 16S data ----------------------------------------------------------------

# Import 16S phyloseq object
load(paste0(input_16S, 'PhyloSeq_edited2.RDATA'))
ps_raw <- ps_new

# Set stage order and remove samples without a stage
sample_data(ps_raw)$Type <- factor(sample_data(ps_raw)$Type, levels = stage_levels)
ps_raw <- prune_samples(!is.na(sample_data(ps_raw)$Type), ps_raw)

# Class level for ordination: >3 reads in >=1 sample, relative abundance, mean > 1e-4
ps_class <- ps_raw %>%
  tax_glom(taxrank = "Class") %>%
  filter_taxa(function(x) sum(x > 3) > 0, TRUE) %>%
  transform_sample_counts(function(x) x / sum(x)) %>%
  filter_taxa(function(x) mean(x) > 1e-4, TRUE)

# Phylum level for composition: >3 reads in >=1 sample, relative abundance
ps_phylum <- ps_raw %>%
  tax_glom(taxrank = "Phylum") %>%
  filter_taxa(function(x) sum(x > 3) > 0, TRUE) %>%
  transform_sample_counts(function(x) x / sum(x))

## MAG data ----------------------------------------------------------------

# Import MAG taxonomy
mag_tax <- bind_rows(
  read_gtdb(paste0(input_mag, 'gtdbtk.bac120.decorated.tree-taxonomy')),
  read_gtdb(paste0(input_mag, 'gtdbtk.ar53.decorated.tree-taxonomy'))
) %>%
  mutate(Phylum_h = replace_na(harmonize_phylum(Phylum), "Unclassified"))

# Import trees
all_tree <- bind.tree(prune_to_bins(paste0(input_mag, 'gtdbtk.ar53.decorated.tree')),
                      prune_to_bins(paste0(input_mag, 'gtdbtk.bac120.decorated.tree')))

# Import MAG quality
checkm <- read_tsv(paste0(input_mag, 'quality_report.tsv'), show_col_types = FALSE) %>%
  filter(Name %in% all_tree$tip.label)


# 3. Ordination -----------------------------------------------------------

# Calculating distance matrix (used for both the PCoA and the PERMANOVA)
bc_16S <- phyloseq::distance(ps_class, method = "bray")

# Get metadata in the same sample order as the distance matrix
meta_16S <- as(sample_data(ps_class), "data.frame")[labels(bc_16S), , drop = FALSE]
stopifnot("Slope" %in% names(meta_16S), !anyNA(meta_16S$Slope))

## PERMANOVA: overall stage effect (permutations within hillslope)
set.seed(2026)
perm_all <- adonis2(bc_16S ~ Type, data = meta_16S,
                    permutations = how(blocks = factor(meta_16S$Slope), nperm = 9999))

permanova_overall <- tibble(test = "Stage (overall)",
                            comparison = "Bare vs Biocrust vs Moss",
                            n = nrow(meta_16S),
                            df = perm_all$Df[1],
                            F = perm_all$F[1],
                            R2 = perm_all$R2[1],
                            p = perm_all$`Pr(>F)`[1])

## PERMANOVA: pairwise between stages
set.seed(2026)
permanova_pairs <- pairwise_permanova(bc_16S, meta_16S)

## Homogeneity of dispersion (PERMANOVA assumption check)
set.seed(2026)
disp_test <- permutest(betadisper(bc_16S, meta_16S$Type), permutations = 9999)

# Combine and save PERMANOVA results
permanova_table <- bind_rows(permanova_overall, permanova_pairs) %>%
  mutate(betadisper_p = ifelse(test == "Stage (overall)", disp_test$tab$`Pr(>F)`[1], NA_real_))

permanova_table
write_csv(permanova_table, paste0(tables_dir, 'Fig2a_PERMANOVA_16S.csv'))

## Performing PCoA analysis
ord_16S <- ordinate(ps_class, method = "PCoA", distance = bc_16S)

# Variance explained by each axis
eig_rel <- if (!is.null(ord_16S$values$Rel_corr_eig)) ord_16S$values$Rel_corr_eig else ord_16S$values$Relative_eig
ax_lab <- sprintf("PCo%d (%.1f%%)", 1:2, 100 * eig_rel[1:2])

# Extracting PCoA scores and plotting
ord_df <- plot_ordination(ps_class, ord_16S, justDF = TRUE)

permanova_label <- sprintf("PERMANOVA:~italic(R)^2 == '%.2f'*','~~italic(p)~'%s'",
                           permanova_overall$R2, fmt_p(permanova_overall$p))

pcoa_plot <- ggplot(ord_df, aes(Axis.1, Axis.2)) +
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
  scale_colour_manual(values = stage_cols, name = "Stage") +
  scale_fill_manual(values = stage_cols, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  guides(colour = guide_legend(ncol = 1, override.aes = list(size = 2.5))) +
  labs(x = ax_lab[1],
       y = ax_lab[2],
       tag = "a",
       title = "PCoA Ordination - 16S rRNA") +
  theme_fig +
  theme(legend.position = "right",
        legend.background = element_blank())

pcoa_plot


# 4. Diversity ------------------------------------------------------------

# Rarefy to even depth
ps_rare <- rarefy_even_depth(ps_raw, rngseed = 12, verbose = FALSE)

# Diversity Index
rich <- estimate_richness(ps_rare, measures = "Shannon")
sd_rare <- as(sample_data(ps_rare), "data.frame")
stopifnot(identical(make.names(rownames(sd_rare)), make.names(rownames(rich))))

Shannon_plot_table <- bind_cols(rich, sd_rare %>% select(Type)) %>%
  filter(!is.na(Shannon))

# ANOVA with Tukey HSD (only significant comparisons are plotted)
stat_table <- Shannon_plot_table %>%
  rstatix::tukey_hsd(Shannon ~ Type) %>%
  rstatix::add_xy_position(x = "Type", step.increase = 0.08)

stat_table

stat_table_sig <- stat_table %>%
  filter(p.adj < 0.05)

Shannon_plot <- ggplot(Shannon_plot_table, aes(Type, Shannon)) +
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
       y = "Shannon index",
       tag = "b",
       title = "Shannon Diversity - 16S rRNA") +
  theme_fig

Shannon_plot


# 5. Taxonomic composition ------------------------------------------------

# Phylum relative abundance per sample
ph_long <- psmelt(ps_phylum) %>%
  mutate(Phylum = replace_na(harmonize_phylum(Phylum), "Unclassified")) %>%
  group_by(Sample, Type, Phylum) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop")

# Select the top 10 phyla per stage
top_phyla <- ph_long %>%
  group_by(Type, Phylum) %>%
  summarise(m = mean(Abundance), .groups = "drop") %>%
  group_by(Type) %>%
  slice_max(m, n = 10, with_ties = FALSE) %>%
  pull(Phylum) %>%
  unique() %>%
  setdiff("Unclassified")

# Mean relative abundance per stage (summed within sample first, so each stage totals 100%)
phylum_table <- ph_long %>%
  mutate(Phylum_glom = if_else(Phylum %in% top_phyla, Phylum, "Other")) %>%
  group_by(Sample, Type, Phylum_glom) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop") %>%
  group_by(Type, Phylum_glom) %>%
  summarise(r_abundance = mean(Abundance), .groups = "drop")

write_csv(phylum_table, paste0(tables_dir, 'Fig2c_phylum_relabund_16S.csv'))

# Order phyla from most to least abundant
phylum_order <- phylum_table %>%
  filter(Phylum_glom != "Other") %>%
  group_by(Phylum_glom) %>%
  summarise(m = mean(r_abundance), .groups = "drop") %>%
  arrange(desc(m)) %>%
  pull(Phylum_glom)

# MAG phyla with at least 5 MAGs also get their own color in the tree (smaller ones are "Other")
keep_mag_phyla <- mag_tax %>%
  filter(bin %in% all_tree$tip.label) %>%
  count(Phylum_h) %>%
  filter(n >= 5, Phylum_h != "Unclassified") %>%
  arrange(desc(n)) %>%
  pull(Phylum_h)

# Get color palette (shared by c and d)
phylum_levels <- unique(c(phylum_order, keep_mag_phyla, "Other"))
phylum_pal <- build_palette(phylum_levels)

phylum_plot <- phylum_table %>%
  mutate(Phylum_glom = factor(Phylum_glom, levels = phylum_levels)) %>%
  ggplot(aes(Type, r_abundance, fill = Phylum_glom)) +
  geom_col(width = 0.7, colour = "black", linewidth = 0.15, show.legend = TRUE) +
  scale_fill_manual(values = phylum_pal, limits = phylum_levels, drop = FALSE,
                    name = "Phylum") +
  scale_y_continuous(labels = scales::label_percent(), expand = expansion(mult = c(0, 0.01))) +
  guides(fill = guide_legend(ncol = 1)) +
  labs(x = NULL,
       y = "Relative abundance",
       tag = "c",
       title = "Taxonomy profile - 16S rRNA") +
  theme_fig +
  theme(legend.position = "right",
        legend.title.position = "top",
        legend.key.size = unit(3, "mm"),
        legend.key.spacing.x = unit(1.5, "mm"),
        legend.key.spacing.y = unit(0.4, "mm"))

phylum_plot


# 6. MAG phylogeny --------------------------------------------------------

# Add taxonomy to the tree
tree_td <- as_tibble(all_tree) %>%
  left_join(mag_tax %>%
              mutate(Phylum_tree = if_else(Phylum_h %in% phylum_levels, Phylum_h, "Other")),
            by = c("label" = "bin")) %>%
  as.treedata()

# Color bar settings for the ring legends
bar_guide <- guide_colourbar(theme = theme(legend.title.position = "top",
                                           legend.key.width = unit(16, "mm"),
                                           legend.key.height = unit(2.2, "mm")))

# Tree with tips colored by phylum, and completeness, contamination and genome size rings
tree_plot <- ggtree(tree_td, layout = "fan", open.angle = 15, linewidth = 0.15) +
  geom_tippoint(aes(fill = Phylum_tree), shape = 21, size = 1.4, stroke = 0.1) +
  scale_fill_manual(values = phylum_pal, limits = phylum_levels, guide = "none") +
  new_scale_fill() +
  geom_fruit(data = checkm, geom = geom_col,
             mapping = aes(y = Name, x = Completeness, fill = Completeness),
             orientation = "y", offset = 0.04, pwidth = 0.22) +
  scale_fill_distiller(palette = "PuBuGn", direction = 1, limits = c(50, 100),
                       breaks = c(50, 75, 100), labels = function(x) paste0(x, "%"),
                       oob = scales::squish, name = "Completeness", guide = bar_guide) +
  new_scale_fill() +
  geom_fruit(data = checkm, geom = geom_col,
             mapping = aes(y = Name, x = Contamination, fill = Contamination),
             orientation = "y", offset = 0.03, pwidth = 0.12) +
  scale_fill_distiller(palette = "Greys", direction = 1, limits = c(0, 10),
                       breaks = c(0, 5, 10), labels = function(x) paste0(x, "%"),
                       oob = scales::squish, name = "Contamination", guide = bar_guide) +
  new_scale_fill() +
  geom_fruit(data = checkm, geom = geom_col,
             mapping = aes(y = Name, x = Genome_Size, fill = Genome_Size),
             orientation = "y", offset = 0.03, pwidth = 0.18) +
  scale_fill_distiller(palette = "Purples", direction = 1, name = "Genome size",
                       n.breaks = 4,
                       labels = scales::label_number(scale = 1e-6, suffix = " Mb"),
                       guide = bar_guide) +
  theme(legend.position = "bottom",
        legend.direction = "horizontal",
        legend.box = "horizontal",
        legend.box.just = "top",
        legend.title = element_text(size = 8, face = "bold", family = "sans"),
        legend.text = element_text(size = 8, family = "sans"),
        legend.spacing.x = unit(4, "mm"),
        legend.background = element_blank())

tree_plot


# 7. Figure 2 -------------------------------------------------------------

# Save the legends separately (stage: between a and b, phylum: between c and d, rings: under d)
leg_stage <- get_leg(pcoa_plot)
leg_phylum <- get_leg(phylum_plot)
leg_rings <- get_leg(tree_plot)

tree_grob <- grid::gTree(
  children = grid::gList(ggplotGrob(
    tree_plot +
      theme(legend.position = "none",
            plot.background = element_blank(),
            panel.background = element_blank(),
            plot.margin = margin(-10, -10, -10, -10, "mm")))),
  vp = grid::viewport(clip = "on"))

# Row 1: a | Stage legend | b
# Row 2: c | Phylum legend | d, with the ring legends under d
design <- "
AAAAASSBBBBB
CCCCPPDDDDDD
CCCCPPDDDDDD
CCCCPPRRRRRR
"

# Combine all panels
final_plot <- wrap_plots(
  D = wrap_elements(panel = tree_grob) +   # drawn first
    labs(tag = "d", title = "MAG phylogeny - Metagenomes") +
    tag_theme +
    theme(plot.background = element_blank(),
          plot.title = element_text(size = 9, face = "bold", hjust = 0.5, family = "sans")),
  A = pcoa_plot + theme(legend.position = "none"),
  S = wrap_elements(full = leg_stage),
  B = Shannon_plot,
  C = phylum_plot + theme(legend.position = "none"),
  P = wrap_elements(full = leg_phylum),
  R = wrap_elements(full = leg_rings),
  design = design,
  heights = c(1, 0.7, 0.7, 0.22)
)

# Display the combined plot
print(final_plot)

# Save (178 mm = Advanced Science two-column width)
ggsave(paste0(figures_dir, 'Fig2.pdf'), final_plot, width = 178, height = 205, units = "mm", device = cairo_pdf)
ggsave(paste0(figures_dir, 'Fig2.tiff'), final_plot, width = 178, height = 205, units = "mm", dpi = 600, device = "tiff", compression = "lzw", bg = "white")