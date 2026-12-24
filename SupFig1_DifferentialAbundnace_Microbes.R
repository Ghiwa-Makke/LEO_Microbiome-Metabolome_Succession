##### LEO paper - Advanced Science (Wiley)
##### LEO - surface samples - 16S rRNA - Figure S1
##### Differential abundance of bacterial and archaeal classes between successional stages


# 1. Setup ----------------------------------------------------------------

# Load Libraries -- (lme4 and multcomp must also be installed)
suppressPackageStartupMessages({
  library(tidyverse)
  library(phyloseq)
})

## Directories -------------------------------------------------------------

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
        panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.2),
        strip.background = element_rect(fill = "grey92", colour = "black", linewidth = 0.4),
        strip.text = element_text(size = 9, colour = "black"),
        legend.title = element_text(size = 8, face = "bold"),
        legend.text = element_text(size = 8),
        legend.position = "bottom",
        legend.key.size = unit(3, "mm"),
        legend.background = element_blank(),
        plot.title = element_text(size = 9, face = "bold", hjust = 0.5),
        plot.title.position = "plot",
        plot.margin = margin(2, 2, 2, 2, "mm"))

# Stage order and colors
stage_levels <- c("Bare", "Biocrust", "Moss")
direction_cols <- c("Higher in later stage" = "tomato2",
                    "Lower in later stage" = "lightsteelblue3")

# Phylum names: 16S names are mapped to current names (same as Figure 2)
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
  Patescibacteria = "Patescibacteriota",
  Chlorobi = "Chlorobiota",
  Fibrobacteres = "Fibrobacterota"
)

## Functions ---------------------------------------------------------------

# Clean phylum names
harmonize_phylum <- function(x) {
  x <- as.character(x) %>%
    str_remove("^[a-z]__") %>%
    str_remove("_[A-Z]+$") %>%
    str_trim()
  x[x == "" | x == "Other"] <- NA
  replace_na(dplyr::recode(x, !!!phylum_map), "Unclassified")
}

# Contrasts on (bare, Biocrust, Moss); a positive estimate means higher in the later stage
contrasts <- list(
  `Biocrust compared to Bare` = c(0, 1, 0),
  `Moss compared to Biocrust` = c(0, -1, 1),
  `Moss compared to Bare` = c(0, 0, 1)
)

# Negative binomial GLMM for one class, followed by the three contrasts
fit_glmm <- function(df) {
  warn <- character(0)
  mod <- withCallingHandlers(
    tryCatch(suppressMessages(
      lme4::glmer.nb(Abundance ~ Type + offset(log(lib_size)) + (1 | Slope/Location), data = df)),
      error = function(e) NULL),
    warning = function(w) {
      warn <<- c(warn, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  if (is.null(mod)) return(NULL)
  
  imap_dfr(contrasts, function(k, comparison) {
    s <- summary(multcomp::glht(mod, linfct = matrix(k, nrow = 1)))
    tibble(comparison = comparison,
           log2FC = unname(s$test$coefficients) / log(2),
           p = unname(s$test$pvalue))
  }) %>%
    mutate(conv_warning = paste(unique(warn), collapse = "; "))
}


# 2. Data Reformatting ----------------------------------------------------

# Import 16S phyloseq object 
load('Microbial_input/16S_data/PhyloSeq_edited2.RDATA')
ps_raw <- ps_new

# Class level counts: >3 reads in >=1 sample, mean relative abundance > 1e-4 (same as Figure 2a)
ps_class <- ps_raw %>%
  tax_glom(taxrank = "Class") %>%
  filter_taxa(function(x) sum(x > 3) > 0, TRUE)

keep_taxa <- ps_class %>%
  transform_sample_counts(function(x) x / sum(x)) %>%
  filter_taxa(function(x) mean(x) > 1e-4, TRUE) %>%
  taxa_names()

ps_class <- prune_taxa(keep_taxa, ps_class)

# Long table with the sequencing depth of each sample
class_long <- psmelt(ps_class) %>%
  mutate(lib_size = sample_sums(ps_raw)[Sample],
         Type = factor(Type, levels = stage_levels),
         Slope = factor(Slope),
         Location = factor(Location)) %>%
  filter(!is.na(Type))

# Taxonomy table
class_tax <- as.data.frame(tax_table(ps_class)) %>%
  rownames_to_column("OTU") %>%
  select(OTU, Phylum, Class) %>%
  mutate(Phylum = harmonize_phylum(Phylum))


# 3. Differential abundance -----------------------------------------------
# One model per class: Type is a fixed effect, sequencing depth is an offset, and
# Location nested within Slope is a random effect (this step takes a while)
da_table <- class_long %>%
  group_by(OTU) %>%
  nest() %>%
  ungroup() %>%
  mutate(tests = map(data, fit_glmm, .progress = TRUE)) %>%
  select(-data) %>%
  unnest(tests) %>%
  mutate(p_adj = p.adjust(p, method = "BH"),     # across all classes and comparisons
         significant = p_adj < 0.05,
         Direction = if_else(log2FC > 0, "Higher in later stage", "Lower in later stage"),
         comparison = factor(comparison, levels = names(contrasts))) %>%
  left_join(class_tax, by = "OTU") %>%
  relocate(Phylum, Class, .after = OTU)

# Number of classes tested, fitted, and with a convergence warning
da_table %>%
  summarise(tested = ntaxa(ps_class),
            fitted = n_distinct(OTU),
            with_warning = n_distinct(OTU[conv_warning != ""]))

# Number of significant classes per comparison
da_table %>%
  filter(significant) %>%
  count(comparison, Direction)

write_csv(da_table, paste0(tables_dir, 'SupFigS1_differential_abundance_16S.csv'))


# 4. Figure S1 ------------------------------------------------------------

# Number of significant classes per phylum (negative = lower in the later stage)
da_count <- da_table %>%
  filter(significant) %>%
  count(comparison, Phylum, Direction) %>%
  mutate(n_signed = if_else(Direction == "Lower in later stage", -n, n))

# Order phyla from most to fewest significant classes
phylum_order <- da_count %>%
  group_by(Phylum) %>%
  summarise(total = sum(n), .groups = "drop") %>%
  arrange(Phylum == "Unclassified", desc(total), Phylum) %>%
  pull(Phylum)

figS1 <- ggplot(da_count, aes(n_signed, Phylum, fill = Direction)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "black") +
  geom_col(width = 0.7, colour = "black", linewidth = 0.15) +
  facet_wrap(~comparison, nrow = 1, drop = FALSE) +
  scale_y_discrete(limits = rev(phylum_order)) +
  scale_x_continuous(limits = c(-1.05, 1.05) * max(abs(da_count$n_signed)),
                     breaks = scales::breaks_pretty(n = 5),
                     labels = function(x) abs(x)) +
  scale_fill_manual(values = direction_cols, name = NULL) +
  labs(x = "Number of differentially abundant classes",
       y = "Phylum",
       title = "Differential abundance - 16S rRNA") +
  theme_fig

figS1

# Save (178 mm = Advanced Science two-column width; height follows the number of phyla)
figS1_h <- min(230, 45 + 4.5 * length(phylum_order))

ggsave(paste0(figures_dir, 'SupFigS1.pdf'), figS1, width = 178, height = figS1_h, units = "mm", device = cairo_pdf)
ggsave(paste0(figures_dir, 'SupFigS1.tiff'), figS1, width = 178, height = figS1_h, units = "mm", dpi = 600, device = "tiff", compression = "lzw", bg = "white")