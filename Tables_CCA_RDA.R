##### LEO paper - Advanced Science (Wiley)
##### LEO - surface samples - Metabolites (RP) and microbes (16S rRNA) - Table S4
##### CCA (sampling design) and RDA (environmental variables) of metabolite and microbial composition


# 1. Setup ----------------------------------------------------------------

# Load Libraries --
suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(phyloseq)
  library(flextable)
})

## Directories -------------------------------------------------------------

input_met <- 'Metabolomics_input/'
input_16S <- 'Microbial_input/16S_data/'
tables_dir <- 'Outputs/output_tables_final/'

dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)

## Functions ---------------------------------------------------------------

# Environmental variables in the same sample order as the response table, standardized
get_env <- function(sample_ids, id_col) {
  env_rows <- match(sample_ids, env_metadata[[id_col]])
  stopifnot("Samples missing from env_metadata.csv" = !anyNA(env_rows))
  
  env_metadata[env_rows, ] %>%
    transmute(Moss_Coverage = MossCoverage,
              Biocrust_Coverage = Biocrust,
              Microbial_Diversity = MAG_Shannon,
              Water_Content = WaterContent,
              pH = pH,
              C_N = C_N) %>%
    mutate(across(everything(), as.numeric)) %>%
    decostand(method = 'standardize')
}

# Sequential permutation test, one row per term (Explained = % of the total variance)
test_terms <- function(model) {
  set.seed(123)
  fit <- anova.cca(model, by = 'terms', permutations = how(nperm = 999))
  
  tibble(Term = rownames(fit),
         df = fit$Df,
         Variance = fit[[2]],
         F = fit$F,
         p = fit$`Pr(>F)`) %>%
    mutate(Explained = 100 * Variance / sum(Variance))
}


# 2. Data Reformatting ----------------------------------------------------

# Import environmental variables
env_metadata <- read.csv(paste0(input_met, 'env_metadata.csv'), check.names = FALSE)

## Metabolites -------------------------------------------------------------

# Import normalized RP intensities (log-transformed, Pareto-scaled; samples x features)
met_data <- read.csv(paste0(input_met, 'LEO_RP_ML_Input_paretoLMM.csv'), row.names = 1, check.names = FALSE)

met_design <- met_data %>%
  select(Type, Slope, Location) %>%
  mutate(across(everything(), as.factor))

met_matrix <- met_data %>%
  select(-Type, -Slope, -Location)
met_matrix <- met_matrix[, colSums(abs(met_matrix), na.rm = TRUE) > 0]

# CCA needs non-negative values, so the data are shifted by the minimum
met_matrix_cca <- met_matrix + abs(min(met_matrix))

met_env <- get_env(rownames(met_data), 'SampleID')

## Microbes ----------------------------------------------------------------

# Import 16S phyloseq object 
load(paste0(input_16S, 'PhyloSeq_edited2.RDATA'))

sample_data(ps_new)$Type <- factor(sample_data(ps_new)$Type, levels = c('Bare', 'Biocrust', 'Moss'))

# Class level, >3 reads in >=1 sample, relative abundance, mean > 1e-4 (same as Figure 2a)
ps_class <- prune_samples(!is.na(sample_data(ps_new)$Type), ps_new) %>%
  tax_glom(taxrank = 'Class') %>%
  filter_taxa(function(x) sum(x > 3) > 0, TRUE) %>%
  transform_sample_counts(function(x) x / sum(x)) %>%
  filter_taxa(function(x) mean(x) > 1e-4, TRUE)

mic_matrix <- as(otu_table(ps_class), 'matrix')
if (taxa_are_rows(ps_class)) mic_matrix <- t(mic_matrix)

mic_design <- as(sample_data(ps_class), 'data.frame')[rownames(mic_matrix), ] %>%
  select(Type, Slope, Location) %>%
  mutate(across(everything(), as.factor))

mic_env <- get_env(rownames(mic_matrix), 'Sample_code')


# 3. CCA: sampling design -------------------------------------------------

met_cca <- cca(met_matrix_cca ~ Type * Slope + Location, data = met_design)
mic_cca <- cca(mic_matrix ~ Type * Slope + Location, data = mic_design)


# 4. RDA: environmental variables -----------------------------------------

## Metabolites (RDA) -------------------------------------------------------

met_rda_all <- rda(met_matrix ~ Moss_Coverage + Biocrust_Coverage + Microbial_Diversity +
                     Water_Content + pH + C_N, data = met_env)
met_rda_biotic <- rda(met_matrix ~ Moss_Coverage * Biocrust_Coverage * Microbial_Diversity, data = met_env)
met_rda_abiotic <- rda(met_matrix ~ Water_Content * pH * C_N, data = met_env)

## Microbes (distance-based RDA on Bray-Curtis, same distance as Figure 2a) --

mic_rda_all <- dbrda(mic_matrix ~ Moss_Coverage + Biocrust_Coverage + Microbial_Diversity +
                       Water_Content + pH + C_N, data = mic_env, distance = 'bray')
mic_rda_biotic <- dbrda(mic_matrix ~ Moss_Coverage * Biocrust_Coverage * Microbial_Diversity,
                        data = mic_env, distance = 'bray')
mic_rda_abiotic <- dbrda(mic_matrix ~ Water_Content * pH * C_N, data = mic_env, distance = 'bray')

# Collinearity check (values above 10 indicate strongly collinear variables)
vif.cca(met_rda_all)
vif.cca(mic_rda_all)


# 5. Table S4 -------------------------------------------------------------

results <- bind_rows(
  Metabolites = bind_rows(`CCA: design` = test_terms(met_cca),
                          `RDA: all variables` = test_terms(met_rda_all),
                          `RDA: biotic` = test_terms(met_rda_biotic),
                          `RDA: abiotic` = test_terms(met_rda_abiotic), .id = 'Model'),
  Microbes = bind_rows(`CCA: design` = test_terms(mic_cca),
                       `RDA: all variables` = test_terms(mic_rda_all),
                       `RDA: biotic` = test_terms(mic_rda_biotic),
                       `RDA: abiotic` = test_terms(mic_rda_abiotic), .id = 'Model'),
  .id = 'Dataset'
)

# One row per term, with metabolites and microbes side by side
table_s4 <- results %>%
  mutate(Term = Term %>%
           str_replace_all(':', ' \u00d7 ') %>%
           str_replace_all(c('Type' = 'Cover type',
                             'Moss_Coverage' = 'Moss cover',
                             'Biocrust_Coverage' = 'Biocrust cover',
                             'Microbial_Diversity' = 'Microbial diversity',
                             'Water_Content' = 'Water content',
                             'C_N' = 'C:N')),
         F = ifelse(is.na(F), '', sprintf('%.2f', F)),
         p = case_when(is.na(p) ~ '',
                       p <= 0.001 ~ '\u2264 0.001',
                       TRUE ~ sprintf('%.3f', p)),
         Explained = sprintf('%.1f', Explained)) %>%
  select(-Variance) %>%
  pivot_wider(names_from = Dataset, values_from = c(df, F, p, Explained),
              names_glue = '{Dataset} {.value}') %>%
  select(Model, Term, starts_with('Metabolites'), starts_with('Microbes'))

print(table_s4, n = Inf, width = Inf)

write_csv(table_s4, paste0(tables_dir, 'Table_S4_CCA_RDA.csv'))

# Word version
flextable(table_s4) %>%
  merge_v(j = 'Model') %>%
  fontsize(size = 8, part = 'all') %>%
  font(fontname = 'Arial', part = 'all') %>%
  autofit() %>%
  save_as_docx(path = paste0(tables_dir, 'Table_S4_CCA_RDA.docx'))