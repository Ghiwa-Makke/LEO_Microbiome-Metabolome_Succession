##### LEO paper - Advanced Science (Wiley)
##### LEO - surface samples - MAG networks - Figure 5, Figure S5, Tables S1 and S2, Data S2
##### Figure 5: a) metabolic interaction potential (MIP) networks, b-d) metabolites exchanged by the network hubs
##### Figure S5: MAG co-occurrence networks


# 1. Setup ----------------------------------------------------------------

# Load Libraries --
suppressPackageStartupMessages({
  library(patchwork)
  library(ggpubr)
  library(igraph)
  library(ggfx)
  library(ggh4x)
  library(ggnetwork)
  library(MetaNet)
  library(cowplot)
  library(tidyverse)
})

## Directories -------------------------------------------------------------

input_mag <- 'Microbial_input/Metagenomic_data/'
figures_dir <- 'Outputs/output_figures_final/'
tables_dir <- 'Outputs/output_tables_final/'

dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)

## Themes and colors -------------------------------------------------------

# Theme for the networks (text sizes in pt at final print size)
theme_net <- theme(text = element_text(family = 'sans'),
                   plot.title = element_text(face = 'bold', hjust = 0.5, size = 8),
                   strip.background = element_blank(),
                   strip.text = element_text(size = 8),
                   legend.position = 'bottom',
                   legend.title = element_text(size = 7),
                   legend.text = element_text(size = 7),
                   legend.key.spacing.y = unit(.01, 'lines'),
                   legend.key.spacing.x = unit(.5, 'lines'),
                   legend.key.size = unit(0.3, 'lines'))

# Theme for the hub exchange panels
theme_hub <- theme_bw(base_size = 7, base_family = 'sans') +
  theme(plot.title = element_text(face = 'bold', size = 8, hjust = 0.5),
        panel.grid = element_blank(),
        panel.spacing = unit(0.1, 'lines'),
        axis.title = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 6),
        axis.text.y = element_text(size = 6),
        strip.text = element_text(size = 6),
        strip.text.y.left = element_text(angle = 0),
        strip.placement = 'outside',
        strip.background = element_rect(fill = 'grey95', colour = NA),
        legend.position = 'top',
        legend.key.size = unit(0.4, 'lines'))

# Panel letters
tag_theme <- theme(plot.tag = element_text(size = 9, face = 'bold', family = 'sans'),
                   plot.tag.position = c(0, 1))

# Stage order
stage_levels <- c('Bare', 'Biocrust', 'Moss')

# Shapes and colors
role_shapes <- c('Connectors' = 23,
                 'Module hubs' = 22,
                 'Network hubs' = 24,
                 'Peripherals' = 21)
edge_cols <- c('Negative' = 'steelblue', 'Positive' = 'indianred2')
exchange_cols <- c('Donates' = '#1b7837', 'Receives' = '#762a83', 'Both' = 'grey55')

## Functions ---------------------------------------------------------------

# Pull the legend out of a plot
get_leg <- function(p) {
  g <- ggplotGrob(p)
  boxes <- g$grobs[grepl("^guide-box", g$layout$name)]
  boxes <- boxes[!vapply(boxes, inherits, logical(1), "zeroGrob")]
  boxes[[1]]
}

# Clean MAG names 
clean_id <- function(x) {
  x %>%
    str_remove('_genes.*') %>%
    str_remove('_model.*') %>%
    str_remove_all('[_\\.]')
}

# Read GTDB-Tk taxonomy and keep MAGs only
read_gtdb <- function(f) {
  read_tsv(f, col_names = c('bin', 'taxonomy'), show_col_types = FALSE) %>%
    filter(str_detect(bin, 'bin')) %>%
    separate_wider_delim(taxonomy, delim = '; ',
                         names = c('Domain', 'Phylum', 'Class', 'Order',
                                   'Family', 'Genus', 'Species'),
                         too_few = 'align_start') %>%
    mutate(across(Domain:Species, ~ str_remove(.x, '^[a-z]__')))
}

# Read the co-occurrence network files (MENA output) of one stage
read_nodes <- function(f, stage) {
  read_delim(paste0(input_mag, f), show_col_types = FALSE) %>%
    distinct(Name, .keep_all = TRUE) %>%
    mutate(stage = stage)
}

read_edges <- function(f, stage) {
  read_delim(paste0(input_mag, f), show_col_types = FALSE) %>%
    select(from, to, interaction, value) %>%
    mutate(interaction = ifelse(interaction == 'pp', 'Positive', 'Negative'),
           stage = stage)
}

# Co-occurrence network of one stage
cooc_network <- function(st) {
  nodes <- cooc_nodes %>%
    filter(stage == st) %>%
    select(Name, Phylum_lump, node.degree, node_topological_role, module_key)
  edges <- cooc_edges %>%
    filter(stage == st, from %in% nodes$Name, to %in% nodes$Name) %>%
    select(from, to, interaction, value)
  graph_from_data_frame(edges, directed = FALSE, vertices = nodes)
}

# MIP edges between the MAGs of one stage (one edge per pair)
mip_stage_edges <- function(st) {
  mags <- intersect(mip_nodes$Name, cooc_genomes$Genome[cooc_genomes$stage == st])
  mip_pairs %>%
    filter(mip >= 5, a %in% mags, b %in% mags) %>%
    select(from = a, to = b, mip)
}

# MIP network of one stage, with modules and topological roles (Zi-Pi)
mip_network <- function(st) {
  nodes <- mip_nodes %>%
    filter(Name %in% cooc_genomes$Genome[cooc_genomes$stage == st])
  graph <- graph_from_data_frame(mip_stage_edges(st), directed = FALSE, vertices = nodes)
  
  node_par <- net_par(graph, mode = 'all')$v_index
  
  nodes_zipi <- module_detect(graph, method = 'cluster_fast_greedy') %>%
    zp_analyse() %>%
    MetaNet::get_v() %>%
    mutate(module = paste0('Module_', module),
           # MetaNet returns role numbers instead of names if a MAG has no role
           roles = if (is.numeric(roles)) {
             c('Peripherals', 'Network hubs', 'Module hubs', 'Connectors')[roles]
           } else {
             as.character(roles)
           }) %>%
    left_join(node_par)
  
  graph_from_data_frame(mip_stage_edges(st), directed = FALSE, vertices = nodes_zipi)
}

# Node and edge coordinates of a MIP network
mip_node_table <- function(graph, st) {
  coords <- layout_on_sphere(graph)
  igraph::as_data_frame(graph, what = 'vertices') %>%
    mutate(x = coords[, 1], y = coords[, 2], stage = st) %>%
    filter(!is.na(roles))
}

mip_edge_table <- function(graph, st) {
  coords <- layout_on_sphere(graph)
  ends <- ends(graph, E(graph), names = FALSE)
  tibble(x = coords[ends[, 1], 1], y = coords[ends[, 1], 2],
         xend = coords[ends[, 2], 1], yend = coords[ends[, 2], 2],
         stage = st)
}

# Hub exchange panel of one stage
hub_panel <- function(st) {
  hub_plot_table %>%
    filter(stage == st) %>%
    ggplot(aes(x = partner_phylum, y = compound_name, fill = role)) +
    geom_tile(colour = 'white', linewidth = 0.3) +
    scale_fill_manual(values = exchange_cols, limits = names(exchange_cols), name = 'Hub') +
    facet_grid2(rows = vars(group), cols = vars(hub_label),
                scales = 'free', space = 'free', switch = 'y') +
    labs(title = st) +
    theme_hub
}

# Topological properties of one co-occurrence network (Table S1)
network_topology <- function(st) {
  nodes <- cooc_nodes_all %>% filter(stage == st)
  edges <- cooc_edges %>% filter(stage == st) %>% select(from, to)
  graph <- graph_from_data_frame(edges, directed = FALSE, vertices = select(nodes, Name))
  
  N <- vcount(graph)
  L <- ecount(graph)
  k <- degree(graph)
  module_size <- table(nodes$`No. module`)
  comp_size <- components(graph)$csize
  
  # Shortest path lengths and number of shortest paths between all nodes
  d <- distances(graph, weights = NA)
  pair_d <- d[upper.tri(d)]
  n_paths <- sapply(V(graph), function(s) all_shortest_paths(graph, from = s, weights = NA)$nrgeo)
  
  # Betweenness, stress (number of shortest paths through a node) and eigenvector centrality
  btw <- betweenness(graph, weights = NA)
  stress <- sapply(seq_len(N), function(v) {
    through <- is.finite(d) & outer(d[, v], d[v, ], '+') == d
    through[v, ] <- FALSE
    through[, v] <- FALSE
    diag(through) <- FALSE
    sum(outer(n_paths[, v], n_paths[v, ])[through]) / 2
  })
  names(stress) <- names(k)
  eig <- eigen_centrality(graph, weights = NA)$vector
  eig <- eig / sqrt(sum(eig^2))
  
  # Degree distribution for the power-law fit
  k_dist <- table(k[k > 0])
  
  num <- function(x) as.character(round(x, 3))
  top <- function(x) paste(names(x)[x > max(x) - 1e-9], collapse = ', ')
  
  tribble(
    ~Property,                                          ~value,
    'Total nodes',                                      num(N),
    'Total links',                                      num(L),
    'Node/edge ratio',                                  num(N / L),
    'Number of modules',                                num(length(module_size)),
    'Maximum number of nodes in a module',              num(max(module_size)),
    'Average number of nodes within a module',          num(mean(module_size)),
    'Modularity',                                       num(modularity(graph, as.integer(factor(nodes$`No. module`)))),
    'R square of power-law',                            num(cor(log(as.numeric(names(k_dist))), log(as.numeric(k_dist)))^2),
    'Average degree (avgK)',                            num(mean(k)),
    'Average clustering coefficient (avgCC)',           num(transitivity(graph, type = 'localaverage', isolates = 'zero')),
    'Average path distance (GD)',                       num(mean(pair_d[is.finite(pair_d)])),
    'Geodesic efficiency (E)',                          num(mean(1 / pair_d)),
    'Harmonic geodesic distance (HD)',                  num(1 / mean(1 / pair_d)),
    'Maximal degree',                                   num(max(k)),
    'Nodes with max degree',                            top(k),
    'Centralization of degree (CD)',                    num(sum(max(k) - k) / ((N - 1) * (N - 2))),
    'Maximal betweenness',                              num(max(btw)),
    'Nodes with max betweenness',                       top(btw),
    'Centralization of betweenness (CB)',               num(2 * sum(max(btw) - btw) / ((N - 1)^2 * (N - 2))),
    'Maximal stress centrality',                        num(max(stress)),
    'Nodes with max stress centrality',                 top(stress),
    'Centralization of stress centrality (CS)',         num(2 * sum(max(stress) - stress) / ((N - 1)^2 * (N - 2))),
    'Maximal eigenvector centrality',                   num(max(eig)),
    'Nodes with max eigenvector centrality',            top(eig),
    'Centralization of eigenvector centrality (CE)',    num(mean(max(eig) - eig)),
    'Density (D)',                                      num(edge_density(graph)),
    'Transitivity (Trans)',                             num(transitivity(graph)),
    'Connectedness (Con)',                              num(mean(is.finite(pair_d))),
    'Efficiency',                                       num(1 - sum(2 * L - sum(comp_size - 1)) / sum((comp_size - 1)^2))
  ) %>%
    rename(!!st := value)
}


# 2. Data Reformatting ----------------------------------------------------

## MAG names and taxonomy --------------------------------------------------

# Import MAG taxonomy; the 12 largest phyla keep their name and the rest become "Other"
mag_taxonomy <- bind_rows(
  read_gtdb(paste0(input_mag, 'gtdbtk.bac120.decorated.tree-taxonomy')),
  read_gtdb(paste0(input_mag, 'gtdbtk.ar53.decorated.tree-taxonomy'))
) %>%
  mutate(Genome = clean_id(bin),
         Phylum_lump = as.character(fct_lump_n(Phylum, n = 12))) %>%
  distinct(Genome, .keep_all = TRUE)

# Import network names (ID = name used in the networks and text, e.g. bin503)
bin_code <- read_csv(paste0(input_mag, 'mag_network_names_updated.csv'), show_col_types = FALSE) %>%
  select(ID, Genome)

# Convert genome names to network IDs (keeps the genome name if there is no ID)
to_id <- function(x) coalesce(bin_code$ID[match(x, bin_code$Genome)], x)

# Phylum colors
phyla <- sort(unique(mag_taxonomy$Phylum_lump[mag_taxonomy$Genome %in% bin_code$Genome]))
phyla_colors <- set_names(get_palette('Paired', length(phyla)), phyla)

## Co-occurrence networks --------------------------------------------------

cooc_nodes_all <- bind_rows(
  read_nodes('Bare_node_attribute.txt', 'Bare'),
  read_nodes('Crust_node_attribute.txt', 'Biocrust'),
  read_nodes('Moss_node_attribute.txt', 'Moss')
)

cooc_edges <- bind_rows(
  read_edges('Bare_edge_attribute.txt', 'Bare'),
  read_edges('Crust_edge_attribute.txt', 'Biocrust'),
  read_edges('Moss_edge_attribute.txt', 'Moss')
)

# Genomes in each stage's network
cooc_genomes <- cooc_nodes_all %>%
  inner_join(bin_code, by = c('Name' = 'ID')) %>%
  distinct(stage, Genome)

# Add taxonomy, modules and topological roles
cooc_nodes <- cooc_nodes_all %>%
  inner_join(bin_code, by = c('Name' = 'ID')) %>%
  distinct(stage, Name, .keep_all = TRUE) %>%
  left_join(select(mag_taxonomy, Genome, Phylum_lump), by = 'Genome') %>%
  mutate(module_key = paste(stage, `No. module`),
         node_topological_role = case_when(Zi <= 2.5 & Pi <= 0.62 ~ 'Peripherals',
                                           Zi <= 2.5 & Pi > 0.62 ~ 'Connectors',
                                           Zi > 2.5 & Pi <= 0.62 ~ 'Module hubs',
                                           Zi > 2.5 & Pi > 0.62 ~ 'Network hubs')) %>%
  add_count(module_key, name = 'nodes_per_module')

## SMETANA results ---------------------------------------------------------

# Global mode: MIP and MRO per MAG pair (for pairs run in both directions, keep the highest MIP)
mip_pairs <- read_tsv(paste0(input_mag, 'smetana_pairwise_summary.tsv'), show_col_types = FALSE) %>%
  mutate(comparison = str_remove(comparison, '_results.*\\.tsv$'),
         MAG_1 = clean_id(str_c(word(comparison, 1, sep = '_'), '_', word(comparison, 2, sep = '_'))),
         MAG_2 = clean_id(str_c(word(comparison, 3, sep = '_'), '_', word(comparison, 4, sep = '_'))),
         mip = as.numeric(mip),
         mro = as.numeric(mro)) %>%
  arrange(desc(mip)) %>%
  mutate(a = pmin(MAG_1, MAG_2),
         b = pmax(MAG_1, MAG_2)) %>%
  distinct(a, b, .keep_all = TRUE)

# Detailed mode: predicted exchanges between a donor and a receiver
exchanges <- read_tsv(paste0(input_mag, 'smetana_pairwise_detailed_summary.tsv'), show_col_types = FALSE) %>%
  mutate(receiver = clean_id(receiver),
         donor = clean_id(donor),
         smetana = as.numeric(smetana))

# MAGs with MIP >= 5 and predicted exchanges
mip_nodes <- mip_pairs %>%
  filter(mip >= 5) %>%
  { tibble(Name = unique(c(.$MAG_1, .$MAG_2))) } %>%
  filter(Name %in% c(exchanges$donor, exchanges$receiver)) %>%
  inner_join(select(mag_taxonomy, Name = Genome, Domain:Species), by = 'Name')

## Compound names and classes ----------------------------------------------

# BiGG names, without the molecular formulas appended to some of them
bigg_names <- read_tsv(paste0(input_mag, 'bigg_metabolites.tsv'), show_col_types = FALSE) %>%
  distinct(universal_bigg_id, .keep_all = TRUE) %>%
  transmute(compound_id = universal_bigg_id,
            compound_name = name %>%
              str_remove('\\s+C\\d*H\\d+[A-Za-z0-9]*$') %>%
              str_replace('^([LD]) ', '\\1-'))

# Compound classes shown in Figure 5 (BiGG IDs; each compound is in one class only)
compound_classes <- list(
  `nitrogen\nmetabolites` = c('no3', 'no2', 'n2', 'nh3', 'n2o', 'nh4', 'no', 'ham', 'urea', 'alltn',
                              'allphn', 'cynt', 'ptrc', 'spmd', '15dap', 'agm'),
  `sulfur\nmetabolites` = c('so4', 'aps', 'paps', 'so3', 'h2s', 'tsul', 's', 'acser', 'cys__L',
                            'met__L', 'hcys__L', 'gthrd', 'ch4s', 'taur', 'isetac', 'sulfac',
                            'mso3', 'dmsp', 'dms'),
  `amino\nacids` = c('arg__L', 'his__L', 'lys__L', 'asp__L', 'glu__L', 'ser__L', 'thr__L', 'asn__L',
                     'gln__L', 'selcys', 'gly', 'pro__L', 'ala__L', 'val__L', 'ile__L', 'leu__L',
                     'phe__L', 'tyr__L', 'trp__L', 'orn', 'orn__L', 'hom__L', 'argp', 'asp__D',
                     'citr__L', 'ala__D'),
  sugars = c('rib__D', 'cellb', 'glc__D', 'fru', 'inost', 'man1p', 'lcts', 'f6p', 'abt__L', '6pgc',
             'glcn', 'g6p_B', 'dha', 'mnl1p')
) %>%
  enframe(name = 'group', value = 'compound_id') %>%
  unnest(compound_id) %>%
  mutate(group = fct_inorder(group))

exchanges <- exchanges %>%
  mutate(compound_id = str_remove_all(compound, '^M_|_e$')) %>%
  left_join(compound_classes, by = 'compound_id') %>%
  left_join(bigg_names, by = 'compound_id') %>%
  mutate(compound_name = coalesce(compound_name, compound_id))


# 3. Co-occurrence networks (Figure S5) -----------------------------------

cooc_bare <- cooc_network('Bare')
cooc_crust <- cooc_network('Biocrust')
cooc_moss <- cooc_network('Moss')

# Network layout 
set.seed(2026)
cooc_layout <- bind_rows(
  ggnetwork(cooc_bare) %>% mutate(stage = 'Bare'),
  ggnetwork(cooc_crust) %>% mutate(stage = 'Biocrust'),
  ggnetwork(cooc_moss) %>% mutate(stage = 'Moss')
) %>%
  mutate(node_size = node.degree / max(node.degree) * .5)

# Shade modules with more than 10 MAGs
large_modules <- sort(unique(cooc_nodes$module_key[cooc_nodes$nodes_per_module > 10]))
module_colors <- set_names(rep('transparent', n_distinct(cooc_nodes$module_key)),
                           sort(unique(cooc_nodes$module_key)))
module_colors[large_modules] <- rep_len(get_palette('Dark2', 8), length(large_modules))

cooc_plot <- ggplot(cooc_layout, aes(x = x, y = y, xend = xend, yend = yend)) +
  facet_wrap(~stage) +
  ggforce::geom_mark_ellipse(aes(group = module_key, fill = module_key),
                             color = 'transparent', alpha = .1, show.legend = FALSE) +
  scale_fill_manual(values = module_colors) +
  # Connectors are highlighted with a red glow
  with_outer_glow(
    geom_nodes(data = . %>% filter(node_topological_role == 'Connectors'),
               aes(shape = node_topological_role, size = node_size)),
    colour = 'red', sigma = 5, expand = 7) +
  geom_edges(aes(color = interaction)) +
  scale_color_manual(values = edge_cols) +
  scale_size_continuous(range = c(.5, 2)) +
  ggnewscale::new_scale_fill() +
  geom_nodes(aes(fill = Phylum_lump, shape = node_topological_role, size = node_size)) +
  scale_fill_manual(values = phyla_colors) +
  scale_shape_manual(values = role_shapes) +
  labs(title = 'Co-occurrence networks') +
  theme_blank() +
  theme_net +
  theme(legend.position = 'none')

cooc_plot

# Legend 
cooc_legend <- cooc_layout %>%
  distinct(name, Phylum_lump, node_topological_role) %>%
  ggplot() +
  geom_point(aes(x = Phylum_lump, y = node_topological_role,
                 fill = Phylum_lump, shape = node_topological_role), size = 3) +
  geom_hline(aes(yintercept = 1, color = 'Negative')) +
  geom_hline(aes(yintercept = 2, color = 'Positive')) +
  scale_shape_manual(values = role_shapes, name = 'Topological role') +
  scale_fill_manual(values = phyla_colors, name = 'Phylum') +
  scale_color_manual(values = edge_cols, name = 'Correlation\n(co-occurrence network)') +
  guides(fill = guide_legend(override.aes = list(shape = 21), nrow = 4),
         shape = guide_legend(nrow = 4),
         color = guide_legend(nrow = 4)) +
  theme_blank() +
  theme_net +
  theme(legend.title.position = 'top')


# 4. Metabolic interaction potential networks (Figure 5a) -----------------

mip_bare <- mip_network('Bare')
mip_crust <- mip_network('Biocrust')
mip_moss <- mip_network('Moss')

mip_node_df <- bind_rows(
  mip_node_table(mip_bare, 'Bare'),
  mip_node_table(mip_crust, 'Biocrust'),
  mip_node_table(mip_moss, 'Moss')
) %>%
  mutate(node_size = Degree / max(Degree, na.rm = TRUE) * 0.5)

mip_edge_df <- bind_rows(
  mip_edge_table(mip_bare, 'Bare'),
  mip_edge_table(mip_crust, 'Biocrust'),
  mip_edge_table(mip_moss, 'Moss')
)

# Network hubs in each stage
hubs <- mip_node_df %>%
  filter(roles == 'Network hubs') %>%
  select(stage, hub = name, Phylum_hub = Phylum)

hubs %>% count(stage)

mip_plot <- ggplot() +
  geom_segment(data = mip_edge_df,
               aes(x = x, y = y, xend = xend, yend = yend),
               color = 'grey70', linewidth = 0.2, alpha = 0.6) +
  # Network hubs are highlighted with a red glow
  with_outer_glow(
    geom_point(data = mip_node_df %>% filter(roles == 'Network hubs'),
               aes(x = x, y = y, size = node_size), shape = 24),
    colour = 'red', sigma = 5, expand = 5) +
  geom_point(data = mip_node_df,
             aes(x = x, y = y, fill = Phylum, shape = roles, size = node_size)) +
  facet_wrap(~stage) +
  scale_shape_manual(values = role_shapes) +
  scale_fill_manual(values = phyla_colors) +
  scale_size_continuous(range = c(1, 3)) +
  labs(title = 'Metabolic interaction potential networks',
       x = NULL,
       y = NULL,
       fill = 'Phylum',
       shape = 'Topological role',
       tag = 'a') +
  guides(fill = guide_legend(override.aes = list(shape = 21, size = 4)),
         shape = guide_legend(direction = 'vertical'),
         size = 'none') +
  theme_void(base_size = 8, base_family = 'sans') +
  theme_net +
  tag_theme

mip_plot


# 5. Metabolites exchanged by the network hubs (Figure 5b-d) --------------
hub_exchanges <- exchanges %>%
  filter(smetana > 0.1 | group %in% c('nitrogen\nmetabolites', 'sulfur\nmetabolites')) %>%
  inner_join(select(mip_node_df, stage, donor = name, Phylum_donor = Phylum),
             by = 'donor', relationship = 'many-to-many') %>%
  inner_join(select(mip_node_df, stage, receiver = name, Phylum_receiver = Phylum),
             by = c('stage', 'receiver')) %>%
  mutate(donor_is_hub = paste(stage, donor) %in% paste(hubs$stage, hubs$hub),
         receiver_is_hub = paste(stage, receiver) %in% paste(hubs$stage, hubs$hub)) %>%
  filter(xor(donor_is_hub, receiver_is_hub)) %>%
  mutate(role = ifelse(receiver_is_hub, 'Receives', 'Donates'),
         hub = ifelse(receiver_is_hub, receiver, donor),
         Phylum_hub = ifelse(receiver_is_hub, Phylum_receiver, Phylum_donor),
         partner = ifelse(receiver_is_hub, donor, receiver),
         partner_phylum = ifelse(receiver_is_hub, Phylum_donor, Phylum_receiver))

# One tile per hub, partner phylum and compound ("Both" = the hub donates and receives it)
hub_plot_table <- hub_exchanges %>%
  filter(!is.na(group)) %>%
  mutate(hub_label = str_c(to_id(hub), '\n(', Phylum_hub, ')')) %>%
  group_by(stage, hub_label, partner_phylum, compound_name, group) %>%
  summarise(role = if (n_distinct(role) > 1) 'Both' else first(role), .groups = 'drop')

hub_bare <- hub_panel('Bare') + labs(tag = 'b') + tag_theme
hub_bare

hub_crust <- hub_panel('Biocrust') + labs(tag = 'c') + tag_theme + theme(legend.position = 'none')
hub_crust

hub_moss <- hub_panel('Moss') + labs(tag = 'd') + tag_theme + theme(legend.position = 'none')
hub_moss


# 6. Tables ---------------------------------------------------------------

## Table S1: topological properties of the co-occurrence networks
table_s1 <- network_topology('Bare') %>%
  left_join(network_topology('Biocrust'), by = 'Property') %>%
  left_join(network_topology('Moss'), by = 'Property')

print(table_s1, n = Inf)

write_csv(table_s1, paste0(tables_dir, 'Table_S1_cooccurrence_topology.csv'))

## Table S2: donor and receiver MAGs, MRO and MIP per stage

# Donor and receiver roles, from all exchanges between the linked MAGs (MIP >= 5) of each stage
mag_roles <- bind_rows(Bare = mip_stage_edges('Bare'),
                       Biocrust = mip_stage_edges('Biocrust'),
                       Moss = mip_stage_edges('Moss'), .id = 'stage') %>%
  inner_join(exchanges %>% mutate(from = pmin(donor, receiver), to = pmax(donor, receiver)),
             by = c('from', 'to'), relationship = 'many-to-many') %>%
  select(stage, donor, receiver) %>%
  pivot_longer(c(donor, receiver), names_to = 'role', values_to = 'name') %>%
  count(stage, name, role) %>%
  pivot_wider(names_from = role, values_from = n, values_fill = 0) %>%
  mutate(main_role = ifelse(receiver > donor, 'Receiver', 'Donor'))

# MRO and MIP of all MAG pairs in each co-occurrence network
pair_scores <- map_dfr(set_names(stage_levels), function(st) {
  mags <- cooc_genomes$Genome[cooc_genomes$stage == st]
  mip_pairs %>% filter(a %in% mags, b %in% mags)
}, .id = 'stage')

# Kruskal-Wallis test across stages (scores averaged per MAG, because pairs that share a MAG are not independent)
mag_scores <- pair_scores %>%
  pivot_longer(c(a, b), values_to = 'MAG') %>%
  group_by(stage, MAG) %>%
  summarise(mro = mean(mro, na.rm = TRUE),
            mip = mean(mip, na.rm = TRUE), .groups = 'drop')

table_s2 <- mag_roles %>%
  group_by(stage) %>%
  summarise(`Donor MAGs` = sum(main_role == 'Donor'),
            `Receiver MAGs` = sum(main_role == 'Receiver')) %>%
  mutate(`Donor:receiver ratio` = `Donor MAGs` / `Receiver MAGs`) %>%
  left_join(pair_scores %>%
              group_by(stage) %>%
              summarise(`Mean MRO` = mean(mro, na.rm = TRUE),
                        `Mean MIP` = mean(mip, na.rm = TRUE)),
            by = 'stage') %>%
  add_row(stage = 'Overall (Kruskal-Wallis p)',
          `Mean MRO` = kruskal.test(mro ~ stage, data = mag_scores)$p.value,
          `Mean MIP` = kruskal.test(mip ~ stage, data = mag_scores)$p.value) %>%
  mutate(across(where(is.double), ~ round(.x, 3)))

table_s2

write_csv(table_s2, paste0(tables_dir, 'Table_S2_donor_receiver_MRO_MIP.csv'), na = '')

## Data S2: roles of all MAGs in the MIP networks, and exchanges of the network hubs
data_s2 <- list(
  MAG_roles = mip_node_df %>%
    left_join(mag_roles, by = c('stage', 'name')) %>%
    mutate(across(c(donor, receiver), ~ replace_na(.x, 0))) %>%
    transmute(Stage = stage, MAG = to_id(name), Genome = name,
              Domain, Phylum, Class, Order, Family, Genus, Species,
              `Topological role` = roles, Module = module, Zi, Pi, Degree,
              Donations = donor, Receipts = receiver, `Main role` = main_role) %>%
    arrange(Stage, `Topological role` != 'Network hubs', desc(Degree)),
  Hub_exchanges = hub_exchanges %>%
    transmute(Stage = stage, Hub = to_id(hub), `Hub phylum` = Phylum_hub, `Hub role` = role,
              Partner = to_id(partner), `Partner phylum` = partner_phylum,
              Compound = compound_name, `BiGG ID` = compound_id,
              Class = coalesce(str_replace(as.character(group), '\n', ' '), 'other'),
              `SMETANA score` = smetana) %>%
    arrange(Stage, Hub, `Hub role`, Class, Compound)
)

writexl::write_xlsx(data_s2, paste0(tables_dir, 'Data_S2_MIP_networks.xlsx'))


# 7. Figure 5 -------------------------------------------------------------

# Row 1: a (MIP networks)
# Row 2: b (Bare) | d (Moss)
# Row 3: c (Biocrust)
design <- "
AAAAAAAAA
BBBBDDDDD
CCCCCCCCC
"

n_compounds <- hub_plot_table %>%
  distinct(stage, compound_name) %>%
  count(stage) %>%
  deframe()

fig5 <- mip_plot + free(hub_bare) + free(hub_crust) + free(hub_moss) +
  plot_layout(design = design,
              heights = c(28,
                          max(n_compounds[c('Bare', 'Moss')], na.rm = TRUE) + 12,
                          n_compounds[['Biocrust']] + 12))

# Display the combined plot
print(fig5)

ggsave(paste0(figures_dir, 'Fig5.pdf'), fig5, width = 180, height = 280, units = 'mm', device = cairo_pdf, bg = 'white')
ggsave(paste0(figures_dir, 'Fig5.tiff'), fig5, width = 180, height = 280, units = 'mm', dpi = 600, compression = 'lzw', bg = 'white')


# 8. Figure S5 ------------------------------------------------------------

figS5 <- plot_grid(cooc_plot, get_leg(cooc_legend), ncol = 1, rel_heights = c(1, 0.3))

# Display the combined plot
print(figS5)

ggsave(paste0(figures_dir, 'SupFigS5_MAGNetwork.pdf'), figS5, width = 180, height = 120, units = 'mm', device = cairo_pdf, bg = 'white')
ggsave(paste0(figures_dir, 'SupFigS5_MAGNetwork.tiff'), figS5, width = 180, height = 120, units = 'mm', dpi = 600, compression = 'lzw', bg = 'white')