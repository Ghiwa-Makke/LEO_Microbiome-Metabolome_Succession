##### LEO paper - Advanced Science (Wiley)
##### LEO - surface samples - MAG functional potential - KEGG pathway definitions
##### Builds the pathway definitions from KEGG and scores every MAG against its DRAM annotations
##### Run this before Fig3_Fig4.R


# 1. Setup ----------------------------------------------------------------

# Load Libraries --
suppressPackageStartupMessages({
  library(tidyverse)
})

## Directories -------------------------------------------------------------

data_dir <- 'Microbial_input/Metagenomic_data/'     # DRAM annotations; the MAG tables for Fig3_Fig4.R are saved here
cache_dir <- 'Microbial_input/kegg_cache/'          # KEGG downloads (delete the folder to update them)
tables_dir <- 'Outputs/output_tables_final/'

dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)

## Functions: KEGG download ------------------------------------------------

# Download one KEGG page (saved in the cache folder and reused)
kegg_fetch <- function(path, expect) {
  cache_file <- paste0(cache_dir, gsub("[^A-Za-z0-9._+-]", "_", path), ".txt")
  if (file.exists(cache_file)) {
    cached <- readLines(cache_file, warn = FALSE)
    if (any(grepl(expect, cached))) return(cached)
  }
  for (i in 1:3) {
    txt <- tryCatch(readLines(paste0("https://rest.kegg.jp/", path), warn = FALSE),
                    error = function(e) NULL)
    if (any(grepl(expect, txt))) {
      writeLines(txt, cache_file)
      Sys.sleep(0.35)
      return(txt)
    }
    Sys.sleep(2 * i)
  }
  stop("KEGG request failed: ", path, call. = FALSE)
}

# Download KEGG entries (10 per request, the KEGG limit)
kegg_get <- function(ids) {
  split(ids, ceiling(seq_along(ids) / 10)) %>%
    map(~ kegg_fetch(paste0("get/", paste(.x, collapse = "+")), expect = "^ENTRY")) %>%
    unlist(use.names = FALSE)
}

# KEGG flat file -> list of records (field name -> text)
parse_kegg_flat <- function(lines) {
  stops <- which(trimws(lines) == "///")
  starts <- c(1L, head(stops, -1L) + 1L)
  map2(starts, stops, function(a, b) {
    rec <- lines[a:(b - 1L)]
    rec <- rec[nzchar(trimws(rec))]
    is_new <- !grepl("^[[:space:]]", rec)
    field <- sub("^([^[:space:]]+).*$", "\\1", rec[is_new])[cumsum(is_new)]
    value <- trimws(ifelse(is_new, sub("^[^[:space:]]+[[:space:]]*", "", rec), rec))
    split(value, field)
  })
}

## Functions: KO expressions -----------------------------------------------

# KEGG syntax: ' ' and '+' = AND, ',' = OR, '-' = optional component,
# '--' = step with no known KO, '(...)' = group. A space outside parentheses separates steps.

# Split at spaces outside parentheses
split_top <- function(expr) {
  ch <- strsplit(expr, "")[[1]]
  depth <- cumsum(ch == "(") - cumsum(ch == ")")
  ch[ch == " " & depth == 0] <- "\n"
  strsplit(paste(ch, collapse = ""), "\n", fixed = TRUE)[[1]]
}

# Remove optional components: "-K00374" and "-(K1+K2)" ("--" is kept)
strip_optional <- function(d) {
  ch <- strsplit(d, "")[[1]]
  n <- length(ch)
  out <- character(0)
  i <- 1L
  while (i <= n) {
    if (ch[i] == "-" && i < n && ch[i + 1L] == "-") {
      out <- c(out, "--")
      i <- i + 2L
    } else if (ch[i] == "-") {
      j <- i + 1L
      if (j <= n && ch[j] == "(") {
        depth <- 0L
        repeat {
          if (ch[j] == "(") depth <- depth + 1L
          if (ch[j] == ")") depth <- depth - 1L
          if (depth == 0L || j == n) break
          j <- j + 1L
        }
        i <- j + 1L
      } else {
        while (j <= n && grepl("[A-Za-z0-9]", ch[j])) j <- j + 1L
        i <- j
      }
    } else {
      out <- c(out, ch[i])
      i <- i + 1L
    }
  }
  x <- paste(out, collapse = "")
  # Tidy operators left behind by a removed component
  for (k in 1:3) {
    x <- gsub("[+,]+(?=[) ]|$)", "", x, perl = TRUE)
    x <- gsub("(?<=[( ]|^)[+,]+", "", x, perl = TRUE)
    x <- gsub("\\(\\s*\\)", "", x)
  }
  str_squish(x)
}

# Module definition -> reaction steps (steps with no known KO are dropped)
split_steps <- function(definition) {
  s <- str_trim(split_top(strip_optional(definition)))
  s[str_detect(s, "K\\d{5}")]
}

# All KO numbers in a set of expressions
kos_in <- function(x) unique(unlist(str_extract_all(x[!is.na(x)], "K\\d{5}")))

# Evaluate KO expressions for all MAGs at once, e.g. "K1+K2,K3" -> (K1 & K2) | K3
# (returns a MAG x expression matrix; NA for empty expressions)
eval_exprs <- function(exprs, ids) {
  res <- vapply(exprs, function(e) {
    if (is.na(e)) return(rep(NA, nrow(ko_mat)))
    r_expr <- strip_optional(e) %>%
      str_replace_all("--", "FALSE") %>%
      str_replace_all("\\b(?!K)[A-Z]\\d{5}\\b", "FALSE") %>%     # references to other modules
      str_replace_all(c("[+ ]" = "&", "," = "|"))
    eval(parse(text = r_expr), envir = as.data.frame(ko_mat))
  }, logical(nrow(ko_mat)))
  matrix(res, nrow = nrow(ko_mat), dimnames = list(rownames(ko_mat), ids))
}

# Replace KO numbers with gene names
to_symbols <- function(def) {
  kos <- intersect(kos_in(def), names(ko_sym))
  if (length(kos) == 0) return(def)
  str_replace_all(def, ko_sym[kos])
}


# 2. Pathway definitions --------------------------------------------------

## Pathways without a KEGG module -----------------------------------------
# One row per reaction step: ' ' and '+' = AND, ',' = OR

custom_defs <- tribble(
  ~pathway_id, ~Category_2, ~Category_1, ~step, ~Definition,
  
  # Nitrogen
  "NIF", "Nitrogen metabolism", "Nitrogen fixation (nifHDKEN)", 1, "K02588",
  "NIF", "Nitrogen metabolism", "Nitrogen fixation (nifHDKEN)", 2, "K02586",
  "NIF", "Nitrogen metabolism", "Nitrogen fixation (nifHDKEN)", 3, "K02591",
  "NIF", "Nitrogen metabolism", "Nitrogen fixation (nifHDKEN)", 4, "K02587",
  "NIF", "Nitrogen metabolism", "Nitrogen fixation (nifHDKEN)", 5, "K02592",
  "UREA", "Nitrogen metabolism", "Urea hydrolysis", 1, "K01428,K01427",
  "UREA", "Nitrogen metabolism", "Urea hydrolysis", 2, "K01429+K01430,K14048,K01427",
  "UREA", "Nitrogen metabolism", "Urea hydrolysis", 3, "K03187,K03188,K03189,K03190",
  
  # Substrate stabilization
  "EPSWZ", "Substrate stabilization", "EPS export (Wza-Wzc)", 1, "K01991",
  "EPSWZ", "Substrate stabilization", "EPS export (Wza-Wzc)", 2, "K16554,K16692",
  "EPSWZ", "Substrate stabilization", "EPS export (Wza-Wzc)", 3, "K25307",
  "KPS", "Substrate stabilization", "Capsule export (KpsMT)", 1, "K09688",
  "KPS", "Substrate stabilization", "Capsule export (KpsMT)", 2, "K09689",
  "BCS", "Substrate stabilization", "Cellulose synthesis", 1, "K00694",
  "BCS", "Substrate stabilization", "Cellulose synthesis", 2, "K20541",
  "BCS", "Substrate stabilization", "Cellulose synthesis", 3, "K20543",
  "ALG", "Substrate stabilization", "Alginate synthesis", 1, "K19292",
  "ALG", "Substrate stabilization", "Alginate synthesis", 2, "K19293",
  "ALG", "Substrate stabilization", "Alginate synthesis", 3, "K16081",
  "CSG", "Substrate stabilization", "Curli", 1, "K06214",
  "CSG", "Substrate stabilization", "Curli", 2, "K04334,K04335",
  "T4P", "Substrate stabilization", "Type IV pili", 1, "K02650,K02651,K23255",
  "T4P", "Substrate stabilization", "Type IV pili", 2, "K02652",
  "T4P", "Substrate stabilization", "Type IV pili", 3, "K02653",
  "T4P", "Substrate stabilization", "Type IV pili", 4, "K02669,K02670",
  
  # Phosphorus
  "ALKP", "Phosphorus metabolism", "Alkaline phosphatase", 1, "K01077,K01113,K07093",
  "CPL", "Phosphorus metabolism", "C-P lyase (phnGHIJKLM)", 1, "K06166",
  "CPL", "Phosphorus metabolism", "C-P lyase (phnGHIJKLM)", 2, "K06165",
  "CPL", "Phosphorus metabolism", "C-P lyase (phnGHIJKLM)", 3, "K06164",
  "CPL", "Phosphorus metabolism", "C-P lyase (phnGHIJKLM)", 4, "K06163",
  "CPL", "Phosphorus metabolism", "C-P lyase (phnGHIJKLM)", 5, "K05780",
  "CPL", "Phosphorus metabolism", "C-P lyase (phnGHIJKLM)", 6, "K05781",
  "CPL", "Phosphorus metabolism", "C-P lyase (phnGHIJKLM)", 7, "K06162",
  "PPK", "Phosphorus metabolism", "Polyphosphate cycling", 1, "K00937,K22468",
  "PPK", "Phosphorus metabolism", "Polyphosphate cycling", 2, "K01524"
)

## Rules -------------------------------------------------------------------
# key           = enzymes a MAG must have (NA = none)
# min_frac      = fraction of steps required
# exclude_if    = enzymes that rule the MAG out (NA = none)
# heatmap_label = pathway name used by Fig3_Fig4.R (NA = not in Figure 4)
# Pathways not listed here need all steps if they have 3 or fewer, otherwise half

# Methanotroph markers (mmoX, mxaF, xoxF): KEGG cannot tell amoABC from pmoABC,
# so MAGs with these genes are not counted as ammonia oxidizers
methanotroph <- "K16157,K14028,K23995"

pathway_rules <- tribble(
  ~pathway_id, ~key, ~min_frac, ~exclude_if, ~heatmap_label,
  
  # Nitrogen cycling
  "NIF", "K02588+K02586+K02591", 4/5, NA, "Nitrogen fixation",
  "M00528", "K10944+K10945+K10946", 1/2, methanotroph, "Ammonia oxidation",      # archaea lack hao
  "M00804", "K10944+K10945+K10946 K10535 K00370+K00371", 1, methanotroph, "Comammox",
  "M00529", "K00368,K15864", 3/4, NA, "Denitrification",                         # nirK or nirS
  "M00530", "K00362+K00363,K03385+K15876", 1, NA, "DNRA",                        # nirBD or nrfAH
  "M00973", "K20932+K20933+K20934", 1, NA, "Anammox",                            # hzsABC
  "M00531", NA, 1, NA, "Nitrate assimilation",
  "UREA", "K01428,K01427", 2/3, NA, "Urea hydrolysis",                           # ureC or URE
  
  # Substrate stabilization
  "EPSWZ", "K01991+(K16554,K16692)", 2/3, NA, "EPS export (Wza-Wzc)",
  "KPS", "K09688+K09689", 1, NA, "Capsule export (Kps)",
  "BCS", "K00694+K20541", 2/3, NA, "Cellulose synthesis",
  "ALG", NA, 1, NA, "Alginate synthesis",
  "CSG", NA, 1, NA, "Curli",
  "T4P", "(K02650,K02651,K23255)+K02652", 3/4, NA, "Type IV pili",
  
  # Phosphorus (ordination only)
  "CPL", "K06163", 5/7, NA, NA,                                                  # phnJ
  "PPK", "K00937,K22468", 1/2, NA, NA
)


# 3. KEGG data ------------------------------------------------------------

# KO names
ko_dict <- tibble(line = kegg_fetch("list/ko", expect = "^K[0-9]{5}")) %>%
  separate(line, into = c("ko", "desc"), sep = "\t", extra = "merge", fill = "right") %>%
  filter(!is.na(desc)) %>%
  mutate(ko = str_remove(ko, "^ko:"),
         symbol = if_else(str_detect(desc, ";"), str_trim(str_extract(desc, "^[^,;]+")), ko),
         enzyme = str_trim(str_remove(desc, "^[^;]+;")))

ko_sym <- deframe(select(ko_dict, ko, symbol))

# KEGG modules for carbon fixation, nitrogen and sulfur metabolism
module_ids <- unique(na.omit(str_extract(kegg_fetch("list/module", expect = "^M[0-9]{5}"), "M\\d{5}")))

kegg_modules <- parse_kegg_flat(kegg_get(module_ids)) %>%
  map_dfr(function(r) {
    class <- str_trim(str_split(str_squish(paste(r$CLASS, collapse = " ")), ";")[[1]])
    tibble(pathway_id = str_extract(paste(r$ENTRY, collapse = " "), "M\\d{5}"),
           module_name = str_squish(paste(r$NAME, collapse = " ")),
           class_A = class[1],
           Category_2 = class[3],
           definition = str_squish(paste(r$DEFINITION, collapse = " ")))
  }) %>%
  filter(class_A == "Pathway modules",
         Category_2 %in% c("Carbon fixation", "Nitrogen metabolism", "Sulfur metabolism"),
         # M00175 is replaced by NIF, M01069 repeats other nitrogen modules, M00579 produces acetate
         !pathway_id %in% c("M00175", "M01069", "M00579")) %>%
  mutate(Category_1 = str_trim(str_remove(module_name, ",\\s*[^,]*=>.*$")),
         Definition = map(definition, split_steps)) %>%
  select(pathway_id, Category_2, Category_1, Definition) %>%
  unnest_longer(Definition, indices_to = "step")

# One row per reaction step, with the rules
steps_table <- bind_rows(kegg_modules, custom_defs) %>%
  group_by(pathway_id) %>%
  mutate(n_steps = n()) %>%
  ungroup() %>%
  left_join(pathway_rules, by = "pathway_id") %>%
  mutate(min_frac = coalesce(min_frac, ifelse(n_steps <= 3, 1, 0.5)),
         Module_id = sprintf("%s_%03d", pathway_id, step),
         gene_names = map_chr(Definition, to_symbols)) %>%
  arrange(Category_2, Category_1, Module_id)

# Check: every rule matches a pathway, and the KO numbers typed above have the expected names
stopifnot(all(pathway_rules$pathway_id %in% steps_table$pathway_id))

tibble(ko = kos_in(c(custom_defs$Definition, pathway_rules$key, pathway_rules$exclude_if))) %>%
  left_join(ko_dict, by = "ko") %>%
  select(ko, symbol, enzyme) %>%
  print(n = Inf)

write_csv(steps_table %>% select(pathway_id, Category_2, Category_1, Module_id, Definition, gene_names),
          paste0(data_dir, 'definitions_auto.csv'))

# One row per pathway (supplementary table)
pathway_table <- steps_table %>%
  group_by(Category_2, Category_1, pathway_id, n_steps, min_frac, key, exclude_if) %>%
  summarise(steps = paste(gene_names, collapse = " ; "), .groups = "drop") %>%
  mutate(steps_required = ceiling(min_frac * n_steps - 1e-9),
         key_genes = str_replace_all(map_chr(key, to_symbols), ",", " or "),
         exclude_genes = str_replace_all(map_chr(exclude_if, to_symbols), ",", " or ")) %>%
  select(Category = Category_2, Pathway = Category_1, ID = pathway_id, `Steps (genes)` = steps,
         `Number of steps` = n_steps, `Steps required` = steps_required,
         `Required genes` = key_genes, `Excluded if present` = exclude_genes)

write_csv(pathway_table, paste0(tables_dir, 'TableS_pathway_definitions.csv'), na = '')


# 4. Score MAGs -----------------------------------------------------------

# Import DRAM annotations
annotations <- read_tsv(paste0(data_dir, 'annotations_merged.tsv'), show_col_types = FALSE)
bin_col <- intersect(c("fasta", "bin", "Bin", "genome", "Genome"), names(annotations))[1]
ko_col <- intersect(c("ko_id", "kegg_id", "kegg_hit", "ko", "KO"), names(annotations))[1]

mag_ko <- annotations %>%
  transmute(bin = .data[[bin_col]],
            ko = str_extract_all(.data[[ko_col]], "K\\d{5}")) %>%
  unnest(ko) %>%
  distinct()

# MAG x KO matrix (TRUE = annotated)
all_ko <- kos_in(c(steps_table$Definition, steps_table$key, steps_table$exclude_if))
bins <- sort(unique(annotations[[bin_col]]))
ko_mat <- sapply(all_ko, function(k) bins %in% mag_ko$bin[mag_ko$ko == k])
rownames(ko_mat) <- bins

## Presence of each step ---------------------------------------------------

step_presence <- eval_exprs(steps_table$Definition, steps_table$Module_id) %>%
  as_tibble(rownames = "bin") %>%
  pivot_longer(-bin, names_to = "Module_id", values_to = "present")

write_csv(step_presence, paste0(data_dir, 'presence_by_bin_auto.csv'))

## Presence of each pathway ------------------------------------------------

rules <- steps_table %>%
  distinct(pathway_id, Category_1, Category_2, min_frac, key, exclude_if, heatmap_label)

key_ok <- eval_exprs(rules$key, rules$pathway_id) %>%
  as_tibble(rownames = "bin") %>%
  pivot_longer(-bin, names_to = "pathway_id", values_to = "key_ok")

excluded <- eval_exprs(rules$exclude_if, rules$pathway_id) %>%
  as_tibble(rownames = "bin") %>%
  pivot_longer(-bin, names_to = "pathway_id", values_to = "excluded")

# A pathway is present if the MAG has enough steps, the key enzymes and no excluded gene
pathway_presence <- step_presence %>%
  left_join(select(steps_table, Module_id, pathway_id), by = "Module_id") %>%
  group_by(bin, pathway_id) %>%
  summarise(rx_total = n(), rx_present = sum(present), .groups = "drop") %>%
  left_join(key_ok, by = c("bin", "pathway_id")) %>%
  left_join(excluded, by = c("bin", "pathway_id")) %>%
  left_join(rules, by = "pathway_id") %>%
  mutate(key_ok = coalesce(key_ok, TRUE),
         excluded = coalesce(excluded, FALSE),
         pathway_present = rx_present / rx_total >= min_frac - 1e-9 & key_ok & !excluded) %>%
  select(bin, pathway_id, Category_1, Category_2, heatmap_label,
         rx_present, rx_total, key_ok, excluded, pathway_present)

write_csv(pathway_presence, paste0(data_dir, 'presence_by_bin_auto_completeness.csv'), na = '')

# Check: number of MAGs with each Figure 4 pathway
pathway_presence %>%
  filter(!is.na(heatmap_label)) %>%
  group_by(Category_2, heatmap_label) %>%
  summarise(n_MAGs = sum(pathway_present), .groups = "drop") %>%
  print(n = Inf)