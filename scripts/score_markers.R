library(tidyverse)
library(magrittr)


genome_tb <-
  read_csv("metadata/genome_machine.csv", show_col_types = FALSE) %>%
  filter(set != "none") %>%
  mutate(across(everything(), ~ replace_na(as.character(.x), "")),
         stem = str_remove(basename(proteinpath), "\\.proteins\\.fasta$"))

ipr_path  <- set_names(str_c(genome_tb$proteinpath, ".tsv"), genome_tb$stem)
hmm_path  <- set_names(str_c("rquA/hmm/", genome_tb$stem, ".tbl"), genome_tb$stem)
egg_path  <- set_names(str_c("eggnog/", genome_tb$eggnogid, ".emapper.annotations"),
                       genome_tb$stem)


mito_path <- set_names(if_else(genome_tb$mitogff == "", NA_character_,
                               str_c("mito/gff/", genome_tb$mitogff)),
                       genome_tb$stem)
label_of  <- set_names(genome_tb$label, genome_tb$stem)
set_of    <- set_names(genome_tb$set, genome_tb$stem)
genome_id <- genome_tb$stem

defs_tb <-
  read_csv("metadata/marker_definitions_full.csv", show_col_types = FALSE) %>%
  filter(comparative %in% c("yes", "table only") | central_metabolism == "yes") %>%
  mutate(across(everything(), ~ replace_na(as.character(.x), "")),
         # a leading "|" means the expression only filters what another key selected
         method = case_when(str_detect(interpro, "^[A-Za-z]") ~ "interpro",
                            hmm       != "" ~ "hmm",
                            kegg_ko   != "" ~ "kegg",
                            EC        != "" ~ "ec",
                            other_key != "" ~ "mito",
                            TRUE ~ NA_character_))

gene <- function(x) str_remove(x, "-T\\d+$")

# one pass per genome turns every rule into a lookup: accession
index_of <- function(tb) {
  long <- bind_rows(tibble(acc = tb$X5, gene = tb$X1), tibble(acc = tb$X12, gene = tb$X1)) %>%
    filter(!is.na(acc), acc != "", acc != "-") %>%
    mutate(gene = gene(gene)) %>%
    distinct()
  split(long$gene, long$acc)
}



ipr_tb <- map(genome_id, ~ read_tsv(ipr_path[[.x]], col_names = FALSE,
            col_select = c(X1, X5, X12), show_col_types = FALSE,
            progress = FALSE)) %>% set_names(genome_id) %>% map(index_of)

token_index <- function(tb, col) {
  long <- tibble(gene = gene(tb$`#query`), tok = tb[[col]]) %>%
    filter(!is.na(tok), tok != "-") %>%
    separate_longer_delim(tok, ",") %>%
    mutate(tok = str_remove(str_trim(tok), "^ko:")) %>%
    filter(tok != "") %>%
    distinct()
  split(long$gene, long$tok)
}

egg_raw <- map(genome_id, ~ read_tsv(egg_path[[.x]], comment = "##",
            show_col_types = FALSE, progress = FALSE)) %>% set_names(genome_id)
ko_tb <- map(egg_raw, token_index, "KEGG_ko")
ec_tb <- map(egg_raw, token_index, "EC")
rm(egg_raw)

# exact-token match
carries <- function(idx, acc) unique(unlist(idx[acc], use.names = FALSE))

# interpro expression: "|" or, ";" groups all required, "!" exclusions, leading ";" filter only
parse_ipr <- function(x) {
  part <- str_split_1(x, "!") %>% str_trim()
  grp  <- str_split_1(part[1], ";") %>% str_trim()
  acc  <- function(y) str_split_1(y, "\\|") %>% str_trim() %>% keep(~ .x != "")
  list(sel = if (grp[1] == "") character(0) else acc(grp[1]),
       and = if (length(grp) > 1) map(grp[-1], acc) else list(),
       not = if (length(part) > 1) acc(part[2]) else character(0))
}

hits <- function(d, g) {
  key <- str_split_1(d$key_value, "\\|") %>% str_trim()
  expr <- parse_ipr(d$interpro)
  found <- switch(d$method,
    interpro = carries(ipr_tb[[g]], expr$sel),
    # RquA has no InterPro entry, so it is scored from the hmmsearch table
    hmm      = { f <- hmm_path[[g]]
                 if (!file.exists(f)) return(character(0))
                 read_lines(f) %>% discard(~ str_starts(.x, "#")) %>%
                   str_extract("^\\S+") %>% gene() %>% unique() },
    kegg     = carries(ko_tb[[g]], key),
    ec       = carries(ec_tb[[g]], key),
    # outgroups have no mitogenome: mito-encoded markers reported as not assessed
    mito     = { if (is.na(mito_path[[g]])) return(character(0))
                 cds <- read_tsv(mito_path[[g]], col_names = FALSE, comment = "#",
                                 show_col_types = FALSE, progress = FALSE) %>%
                          filter(X3 == "CDS") %>%
                          mutate(gene = str_match(X9, "(?:Name|gene)=([A-Za-z0-9]+)")[, 2]) %>%
                          pull(gene) %>% str_to_lower() %>% unique()
                 return(key[key %in% cds]) })
  for (req in expr$and) found <- intersect(found, carries(ipr_tb[[g]], req))
  if (length(expr$not))  found <- setdiff(found, carries(ipr_tb[[g]], expr$not))
  found
}

score_tb <-
  expand_grid(marker = defs_tb$marker, key = genome_id) %>%
  left_join(defs_tb %>% transmute(marker, method, interpro, hmm,
              key_value = if_else(method == "hmm", hmm,
                          if_else(method == "interpro", interpro,
                          if_else(method == "kegg", kegg_ko,
                          if_else(method == "ec", EC, other_key))))), by = "marker") %>%
  rowwise() %>%
  mutate(found = list(hits(cur_data(), key)),
         n     = length(found)) %>%
  ungroup()

# write the gene-level rows
scored_tb <- score_tb
score_tb <-
  score_tb %>%
  transmute(genome = unname(label_of[key]), marker, n,
            genome_set = unname(set_of[key]))
write_csv(score_tb, "tables/marker_score_long.csv")

# the genes behind every marker call, one row per gene
gene_tb <-
  scored_tb %>%
  select(key, marker, found) %>%
  unnest(found) %>%
  left_join(defs_tb %>% select(marker, group), by = "marker") %>%
  transmute(genome = unname(label_of[key]), genome_set = unname(set_of[key]),
            marker, group, gene = found) %>%
  arrange(genome, marker, gene)
write_csv(gene_tb, "tables/marker_genes_long.csv")

cat("markers:", n_distinct(score_tb$marker), " genomes:", n_distinct(score_tb$genome),
    " rows:", nrow(score_tb), "\n")
cat("method used:\n"); print(table(defs_tb$method))

# check if enzyme hit a least in one genome
control_tb <-
  score_tb %>% filter(n > 0) %>%
  group_by(marker) %>%
  summarise(genomes = n(), max_n = max(n),
            control = str_c(head(sort(genome), 3), collapse = "; "), .groups = "drop")
no_control <- setdiff(defs_tb$marker, control_tb$marker)

# markers with no positives, checked for a reference protein
ref_tb <- defs_tb %>% filter(marker %in% no_control, reference_uniprot != "")
cat("\nfound in none of the", length(genome_id), "genomes:",
    if (length(no_control)) str_c(no_control, collapse = ", ") else "none", "\n")
if (nrow(ref_tb)) cat("  of those, fires on its reference protein:",
                   str_c(ref_tb$marker, " (", ref_tb$reference_uniprot, ")", collapse = ", "), "\n")
uncontrolled <- setdiff(no_control, ref_tb$marker)
if (length(uncontrolled)) cat("  of those, with no reference protein either:", str_c(uncontrolled, collapse = ", "), "\n")
