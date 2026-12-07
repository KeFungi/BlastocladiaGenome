library(tidyverse)
library(magrittr)

meta_tb <-
  read_csv("metadata/genome_machine.csv", show_col_types = FALSE) %>%
  filter(ingroup == "yes") %>%
  transmute(genome_id = if_else(focal %in% "yes", Namecode, Genomeid),
            species,
            strain = str_trim(str_remove(Strain, fixed(species))),
            accession, source, reference,
            # file stem shared by the genomic fasta, gff and InterPro tsv in data/ref_genomes
            stem = str_remove(basename(proteinpath), "\\.proteins\\.fasta$"))

# stem -> genome_id, the key every per-genome file is read by
code <- set_names(meta_tb$genome_id, meta_tb$stem)
# abbrev_species keeps Bl./Ca./Co. apart, which a bare first initial would collapse
source("scripts/read_species_tree.R")
short <- set_names(abbrev_species(meta_tb$species), meta_tb$genome_id)
classes <- c("GH", "GT", "CE", "PL", "AA", "CBM")

# YHK116 annotation has alternative transcripts, so counts are per gene
gene_id <- function(x) str_remove(x, "-T\\d+$")

assembly <- function(fa) {
  l <- read_lines(fa)
  s <- str_to_upper(str_c(l[!str_starts(l, ">")], collapse = ""))
  tibble(size_Mb = round(str_length(s) / 1e6, 2),
         GC_pct  = round(100 * str_count(s, "[GC]") / str_count(s, "[GCAT]"), 2),
         scaffolds = sum(str_starts(l, ">")))
}

n_genes <- function(gff)
  read_tsv(gff, col_names = FALSE, comment = "#", show_col_types = FALSE,
           progress = FALSE) %>% filter(X3 == "gene") %>% nrow()

# one row per gene per CAZyme class
cazy <- function(id) {
  f <- str_c("dbCAN3/", id, "/overview.tsv")
  if (!file.exists(f)) return(tibble(gene = character(), class = character()))
  read_tsv(f, show_col_types = FALSE, progress = FALSE) %>%
    filter(`#ofTools` >= 2) %>%
    mutate(dbCAN_hmm = str_remove(dbCAN_hmm, "\\(.+$"),
           dbCAN_sub = str_remove(dbCAN_sub, "_.+$")) %>%
    rowwise() %>%
    mutate(s = list(c(dbCAN_hmm, dbCAN_sub, DIAMOND)),
           s = list(grep("-", s, value = TRUE, invert = TRUE)),
           s = list(str_split(s, "\\+", simplify = TRUE)),
           s = list(str_remove(s, "_.+$")),
           s = list(unique(grep("^$|^\\d", s, value = TRUE, invert = TRUE)))) %>%
    ungroup() %>%
    select(gene = `Gene ID`, s) %>% unnest(s) %>%
    mutate(gene = gene_id(gene), class = str_remove(s, "[0-9_(].*$")) %>%
    filter(class %in% classes) %>%
    distinct(gene, class)
}

stats_tb <- imap_dfr(code, function(id, key) {
  bind_cols(tibble(genome_id = id), assembly(str_c("data/ref_genomes/", key, ".genomic.fasta"))) %>%
    mutate(genes = n_genes(str_c("data/ref_genomes/", key, ".gff")),
           CAZyme = n_distinct(cazy(id)$gene))
})

busco_tb <-
  read_csv("busco/busco_summary.csv", show_col_types = FALSE) %>%
  transmute(genome_id = if_else(str_detect(genome_id, focal_id), focal_id, genome_id),
            busco_complete = complete_pct, busco_dup = dup_pct, busco_missing = missing_pct)

# RepeatMasker
want <- c("LTR elements" = "LTR", "LINEs" = "LINE", "SINEs" = "SINE",
          "DNA transposons" = "DNA", "Rolling-circles" = "Rolling-circle",
          "Unclassified" = "Unclassified", "Simple repeats" = "Simple",
          "Low complexity" = "Other", "Small RNA" = "Other", "Satellites" = "Other")
rorder <- c("LTR", "LINE", "SINE", "DNA", "Rolling-circle", "Unclassified", "Simple", "Other")

rep_tb <- map_dfr(sort(list.files("repeatmodeler", "\\.tbl$", full.names = TRUE)), function(f) {
  txt <- read_lines(f)
  gid <- basename(f) %>% str_remove(".genomic.fasta.tbl") %>% str_remove(".final.fasta.tbl")
  pct <- set_names(rep(0, length(rorder)), rorder)
  for (nm in names(want)) {
    hit <- str_match(txt, str_c("^\\s*", str_escape(nm), "\\s*:?\\s+\\d+\\s+\\d+ bp\\s+([\\d.]+)\\s*%"))[, 2]
    hit <- hit[!is.na(hit)]
    if (length(hit)) pct[[want[[nm]]]] <- pct[[want[[nm]]]] + sum(as.numeric(hit))
  }
  masked <- str_match(txt[str_starts(txt, "bases masked")], "\\(\\s*([\\d.]+) %\\)")[, 2]
  tibble(genome_id = gid, masked_pct = as.numeric(masked[!is.na(masked)][1])) %>%
    bind_cols(as_tibble_row(round(pct, 3)))
})
rep_tb <- rep_tb %>% filter(genome_id %in% meta_tb$genome_id)
write_csv(rep_tb, "tables/repeat_classes.csv")

rep_pct_tb <- rep_tb %>% transmute(genome_id, repeat_pct = masked_pct)

# tRNA-Sec Secmarker, one directory per genome_id
sec_tb <- map_dfr(code, function(id) {
  f <- str_c("Secmarker/", id, "/trnasec.fa")
  tibble(genome_id = id,
         tRNA_Sec = if (file.exists(f)) sum(str_starts(read_lines(f), ">")) else 0L)
})

stats_tb <-
  meta_tb %>%
  left_join(sec_tb, by = "genome_id") %>%
  left_join(stats_tb, by = "genome_id") %>%
  left_join(rep_pct_tb, by = "genome_id") %>%
  left_join(busco_tb, by = "genome_id") %>%
  select(genome_id, species, strain, accession, source, reference,
         size_Mb, GC_pct, genes, repeat_pct, CAZyme,
         busco_complete, busco_dup, busco_missing, scaffolds, tRNA_Sec)

caz_tb <- imap_dfr(code, function(id, key)
    cazy(id) %>% count(class) %>% pivot_wider(names_from = class, values_from = n) %>%
      mutate(genome_id = id, .before = 1)) %>%
  mutate(across(any_of(classes), ~ replace_na(.x, 0L)),
         total = rowSums(across(any_of(classes)))) %>%
  left_join(meta_tb %>% select(genome_id, species), by = "genome_id") %>%
  select(genome_id, species, any_of(classes), total)

write_csv(stats_tb, "tables/genome_stats.csv")
write_csv(caz_tb, "tables/cazyme_classes.csv")

#EFL and eEF1A from tables/efl_calls.csv, tRNA-Sec via stats_tb

# E2F, Rb and SBF scored by scripts/score_markers.R
mk_count_tb <- read_csv("tables/marker_score_long.csv", show_col_types = FALSE)
marker_n <- function(m)
  map_int(unname(short), function(sp) {
    v <- mk_count_tb$n[mk_count_tb$marker == m & mk_count_tb$genome == sp]
    if (length(v)) as.integer(v[1]) else NA_integer_
  })

# EFL vs eEF1A from tree placement, scripts/efl_call.R
# selenoprofiles keeps every prediction, so a component counts as present on one or more
sec_tb <-
  read_csv("tables/sec_machinery.csv", show_col_types = FALSE) %>%
  filter(n > 0, genome_id %in% names(short))

efl_tb <-
  read_csv("tables/efl_calls.csv", show_col_types = FALSE) %>%
  filter(genome %in% names(short), tree_call %in% c("EFL", "eEF1A")) %>%
  mutate(gene = gene_id(protein))
efl_n <- function(call)
  map_int(names(short), ~ sum(efl_tb$genome == .x & efl_tb$tree_call == call))

trait <-
  function(lab, grp, desc, vals) tibble(trait = lab, group = grp, description = desc) %>%
  bind_cols(as_tibble_row(set_names(as.integer(vals), unname(short))))

anc_tb <- bind_rows(
  trait("EFL", "EF1A", "elongation factor-like, replaces eEF1A", efl_n("EFL")),
  trait("eEF1A", "EF1A", "canonical elongation factor 1-alpha", efl_n("eEF1A")),
  trait("tRNA-Sec", "Selenoprotein", "selenocysteine tRNA",
        map_int(names(short), ~ stats_tb$tRNA_Sec[match(.x, stats_tb$genome_id)])),
  trait("Machinery", "Selenoprotein", "components of the Sec insertion machinery, of six searched",
        map_int(names(short), ~ sum(sec_tb$genome_id == .x))),
  trait("E2F", "Cell cycle", "E2F/DP, ancestral E2F-Rb pathway", marker_n("E2F")),
  trait("Rb", "Cell cycle", "retinoblastoma-like, ancestral pathway", marker_n("Rb")),
  trait("SBF", "Cell cycle", "APSES-type, derived SBF-Whi5 pathway", marker_n("SBF")),
  trait("Whi5", "Cell cycle", "Whi5, the SBF inhibitor; short and poorly conserved, so absence is weak",
        marker_n("Whi5")))
write_csv(anc_tb, "tables/ancestral_traits.csv")

# the genes behind every ancestral trait call, one row per gene
mk_gene_tb <- read_csv("tables/marker_genes_long.csv", show_col_types = FALSE)
mk_key_tb <-
  read_csv("metadata/marker_definitions_full.csv", show_col_types = FALSE) %>%
  transmute(marker, key = interpro)

assign_mk_tb <-
  mk_gene_tb %>%
  filter(marker %in% c("E2F", "Rb", "SBF", "Whi5"), genome %in% unname(short)) %>%
  left_join(mk_key_tb, by = "marker") %>%
  transmute(genome, trait = marker, gene, evidence = str_c("InterPro ", key))

assign_efl_tb <-
  efl_tb %>%
  transmute(genome = unname(short[genome]), trait = tree_call, gene,
            evidence = str_c("placed in the ", tree_call, " reference clade of efl/candidates.tree"))

assign_mach_tb <-
  sec_tb %>%
  transmute(genome = unname(short[genome_id]), trait = "Machinery", gene = component,
            evidence = str_c("selenoprofiles ", predictors, ", ", labels, ", AWSIc z ", awsic_z))

assign_sec_tb <- map_dfr(code, function(id) {
  f <- str_c("Secmarker/", id, "/trnasec.fa")
  if (!file.exists(f)) return(tibble())
  h <- read_lines(f) %>% keep(~ str_starts(.x, ">"))
  if (!length(h)) return(tibble())
  tibble(genome = unname(short[id]), trait = "tRNA-Sec",
         gene = str_extract(h, "(?<=^>)\\S+"),
         evidence = str_c("Secmarker ", str_extract(h, "(?<=positions:)\\S+"),
                          ", infernal score ", str_extract(h, "(?<=infernal_score:)\\S+")))
})

bind_rows(assign_mk_tb, assign_efl_tb, assign_sec_tb, assign_mach_tb) %>%
  left_join(anc_tb %>% distinct(trait, group, description), by = "trait") %>%
  select(genome, trait, group, description, gene, evidence) %>%
  arrange(genome, trait, gene) %>%
  write_csv("tables/ancestral_assignment.csv")

