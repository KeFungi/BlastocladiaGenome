library(tidyverse)
library(magrittr)
library(ggtree)
source("scripts/read_species_tree.R")

# species names from metadata/genome_machine.csv
meta_tb <-
  read_csv("metadata/genome_machine.csv", show_col_types = FALSE) %>%
  filter(set != "none") %>%
  transmute(genome_id = if_else(focal %in% "yes", Namecode, Genomeid), species)

tree <- read_species_tree(keep_outgroups = TRUE)

out_name <- setNames(genome_meta_tb$species, genome_meta_tb$Genomeid)[outgroups]

pretty_tips <- function(tr) {
  lab_tb <-
    tibble(label = tr$tip.label) %>%
    mutate(genome_id = label %>% str_remove("\\.proteins$") %>% str_remove("\\.0$") %>%
             str_remove(paste0("^", focal_prefix))) %>%
    left_join(meta_tb, by = "genome_id") %>%
    mutate(species = coalesce(species, unname(out_name[genome_id])),
           shown   = species,
           shown   = replace(shown, !genome_id %in% names(out_name),
                             abbrev_species(species[!genome_id %in% names(out_name)])),
           pretty  = case_when(
             genome_id == focal_id          ~ paste0('bolditalic("', shown, '")'),
             genome_id %in% names(out_name) ~ paste0('italic("', shown, '")~"(outgroup)"'),
             TRUE                           ~ paste0('italic("', shown, '")')))
  tr$tip.label <- lab_tb$pretty[match(tr$tip.label, lab_tb$label)]
  tr
}

tree <- pretty_tips(tree)

# node labels are bootstrap percentages; the root carries none
sup <- suppressWarnings(as.numeric(tree$node.label))
tree$node.label <- ifelse(is.na(sup), "", as.character(sup))

draw <- function(tr, scale_w, sup_digits = 0) {
  sup <- suppressWarnings(as.numeric(tr$node.label))
  tr$node.label <- ifelse(is.na(sup), "", formatC(sup, format = "f", digits = sup_digits))
  ggtree(tr, linewidth = 0.5) +
    geom_tiplab(size = 4.2, parse = TRUE, offset = 0.015) +
    geom_text2(aes(subset = !isTip & label != "", label = label),
               hjust = 1.2, vjust = -0.6, size = 2.6, colour = "grey30") +
    geom_treescale(width = scale_w, fontsize = 2.6, linesize = 0.4, offset = 0.25) +
    hexpand(0.85) +
    theme_tree()
}

A <- draw(tree, scale_w = 0.2)

ggsave("plots/species_tree.pdf", A, width = 7.4 * 1.2, height = 4.0 * 1.2, units = "in")
ggsave("plots/species_tree.png", A, width = 7.4 * 1.2, height = 4.0 * 1.2,
       units = "in", dpi = 200)
cat("species tree written |", length(tree$tip.label), "tips\n")


# 18S rDNA tree, drawn on its own because 62 tips do not fit beside the species tree
rdna <- read_rdna_tree()

amp_tb <- read_csv("metadata/rdna_amplicons.csv", show_col_types = FALSE)
rdna_lab_tb <-
  rdna_tip_labels() %>%
  bind_rows(amp_tb %>% select(label, organism)) %>%
  mutate(pretty = if_else(label %in% amp_tb$label,
                          paste0('bolditalic("', organism, ' ', amp_tb$strain[match(label, amp_tb$label)], '")'),
                          paste0('italic("', organism, '")~"', label, '"')))

rdna$tip.label <- rdna_lab_tb$pretty[match(rdna$tip.label, rdna_lab_tb$label)]
# the strain sequenced in this study is drawn in red
focal_tip <- rdna_lab_tb$pretty[rdna_lab_tb$label %in% amp_tb$label]

sup <- suppressWarnings(as.numeric(rdna$node.label))
rdna$node.label <- ifelse(is.na(sup) | sup < 70, "", as.character(sup))

C <-
  ggtree(rdna, linewidth = 0.35) +
  geom_tiplab(aes(colour = label == focal_tip), size = 2.4, parse = TRUE, offset = 0.004) +
  scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "red"), guide = "none") +
  geom_text2(aes(subset = !isTip & label != "", label = label),
             hjust = 1.2, vjust = -0.5, size = 1.9, colour = "grey30") +
  geom_treescale(width = 0.05, fontsize = 2.4, linesize = 0.4, offset = 0.4) +
  hexpand(0.55) +
  theme_tree()

ggsave("plots/rdna_18S_tree.pdf", C, width = 7.5 * 1.2, height = 9.5 * 1.2, units = "in")
ggsave("plots/rdna_18S_tree.png", C, width = 7.5 * 1.2, height = 9.5 * 1.2,
       units = "in", dpi = 200)
cat("18S tree written |", length(rdna$tip.label), "tips\n")
