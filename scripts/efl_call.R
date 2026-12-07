library(tidyverse)
library(magrittr)
library(ape)
library(phangorn)

# which label is which protein is in the one reference table, not in this script
ref_tb   <- read_csv("metadata/efl_references.csv", show_col_types = FALSE)
efl_ref  <- ref_tb %>% filter(protein == "EFL") %>% pull(label)
e1a_ref  <- ref_tb %>% filter(protein == "eEF1A") %>% pull(label)

# EFL or eEF1A by which reference clade a candidate falls in, on one tree
call_tree <- function(path) {
  tr <- read.tree(path) %>% midpoint() %>% ladderize()
  cand <- setdiff(tr$tip.label, ref_tb$label)
  # a call needs only that neither reference clade holds the other set
  side <- function(set, other) {
    r <- root(tr, outgroup = other[1], resolve.root = TRUE)
    extract.clade(r, getMRCA(r, set))$tip.label
  }
  stopifnot(!any(efl_ref %in% side(e1a_ref, efl_ref)), !any(e1a_ref %in% side(efl_ref, e1a_ref)))
  clade <- function(tips) extract.clade(tr, getMRCA(tr, tips))$tip.label
  efl_clade <- clade(efl_ref)
  e1a_clade <- clade(e1a_ref)
  cat(path, "| EFL clade", length(efl_clade), "tips, eEF1A clade", length(e1a_clade), "tips\n")
  tibble(tip = cand) %>%
    separate(tip, c("genome", "protein"), sep = "\\|", remove = FALSE) %>%
    mutate(tree_call = case_when(tip %in% efl_clade & !tip %in% e1a_clade ~ "EFL",
                                 tip %in% e1a_clade & !tip %in% efl_clade ~ "eEF1A",
                                 TRUE ~ "other"))
}

# S. milnesiophthora called on the tree with all candidates, every other genome on the tree without it
base_tb <- call_tree("efl/candidates_base.tree")
full_tb <- call_tree("efl/candidates.tree")
call_tb <- bind_rows(base_tb, full_tb %>% filter(!genome %in% base_tb$genome))

write_csv(call_tb %>% dplyr::select(genome, protein, tree_call), "tables/efl_calls.csv")

cat("\nEFL and eEF1A copies per genome, by the tree\n")
call_tb %>% filter(tree_call != "other") %>% count(genome, tree_call) %>%
  pivot_wider(names_from = tree_call, values_from = n, values_fill = 0) %>%
  arrange(genome) %>% print(n = 30)
