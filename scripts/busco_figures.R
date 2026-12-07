library(tidyverse)
library(magrittr)
library(ggtree)
library(patchwork)

source("scripts/read_species_tree.R")

meta_tb <-
  read_csv("metadata/genome_machine.csv", show_col_types = FALSE) %>%
  filter(ingroup == "yes") %>%
  transmute(genome_id = if_else(focal %in% "yes", Namecode, Genomeid),
            code   = buscocode,
            species,
            strain = str_trim(str_remove(Strain, fixed(species))),
            abbrev = abbrev_species(species),
            pretty = paste0('italic("', abbrev, '")~"- ', strain, '"'))

busco_tb <-
  read_csv("busco/busco_status_matrix.csv", show_col_types = FALSE) %>%
  pivot_longer(-busco_id, names_to = "code", values_to = "status") %>%
  filter(code %in% meta_tb$code) %>%
  left_join(meta_tb, by = "code") %>%
  # single copy and duplicated are both BUSCO "complete", so they share one class
  mutate(status = case_match(status,
                             c("S", "D") ~ "Complete",
                             "F" ~ "Fragmented",
                             "M" ~ "Missing") %>%
           factor(levels = c("Complete", "Fragmented", "Missing")))

n_mark <- n_distinct(busco_tb$busco_id)
miss_min <- 7 #miss to count

# keep the tips the genome table lists as ingroup
tree <- read_species_tree()
tree <- ape::keep.tip(tree,
  tibble(label = tree$tip.label) %>%
    mutate(gid = label %>% str_remove("\\.proteins$") %>% str_remove("\\.0$")) %>%
    filter(gid %in% meta_tb$genome_id) %>% pull(label))
tip_map_tb <-
  tibble(label = tree$tip.label) %>%
  mutate(genome_id = label %>% str_remove("\\.proteins$") %>% str_remove("\\.0$")) %>%
  left_join(meta_tb, by = "genome_id")

# clade tested: the root child holding the focal genome; the other root child is the comparison
root_kids <- tree$edge[tree$edge[, 1] == ape::Ntip(tree) + 1, 2]
kid_tips <- map(root_kids, function(k)
  if (k <= ape::Ntip(tree)) tree$tip.label[k] else ape::extract.clade(tree, k)$tip.label)
focal_label <- tip_map_tb$label[tip_map_tb$genome_id == focal_id]
in_clade <- map_lgl(kid_tips, ~ focal_label %in% .x)
clade_codes  <- tip_map_tb$code[match(kid_tips[[which(in_clade)]], tip_map_tb$label)]
exclude_code <- tip_map_tb$code[match(kid_tips[[which(!in_clade)]], tip_map_tb$label)]
cat("clade:", clade_codes, "| sister lineage:", exclude_code, "\n")

tree$tip.label <- tip_map_tb$pretty[match(tree$tip.label, tip_map_tb$label)]

P <- ggtree(tree) + geom_tiplab(size = 3.1, parse = TRUE) + hexpand(1.25)
tip_y_tb <- P$data %>% filter(isTip) %>% select(pretty = label, y)

miss_tb <-
  busco_tb %>%
  filter(code %in% clade_codes) %>%
  group_by(busco_id) %>%
  summarise(n_missing = sum(status %in% c("Missing", "Fragmented")), .groups = "drop")

col_order <- miss_tb %>% arrange(desc(n_missing), busco_id) %>% pull(busco_id)

n_all   <- sum(miss_tb$n_missing >= miss_min)
pct_all <- 100 * n_all / n_mark #the miss number annotation

heat_tb <-
  busco_tb %>%
  left_join(tip_y_tb, by = "pretty") %>%
  mutate(xi = match(busco_id, col_order))

# per-genome completeness table, single copy plus duplicated
pct_tb <-
  busco_tb %>%
  group_by(pretty) %>%
  summarise(pct = 100 * mean(status == "Complete"), .groups = "drop") %>%
  left_join(tip_y_tb, by = "pretty")

# square annotation position, which are the seven rows except Paraphysoderma
clade_y <-
  busco_tb %>% filter(code %in% clade_codes) %>% distinct(pretty) %>%
  left_join(tip_y_tb, by = "pretty") %>% pull(y)
rect_ymin <- min(clade_y) - 0.5
rect_ymax <- max(clade_y) + 0.5

lab_x <- n_mark + 55
top_y <- max(tip_y_tb$y) + 1.25
bar_y <- max(tip_y_tb$y) + 0.60

H <-
  ggplot(heat_tb, aes(x = xi, y = y, fill = status)) +
  geom_tile() +
  # bracket over the markers absent from at least miss_min genomes in the clade
  annotate("rect", xmin = 0.5, xmax = n_all + 0.5,
           ymin = rect_ymin, ymax = rect_ymax,
           fill = NA, colour = "red", linewidth = 0.8) +
  annotate("text", x = 0.5, y = rect_ymax + 0.22, hjust = 0, size = 3.1, colour = "red",
           label = paste0(n_all, " markers (", sprintf("%.1f", pct_all),
                          "%) absent from at least ", miss_min, " of the ",
                          length(clade_codes), " genomes in the clade")) +
  geom_text(data = pct_tb, aes(x = lab_x, y = y, label = sprintf("%.1f%%", pct)),
            inherit.aes = FALSE, size = 3.1, hjust = 0.5) +
  annotate("text", x = lab_x, y = bar_y, label = "complete", size = 3.1, fontface = "bold") +
  # complete or not: fragmented counts as absent throughout, so it is drawn as missing
  scale_fill_manual(values = c("Complete" = "grey20",
                               "Fragmented" = "white", "Missing" = "white"), guide = "none") +
  scale_y_continuous(limits = c(0.4, top_y), expand = c(0, 0)) +
  scale_x_continuous(limits = c(0.5, lab_x + 45), expand = c(0, 0)) +
  labs(x = paste0("BUSCO markers (n = ", n_mark, ")")) +
  theme_classic() +
  theme(axis.title.y = element_blank(),
        axis.text = element_blank(), axis.ticks = element_blank(),
        axis.line = element_blank(),
        axis.title.x = element_text(size = 10),
        legend.position = "right", legend.title = element_blank(),
        plot.margin = margin(5, 10, 5, 0))

A <- P + scale_y_continuous(limits = c(0.4, top_y), expand = c(0, 0)) +
  theme(plot.margin = margin(5, 0, 5, 5))

S3 <- A + H + plot_layout(widths = c(1, 2.4))
ggsave("plots/busco_status.pdf", S3, width = 11 * 1.2, height = 4.2 * 1.2, units = "in")
ggsave("plots/busco_status.png", S3, width = 11 * 1.2, height = 4.2 * 1.2, units = "in", dpi = 200)

cat("markers absent from >=", miss_min, "of", length(clade_codes), "clade genomes:", n_all,
    sprintf("(%.1f%%)", pct_all), "\n")

# permutation test
bin_mat <-
  busco_tb %>%
  filter(code %in% clade_codes) %>%
  mutate(absent = as.integer(status %in% c("Missing", "Fragmented"))) %>%
  select(busco_id, code, absent) %>%
  pivot_wider(names_from = busco_id, values_from = absent) %>%
  column_to_rownames("code") %>%
  as.matrix()

observed_tb <- tibble(n_absent = colSums(bin_mat))

set.seed(1)
n_perms <- 200
perm_tb <-
  map_dfr(seq_len(n_perms), function(i) {
    shuffled <- t(apply(bin_mat, 1, sample))
    tibble(permutation = i, n_absent = colSums(shuffled))
  })

# complete() restores the empty bins that count() drops
perm_mean_tb <-
  perm_tb %>%
  count(permutation, n_absent) %>%
  complete(permutation, n_absent = 0:length(clade_codes), fill = list(n = 0)) %>%
  group_by(n_absent) %>%
  summarise(n = mean(n), .groups = "drop")

y_max  <- max(c(table(observed_tb$n_absent), perm_mean_tb$n))
key_x <- length(clade_codes) * 0.62

S4 <-
  ggplot() +
  geom_bar(data = observed_tb, aes(x = n_absent),
           fill = "grey80", colour = "black", linewidth = 0.3) +
  geom_line(data = perm_mean_tb, aes(x = n_absent, y = n), linewidth = 0.7) +
  geom_point(data = perm_mean_tb, aes(x = n_absent, y = n),
             shape = 21, fill = "white", size = 2) +
  annotate("text", x = key_x + 0.6, y = y_max * 0.96, label = "observed",
           hjust = 0, size = 3.6) +
  annotate("segment", x = key_x, xend = key_x + 0.45,
           y = y_max * 0.96, yend = y_max * 0.96, linewidth = 4, colour = "grey80") +
  annotate("text", x = key_x + 0.6, y = y_max * 0.88,
           label = paste0("permuted (n = ", n_perms, ")"), hjust = 0, size = 3.6) +
  annotate("segment", x = key_x, xend = key_x + 0.45,
           y = y_max * 0.88, yend = y_max * 0.88, linewidth = 0.7) +
  scale_x_continuous(breaks = 0:length(clade_codes)) +
  ylim(0, NA) +
  labs(x = paste0("Genomes lacking a given BUSCO marker (of ", length(clade_codes), ")"),
       y = "Number of BUSCO markers") +
  theme_classic() +
  theme(axis.title.y = element_text(size = 12))

n_ge <- perm_tb %>% filter(n_absent >= miss_min) %>% count(permutation) %>% pull(n)
cat("absent from >=", miss_min, "of", length(clade_codes), ": observed", n_all,
    "vs permuted expectation", sprintf("%.2f", sum(perm_mean_tb$n[perm_mean_tb$n_absent >= miss_min])),
    sprintf("(%d of %d permutations reached the observed count)\n", sum(n_ge >= n_all), n_perms))

ggsave("plots/busco_permutation.pdf", S4, width = 6.5 * 1.2, height = 4.2 * 1.2, units = "in")
ggsave("plots/busco_permutation.png", S4, width = 6.5 * 1.2, height = 4.2 * 1.2, units = "in", dpi = 200)

absent_tb <-
  busco_tb %>%
  filter(code %in% clade_codes) %>%
  group_by(busco_id) %>%
  summarise(n_absent = sum(status %in% c("Missing", "Fragmented")), .groups = "drop") %>%
  filter(n_absent >= miss_min)

# column order follows the tree, top row first, rather than a hand-written list
t13_col_order <-
  tip_y_tb %>%
  left_join(meta_tb, by = "pretty") %>%
  filter(code %in% clade_codes) %>%
  arrange(desc(y)) %>%
  pull(code)

# raw BUSCO codes, keeping single-copy vs duplicated
wide_tb <-
  read_csv("busco/busco_status_matrix.csv", show_col_types = FALSE) %>%
  pivot_longer(-busco_id, names_to = "code", values_to = "status") %>%
  filter(code %in% meta_tb$code) %>%
  semi_join(absent_tb, by = "busco_id") %>%
  pivot_wider(names_from = code, values_from = status)

out_tb <-
  wide_tb %>%
  left_join(absent_tb, by = "busco_id") %>%
  rename(n_blastocladiomycetes_absent = n_absent) %>%
  mutate(outgroup_status = if_else(if_any(all_of(exclude_code), ~ .x %in% c("S", "D")),
                                   "present", "absent"),
         category = if_else(outgroup_status == "present",
                            "lost on the Blastocladiomycetes branch",
                            "absent from the phylum")) %>%
  select(busco_id, all_of(t13_col_order), all_of(exclude_code),
         n_blastocladiomycetes_absent, outgroup_status, category) %>%
  arrange(desc(n_blastocladiomycetes_absent), busco_id)

write_csv(out_tb, "tables/busco_shared_absences.csv")
cat("shared absences:", nrow(out_tb), "markers absent from >=", miss_min,
    "of", length(clade_codes), "Blastocladiomycetes genomes\n")
print(count(out_tb, category))
