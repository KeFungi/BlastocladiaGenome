library(tidyverse)
library(magrittr)
library(ggtree)
library(ape)
library(patchwork)
library(khroma)
library(ggh4x)
library(ggtext)

stats_tb <- read_csv("tables/genome_stats.csv", show_col_types = FALSE)
caz_tb   <- read_csv("tables/cazyme_classes.csv", show_col_types = FALSE)
rep_tb   <- read_csv("tables/repeat_classes.csv", show_col_types = FALSE)
anc_tb   <- read_csv("tables/ancestral_traits.csv", show_col_types = FALSE)

# categorical hues from khroma, Paul Tol's bright palette, colour-vision safe
cat_col <- colour("bright")(7)

# ingroup and focal species from metadata/genome_machine.csv
genome_tb <-
  read_csv("metadata/genome_machine.csv", show_col_types = FALSE) %>%
  filter(set != "none") %>%
  mutate(across(everything(), ~ replace_na(as.character(.x), "")),
         genome_id = str_remove(Genomeid, "\\.final$"))

focal_id <- genome_tb %>% filter(focal == "yes") %>% pull(genome_id)
short_tb <- genome_tb %>% filter(ingroup == "yes") %>% transmute(col = label, genome_id)

# ---- tree, rooted on Paraphysoderma ------------------------------------------
source("scripts/read_species_tree.R")
# rooted on Paraphysoderma sedebokerense JEL821, outgroup branch split evenly
tree <- read_species_tree()

tip_tb <-
  tibble(label = tree$tip.label) %>%
  mutate(genome_id = label %>% str_remove("\\.proteins$") %>% str_remove("\\.0$")) %>%
  left_join(stats_tb, by = "genome_id") %>%
  mutate(abbrev = abbrev_species(species),
         pretty = if_else(genome_id %in% focal_id,
                          paste0('bolditalic("', abbrev, '")'),
                          paste0('italic("', abbrev, '")')))
tree$tip.label <- tip_tb$pretty[match(tree$tip.label, tip_tb$label)]

P <- ggtree(tree) + geom_tiplab(size = 2.5, parse = TRUE) + hexpand(1.35)
tip_y_tb <- P$data %>% filter(isTip) %>% select(pretty = label, y)
ylim_r <- c(0.4, max(tip_y_tb$y) + 0.6)

base_theme <-
  theme_classic() +
  theme(axis.title = element_blank(), axis.text.y = element_blank(),
        axis.text.x = element_text(size = 5.5),
        axis.ticks.y = element_blank(), axis.line.y = element_blank(),
        strip.text = element_text(face = "bold", size = 6.5),
        strip.background = element_blank(), strip.clip = "off",
        plot.margin = margin(2, 6, 2, 0))

# ---- block 1: genome features ------------------------------------------------
feat_tb <-
  tip_tb %>%
  left_join(tip_y_tb, by = "pretty") %>%
  transmute(y,
            `Assembly (Mb)` = size_Mb,
            `GC (%)` = GC_pct,
            `Genes` = genes,
            ) %>%
  pivot_longer(-y, names_to = "metric", values_to = "value") %>%
  mutate(metric = factor(metric, levels = c("Assembly (Mb)", "GC (%)", "Genes")),
         )

B <-
  ggplot(feat_tb, aes(x = value, y = y)) +
  geom_col(width = 0.68, fill = "grey85", colour = "black", linewidth = 0.25,
           orientation = "y") +
  geom_text(aes(label = round(value, 1)), hjust = -0.15, size = 1.9) +
  facet_wrap(~ metric, nrow = 1, scales = "free_x") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.85)), limits = c(0, NA), breaks = scales::breaks_pretty(n = 2),
                     labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  scale_y_continuous(limits = ylim_r, expand = c(0, 0)) +
  base_theme + theme(panel.spacing = unit(0.9, "lines"), plot.margin = margin(5, 14, 5, 0))

# ---- BUSCO, split into its two complete classes -------------------------------
bus_long_tb <-
  tip_tb %>%
  left_join(tip_y_tb, by = "pretty") %>%
  transmute(y, `Single copy` = busco_complete - busco_dup, Duplicated = busco_dup) %>%
  pivot_longer(-y, names_to = "class", values_to = "pct") %>%
  mutate(class = factor(class, levels = rev(c("Single copy", "Duplicated"))))

Bus <-
  ggplot(bus_long_tb, aes(x = pct, y = y, fill = class)) +
  geom_col(width = 0.68, colour = "white", linewidth = 0.3, orientation = "y") +
  scale_fill_manual(values = setNames(cat_col[1:2], c("Single copy", "Duplicated")),
                    breaks = c("Single copy", "Duplicated")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.04)), limits = c(0, NA),
                     breaks = scales::breaks_pretty(n = 2)) +
  scale_y_continuous(limits = ylim_r, expand = c(0, 0)) +
  facet_wrap(~ "BUSCO (%)") +
  base_theme +
  theme(legend.title = element_blank()) +
  guides(fill = guide_legend(ncol = 1))

# ---- block 2: repeat composition by class ------------------------------------
rep_class <- c("LTR", "LINE", "DNA", "Rolling-circle", "Unclassified", "Simple", "Other")

rep_long_tb <-
  rep_tb %>%
  left_join(tip_tb %>% select(genome_id, pretty), by = "genome_id") %>%
  left_join(tip_y_tb, by = "pretty") %>%
  select(y, all_of(rep_class)) %>%
  pivot_longer(-y, names_to = "class", values_to = "pct") %>%
  mutate(class = factor(class, levels = rev(rep_class)))

Rep <-
  ggplot(rep_long_tb, aes(x = pct, y = y, fill = class)) +
  geom_col(width = 0.68, colour = "white", linewidth = 0.3, orientation = "y") +
  scale_fill_manual(values = setNames(cat_col, rep_class), breaks = rep_class) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.04)), limits = c(0, NA), n.breaks = 3) +
  scale_y_continuous(limits = ylim_r, expand = c(0, 0)) +
  facet_wrap(~ "Repeats (%)") +
  base_theme +
  theme(legend.title = element_blank()) +
  guides(fill = guide_legend(ncol = 2))

# ---- block 3: CAZyme composition ---------------------------------------------
caz_long_tb <-
  caz_tb %>%
  left_join(tip_tb %>% select(genome_id, pretty), by = "genome_id") %>%
  left_join(tip_y_tb, by = "pretty") %>%
  select(y, GH, GT, CBM, CE, AA, PL) %>%
  pivot_longer(-y, names_to = "class", values_to = "n") %>%
  mutate(class = factor(class, levels = rev(c("GH", "GT", "CBM", "CE", "AA", "PL"))))

D <-
  ggplot(caz_long_tb, aes(x = n, y = y, fill = class)) +
  geom_col(width = 0.68, colour = "white", linewidth = 0.3, orientation = "y") +
  scale_fill_manual(values = setNames(cat_col[1:6], c("GH", "GT", "CBM", "CE", "AA", "PL")),
                    breaks = c("GH", "GT", "CBM", "CE", "AA", "PL")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.04)), limits = c(0, NA), n.breaks = 3) +
  scale_y_continuous(limits = ylim_r, expand = c(0, 0)) +
  facet_wrap(~ "CAZymes (n)") +
  base_theme +
  theme(legend.title = element_blank()) +
  guides(fill = guide_legend(ncol = 2))

# ---- block 4: anaerobic markers ----------------------------------------------
presence_only <- c("Complex I", "Complex III", "Complex IV")
defs_tb <-
  read_csv("metadata/marker_definitions_full.csv", show_col_types = FALSE) %>%
  filter(comparative == "yes") %>% select(marker, group)

mark_tb <-
  read_csv("tables/marker_score_long.csv", show_col_types = FALSE) %>%
  dplyr::rename(col = genome) %>%
  inner_join(defs_tb, by = "marker") %>%
  filter(col %in% short_tb$col) %>%
  left_join(short_tb, by = "col") %>%
  left_join(tip_tb %>% select(genome_id, pretty), by = "genome_id") %>%
  left_join(tip_y_tb, by = "pretty") %>%
  left_join(read_csv("metadata/marker_definitions_full.csv", show_col_types = FALSE) %>%
              transmute(marker, n_expected = if_else(other_key == "", NA_integer_,
                                 str_count(other_key, "\\|") + 1L)), by = "marker") %>%
  mutate(call = if_else(if_else(marker %in% presence_only, n >= n_expected, n > 0),
                        "Present", "Absent"),
         group_lab = case_match(group,
           "hydrogenosome"  ~ "H<sub>2</sub> production<br>(hydrogenosome)",
           "anaerobic mito" ~ "Anaerobic<br>mitochondrion",
           "shared mito"    ~ "Shared mitochondrial<br>components",
           "aerobic mito"   ~ "Oxidative<br>respiration",
           "shared"         ~ "Shared mitochondrial<br>components",
           "end products"   ~ "Fermentation<br>end product") %>%
           factor(levels = c("H<sub>2</sub> production<br>(hydrogenosome)", "Anaerobic<br>mitochondrion",
                             "Shared mitochondrial<br>components",
                             "Oxidative<br>respiration", "Fermentation<br>end product")),
         marker_lab = str_replace(marker, "FeFe-hydrogenase", "FeFe-Hyd"),
         cap = "Energy metabolism") %>%
  filter(!is.na(group_lab))

# the defining enzyme leads each facet, the supporting genes follow
mark_order <- c("PFO", "FeFe-Hyd", "HydE", "HydF", "HydG",
                "ASCT-1A", "ASCT-1B", "ASCT-1C/ACH1", "RquA", "PNO",
                "Complex I", "SDHA", "SDHB", "SDHC", "SDHD", "MCM", "MCE", "PCC",
                "ME", "PEPCK", "MDH", "FH", "PFL", "PFL-AE",
                "Complex III", "Complex IV", "AOX", "PDH",
                "FRD-s", "D-LDH", "LDH", "PDC", "ADH1", "ADHE", "ACK")

# bold marks the diagnostic enzyme of each class
diagnostic <- c("FeFe-Hyd", "PFO", "PFL", "PNO", "ASCT-1A", "ASCT-1B", "ASCT-1C/ACH1",
                "RquA", "ME")
mark_tb %<>% filter(marker_lab %in% mark_order) %>%
  mutate(marker_lab = factor(marker_lab, levels = mark_order))

# facet width follows marker count
E <-
  ggplot(mark_tb, aes(x = marker_lab, y = y, fill = call)) +
  geom_tile(colour = "grey40", linewidth = 0.25) +
  # present cells show the gene count, mitogenome-encoded complexes presence only
  geom_text(data = filter(mark_tb, n > 0, !marker %in% presence_only), aes(label = n),
            colour = "white", size = 1.8) +
  facet_nested(~ cap + group_lab, scales = "free_x", space = "free_x", nest_line = element_line(), strip = strip_nested(clip = "off")) +
  scale_fill_manual(values = c(Present = "grey25", Absent = "white"), guide = "none") +
  scale_x_discrete(expand = c(0, 0),
                   labels = ~ if_else(.x %in% diagnostic, paste0("**", .x, "**"), .x)) +
  scale_y_continuous(limits = ylim_r, expand = c(0, 0)) +
  base_theme +
  theme(axis.text.x = element_markdown(angle = 45, hjust = 1, size = 5),
        # smaller strip text and clip = off so long facet labels overflow rather than clip
        strip.text = element_markdown(face = "bold", size = 5.5, lineheight = 1.15),
        panel.spacing = unit(0.7, "lines"))

# ---- ancestral traits --------------------------------------------------------
anc_long_tb <-
  anc_tb %>%
  pivot_longer(all_of(short_tb$col), names_to = "col", values_to = "n") %>%
  left_join(short_tb, by = "col") %>%
  left_join(tip_tb %>% select(genome_id, pretty), by = "genome_id") %>%
  left_join(tip_y_tb, by = "pretty") %>%
  mutate(call  = if_else(n > 0, "Present", "Absent"),
         # padded to two lines so the cap strip aligns with the energy block
         group = if_else(group == "Selenoprotein", "Seleno-\nprotein",
                         paste0(group, "\n")) %>%
           factor(levels = c("EF1A\n", "Seleno-\nprotein", "Cell cycle\n")),
         trait = factor(trait, levels = unique(trait)),
         cap   = "Ancestral traits")

Anc <-
  ggplot(anc_long_tb, aes(x = trait, y = y, fill = call)) +
  geom_tile(colour = "grey40", linewidth = 0.25) +
  geom_text(data = filter(anc_long_tb, n > 0), aes(label = n),
            colour = "white", size = 1.8) +
  facet_nested(~ cap + group, scales = "free_x", space = "free_x", nest_line = element_line(), strip = strip_nested(clip = "off")) +
  scale_fill_manual(values = c(Present = "grey25", Absent = "white"), guide = "none") +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_continuous(limits = ylim_r, expand = c(0, 0)) +
  base_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 5),
        strip.text = element_text(face = "bold", size = 5.5),
        panel.spacing = unit(1.3, "lines"),
        legend.title = element_blank())

tree_panel <- function(top, bottom) {
  P + scale_y_continuous(limits = ylim_r, expand = c(0, 0)) +
    theme(plot.margin = margin(top, 0, bottom, 5))
}

# widths scaled so the tree takes the same fraction of both rows and the tips align
row_bar  <- wrap_plots(tree_panel(16, 6) + labs(tag = "A"), B, Bus, Rep, D, nrow = 1,
                       widths = c(0.86, 1.39, 0.49, 1.12, 0.91))
row_heat <- wrap_plots(tree_panel(2, 34) + labs(tag = "B"), Anc, E, nrow = 1,
                       widths = c(0.86, 0.80, 3.11))

FIG <- wrap_plots(row_bar, row_heat, ncol = 1, heights = c(1, 1)) &
  theme(legend.position = "bottom", legend.justification = c(0, 1),
        legend.box.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(0.12, "cm"),
        legend.key.size = unit(0.26, "cm"), legend.text = element_text(size = 5.5),
        legend.margin = margin(0, 6, 0, 6),
        plot.tag = element_text(face = "bold", size = 11))

ggsave("plots/comparative_genomics.pdf", FIG, width = 7.2, height = 6.3, units = "in")
ggsave("plots/comparative_genomics.png", FIG, width = 7.2, height = 6.3, units = "in", dpi = 300)
cat("combined figure written, markers:", n_distinct(mark_tb$marker_lab), "\n")

# ---- energy panel for all 27 genomes --------------------------------------
local({

  all_tb  <- read_csv("tables/marker_score_long.csv", show_col_types = FALSE)

  # genome id -> species label and phylum, from the one genome table
  tax_tb <- read_csv("metadata/genome_machine.csv", show_col_types = FALSE) %>%
    filter(set != "none") %>%
    transmute(genome_id = Genomeid, genome = label, phylum, sp = species)

  # phylum topology of Amses et al. 2022 Fig. 2, polytomy within a phylum
  backbone <- paste0(
    "((Rozellomycota,Microsporidia),(Aphelidiomycota,",
    "((Chytridiomycota,(Monoblepharomycota,Neocallimastigomycota)),",
    "(Blastocladiomycota,(Olpidiomycota,(Ascomycota,Basidiomycota))))));")

  # newick tips cannot hold spaces, so phyla expand to genome ids and are relabelled after
  clade <- function(p) {
    tips <- tax_tb %>% filter(phylum == p) %>% pull(genome_id)
    if (length(tips) == 1) tips else str_c("(", str_c(tips, collapse = ","), ")")
  }
  nwk <- backbone
  for (p in unique(tax_tb$phylum)) nwk <- str_replace(nwk, fixed(p), clade(p))
  tree <- read.tree(text = nwk)

  lab_tb <- tax_tb %>%
    mutate(pretty = if_else(genome_id %in% focal_id,
                            paste0('bolditalic("', sp, '")'),
                            paste0('italic("', sp, '")')))
  tree$tip.label <- lab_tb$pretty[match(tree$tip.label, lab_tb$genome_id)]

  # drawn as a cladogram
  P <- ggtree(tree, size = 0.3, branch.length = "none") +
    geom_tiplab(size = 2.1, parse = TRUE) + hexpand(0.8)
  tip_y_tb <- P$data %>% filter(isTip) %>% select(pretty = label, y)
  ylim_r <- c(0.4, max(tip_y_tb$y) + 0.6)

  base_theme <-
    theme_classic() +
    theme(axis.title = element_blank(), axis.text.y = element_blank(),
          axis.ticks.y = element_blank(), axis.line.y = element_blank(),
          strip.background = element_blank(), strip.clip = "off",
          axis.line.x = element_blank(), axis.ticks.x = element_blank(),
          plot.margin = margin(2, 2, 2, 2))

  # the mitogenome-encoded markers are not drawn here
  from_mitogenome <- c("CIII+CIV", "Complex I", "Complex III", "Complex IV")
  mark_order27 <- setdiff(mark_order, from_mitogenome)
  diagnostic27 <- setdiff(diagnostic, from_mitogenome)
  grp_lab <- c("H<sub>2</sub> production<br>(hydrogenosome)", "Anaerobic<br>mitochondrion",
           "Shared mitochondrial<br>components", "Oxidative<br>respiration",
           "Fermentation<br>end product")

  mark_tb <-
    all_tb %>%
    inner_join(defs_tb, by = "marker") %>%
    left_join(lab_tb %>% select(genome, pretty, phylum), by = "genome") %>%
    left_join(tip_y_tb, by = "pretty") %>%
    mutate(marker_lab = str_replace(marker, "FeFe-hydrogenase", "FeFe-Hyd"),
           group_lab = case_match(group,
             "hydrogenosome"  ~ grp_lab[1], "anaerobic mito" ~ grp_lab[2],
             "shared mito"    ~ grp_lab[3], "aerobic mito"   ~ grp_lab[4],
             "shared"         ~ grp_lab[3],
             "end products"   ~ grp_lab[5]) %>% factor(levels = grp_lab),
           call = if_else(n > 0, "Present", "Absent")) %>%
    filter(!is.na(group_lab), marker_lab %in% mark_order27) %>%
    mutate(marker_lab = factor(marker_lab, levels = mark_order27))

  E <-
    ggplot(mark_tb, aes(x = marker_lab, y = y, fill = call)) +
    geom_tile(colour = "grey40", linewidth = 0.25) +
    geom_text(data = filter(mark_tb, n > 0), aes(label = n),
              colour = "white", size = 1.7) +
    facet_nested(~ group_lab, scales = "free_x", space = "free_x",
                 nest_line = element_line(), strip = strip_nested(clip = "off")) +
    scale_fill_manual(values = c(Present = "grey25", Absent = "white")) +
    scale_x_discrete(expand = c(0, 0),
                     labels = ~ if_else(.x %in% diagnostic27, paste0("**", .x, "**"), .x)) +
    scale_y_continuous(limits = ylim_r, expand = c(0, 0)) +
    base_theme +
    theme(axis.text.x = element_markdown(angle = 45, hjust = 1, size = 5),
          strip.text = element_markdown(face = "bold", size = 5.5, lineheight = 1.15),
          panel.spacing = unit(1.15, "lines"),
          legend.title = element_blank())

  # phylum column, after the heatmap, following the house layout
  phy_tb <- mark_tb %>% distinct(pretty, y, phylum)
  Phy <-
    ggplot(phy_tb, aes(x = 1, y = y, label = phylum)) +
    geom_text(hjust = 0, size = 2.1) +
    scale_x_continuous(limits = c(1, 2.6), expand = c(0, 0)) +
    scale_y_continuous(limits = ylim_r, expand = c(0, 0)) +
    theme_void() + theme(plot.margin = margin(2, 2, 2, 0))

  tree_panel <- P + scale_y_continuous(limits = ylim_r, expand = c(0, 0)) +
    theme(plot.margin = margin(14, 0, 40, 4))

  FIG <- wrap_plots(tree_panel, E, Phy, nrow = 1, widths = c(1.22, 2.52, 0.50)) &
    theme(legend.position = "bottom", legend.justification = c(0, 1),
          legend.key.size = unit(0.30, "cm"), legend.text = element_text(size = 6),
          legend.box.spacing = unit(0.12, "cm"))

  ggsave("plots/energy_all_genomes.pdf", FIG, width = 11, height = 4.85, units = "in")
  ggsave("plots/energy_all_genomes.png", FIG, width = 11, height = 4.85,
         units = "in", dpi = 300)
  cat("supplementary energy figure written, genomes:", n_distinct(mark_tb$genome),
      " markers:", n_distinct(mark_tb$marker), "\n")
})
