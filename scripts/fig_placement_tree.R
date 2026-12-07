library(tidyverse)
library(magrittr)
library(ape)
library(ggtree)
library(ggtext)

focal_tb <- read_csv("metadata/genome_machine.csv", show_col_types = FALSE) %>% filter(focal %in% "yes")
focal_name <- str_c("*", focal_tb$species, "* ", focal_tb$Namecode)

tre <- read.tree("mycodnaviridae/placement/grafted.tre")
wt_tb  <- read_tsv("mycodnaviridae/placement/placement_weights.tsv",
                show_col_types = FALSE)

myco_ref <- grep("Blastocladiomycota_virus|Chytridiomycota_virus", tre$tip.label, value = TRUE)
fungal   <- getMRCA(tre, myco_ref)
# one node up, so the sister group of the fungal clade is in the picture
anc  <- tre$edge[tre$edge[, 2] == fungal, 1]
sub  <- extract.clade(tre, anc)

lab_tb <-
  tibble(label = sub$tip.label) %>%
  mutate(query   = str_detect(label, "LWR"),
         lwr     = if_else(query, str_extract(label, "(?<=LWR)[0-9.]+"), NA_character_),
         contig  = if_else(query, str_extract(label, "^scaffold_\\d+"), NA_character_),
         marker  = if_else(query, str_extract(label, "(?<=_)[A-Za-z0-9]+(?=__LWR)"), NA_character_),
         kind    = case_when(query ~ focal_name,
                             label %in% myco_ref ~ "Mycodnaviridae (Myers et al. 2026)",
                             TRUE ~ "reference genome"),
         pretty  = case_when(
           # a confident placement is called out in red
           query ~ str_c("**YHK116 ", str_replace(contig, "_", " "), " ", marker, "** &nbsp;",
                         if_else(as.numeric(lwr) >= 0.97,
                                 str_c("<span style='color:red'>LWR ", lwr, "</span>"),
                                 str_c("LWR ", lwr))),
           label == "Allomyces_arbuscula_Burma_1F_Blastocladiomycota_virus" ~
             "_Allomyces arbuscula_ Burma 1F mycodnavirus",
           label == "Allomyces_javanicus_California_12_Blastocladiomycota_virus" ~
             "_Allomyces javanicus_ California 12 mycodnavirus",
           label == "Blyttiomyces_helicus_Chytridiomycota_virus" ~
             "_Blyttiomyces helicus_ mycodnavirus",
           label == "Chytriomyces_hyalinus_JEL345_Chytridiomycota_virus" ~
             "_Chytriomyces hyalinus_ JEL345 mycodnavirus",
           label == "Synchytrium_microbalum_JEL0517_Chytridiomycota_virus" ~
             "_Synchytrium microbalum_ JEL0517 mycodnavirus",
           TRUE ~ str_replace_all(label, "_", " ")))

kind_lv <- c(focal_name, "Mycodnaviridae (Myers et al. 2026)", "reference genome")
lab_tb %<>% mutate(kind = factor(kind, levels = kind_lv))

p <- ggtree(sub, size = 0.4) %<+% lab_tb

# ultrafast bootstrap of the published tree, on the reference nodes only
sup_tb <-
  p$data %>%
  filter(!isTip, !is.na(label), label != "") %>%
  mutate(sup = suppressWarnings(as.numeric(label))) %>%
  filter(!is.na(sup), sup >= 70)

xmax <- max(p$data$x, na.rm = TRUE)

A <- p +
  # reference genomes carry no symbol; only the queries and the Myers genomes do
  geom_point(data = . %>% filter(isTip, kind != "reference genome"),
             aes(shape = kind, fill = kind), size = 2.4, stroke = 0.4) +
  geom_richtext(data = . %>% filter(isTip),
                aes(x = x + xmax * 0.02, label = pretty),
                hjust = 0, size = 3.1, fill = NA, label.color = NA,
                label.padding = unit(0, "lines")) +
  geom_text(data = sup_tb, aes(x = x, y = y, label = round(sup)),
            size = 2.5, hjust = 1.15, vjust = -0.4, colour = "grey30") +
  scale_shape_manual(values = c(24, 21), name = NULL, na.translate = FALSE, drop = TRUE) +
  scale_fill_manual(values = c("black", "grey80"), name = NULL, na.translate = FALSE, drop = TRUE) +
  geom_treescale(x = 0, y = Ntip(sub) * 0.02, width = 0.2, fontsize = 3, offset = 0.6) +
  guides(shape = guide_legend(override.aes = list(size = 2.8))) +
  theme(legend.position = "top",
        legend.text = element_markdown(size = 9),
        plot.margin = margin(5, 10, 5, 10)) +
  hexpand(1.15, direction = 1)

ggsave("plots/placement_gvog7.pdf", A, width = 9, height = 6.5)
ggsave("plots/placement_gvog7.png", A, width = 9, height = 6.5, dpi = 200)

cat("tips plotted:", Ntip(sub), " queries:", sum(lab_tb$query), "\n")
cat("queries not in this subtree:\n")
wt_tb %>% filter(!str_c(query, "__LWR", formatC(lwr, format = "f", digits = 2)) %in% sub$tip.label) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>% print()
