library(tidyverse)
library(magrittr)
library(ape)
library(ggtree)
library(ggtext)

focal_tb <- read_csv("metadata/genome_machine.csv", show_col_types = FALSE) %>% filter(focal %in% "yes")
focal_name <- str_c("*", focal_tb$species, "* ", focal_tb$Namecode)

tre <- read.tree("rdrp_placement/grafted.tre")

# one row per RVMT tree tip: the representative row of each RCR90 cluster
info_tb <-
  read_tsv("data/rvmt/Duplopiviricetes_Info.tsv", show_col_types = FALSE) %>%
  filter(RID == RCR90) %>%
  select(label = RCR90, Family, Genus, Full_name)

# subtree: Curvulaviridae plus the five nearest lineages outside it
n_sister <- 5
curvula <- info_tb %>% filter(Family == "Curvulaviridae", label %in% tre$tip.label) %>% pull(label)
anc <- getMRCA(tre, curvula)
repeat {
  anc <- tre$edge[tre$edge[, 2] == anc, 1]
  fam <- info_tb %>% filter(label %in% extract.clade(tre, anc)$tip.label) %>% pull(Family)
  if (n_distinct(setdiff(fam, "Curvulaviridae")) >= n_sister) break
}
sub <- extract.clade(tre, anc)

lab_tb <-
  tibble(label = sub$tip.label) %>%
  left_join(info_tb, by = "label") %>%
  mutate(query = str_detect(label, "LWR"),
         lwr   = str_extract(label, "(?<=LWR)[0-9.]+"),
         kind  = case_when(query ~ focal_name,
                           !is.na(Genus) ~ "named virus (RefSeq/GenBank)",
                           TRUE ~ "metatranscriptome RdRp"),
         # RVMT family codes such as f.0107.base-Curvula are shown as given
         pretty = case_when(
           query ~ str_c("**YHK116 contig 8 RdRp** &nbsp;",
                         if_else(as.numeric(lwr) >= 0.97,
                                 str_c("<span style='color:red'>LWR ", lwr, "</span>"),
                                 str_c("LWR ", lwr))),
           !is.na(Genus) ~ str_c("_", str_replace_all(Genus, "_", " "), "_"),
           TRUE ~ str_c(Family, " ", label)))

kind_lv <- c(focal_name, "named virus (RefSeq/GenBank)",
             "metatranscriptome RdRp")
lab_tb %<>% mutate(kind = factor(kind, levels = kind_lv))

p <- ggtree(sub, size = 0.4) %<+% lab_tb
xmax <- max(p$data$x, na.rm = TRUE)

A <- p +
  # metatranscriptome tips carry no symbol; only the query and the named viruses do
  geom_point(data = . %>% filter(isTip, query),
             aes(shape = kind, fill = kind), size = 2.4, stroke = 0.4) +
  geom_richtext(data = . %>% filter(isTip),
                aes(x = x + xmax * 0.02, label = pretty),
                hjust = 0, size = 2.6, fill = NA, label.color = NA,
                label.padding = unit(0, "lines")) +
  scale_shape_manual(values = c(24, 21), name = NULL, na.translate = FALSE, drop = TRUE) +
  scale_fill_manual(values = c("black", "grey80"), name = NULL, na.translate = FALSE, drop = TRUE) +
  geom_treescale(x = 0, y = Ntip(sub) + 0.5, width = 0.2, fontsize = 3, offset = 0.6) +
  guides(shape = guide_legend(override.aes = list(size = 2.8))) +
  theme(legend.position = "top",
        legend.text = element_markdown(size = 9),
        plot.margin = margin(5, 10, 5, 10)) +
  hexpand(0.6, direction = 1)

ggsave("plots/placement_rvmt.pdf", A, width = 8, height = 8.5)
ggsave("plots/placement_rvmt.png", A, width = 8, height = 8.5, dpi = 200)

cat("tips plotted:", Ntip(sub), " named:", sum(!is.na(lab_tb$Genus)), "\n")
