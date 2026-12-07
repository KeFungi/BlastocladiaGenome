library(tidyverse)
library(tidytree)
library(ggtree)
library(gggenomes)
library(geneviewer)

source("scripts/read_species_tree.R")

# rooted on Paraphysoderma, root edge split evenly, ladderized with the outgroup at the bottom
mito_tree <-
  read.tree("paml_11sp9gene/boot.contree") %>%
  ape::root(outgroup = "Parsed1_mito", resolve.root = TRUE) %>%
  split_root_edge() %>%
  ape::ladderize(right = FALSE)

# row order of every panel, top first, read off the drawn tree
tree_order <- rev(mito_tree$tip.label[mito_tree$edge[mito_tree$edge[, 2] <= ape::Ntip(mito_tree), 2]])
names(tree_order) <- tree_order

# tip labels from metadata/mito_sources.csv
mito_source_tb <- read_csv("metadata/mito_sources.csv", show_col_types = FALSE)
mito_id_of <- c(
  "YHK116_mito"            = "Blastocladia pringsheimii|YHK116",
  "AlloATCC46923_mito"     = "Allomyces macrogynus|ATCC 46923",
  "AllarbBurma1F_mito"     = "Allomyces arbuscula|Burma 1F",
  "AlljavCaliforn12_mito"  = "Allomyces javanicus|California 12",
  "Blasp_mito"             = "Blastocladiella sp.|",
  "Blaem_mito"             = "Blastocladiella emersonii|ATCC 22665",
  "Blabri1_mito"           = "Blastocladiella britannica|JEL711",
  "Catan2_mito"            = "Catenaria anguillulae|PL171",
  "Coela_mito"             = "Coelomomyces lativittatus|ClRM-AVA-1",
  "Parsed1_mito"           = "Paraphysoderma sedebokerense|JEL821",
  "SormilCZEUM2018_mito"   = "Sorochytrium milnesiophthora|CZEUM2018")

tip_label_of <- function(ids) {
  key <- mito_id_of[ids]
  sp  <- str_remove(key, "\\|.*$")
  st  <- str_remove(key, "^.*\\|")
  known <- map2_lgl(sp, st, ~ any(mito_source_tb$species == .x &
                                    (is.na(mito_source_tb$strain) | mito_source_tb$strain == .y | .y == "")))
  if (any(!known, na.rm = TRUE))
    warning("not in mito_sources.csv: ", paste(ids[!known], collapse = ", "))
  # genus abbreviated as in scripts/read_species_tree.R; an unnamed isolate by its accession
  acc <- mito_source_tb$accession_or_library[match(str_c(sp, "|", st),
            str_c(mito_source_tb$species, "|", replace_na(mito_source_tb$strain, "")))]
  tag <- if_else(st == "" | is.na(st), replace_na(acc, ""), st)
  if_else(is.na(key), ids, str_trim(str_c(abbrev_species(sp), " ", tag)))
}
mito_tree$tip.label <- tip_label_of(mito_tree$tip.label)

# Coelomomyces branch drawn at a fifth of its length with a break
long_tip <- grep("^Co\\.", mito_tree$tip.label)
long_edge <- which(mito_tree$edge[, 2] == long_tip)
mito_tree$edge.length[long_edge] <- mito_tree$edge.length[long_edge] / 5

# y range pinned to the tips so the tree rows match the other panels
p <- ggtree(mito_tree, ladderize = FALSE) +
  geom_tiplab(size=2.5, fontface = "italic") +
  geom_treescale(x = 1.55, y = 11.3, fontsize=1.5, offset=0.1, width = 0.2) +
  xlim(0, 1.6) +
  scale_y_continuous(limits = c(0.5, ape::Ntip(mito_tree) + 0.5), expand = c(0, 0))

brk_tb <-
  p$data %>%
  filter(node %in% c(long_tip, mito_tree$edge[long_edge, 1])) %>%
  summarise(x = mean(x), y = max(y[node == long_tip]))
p <- p + geom_text(data = brk_tb, aes(x = x, y = y, label = "//"),
                   size = 3, vjust = 0.35, inherit.aes = FALSE)
p

annot_tb <-
  list.files("mito/gff", pattern = "\\.gff$", full.names = TRUE) %>%
  map(read_gff3) %>%
  bind_rows() %>%
  mutate(seq_id=factor(seq_id, levels=tree_order)) %>%
  mutate(name=str_match(name, "(^\\S+)")[,2]) %>%
  arrange(seq_id) %>%
  rowwise() %>%
  mutate(sstart=ifelse(strand=="+", start, end),
         send=ifelse(strand=="+", end, start)
         ) %>%
  select(-start, -end) %>%
  rename(start=sstart, end=send)


f_genes <-
  annot_tb %>%
  filter(type %in% c("CDS", "rRNA")) %>%
  pull(name) %>%
  unique()

rnl_cords <-
  map(tree_order, ~c(pull(filter(annot_tb, type=="gene", name=="rnl", seq_id==.x), start),
    pull(filter(annot_tb, type=="gene", name=="rnl", seq_id==.x), end)),

    )

rnl_centers <-
  map_int(rnl_cords, ~round(mean(c(.x[1], .x[2])), 0))

rnl_to_match <-
  max(rnl_centers)

indentations <-
  rnl_to_match - rnl_centers + 2

tails <-
  map_int(tree_order, ~ as.integer(max(c(filter(annot_tb, seq_id == .x)$start,
                                         filter(annot_tb, seq_id == .x)$end), na.rm = TRUE)) +
            indentations[.x])

aligned_annot_tb <-
  map_dfr(tree_order,
      ~filter(annot_tb, seq_id==.x) %>%
        mutate(start=start+indentations[.x],
               end=end+indentations[.x]
        ) %>%
        bind_rows(tibble(seq_id=.x, type="filler", start=1, end=1, name="filler")) %>%
        bind_rows(tibble(seq_id=.x, type="filler", start=indentations[.x], end=indentations[.x], name="start/end")) %>%
        bind_rows(tibble(seq_id=.x, type="filler", start=tails[.x], end=tails[.x], name="start/end"))
  )

gene_content_tb <-
  annot_tb %>%
  filter(name %in% f_genes) %>%
  group_by(seq_id, name) %>%
  # intron status for protein-coding genes only
  summarise(gene=sum(type=="gene"), CDS=sum(type=="CDS"|type=="rRNA"),
            intron=if_else(first(name) %in% c("rnl", "rns"), 0L, sum(type=="intron"))) %>%
  mutate(
    status=
      case_when(
        gene == 0 ~ "absent",
        CDS == 0 ~ "pseudogene",
        gene >= 1 & CDS>=1 & intron>=1 ~ "present with intron",
        gene >=1  & CDS>=1 & intron==0 ~ "present without intron",
        TRUE ~ "problem"
      )
  ) %>%
  pivot_wider(id_cols=1, names_from = "name", values_from = "status", values_fill = "absent")

tRNA_tb <-
  annot_tb %>%
  filter(type=="tRNA") %>%
  mutate(name=str_remove(name, "\\(.+$")) %>%
  group_by(seq_id) %>%
  filter(name!="trnX") %>%
  summarise(n_tRNA=length(unique(name)))

  library(ggnewscale)
gene_content_long_tb <-
  gene_content_tb %>%
  pivot_longer(-1, names_to = "name", values_to = "status") %>%
  mutate(intron=ifelse(status=="present with intron", TRUE, NA))

g_content <-
  ggplot(gene_content_long_tb) +
  # both present classes share one key; the intron is shown by the dot
  geom_point(aes(x=name, y=seq_id, shape=str_remove(status, " with(out)? intron")), size=4) +
  scale_shape_manual(values=c("present"=15, "pseudogene"=7, "absent"=0),
    breaks=c("present", "pseudogene", "absent"), name="status") +
  new_scale(new_aes = "shape") +
  geom_point(aes(x=name, y=seq_id, shape=intron), color="white", size=1.5) +
  # the key shows the marker as drawn, a white dot on the black square
  scale_shape_manual(values = c("TRUE"=19), labels = c("TRUE"="intron"),
                     name=NULL, na.translate=FALSE,
                     guide=guide_legend(position="bottom", order=2,
                                        override.aes=list(shape=21, fill="white",
                                                          colour="black", size=2.5))) +
  geom_text(data=tRNA_tb, aes(x="tRNA type", y=seq_id, label=n_tRNA), size=2.5) +
  geom_point(data=tRNA_tb, aes(x="tRNA type", y=seq_id), shape=0, size=4) +
  scale_x_discrete(position = "top") +
  scale_y_discrete(limits=rev(tree_order)) +
  theme_minimal() +
  theme(axis.title=element_blank(),
        axis.text.x =element_text(angle = 45, hjust = 0),
        axis.text.y=element_blank(),
        # both keys sit under the panels rather than beside them
        legend.position="bottom", legend.box="horizontal",
        legend.title=element_text(size=9), legend.text=element_text(size=8),
        legend.margin=margin(0,0,0,0), legend.box.spacing=unit(0.15,"cm"),
        plot.margin=margin(5, 34, 5, 5)) +
  ylab(NULL)

geom_point(aes(x=name, y=seq_id, shape=status))

map(f_genes, ~filter(annot_tb, name==.x) %>% group_by(seq_id) %>%
      summarise(CDS=type=="CDS"), gene=type=="gene")

mito_seq <-
  map(tree_order, ~paste0("mito/gbk/", .x, ".gb") %>%
        read_gbk() %>%
        .[[.x]]%>%
        .$ORIGIN)

mito_length <-
  map(mito_seq, ~nchar(.x))

mito_GC <-
  map(mito_seq, ~str_count(.x, "[c|g]") / (str_count(.x, "[a|t]") + str_count(.x, "[c|g]")))

mito_stats_tb <-
  tibble(seq_id=tree_order, length=mito_length, mito_GC=mito_GC) %>%
  unnest()

library(ggstance)
g_length <-
mito_stats_tb %>%
  ggplot() +
  geom_colh(aes(y=seq_id, x=length/1000), width = 0.5) +
  theme_minimal() +
  theme(axis.text.y = element_blank(), axis.text.x = element_text(size=5, angle = 0), axis.title.x = element_text(size=6, angle = 0)) +
  ylab(NULL) +
  scale_y_discrete(limits=rev(tree_order)) +
  scale_x_continuous(breaks = c(0, 50)) +
  xlab("Size (kbp)")

# ---- synteny: gene order on each mitogenome, aligned on rnl ------------------
row_of <- setNames(seq_along(tree_order), rev(tree_order))

syn_gene_tb <-
  aligned_annot_tb %>%
  ungroup() %>%
  filter(type == "gene", name %in% f_genes) %>%
  mutate(seq_id = as.character(seq_id), y = row_of[seq_id],
         x1 = pmin(start, end), x2 = pmax(start, end))

syn_track_tb <-
  aligned_annot_tb %>%
  ungroup() %>%
  # the filler at position 1 only pads the widget layout, it is not part of the genome
  filter(name != "filler") %>%
  mutate(seq_id = as.character(seq_id)) %>%
  group_by(seq_id) %>%
  summarise(x1 = min(c(start, end), na.rm = TRUE), x2 = max(c(start, end), na.rm = TRUE)) %>%
  mutate(y = row_of[seq_id])

# orientation of each gene on its track, so a strand flip between neighbours shows
syn_span_tb <-
  syn_gene_tb %>% group_by(y, name) %>%
  summarise(x1 = min(x1), x2 = max(x2), dir = sign(sum(end - start)), .groups = "drop")
gap <- 0.2
syn_ribbon_tb <-
  map_dfr(seq_len(length(tree_order) - 1), function(k) {
    inner_join(filter(syn_span_tb, y == k), filter(syn_span_tb, y == k + 1),
               by = "name", suffix = c("_lo", "_hi")) %>%
      mutate(id = str_c(k, name), inverted = dir_lo != dir_hi) %>%
      rowwise() %>%
      reframe(id, name, inverted,
              x = c(x1_lo, x2_lo, x2_hi, x1_hi),
              y = c(k + gap, k + gap, k + 1 - gap, k + 1 - gap))
  })

gene_col <- setNames(grDevices::hcl.colors(length(f_genes), "Dark 3"), sort(f_genes))

# genes as outlined arrows along the strand
arrow_poly <- function(s, e, y, h = 0.16) {
  len <- abs(e - s); hl <- min(len * 0.35, 900); d <- sign(e - s)
  b <- e - d * hl
  tibble(x = c(s, b, b, e, b, b, s), y = y + c(-h, -h, -1.7 * h, 0, 1.7 * h, h, h))
}
syn_arrow_tb <-
  syn_gene_tb %>%
  mutate(id = row_number()) %>%
  rowwise() %>%
  reframe(id, name, arrow_poly(start, end, y))

# gene names over the top track, with leaders
syn_label_tb <-
  syn_gene_tb %>%
  filter(y == max(y)) %>%
  mutate(x = (start + end) / 2) %>%
  arrange(x)
label_gap <- 1900
xl <- syn_label_tb$x
for (i in seq_along(xl)[-1]) xl[i] <- max(xl[i], xl[i - 1] + label_gap)
syn_label_tb <-
  syn_label_tb %>%
  mutate(xl = xl - mean(xl - x), y0 = y + 0.2, y1 = y + 0.5, y = y + 0.55)

g_synteny <-
  ggplot() +
  geom_polygon(data = filter(syn_ribbon_tb, !inverted), aes(x = x, y = y, group = id),
               fill = "grey75", alpha = 0.45, colour = NA) +
  # red where the gene is in opposite orientation on the two tracks
  geom_polygon(data = filter(syn_ribbon_tb, inverted), aes(x = x, y = y, group = id),
               fill = "red3", alpha = 0.45, colour = NA) +
  geom_segment(data = syn_track_tb, aes(x = x1, xend = x2, y = y, yend = y),
               colour = "grey30", linewidth = 0.25) +
  geom_polygon(data = syn_arrow_tb, aes(x = x, y = y, group = id, fill = name),
               colour = "black", linewidth = 0.15) +
  geom_segment(data = syn_label_tb, aes(x = x, xend = xl, y = y0, yend = y1),
               colour = "grey45", linewidth = 0.2) +
  geom_text(data = syn_label_tb, aes(x = xl, y = y, label = name),
            size = 2.1, angle = 60, hjust = 0, vjust = 0.5, fontface = "italic") +
  scale_fill_manual(values = gene_col, name = NULL) +
  scale_y_discrete(limits = rev(tree_order), expand = expansion(add = 0.6)) +
  scale_x_continuous(labels = function(b) b / 1000, name = "position, aligned on rnl (kbp)") +
  coord_cartesian(clip = "off") +
  theme_minimal() +
  theme(axis.title.y = element_blank(), axis.text.y = element_blank(),
        panel.grid = element_blank(), axis.title.x = element_text(size = 8),
        axis.text.x = element_text(size = 7), axis.line.x = element_line(linewidth = 0.3),
        axis.ticks.x = element_line(linewidth = 0.3),
        legend.position = "bottom", legend.text = element_text(size = 7),
        legend.key.size = unit(0.3, "cm")) +
  guides(fill = guide_legend(nrow = 2))

library(aplot)
# layout: tree, genome size, gene grid and synteny on shared rows
rows_plot <-
  insert_right(g_length, g_content + theme(legend.position = "none"), width = 6.2) %>%
  insert_right(g_synteny + theme(legend.position = "none"), width = 7) %>%
  insert_left(p, 2.85)

# status key drawn by hand: intron as a white dot in the black square
key_tb <- tibble(y = 4:1, lab = c("present", "present with intron", "pseudogene", "absent"))
status_key <-
  ggplot(key_tb, aes(x = 0, y = y)) +
  annotate("text", x = -0.15, y = 5.1, label = "status", hjust = 0, size = 3.3) +
  geom_point(data = key_tb[1:2, ], shape = 15, size = 3.2) +
  geom_point(data = key_tb[2, ], shape = 19, size = 1.1, colour = "white") +
  geom_point(data = key_tb[3, ], shape = 7, size = 3.2) +
  geom_point(data = key_tb[4, ], shape = 0, size = 3.2) +
  geom_text(aes(x = 0.18, label = lab), hjust = 0, size = 2.8) +
  scale_x_continuous(limits = c(-0.2, 2)) +
  scale_y_continuous(limits = c(0.5, 5.4)) +
  theme_void()

gene_key <- cowplot::get_plot_component(
  g_synteny + theme(legend.position = "bottom", legend.justification = "left") +
    guides(fill = guide_legend(nrow = 2)),
  "guide-box-bottom", return_all = TRUE)

# spacer under the tree and size panel, then each key under its own panel
legends <- patchwork::wrap_plots(patchwork::plot_spacer(), status_key,
                                 patchwork::wrap_elements(full = gene_key),
                                 nrow = 1, widths = c(3.6, 6.2, 7))

mito_plot1 <-
  patchwork::wrap_plots(patchwork::wrap_elements(full = ggplotify::as.grob(rows_plot)),
                        legends, ncol = 1, heights = c(1, 0.32))

ggsave("plots/mito_plot1.pdf", mito_plot1, width = 12, height = 4.6)
ggsave("plots/mito_plot1.png", mito_plot1, width = 12, height = 4.6, dpi = 300)
