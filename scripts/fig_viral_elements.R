library(tidyverse)
library(magrittr)
library(ggtree)
library(patchwork)
library(khroma)
library(ggtext)

# counts from tables/marker_score_long.csv


genome_tb <-
  read_csv("metadata/genome_machine.csv", show_col_types = FALSE) %>%
  filter(set != "none")
focal_tb <- genome_tb %>% filter(focal %in% "yes")
stats_tb <- read_csv("tables/genome_stats.csv", show_col_types = FALSE)

# analysis set: ViralRecall regions supported by a curated hallmark
gv_tb <-
  map_dfr(Sys.glob("viralrecall/out/*_summary.tsv"), read_tsv,
          show_col_types = FALSE) %>%
  filter(!is.na(NCLDV_markers),
         Predicted_order %in% c("Imitervirales", "Pandoravirales")) %>%
  mutate(stem = str_remove(file, "\\.(genomic\\.)?fasta$")) %>%
  left_join(genome_tb %>%
              transmute(stem = str_remove(basename(fastapath), "\\.(genomic\\.)?fasta$"),
                        genome = label),
            by = "stem") %>%
  select(genome, contig, region = num_viral_region, vstart, vend, vir_length,
         num_prots, num_viral_hits, score, NCLDV_markers,
         order = Predicted_order, confidence = Order_confidence)

fai_tb   <- read_tsv(str_c(focal_tb$fastapath, ".fai"), col_names = FALSE,
                     show_col_types = FALSE) %>%
  transmute(scaffold = X1, len = X2)

# the five NCLDV core genes plus the RNA virus RdRp
vclass <- c("mcp", "D5", "A32", "PolB", "VLTF3", "RdRp")
# khroma Okabe-Ito palette
vcol <- setNames(colour("okabeitoblack")(length(vclass)), vclass)

# ---- tree, rooted on Paraphysoderma ------------------------------------------
source("scripts/read_species_tree.R")

# the RdRp comes from RdRpCATCH, kept where at least two of its eight databases agree
rdrp_tb <-
  read_csv("tables/rdrpcatch_genomes.csv", show_col_types = FALSE) %>%
  mutate(genome = abbrev_species(genome), scaffold = contig,
         start = as.numeric(start), marker = "RdRp") %>%
  select(genome, scaffold, start, marker)
tree <- read_species_tree()
# keep only the tips the genome table still lists; the focal tip carries a .0 suffix
tree <- ape::keep.tip(tree,
  tibble(label = tree$tip.label) %>%
    mutate(gid = label %>% str_remove("\\.proteins$") %>% str_remove("\\.0$")) %>%
    filter(gid %in% str_remove(genome_tb$Genomeid, "\\.final$")) %>% pull(label))

tip_tb <-
  tibble(label = tree$tip.label) %>%
  mutate(genome_id = label %>% str_remove("\\.proteins$") %>% str_remove("\\.0$")) %>%
  left_join(stats_tb, by = "genome_id") %>%
  mutate(abbrev = abbrev_species(species),
         pretty = if_else(genome_id == focal_tb$Namecode,
                          paste0('bolditalic("', abbrev, '")'),
                          paste0('italic("', abbrev, '")')))
tree$tip.label <- tip_tb$pretty[match(tree$tip.label, tip_tb$label)]

P <- ggtree(tree, linewidth = 0.4) + geom_tiplab(size = 3.4, parse = TRUE) + hexpand(0.75)
tip_y_tb <- P$data %>% filter(isTip) %>% select(pretty = label, y)
ylim_r <- c(0.4, max(tip_y_tb$y) + 0.6)

base_theme <-
  theme_classic() +
  theme(axis.title = element_blank(), axis.text.y = element_blank(),
        axis.ticks.y = element_blank(), axis.line.y = element_blank(),
        strip.text = element_text(face = "bold", size = 9),
        strip.background = element_blank(), strip.clip = "off",
        plot.margin = margin(5, 6, 5, 0))

# ---- (A) markers per genome, stacked by domain class -------------------------
# ViralRecall hallmark hits in called regions, filtered at Aylward's per-marker cutoffs
CUT <- c(mcp = 80, D5 = 80, A32 = 80, PolB = 150, VLTF3 = 80)

vr_stem <- function(x) str_remove(basename(x), "[.](genomic|final)$")
vr_key_tb <-
  genome_tb %>%
  transmute(genome = label,
            stem = vr_stem(str_remove(basename(fastapath), "[.](genomic[.])?fasta$")))

vr_read <- function(pat, ...) {
  map_dfr(Sys.glob(file.path("viralrecall/out", pat)), function(f) {
    read_tsv(f, show_col_types = FALSE, ...) %>%
      mutate(stem = vr_stem(str_remove(basename(f), pat_suffix)))
  })
}
pat_suffix <- "_NCLDV_markers[.]tsv$"
vr_mark_tb <- vr_read("*_NCLDV_markers.tsv")
pat_suffix <- "_viralregions[.]annot[.]tsv$"
vr_ann_tb <- vr_read("*_viralregions.annot.tsv")

core_all_tb <-
  vr_ann_tb %>%
  select(stem, contig, query, start = pstart, end = pend) %>%
  inner_join(vr_mark_tb %>% select(stem, query, marker = HMM_hit, bitscore),
             by = c("stem", "query")) %>%
  filter(marker %in% names(CUT), bitscore >= CUT[marker]) %>%
  left_join(vr_key_tb, by = "stem") %>%
  mutate(scaffold = contig, cds = query,
         start = as.numeric(start), end = as.numeric(end)) %>%
  inner_join(gv_tb %>% select(genome, scaffold = contig, region, vstart, vend),
             by = c("genome", "scaffold"), relationship = "many-to-many") %>%
  filter(start >= vstart, start <= vend)

# the two tables the analysis reads from
gv_tb %>% semi_join(core_all_tb, by = c("genome", "contig" = "scaffold", "region")) %>%
  write_csv("tables/viral_regions.csv")
core_all_tb %>%
  transmute(genome, contig = scaffold, region, marker, cds, start, end, bitscore) %>%
  arrange(genome, contig, start) %>%
  write_csv("tables/viral_region_genes.csv")

viral_gene_tb <-
  bind_rows(core_all_tb %>% transmute(genome, marker, gene = cds,
                                      scaffold, start = as.numeric(start)),
            rdrp_tb %>% transmute(genome, marker, gene = paste0(scaffold, ":", start)))

vir_long_tb <-
  viral_gene_tb %>%
  filter(genome %in% genome_tb$label[genome_tb$ingroup == "yes"]) %>%
  count(genome, marker, name = "n") %>%
  left_join(genome_tb %>% select(genome = label, genome_id = Genomeid), by = "genome") %>%
  mutate(genome_id = if_else(genome_id == focal_tb$Genomeid, focal_tb$Namecode, genome_id)) %>%
  left_join(tip_tb %>% select(genome_id, pretty), by = "genome_id") %>%
  left_join(tip_y_tb, by = "pretty") %>%
  transmute(y, class = factor(marker, levels = rev(vclass)), n)

# legend lists only the markers that appear
vshow <- vclass[vclass %in% (vir_long_tb %>% filter(n > 0) %>% pull(class) %>% as.character())]

A <-
  ggplot(vir_long_tb, aes(x = n, y = y, fill = class)) +
  geom_col(width = 0.68, colour = "white", linewidth = 0.3, orientation = "y") +
  scale_fill_manual(values = vcol, breaks = vclass, drop = FALSE, name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.20)), limits = c(0, NA),
                     n.breaks = 4) +
  scale_y_continuous(limits = ylim_r, expand = c(0, 0)) +
  facet_wrap(~ "Viral marker count") +
  base_theme +
  theme(axis.text.x = element_text(size = 8), legend.title = element_blank()) +
  guides(fill = "none")

tree_panel <- function(top, bottom) {
  P + scale_y_continuous(limits = ylim_r, expand = c(0, 0)) +
    theme(plot.margin = margin(top, 0, bottom, 5))
}

# ---- (B) marker positions on the Blastocladia contigs ------------------------

loci_tb <-
  bind_rows(core_all_tb %>% filter(genome == focal_tb$label) %>%
              transmute(scaffold, start = as.numeric(start), marker),
            rdrp_tb %>% filter(genome == focal_tb$label) %>%
              transmute(scaffold, start, marker)) %>%
  transmute(scaffold, start, class = factor(marker, levels = vclass)) %>%
  distinct() %>%
  left_join(fai_tb, by = "scaffold")

keep_ctg <- c(gv_tb$contig[gv_tb$genome == focal_tb$label],
              loci_tb$scaffold[loci_tb$class == "RdRp"])

ctg_tb <-
  loci_tb %>% filter(scaffold %in% keep_ctg) %>%
  distinct(scaffold, len) %>% arrange(desc(len)) %>%
  mutate(y = rev(seq_len(n())),
         lab = str_replace(scaffold, "scaffold_", "contig ")) %>%
  # giant virus contigs labelled Mycodnaviridae, from the GVOG7 placement
  left_join(gv_tb %>% filter(genome == focal_tb$label) %>%
              transmute(scaffold = contig, order = "Mycodnaviridae"), by = "scaffold") %>%
  # the RdRp contig labelled for its RNA virus
  mutate(order = case_when(!is.na(order) ~ order,
                           scaffold %in% loci_tb$scaffold[loci_tb$class == "RdRp"] ~ "RNA virus",
                           TRUE ~ ""))

loci_tb %<>% filter(scaffold %in% keep_ctg) %>%
  left_join(ctg_tb %>% select(scaffold, y), by = "scaffold") %>%
  # spread markers that fall within 12 kb of each other symmetrically about the mean
  arrange(scaffold, start) %>%
  group_by(scaffold) %>%
  mutate(grp = cumsum(c(TRUE, diff(start) > 6000))) %>%
  group_by(scaffold, grp) %>%
  mutate(nudged = pmax(mean(start) + (row_number() - (n() + 1) / 2) * 4500, 1)) %>%
  ungroup() %>%
  mutate(class = factor(class, levels = vclass))

# positions and colours, shared with the genome landscape figure
loci_tb %>% transmute(scaffold, start, class, colour = vcol[as.character(class)]) %>%
  arrange(scaffold, start) %>%
  write_csv("tables/viral_element_positions.csv")

B <-
  ggplot() +
  geom_segment(data = ctg_tb, aes(x = 0, xend = len / 1000, y = y, yend = y),
               colour = "grey85", linewidth = 3.0, lineend = "round") +
  # hollow triangles, nudged apart within a few kb
  geom_point(data = loci_tb, aes(x = nudged / 1000, y = y, colour = class),
             shape = 6, size = 3.1, stroke = 0.9) +
  geom_text(data = ctg_tb, aes(x = len / 1000, y = y, label = order),
            hjust = 0, nudge_x = 12, size = 2.9, colour = "grey25") +
  scale_colour_manual(values = vcol, breaks = vshow, name = NULL,
                      guide = guide_legend(nrow = 1,
                                           override.aes = list(size = 3.6, stroke = 1.1))) +
  # right expansion leaves room for the longest contig label
  scale_x_continuous(expand = expansion(mult = c(0.01, 0.17)),
                     limits = c(0, max(ctg_tb$len) / 1000),
                     n.breaks = 6, name = "position on contig (kb)") +
  # the order label is drawn at a fixed text size, so it can reach past the panel
  coord_cartesian(clip = "off") +
  scale_y_continuous(breaks = ctg_tb$y, labels = ctg_tb$lab,
                     expand = expansion(add = 0.25)) +
  facet_wrap(~ str_c("Marker position on the *", focal_tb$label, "* ", focal_tb$Namecode, " contigs")) +
  theme_classic() +
  theme(axis.title.y = element_blank(),
        axis.title.x = element_text(size = 9),
        axis.text = element_text(size = 8.5),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        panel.grid.major.x = element_line(colour = "grey93", linewidth = 0.3),
        strip.text = element_markdown(face = "bold", size = 9),
        strip.background = element_blank(), strip.clip = "off",
        plot.margin = margin(5, 6, 5, 5))

# ---- (C) the contig carrying a complete set of the five core genes -----------
CTG <- "scaffold_15"
WIN <- 5000
GENOME_GC <- 63.6
GENOME_SNP <- 15.24
ctg_len <- fai_tb %>% filter(scaffold == CTG) %>% pull(len)
bins_tb <-
  tibble(start = seq(0, ctg_len - 1, by = WIN)) %>%
  mutate(end = pmin(start + WIN, ctg_len), mid = (start + end) / 2,
         bin = row_number() - 1)

ctg_seq <- { f <- read_lines(focal_tb$fastapath)
             h <- which(str_starts(f, ">"))
             i <- h[str_extract(str_remove(f[h], ">"), "^\\S+") == CTG]
             j <- h[h > i][1]
             str_c(f[(i + 1):(if (is.na(j)) length(f) else j - 1)], collapse = "") }

# reference lines are the whole-genome values, computed here rather than pinned
asm <- read_lines(focal_tb$fastapath)
asm_seq <- asm[!str_starts(asm, ">")]
GENOME_GC <- 100 * sum(str_count(asm_seq, "[GCgc]")) /
  sum(str_count(asm_seq, "[ACGTacgt]"))

gc_tb <-
  bins_tb %>% rowwise() %>%
  mutate(gc = { x <- str_sub(ctg_seq, start + 1, end)
                100 * str_count(x, "[GCgc]") / max(str_count(x, "[ACGTacgt]"), 1) }) %>%
  ungroup()

site_tb <-
  system2("gzcat", "haplotypecaller_final/YHK116.final.info.hardfiltered.vcf.gz",
          stdout = TRUE) %>%
  keep(~ str_starts(.x, str_c(CTG, "\t"))) %>%
  str_split_fixed("\t", 9) %>% as_tibble(.name_repair = "minimal") %>%
  set_names(c("c", "pos", "id", "ref", "alt", "qual", "filt", "info", "rest")) %>%
  transmute(pos = as.numeric(pos),
            dp = as.numeric(str_extract(info, "(?<=(^|;)DP=)\\d+"))) %>%
  mutate(bin = pmin(pos %/% WIN, nrow(bins_tb) - 1)) %>%
  group_by(bin) %>%
  summarise(snp_kb = n() / (WIN / 1000), depth = median(dp), .groups = "drop") %>%
  right_join(bins_tb, by = "bin") %>% replace_na(list(snp_kb = 0))

gene_tb <-
  read_tsv(focal_tb$gffpath, comment = "#",
           col_names = FALSE, show_col_types = FALSE) %>%
  filter(X1 == CTG, X3 == "gene") %>% transmute(gs = X4, ge = X5) %>%
  { g <- .; bins_tb %>% rowwise() %>%
      mutate(n = sum(g$gs <= end & g$ge >= start)) %>% ungroup() }

core_tb <-
  core_all_tb %>%
  filter(genome == focal_tb$label, scaffold == CTG) %>%
  transmute(mid = (start + end) / 2, marker = factor(marker, levels = vclass))

# position on x, tracks stacked, axis on the bottom track only
trk <- function(p, lab, last = FALSE) p +
  scale_x_continuous(limits = c(0, ctg_len), expand = expansion(mult = 0.012),
                     labels = ~ .x / 1000) +
  coord_cartesian(clip = "off") +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.06)),
                     breaks = scales::breaks_pretty(3)) +
  base_theme + ylab(lab) +
  xlab(if (last) "Position on contig (kb)" else NULL) +
  theme(axis.text = element_text(size = 8), axis.title.y = element_text(size = 8.5),
        # base_theme blanks these for the heatmaps in A and B; line tracks need them
        axis.text.y = element_text(size = 8), axis.ticks.y = element_line(linewidth = 0.3),
        axis.line.y = element_line(linewidth = 0.3),
        plot.margin = margin(1, 6, 1, 2),
        axis.title.x = if (last) element_text(size = 9) else element_blank(),
        axis.text.x  = if (last) element_text(size = 8) else element_blank(),
        axis.ticks.x = if (last) element_line(linewidth = 0.3) else element_blank())

# same hollow triangles as panel B, nudged apart where two genes nearly coincide
core_tb %<>% arrange(mid) %>%
  mutate(grp = cumsum(c(TRUE, diff(mid) > 6000))) %>%
  group_by(grp) %>%
  mutate(nudged = pmax(mean(mid) + (row_number() - (n() + 1) / 2) * 4500, 1)) %>%
  ungroup()

C1 <- trk(ggplot(core_tb, aes(nudged, 0)) +
            geom_point(aes(colour = marker), shape = 6, size = 3.1, stroke = 0.9) +
            scale_colour_manual(values = vcol, breaks = vclass, drop = FALSE,
                                aesthetics = "colour", guide = "none") +
            scale_y_continuous(limits = c(-1.3, 1.3), expand = c(0, 0)),
          "GEVE genes") +
  scale_y_continuous(limits = c(-1.3, 1.3), expand = c(0, 0)) +
  ggtitle(str_c("*", focal_tb$label, "* ", focal_tb$Namecode, " ",
                str_replace(CTG, "scaffold_", "contig "))) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank(),
        plot.title = element_markdown(size = 10, face = "bold", hjust = 0.5))
C2 <- trk(ggplot(gc_tb, aes(mid, gc)) +
            geom_hline(yintercept = GENOME_GC, linetype = "dashed",
                       colour = "grey60", linewidth = 0.3) +
            geom_line(linewidth = 0.3), "GC (%)") +
  scale_y_continuous(limits = c(0, 100), expand = c(0, 0),
                     breaks = c(0, 50, 100))
C3 <- trk(ggplot(site_tb, aes(mid, snp_kb)) +
            geom_hline(yintercept = GENOME_SNP, linetype = "dashed",
                       colour = "grey60", linewidth = 0.3) +
            geom_line(linewidth = 0.3), "SNPs (per kb)")
# samtools depth -a when available, otherwise depth at variant sites
dpath <- str_c("coverage/", CTG, ".depth")
dep_tb <- if (file.exists(dpath)) {
  read_tsv(dpath, col_names = c("c", "pos", "dp"), show_col_types = FALSE) %>%
    mutate(bin = pmin(pos %/% WIN, nrow(bins_tb) - 1)) %>%
    group_by(bin) %>% summarise(depth = mean(dp), .groups = "drop") %>%
    right_join(bins_tb, by = "bin")
} else site_tb %>% filter(!is.na(depth))
# genome mean from the same per-site file the track is drawn from
GENOME_DEPTH <- as.numeric(read_lines("coverage/genome_mean.txt")[1])
C4 <- trk(ggplot(dep_tb, aes(mid, depth)) +
            geom_hline(yintercept = GENOME_DEPTH, linetype = "dashed",
                       colour = "grey60", linewidth = 0.3) +
            geom_line(linewidth = 0.3),
          if (file.exists(dpath)) "Depth" else "Depth\n(variant sites)")
C5 <- trk(ggplot(gene_tb, aes(mid, n / (WIN / 1000))) +
            geom_col(width = WIN, fill = "grey45"),
          "Fungal genes\n(per kb)", last = TRUE)

Cpanel <- C1 / C2 / C3 / C4 / C5 +
  plot_layout(heights = c(0.26, 0.55, 0.55, 0.55, 0.55))

top_row <- wrap_plots(tree_panel(4, 8), A, nrow = 1,
                      widths = c(0.95, 1.20))

left_col <- free(top_row) / B + plot_layout(heights = c(0.85, 1.20))

FIG <- wrap_plots(left_col, Cpanel, nrow = 1, widths = c(1.50, 1.00)) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = list(c("A", "", "B", "C", "", "", "", ""))) &
  theme(plot.tag = element_text(size = 12, face = "bold"),
        legend.position = "bottom", legend.direction = "horizontal",
        legend.title = element_blank(),
        legend.key.size = unit(0.42, "cm"),
        legend.text = element_text(size = 9),
        legend.box.spacing = unit(0.18, "cm"),
        legend.margin = margin(0, 0, 0, 0))

ggsave("plots/viral_elements.pdf", FIG, width = 9.0, height = 5.6, units = "in")
ggsave("plots/viral_elements.png", FIG, width = 9.0, height = 5.6, units = "in", dpi = 300)
cat("viral figure written, loci:", nrow(loci_tb), "on", nrow(ctg_tb), "contigs\n")
