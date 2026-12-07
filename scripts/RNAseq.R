library(DESeq2)
library(tximport)
library(tidyverse)
library(magrittr)
library(topGO)
library(goseq)
library(pheatmap)
library(cowplot)
library(gridExtra)

focal_tb <- read_csv("metadata/genome_machine.csv", show_col_types = FALSE) %>% filter(focal %in% "yes")
anno_path <- str_c("funannotate_genome/annotate_results/", str_replace_all(focal_tb$Strain, " ", "_"), ".annotations.txt")
eggnog_path <- str_c("eggnog/", focal_tb$eggnogid, ".emapper.annotations")

samples_tb <-
  read_csv("metadata/rnaseq_samples.csv", show_col_types = FALSE) %>%
  mutate(condition = factor(condition, levels = c("Bench", "GasPak"))) %>%
  column_to_rownames("run")
seq <- rownames(samples_tb)

files <- paste0("RNAseq/quant/", seq, "_quant/quant.sf")
names(files) <- seq

anno_tb <- read_tsv(anno_path, show_col_types = FALSE)

txi <- tximport(files, type = "salmon", txOut = TRUE)
dds <- DESeqDataSetFromTximport(txi, colData = samples_tb, design = ~ condition)
dds <- dds[rowSums(counts(dds) >= 10) >= 2, ]
dds <- DESeq(dds)

res <- results(dds, contrast = c("condition", "GasPak", "Bench"))
resLFC <- lfcShrink(dds, coef = "condition_GasPak_vs_Bench", type = "apeglm")

DESeq2_tb <-
  res %>%
  as.data.frame() %>%
  rownames_to_column("TranscriptID") %>%
  as_tibble()

# the DE table scripts/fig_central_metabolism.R reads
DESeq2_tb %>%
  left_join(resLFC %>% as.data.frame() %>% rownames_to_column("TranscriptID") %>%
              transmute(TranscriptID, log2FoldChange_shrunk = log2FoldChange),
            by = "TranscriptID") %>%
  write_tsv("RNAseq/DESeq2.p.tsv")

# the DE result joined to the funannotate annotation
DESeq2_tb %>%
  left_join(anno_tb, by = "TranscriptID") %>%
  dplyr::select(-gDNA, -mRNA, -`CDS-transcript`, -Translation) %>%
  write_tsv("RNAseq/top_diff_annotation.tsv")

# significant genes, annotation joined, most significant first
read_tsv("RNAseq/top_diff_annotation.tsv", show_col_types = FALSE) %>%
  filter(!is.na(padj), padj < 0.01) %>%
  mutate(direction = if_else(log2FoldChange > 0, "up in anaerobic", "down in anaerobic")) %>%
  dplyr::select(GeneID, TranscriptID, direction, baseMean, log2FoldChange, padj,
         Contig, Start, Stop, Strand, Name, Product, EC_number, PFAM, InterPro,
         `GO Terms`) %>%
  arrange(padj) %>%
  write_csv("tables/de_significant.csv")

vsd <- vst(dds, blind = FALSE)

pca_tb <-
  plotPCA(vsd, intgroup = "condition", returnData = TRUE) %>%
  as_tibble(rownames = "run") %>%
  mutate(condition = case_match(condition,
                                "Bench" ~ "Aerobic (bench)",
                                "GasPak" ~ "Anaerobic (GasPak)"))

pct_var <- round(100 * attr(plotPCA(vsd, intgroup = "condition", returnData = TRUE), "percentVar"))

A <-
  ggplot(pca_tb, aes(x = PC1, y = PC2, fill = condition)) +
  geom_point(shape = 21, size = 5, colour = "black") +
  scale_fill_manual(values = c("Aerobic (bench)" = "white", "Anaerobic (GasPak)" = "grey40")) +
  scale_x_continuous(expand = expansion(mult = 0.25)) +
  scale_y_continuous(expand = expansion(mult = 0.25)) +
  xlab(paste0("PC1 (", pct_var[1], "%)")) +
  ylab(paste0("PC2 (", pct_var[2], "%)")) +
  theme_classic() +
  theme(legend.position = "top", legend.title = element_blank())

ma_tb <-
  resLFC %>%
  as.data.frame() %>%
  rownames_to_column("TranscriptID") %>%
  as_tibble() %>%
  mutate(sig = ifelse(!is.na(padj) & padj < 0.01, "padj < 0.01", "n.s."))

B <-
  ggplot(ma_tb, aes(x = baseMean, y = log2FoldChange, colour = sig)) +
  geom_point(size = 0.5, alpha = 0.5) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  scale_x_log10(expand = expansion(mult = 0.06)) +
  scale_colour_manual(values = c("padj < 0.01" = "black", "n.s." = "grey75")) +
  xlab("Mean normalised count") +
  ylab(bquote("Anaerobic / aerobic (" * log[2] ~ "fold change, shrunk)")) +
  theme_classic() +
  theme(legend.position = "top", legend.title = element_blank(),
        axis.title.y = element_text(size = 12))

samp_dist <- dist(t(assay(vsd)))
samp_mat <- as.matrix(samp_dist)
rownames(samp_mat) <- paste(ifelse(vsd$condition == "Bench", "Aerobic", "Anaerobic"), colnames(vsd), sep = " - ")
colnames(samp_mat) <- rownames(samp_mat)

pdf("plots/sample_distance.pdf", width = 6 * 1.2, height = 5 * 1.2)
pheatmap(samp_mat, clustering_distance_rows = samp_dist, clustering_distance_cols = samp_dist,
         col = colorRampPalette(rev(RColorBrewer::brewer.pal(9, "Greys")))(255))
dev.off()

png("plots/sample_distance.png", width = 6 * 1.2, height = 5 * 1.2, units = "in", res = 200)
pheatmap(samp_mat, clustering_distance_rows = samp_dist, clustering_distance_cols = samp_dist,
         col = colorRampPalette(rev(RColorBrewer::brewer.pal(9, "Greys")))(255))
dev.off()

QC <- plot_grid(A, B, nrow = 1, labels = "AUTO", rel_widths = c(1, 1.2))
ggsave("plots/rnaseq_qc.pdf", QC, width = 10 * 1.2, height = 4.5 * 1.2, units = "in")
ggsave("plots/rnaseq_qc.png", QC, width = 10 * 1.2, height = 4.5 * 1.2, units = "in", dpi = 200)

# ------------------------------------------------------------ GO table (go_table)

# transcript to GO map for topGO
anno_tb %>%
  dplyr::select(TranscriptID, `GO Terms`) %>%
  rowwise() %>%
  mutate(GoCol = str_extract_all(`GO Terms`, "GO\\:[0-9]{7}")) %>%
  mutate(GoCol = paste0(GoCol, collapse = ", ")) %>%
  dplyr::select(-`GO Terms`) %>%
  write_tsv("RNAseq/gene2go.tsv", col_names = NA)

geneID2GO <- readMappings("RNAseq/gene2go.tsv")

geneList <- DESeq2_tb$padj
names(geneList) <- DESeq2_tb$TranscriptID
geneList <- geneList[!is.na(geneList)]

GOdata <- new("topGOdata",
              description = "GO analysis",
              ontology = "BP",
              allGenes = geneList,
              geneSel = function(allScore) return(allScore < 0.01),
              annot = annFUN.gene2GO,
              gene2GO = geneID2GO)

resultKS <- runTest(GOdata, statistic = "ks")

GO_tb <-
  GenTable(GOdata, KS = resultKS, orderBy = "KS", topNodes = 30) %>%
  as_tibble() %>%
  head(9) %>%
  mutate(Term = Term(GOTERM[GO.ID])) %>%
  transmute(`GO ID` = GO.ID,
            Term = Term,
            `Genes (sig / annotated)` = paste0(Significant, " / ", Annotated),
            `p-value` = KS)

write_csv(GO_tb, "tables/go_enrichment.csv")

go_table <- tableGrob(GO_tb, rows = NULL,
                theme = ttheme_minimal(base_size = 10,
                                       core = list(fg_params = list(hjust = 0, x = 0.02)),
                                       colhead = list(fg_params = list(fontface = "bold", hjust = 0, x = 0.02))))

ggsave("plots/go_enrichment_table.pdf", go_table, width = 9 * 1.2, height = 2.8 * 1.2, units = "in")
ggsave("plots/go_enrichment_table.png", go_table, width = 9 * 1.2, height = 2.8 * 1.2, units = "in", dpi = 200)

# --------------------------------------------------- kegg enrichment (Fig 4)

KO_raw_tb <- read_tsv("RNAseq/kegg/KO.tsv", col_names = FALSE, show_col_types = FALSE)

KO_metabo_map_tb <-
  KO_raw_tb %>%
  filter(X1 == "Metabolism") %>%
  dplyr::select(X6, X2, X4) %>%
  separate(col = X6, "KO", " ") %>%
  separate(col = X2, "KEGGlv1", " ") %>%
  separate(col = X4, "KEGGlv2", " ")

KO_metabo_anno_tb <-
  KO_raw_tb %>%
  filter(X1 == "Metabolism") %>%
  dplyr::select(X2, X4) %>%
  unique() %>%
  separate(col = X2, c("KEGGlv1", "KEGGlv1_anno"), " ", extra = "merge") %>%
  separate(col = X4, c("KEGGlv2", "KEGGlv2_anno"), " ", extra = "merge")

# KO assignments from eggNOG-mapper (current annotation) rather than BlastKOALA
eggKO_tb <-
  read_tsv(eggnog_path, comment = "##", show_col_types = FALSE) %>%
  dplyr::rename(TranscriptID = `#query`) %>%
  dplyr::select(TranscriptID, KEGG_ko) %>%
  filter(KEGG_ko != "-") %>%
  separate_longer_delim(KEGG_ko, ",") %>%
  mutate(KO = str_remove(KEGG_ko, "^ko:")) %>%
  dplyr::select(TranscriptID, KO) %>%
  distinct()

gene_data <-
  DESeq2_tb %>%
  mutate(sig = ifelse(!is.na(padj) & padj < 0.01, 1L, 0L)) %>%
  dplyr::select(TranscriptID, sig) %>%
  deframe()

len_data <-
  anno_tb %>%
  mutate(length = nchar(mRNA)) %>%
  dplyr::select(TranscriptID, length) %>%
  filter(TranscriptID %in% names(gene_data)) %>%
  deframe()
len_data <- len_data[names(gene_data)]

cat_metabo_data_tb <-
  tibble(TranscriptID = names(gene_data)) %>%
  left_join(eggKO_tb, by = "TranscriptID") %>%
  left_join(KO_metabo_map_tb, by = "KO") %>%
  dplyr::select(TranscriptID, KEGGlv2) %>%
  filter(!is.na(KEGGlv2)) %>%
  as.data.frame()

pwf_tb <- nullp(gene_data, bias.data = len_data)
kegg_tb <- goseq(pwf_tb, gene2cat = cat_metabo_data_tb)

KEGG_full_tb <-
  kegg_tb %>%
  arrange(over_represented_pvalue) %>%
  head(8) %>%
  left_join(KO_metabo_anno_tb, by = c("category" = "KEGGlv2")) %>%
  mutate(numNotDEInCat = numInCat - numDEInCat) %>%
  dplyr::select(KEGGlv2_anno, numDEInCat, numNotDEInCat, numInCat, over_represented_pvalue) %>%
  mutate(plab = ifelse(over_represented_pvalue < 0.01, "p < 0.01",
                       paste0("p = ", formatC(over_represented_pvalue, digits = 2, format = "f")))) %>%
  mutate(lab = paste0("  (", numDEInCat, "/", numInCat, ") ", plab)) %>%
  dplyr::rename(DE = numDEInCat, notDE = numNotDEInCat) %>%
  pivot_longer(c(DE, notDE)) %>%
  arrange(-over_represented_pvalue, desc(name)) %>%
  mutate(KEGGlv2_anno = factor(KEGGlv2_anno, levels = unique(KEGGlv2_anno)),
         name = factor(name, levels = c("notDE", "DE")))

write_csv(kegg_tb %>% arrange(over_represented_pvalue) %>%
            left_join(KO_metabo_anno_tb, by = c("category" = "KEGGlv2")),
          "tables/kegg_enrichment.csv")

FIG4 <-
  ggplot(KEGG_full_tb) +
  geom_col(aes(x = KEGGlv2_anno, y = value, fill = name), colour = "black") +
  geom_text(aes(x = KEGGlv2_anno, y = numInCat, label = lab), hjust = 0, size = 3.2) +
  scale_fill_manual(values = c("DE" = "grey80", "notDE" = "white"),
                    breaks = c("DE", "notDE")) +
  xlab("kegg pathway") +
  ylab("Genes") +
  ylim(0, max(KEGG_full_tb$numInCat) + 45) +
  theme_classic() +
  theme(legend.position = "top", legend.title = element_blank(),
        axis.title.x = element_text(size = 12)) +
  coord_flip()

ggsave("plots/kegg_enrichment.pdf", FIG4, width = 9 * 1.2, height = 4.5 * 1.2, units = "in")
ggsave("plots/kegg_enrichment.png", FIG4, width = 9 * 1.2, height = 4.5 * 1.2, units = "in", dpi = 200)

cat("\n==== GO table (go_table) ====\n"); print(as.data.frame(GO_tb))
cat("\n==== kegg enrichment (Fig 4) ====\n")
print(kegg_tb %>% arrange(over_represented_pvalue) %>% head(8) %>%
        left_join(KO_metabo_anno_tb, by = c("category" = "KEGGlv2")) %>%
        transmute(pathway = KEGGlv2_anno, DE = numDEInCat, inCat = numInCat,
                  p = signif(over_represented_pvalue, 3)) %>% as.data.frame())
cat("\n==== KO coverage ====\n")
cat("transcripts tested:", length(gene_data),
    " with eggNOG KO:", sum(names(gene_data) %in% eggKO_tb$TranscriptID),
    " mapped to a kegg metabolism category:", length(unique(cat_metabo_data_tb$TranscriptID)), "\n")
