library(tidyverse)
library(magrittr)
library(ggtext)

focal_tb <- read_csv("metadata/genome_machine.csv", show_col_types = FALSE) %>% filter(focal %in% "yes")

# read once, used twice: the KO table below and the cytochrome subunits further down.
egg_tb <-
  read_tsv(str_c("eggnog/", focal_tb$eggnogid, ".emapper.annotations"),
           comment = "##", show_col_types = FALSE) %>%
  dplyr::mutate(gene = str_remove(`#query`, "-T\\d+$"))

ko_tb <-
  egg_tb %>%
  dplyr::select(gene, KEGG_ko, EC) %>%
  filter(KEGG_ko != "-") %>%
  separate_longer_delim(KEGG_ko, ",") %>%
  mutate(KO = str_remove(KEGG_ko, "^ko:"))

# layout
steps_tb <-
  tribble(
    ~block,       ~order, ~step,   ~marker,
    "glycolysis",  1, "HK",    "HK",
    "glycolysis",  2, "PGI",   "PGI",
    "glycolysis",  3, "PFK",   "PFK",
    "glycolysis",  4, "FBA",   "FBA",
    "glycolysis",  5, "TPI",   "TPI",
    "glycolysis",  6, "GAPDH", "GAPDH",
    "glycolysis",  7, "PGK",   "PGK",
    "glycolysis",  8, "PGAM",  "PGAM",
    "glycolysis",  9, "ENO",   "ENO",
    "glycolysis", 10, "PK",    "PK",
    "link",       11, "PDH",   "PDH complex",
    "tca",        12, "CS",    "CS",
    "tca",        13, "ACO",   "ACO",
    "tca",        14, "IDH",   "IDH",
    "tca",        15, "OGDH",  "OGDH",
    "tca",        16, "SCS",   "SCS",
    "tca",        17, "SDH",   "SDH",
    "tca",        18, "FH",    "FH",
    "tca",        19, "MDH",   "MDH") %>%
  left_join(read_csv("metadata/marker_definitions_full.csv", show_col_types = FALSE) %>%
              transmute(marker, enzyme, ec = EC, kos = kegg_ko, ipr = interpro),
            by = "marker")
stopifnot_msg <- steps_tb %>% filter(is.na(enzyme)) %>% pull(marker)
if (length(stopifnot_msg))
  stop("no marker row for: ", str_c(stopifnot_msg, collapse = ", "))

# the genes are the ones scored by scripts/score_markers.R
step_genes_tb <-
  read_csv("tables/marker_genes_long.csv", show_col_types = FALSE) %>%
  filter(genome == focal_tb$label) %>%
  dplyr::select(marker, gene)

score_tb <-
  steps_tb %>%
  left_join(step_genes_tb %>% group_by(marker) %>% summarise(g = list(sort(unique(gene)))),
            by = "marker") %>%
  rowwise() %>%
  mutate(g         = list(if (is.null(g)) character(0) else g),
         n         = length(g),
         kos_found = str_c(sort(unique(ko_tb$KO[ko_tb$gene %in% g])), collapse = ";"),
         genes     = str_c(g, collapse = ";"),
         key       = if (!is.na(kos) && kos != "") kos else ipr) %>%
  ungroup() %>%
  mutate(call = if_else(n > 0, "Present", "Absent"))

score_tb %>%
  select(block, order, step, enzyme, ec, kos_searched = key, kos_found, n, call, genes) %>%
  write_csv("tables/central_metabolism.csv")

score_tb  <- read_csv("tables/central_metabolism.csv", show_col_types = FALSE)

mat_tb <-
  read_csv("tables/marker_score_long.csv", show_col_types = FALSE) %>%
  filter(genome == focal_tb$label) %>%
  transmute(key = marker, n, call = if_else(n > 0, "Present", "Absent"))

de_alpha <- 0.01   # significance cut for the expression overlay

de_raw_tb <- read_tsv("RNAseq/DESeq2.p.tsv", show_col_types = FALSE)

# one definition of a single gene's call, used for the gene column and for the vote
call_of <- function(padj, lfc) {
  case_when(is.na(padj) | padj >= de_alpha ~ "ns",
            lfc < 0                        ~ "down",
            TRUE                           ~ "up")
}

de_gene_tb <-
  de_raw_tb %>%
  mutate(genes = str_remove(TranscriptID, "-T\\d+$")) %>%
  group_by(genes) %>%
  slice_max(baseMean, n = 1, with_ties = FALSE) %>%
  ungroup()

# the most abundant transcript of a set decides its call
de_call <- function(tb) {
  if (nrow(tb) == 0) return(tibble(de = "ns"))
  tb %>%
    slice_max(baseMean, n = 1, with_ties = FALSE) %>%
    transmute(de = call_of(padj, log2FoldChange_shrunk)) %>%
    ungroup()
}

mk_gene_tb <-
  read_csv("tables/marker_genes_long.csv", show_col_types = FALSE) %>%
  filter(genome == focal_tb$label)

mk_enzyme_tb <-
  read_csv("metadata/marker_definitions_full.csv", show_col_types = FALSE) %>%
  select(marker, enzyme)

gene_de_tb <-
  bind_rows(
    score_tb %>%
      separate_longer_delim(genes, ";") %>%
      transmute(source = "pathway", block, order, node = step, enzyme, gene = genes),
    mk_gene_tb %>%
      left_join(mk_enzyme_tb, by = "marker") %>%
      transmute(source = "marker", block = "marker", order = NA_real_,
                node = marker, enzyme, gene)) %>%
  left_join(de_gene_tb, by = c("gene" = "genes")) %>%
  mutate(gene_call = call_of(padj, log2FoldChange_shrunk))

# one call per node, pathway steps and markers alike
de_node_tb <- gene_de_tb %>% group_by(node) %>% de_call() %>% transmute(step = node, de)
de_step_tb <- de_node_tb

de_long_tb <-
  gene_de_tb %>%
  left_join(de_node_tb, by = c("node" = "step")) %>%
  transmute(source, block, order, node, enzyme, gene,
            base_mean = baseMean, log2fc = log2FoldChange_shrunk, padj,
            gene_call, node_call = de) %>%
  arrange(source, order, node, desc(base_mean))
write_csv(de_long_tb, "tables/central_metabolism_genes.csv")

# AOX gene from tables/marker_genes_long.csv, so it is the gene its count is made of
aox_gene <- mk_gene_tb %>% filter(marker == "AOX") %>% pull(gene)

tca_marker <- c("ACO", "IDH", "OGDH", "SCS", "SDH", "FH", "MDH", "CS")

route_de <- function(ks) {
  m <- setdiff(unlist(ks), tca_marker)
  g <- mk_gene_tb %>% filter(marker %in% m) %>% pull(gene)
  if (length(g) == 0) return("ns")
  de_gene_tb %>% filter(genes %in% g) %>% de_call() %>% pull(de)
}

aox_de <- de_gene_tb %>% filter(genes %in% aox_gene) %>% de_call() %>% pull(de)
if (length(aox_de) == 0) aox_de <- "ns"

# nuclear core by KEGG orthologue markers in metadata/marker_definitions_full.csv
cx_marker <- c(ci = "Complex I (nuclear)", cii = "Complex II (nuclear)",
               ciii = "Complex III (nuclear)", civ = "Complex IV (nuclear)",
               cytc = "Cytochrome c")

cx_gene <- map(cx_marker, ~ mk_gene_tb %>% filter(marker == .x) %>% pull(gene))

# the marker name alone; the enzyme name from the table is too long for this column
cx_lab <- map_chr(cx_marker, ~ str_replace(.x, "^(.+?) \\(nuclear\\)$",
                                           "**\\1**<br>(nuclear)") %>%
                                str_replace("^(?!\\*\\*)(.+)$", "**\\1**"))

cx_de <- map_chr(cx_gene, function(g) {
  d <- de_gene_tb %>% filter(genes %in% g) %>% de_call() %>% pull(de)
  if (length(d) == 0) "ns" else d
})
cx_n <- map_int(cx_gene, length)

de_col   <- c(ns = "grey85", down = "#f6cdc6", up = "#cde2fb")


get   <- function(s) score_tb %>% filter(step == s)
lab   <- function(s) paste0("**", get(s)$step, "**")
lab1  <- lab
shade <- function(s) {
  if (get(s)$call != "Present") return("white")
  d <- de_step_tb$de[match(s, de_step_tb$step)]
  unname(de_col[if (is.na(d)) "ns" else d])
}
line  <- function(s) if_else(get(s)$call == "Present", "solid", "dotted")


route_call <- function(routes) {
  if (!is.list(routes)) routes <- list(routes)
  ok <- map_lgl(routes, function(keys) {
    v <- mat_tb$call[match(keys, mat_tb$key)]
    if (any(is.na(v))) stop("marker not in matrix: ", paste(keys[is.na(v)], collapse = ", "))
    all(v == "Present")
  })
  if (any(ok)) "Present" else "Absent"
}
met_r   <- unit(0.42, "lines")  # metabolite corner radius
met_pad <- unit(0.34, "lines")  # metabolite padding, makes the capsule bigger
enz_r    <- unit(0, "lines")     # enzyme corner radius
# wider than tall: a tag-only label needs horizontal room, while a tall box fills the gap
enz_pad  <- unit(c(0.20, 0.32, 0.20, 0.32), "lines")
enz_size <- 2.6
tca_size <- 3.1                  # the ring has room the glycolysis gaps do not
leg_size <- tca_size             # legend reads at the same size as the labels
met_col <- "grey45"
enz_border <- function(present) if_else(present, "grey15", "grey60")
enz_text   <- function(present) if_else(present, "grey10", "grey55")

# ---- glycolysis, a vertical ladder -------------------------------------------
GX <- 0; EX <- 0.32; DY <- 0.90; top_row <- 9 * DY

gly_tb <- tribble(
  ~i, ~metab,                       ~step,
   0, "Glucose",                    NA,
   1, "Glucose 6-phosphate",        "HK",
   2, "Fructose 6-phosphate",       "PGI",
   3, "Fructose 1,6-bisphosphate",  "PFK",
   4, "DHAP and GAP",               "FBA",
   5, "1,3-bisphosphoglycerate",    "GAPDH",
   6, "3-phosphoglycerate",         "PGK",
   7, "2-phosphoglycerate",         "PGAM",
   8, "Phosphoenolpyruvate",        "ENO",
   9, "Pyruvate",                   "PK"
) %>% mutate(y = top_row - i * DY)

gly_step_tb <-
  gly_tb %>% filter(!is.na(step)) %>%
  mutate(ymid = y + DY / 2, text = map_chr(step, lab1),
         fill = map_chr(step, shade), lty = map_chr(step, line),
         border = enz_border(fill != "white"), ink = enz_text(fill != "white"))

tpi_y <- gly_tb$y[gly_tb$metab == "DHAP and GAP"]

# ---- fermentative exits, fanning down and left from pyruvate ------------------
bus_x <- -2.0; prod_x <- -5.9
exit_dy <- 0.92
exit_top <- 4 * exit_dy

exits_tb <- tribble(
  ~k, ~enzyme,            ~product,                      ~src_x, ~keys,
  -1, "PEPCK + MDH + FH + FRD-s", "Succinate",           -1.70,  list(c("PEPCK", "MDH", "FH", "FRD-s")),
   0, "PFL + PFL-AE",     "Formate + acetyl-CoA",        bus_x,  list(c("PFL", "PFL-AE")),
   1, "PFO + [FeFe]-Hyd", "H<sub>2</sub> + acetyl-CoA",  bus_x,  list(c("PFO", "FeFe-hydrogenase")),
   2, "PDC + ADH1 / ADHE", "Ethanol",                    bus_x,  list(list(c("PDC", "ADH1"), c("ADHE"))),
   3, "D-LDH",            "Lactate",                     bus_x,  list(c("D-LDH")),
   4, "ACK + PTA",        "Acetate + ATP",               bus_x,  list(c("ACK", "PTA")),
   5, "ASCT + SCS",       "Acetate + ATP",               bus_x,  list(list(c("ASCT-1B", "SCS"), c("ASCT-1C/ACH1", "SCS"))),
   6, "ACS",              "Acetate + ATP",               bus_x,  list(c("ACS"))
) %>% mutate(y = exit_top - k * exit_dy,
             kind = map_chr(keys, ~ route_call(if (is.list(.x[[1]])) .x[[1]] else .x)),
             lty  = if_else(kind == "Present", "solid", "dotted"),
             de   = map_chr(keys, route_de),
             fill = if_else(kind == "Present", unname(de_col[de]), "white"),
             border = enz_border(kind == "Present"), ink = enz_text(kind == "Present"),
             elty = if_else(kind == "Present", "solid", "dashed"),
             ehw  = nchar(enzyme) * 0.050 + 0.10,
             ex   = pmax((bus_x + prod_x) / 2 + 0.10, prod_x + 1.40 + ehw))

# ---- TCA, a cycle ------------------------------------------------------------
CX <- 6.0; CY <- 4.0; R <- 2.70
pol <- function(a, r) tibble(x = CX + r * cos(a * pi / 180), y = CY + r * sin(a * pi / 180))
tca_node_tb <- tribble(
  ~ang,   ~metab,
   202.5, "Citrate",
   157.5, "Isocitrate",
   112.5, "2-oxoglutarate",
    67.5, "Succinyl-CoA",
    22.5, "Succinate",
   -22.5, "Fumarate",
   -67.5, "Malate",
  -112.5, "Oxaloacetate"
) %>% bind_cols(pol(.$ang, R))

tca_step_tb <- tibble(
  step = tca_marker,
  a1   = tca_node_tb$ang,
  a2   = tca_node_tb$ang - 45,
  note = c("", "NADH", "NADH", "ATP", "", "", "NADH", "")
) %>%
  mutate(amid = (a1 + a2) / 2,
         text = map_chr(step, lab),
         fill = map_chr(step, shade), lty = map_chr(step, line),
         border = enz_border(fill != "white"), ink = enz_text(fill != "white"),
         # OGDH and MDH sit on the top and bottom chords, labels pulled further in
         lr   = if_else(step %in% c("OGDH", "MDH"), 0.72, 0.80),
         lx   = CX + R * lr * cos(amid * pi / 180),
         ly   = CY + R * lr * sin(amid * pi / 180),
         nx   = CX + (R + 0.50) * cos(amid * pi / 180),
         ny   = CY + (R + 0.50) * sin(amid * pi / 180))

arc_tb <-
  tca_step_tb %>% rowwise() %>%
  mutate(path = list(pol(seq(a1 - 13, a2 + 13, length.out = 30), R))) %>%
  select(step, lty, path) %>% unnest(path) %>% ungroup()

# ---- respiratory chain -------------------------------------------------------
qp_x <- 12.3; qp_y <- 4.80
ci_p   <- c(9.70, 6.05); cii_p <- c(9.70, 2.05)
ciii_p <- c(12.30, 2.10); cytc  <- c(12.30, 0.75); civ_p <- c(12.30, -0.60)
aox    <- c(14.40, 1.00); wat   <- c(12.30, -2.15)
aox_call <- route_call("AOX")

# solid where the nuclear complement is present
cx_fill <- function(k) if (cx_n[[k]] > 0) unname(de_col[cx_de[[k]]]) else "white"
cx_lty  <- function(k) if (cx_n[[k]] > 0) "solid" else "dotted"

# ---- edges -------------------------------------------------------------------
suc_tb   <- exits_tb %>% filter(product == "Succinate")
pep_y <- gly_tb$y[gly_tb$metab == "Phosphoenolpyruvate"]

seg_tb <- bind_rows(
  gly_step_tb %>% transmute(x = GX, xend = GX, y = ymid + 0.28, yend = ymid - 0.28, lty = lty),
  # pyruvate out to the fermentative bus, and the bus itself
  tibble(x = GX - 0.50, xend = bus_x, y = 0, yend = 0, lty = "solid"),
  # PEP out to the succinate exit, which leaves one step above pyruvate
  tibble(x = GX - 1.15, xend = suc_tb$src_x, y = pep_y, yend = pep_y, lty = suc_tb$lty),
  tibble(x = suc_tb$src_x, xend = suc_tb$src_x, y = pep_y, yend = suc_tb$y, lty = suc_tb$lty),
  exits_tb %>% transmute(x = src_x, xend = prod_x + 1.30, y = y, yend = y, lty = lty),
  # pyruvate to acetyl-CoA, then into citrate synthase
  tibble(x = GX + 0.50, xend = 1.50, y = 0, yend = 0, lty = line("PDH")),
  tibble(x = CX + R * cos(38 * pi / 180) + 0.20, xend = ci_p[1] - 0.80,
         y = CY + R * sin(38 * pi / 180) + 0.10, yend = ci_p[2] - 0.05, lty = cx_lty("ci")),
  tibble(x = CX + R * cos(-38 * pi / 180) + 0.20, xend = cii_p[1] - 0.80,
         y = CY + R * sin(-38 * pi / 180) - 0.10, yend = cii_p[2] + 0.05, lty = cx_lty("cii")),
  tibble(x = ci_p[1] + 0.80, xend = qp_x - 0.70, y = ci_p[2] - 0.20, yend = qp_y + 0.34,
         lty = cx_lty("ci")),
  tibble(x = cii_p[1] + 0.80, xend = qp_x - 0.70, y = cii_p[2] + 0.20, yend = qp_y - 0.34,
         lty = cx_lty("cii")),
  tibble(x = qp_x - 0.45, xend = ciii_p[1] + 0.10, y = qp_y - 0.30, yend = ciii_p[2] + 0.46,
         lty = cx_lty("ciii")),
  tibble(x = ciii_p[1], xend = cytc[1], y = ciii_p[2] - 0.46, yend = cytc[2] + 0.40,
         lty = cx_lty("cytc")),
  tibble(x = cytc[1], xend = civ_p[1], y = cytc[2] - 0.40, yend = civ_p[2] + 0.46,
         lty = cx_lty("civ")),
  tibble(x = civ_p[1], xend = wat[1], y = civ_p[2] - 0.46, yend = wat[2] + 0.30,
         lty = cx_lty("civ")),
  tibble(x = qp_x + 0.70, xend = aox[1] - 0.20, y = qp_y - 0.28, yend = aox[2] + 0.26,
         lty = if_else(aox_call == "Present", "solid", "dotted")),
  tibble(x = aox[1] - 0.30, xend = wat[1] + 0.85, y = aox[2] - 0.26, yend = wat[2] + 0.24,
         lty = if_else(aox_call == "Present", "solid", "dotted"))
)

pyr_exit_tb <- exits_tb %>% filter(src_x == bus_x)
bus_tb <- tibble(x = bus_x, xend = bus_x, y = min(pyr_exit_tb$y), yend = max(pyr_exit_tb$y))

arr <- arrow(length = unit(0.13, "cm"), type = "closed")

fig <-
  ggplot() +
  geom_segment(data = bus_tb, aes(x = x, xend = xend, y = y, yend = yend),
               colour = "grey55", linetype = "dotted", linewidth = 0.45) +
  geom_segment(data = seg_tb, aes(x = x, xend = xend, y = y, yend = yend, linetype = lty),
               arrow = arr, colour = "grey35", linewidth = 0.45) +
  geom_path(data = arc_tb, aes(x = x, y = y, group = step, linetype = lty),
            arrow = arr, colour = "grey35", linewidth = 0.45) +
  # acetyl-CoA into citrate, bowed outward
  geom_curve(aes(x = 2.90, xend = tca_node_tb$x[1] - 0.16, y = 0.15,
                 yend = tca_node_tb$y[1] - 0.46), curvature = 0.45,
             arrow = arr, colour = "grey35", linewidth = 0.45,
             linetype = line("CS")) +
  scale_linetype_identity() +

  # glycolysis
  geom_richtext(data = gly_tb, aes(x = GX, y = y, label = metab), size = 2.9,
                label.r = met_r, label.colour = met_col, label.padding = met_pad,
                fill = NA, label.size = 0.35, ) +
  geom_richtext(data = gly_step_tb, aes(x = EX, y = ymid, label = text, fill = fill,
                                    label.colour = border, text.colour = ink),
                size = enz_size, hjust = 0, label.size = 0.25, label.r = enz_r,
                label.padding = enz_pad) +
  # TPI clears its metabolite capsule
  geom_richtext(aes(x = 0.88, y = tpi_y, label = lab1("TPI")),
                size = enz_size, fill = shade("TPI"), hjust = 0,
                label.r = enz_r,
                label.colour = enz_border(shade("TPI") != "white"),
                text.colour  = enz_text(shade("TPI") != "white"),
                label.size = 0.25, label.padding = enz_pad) +

  # fermentative exits
  geom_richtext(data = exits_tb, aes(x = prod_x, y = y, label = product), size = 2.9,
                label.r = met_r, label.colour = met_col, label.padding = met_pad,
                fill = NA, label.size = 0.35, ) +
  # rect plus text so a non-encoded enzyme gets a dashed outline
  geom_rect(data = exits_tb, aes(xmin = ex - ehw, xmax = ex + ehw,
                              ymin = y + 0.26 - 0.13, ymax = y + 0.26 + 0.13,
                              fill = fill, colour = border, linetype = elty),
            linewidth = 0.3, inherit.aes = FALSE) +
  geom_text(data = exits_tb, aes(x = ex, y = y + 0.26, label = enzyme, colour = ink),
            size = 2.6, inherit.aes = FALSE) +

  # link reaction
  geom_richtext(aes(x = 2.20, y = 0, label = "Acetyl-CoA"), size = 2.9,
                label.r = met_r, label.colour = met_col, label.padding = met_pad,
                fill = NA, label.size = 0.35, ) +
  geom_richtext(aes(x = EX, y = -0.52, label = lab1("PDH")), size = enz_size, hjust = 0,
                fill = shade("PDH"), label.size = 0.25, label.padding = enz_pad) +

  # TCA
  geom_richtext(data = tca_node_tb, aes(x = x, y = y, label = metab), size = 2.8,
                label.r = met_r, label.colour = met_col, label.padding = met_pad,
                fill = NA, label.size = 0.35, ) +
  geom_richtext(data = tca_step_tb, aes(x = lx, y = ly, label = text, fill = fill,
                                     label.colour = border, text.colour = ink),
                size = tca_size, label.size = 0.25, label.r = enz_r,
                label.padding = enz_pad) +

  # terminal oxidases
  geom_richtext(aes(x = qp_x, y = qp_y, label = "Ubiquinol pool"), size = 2.9,
                label.r = met_r, label.colour = met_col, label.padding = met_pad,
                fill = NA, label.size = 0.35, ) +
  geom_richtext(data = tibble(x = c(ci_p[1], cii_p[1], ciii_p[1], civ_p[1]),
                              y = c(ci_p[2], cii_p[2], ciii_p[2], civ_p[2]),
                              lab = cx_lab[c("ci", "cii", "ciii", "civ")],
                              fl = c(cx_fill("ci"), cx_fill("cii"),
                                     cx_fill("ciii"), cx_fill("civ"))),
                aes(x = x, y = y, label = lab, fill = fl),
                size = 2.6, label.size = 0.25, label.r = enz_r,
                label.padding = enz_pad) +
  geom_richtext(aes(x = cytc[1], y = cytc[2], label = cx_lab[["cytc"]]), size = 2.6,
                fill = cx_fill("cytc"), label.size = 0.25, label.r = enz_r,
                label.padding = enz_pad) +
  geom_richtext(aes(x = aox[1], y = aox[2],
                    label = "**AOX**"),
                size = 2.6, fill = if_else(aox_call == "Present", unname(de_col[aox_de]), "white"),
                label.size = 0.25, label.r = enz_r,
                label.padding = enz_pad) +
  geom_richtext(aes(x = wat[1], y = wat[2],
                    label = "O<sub>2</sub> reduced to H<sub>2</sub>O"), size = 2.9,
                label.r = met_r, label.colour = met_col, label.padding = met_pad,
                fill = NA, label.size = 0.35, ) +

  # headings
  annotate("text", x = GX, y = 8.60, label = "Glycolysis",
           fontface = "bold", size = 3.3) +
  annotate("text", x = -4.0, y = exit_top + 2.10, label = "Fermentative exits",
           fontface = "bold", size = 3.3) +
  annotate("text", x = CX, y = 8.60, label = "TCA cycle",
           fontface = "bold", size = 3.3) +
  annotate("text", x = qp_x, y = 7.95, label = "Electron transport chain",
           fontface = "bold", size = 3.3) +

  # legend
  annotate("rect", xmin = 2.30, xmax = 2.60, ymin = -1.55, ymax = -1.28,
           fill = de_col["ns"], colour = "grey15", linewidth = 0.35) +
  annotate("text", x = 2.72, y = -1.42, hjust = 0, size = leg_size,
           label = "encoded, no change with oxygen") +
  annotate("rect", xmin = 2.30, xmax = 2.60, ymin = -2.15, ymax = -1.88,
           fill = de_col["down"], colour = "grey15", linewidth = 0.35) +
  annotate("text", x = 2.72, y = -2.02, hjust = 0, size = leg_size,
           label = "encoded, higher aerobically") +
  annotate("rect", xmin = 7.60, xmax = 7.90, ymin = -1.55, ymax = -1.28,
           fill = de_col["up"], colour = "grey15", linewidth = 0.35) +
  annotate("text", x = 8.02, y = -1.42, hjust = 0, size = leg_size,
           label = "encoded, higher anaerobically") +
  annotate("rect", xmin = 7.60, xmax = 7.90, ymin = -2.15, ymax = -1.88,
           fill = "white", colour = "grey60", linewidth = 0.35, linetype = "dashed") +
  annotate("text", x = 8.02, y = -2.02, hjust = 0, size = leg_size, colour = "grey45",
           label = "not detected") +
  scale_fill_identity() +
  scale_colour_identity(aesthetics = c("label.colour", "text.colour", "colour")) +
  scale_linetype_identity() +
  coord_cartesian(xlim = c(-8.3, 15.2), ylim = c(-2.9, 9.0)) +
  theme_void() +
  theme(plot.margin = margin(5, 10, 5, 10))

# every gene behind each drawn element that the RNAseq detected, with the element's vote
pick <- function(label, part, g) {
  r <- de_gene_tb %>% filter(genes %in% unique(g))
  if (nrow(r) == 0) return(tibble())
  r %>%
    transmute(element = label, part = part, gene = genes,
              base_mean = round(baseMean), log2fc = round(log2FoldChange_shrunk, 2),
              padj = signif(padj, 3), call = call_of(padj, log2FoldChange_shrunk)) %>%
    arrange(desc(base_mean)) %>%
    mutate(element_call = de_call(r)$de)
}

picked_tb <- bind_rows(
  # only the blocks the figure draws, not every marker in the table
  gene_de_tb %>% filter(source == "pathway") %>% group_split(block, node) %>%
    map_dfr(~ pick(.x$node[1], .x$block[1], .x$gene)),
  exits_tb %>% rowwise() %>%
    group_split() %>%
    map_dfr(~ pick(.x$product, paste("exit:", .x$enzyme),
                   mk_gene_tb %>% filter(marker %in% setdiff(unlist(.x$keys), tca_marker)) %>%
                     pull(gene))),
  imap_dfr(cx_gene, ~ pick(.y, "respiratory complex", .x)),
  pick("AOX", "terminal oxidase", aox_gene)) %>%
  arrange(part, element, desc(base_mean))

write_csv(picked_tb, "tables/central_metabolism_picked.csv")
cat("\ndetected genes per drawn element:", nrow(picked_tb),
    "rows -> tables/central_metabolism_picked.csv\n")

ggsave("plots/central_metabolism.pdf", fig, width = 12.5 * 1.2, height = 5.89 * 1.2, units = "in")
ggsave("plots/central_metabolism.png", fig, width = 12.5 * 1.2, height = 6.7 * 1.2,
       units = "in", dpi = 200)
cat("respiratory complexes, nuclear core subunits:\n")
print(tibble(complex = names(cx_n), genes = cx_n, de = cx_de[names(cx_n)]))

cat("written | core steps:", nrow(score_tb), "absent:", sum(score_tb$call == "Absent"),
    "| exits present:", sum(exits_tb$kind == "Present"), "of", nrow(exits_tb), "\n")
