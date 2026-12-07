genome_meta_tb  <- read.csv("metadata/genome_machine.csv", check.names = FALSE)
focal_meta_tb   <- genome_meta_tb[genome_meta_tb$focal %in% "yes", ]
focal_id     <- focal_meta_tb$Namecode
focal_label  <- focal_meta_tb$label
focal_name   <- paste0("*", focal_meta_tb$species, "* ", focal_id)
focal_prefix <- sub(paste0(focal_id, "[.]proteins[.]fasta$"), "", basename(focal_meta_tb$proteinpath))
outgroups    <- genome_meta_tb$Genomeid[genome_meta_tb$set %in% "outgroup"]

# rooted on Paraphysoderma sedebokerense, stem split evenly
split_root_edge <- function(tr) {
  root_edges <- which(tr$edge[, 1] == ape::Ntip(tr) + 1)
  if (length(root_edges) == 2) {
    tr$edge.length[root_edges] <- sum(tr$edge.length[root_edges]) / 2
  }
  tr
}

read_species_tree <- function(path = "IQTREE/tree.contree",
                              keep_outgroups = FALSE) {
  tr <- ape::read.tree(path)
  tr$tip.label <- sub("[.]proteins$", "", tr$tip.label)
  # the staged proteome carries the species name, the figures key on the strain
  tr$tip.label <- sub(paste0("^", focal_prefix), "", tr$tip.label)
  tr <- ape::root(tr, outgroup = outgroups, resolve.root = TRUE)
  tr <- split_root_edge(tr)
  if (!keep_outgroups) {
    # split the root edge again on the drawn tree
    tr <- ape::drop.tip(tr, outgroups)
    tr <- split_root_edge(tr)
  }
  # sister clades pinned in order, ladderize cannot order them
  tip_order <- c("GCA_027604705.1", "GCA_027604645.1", focal_id,
                 "GCA_025349905.2", "GCA_002102555.1", "GCA_025594325.1",
                 "GCA_026937265.1", "GCA_025602915.1", "GCA_051624525.1", outgroups)
  tr <- ape::rotateConstr(tr, rev(intersect(tip_order, tr$tip.label)))

  # the figures key tips on the OrthoFinder-style name, so restore the suffix
  tr$tip.label <- ifelse(tr$tip.label == focal_id, paste0(focal_id, ".0.proteins"),
                         paste0(tr$tip.label, ".proteins"))
  tr
}
# genus abbreviation used in every figure
genus_abbrev <- c(
  "Blastocladia"    = "B.",
  "Blastocladiella" = "Bl.",
  "Allomyces"       = "A.",
  "Catenaria"       = "Ca.",
  "Coelomomyces"    = "Co.",
  "Paraphysoderma"  = "P.",
  "Sorochytrium"    = "S."
)

abbrev_species <- function(species) {
  genus <- sub(" .*$", "", species)
  paste(genus_abbrev[genus], sub("^\\S+ ", "", species))
}

# rDNA tree: organism from the fasta deflines, outgroup from the mBio table
rdna_outgroup <- function(table = "metadata/mbio.01313-23-s0005.csv") {
  read_csv(table, skip = 1, show_col_types = FALSE) %>%
    filter(Affiliation %in% c("Ascomycota", "Basidiomycota")) %>%
    pull(`18S rDNA`) %>% na.omit() %>% sub("[.].*$", "", .)
}

read_rdna_tree <- function(path = "rDNA_phylogeny/18S.treefile") {
  tr <- ape::read.tree(path)
  out <- tr$tip.label[sub("[.].*$", "", tr$tip.label) %in% rdna_outgroup()]
  stopifnot(length(out) > 1, ape::is.monophyletic(tr, out))
  tr <- ape::root(tr, outgroup = out, resolve.root = TRUE)
  ape::ladderize(tr)
}

rdna_tip_labels <- function(fasta = "rDNA_phylogeny/18S.fasta") {
  h <- grep("^>", readLines(fasta), value = TRUE) %>% sub("^>", "", .)
  tibble(label = sub(" .*$", "", h), rest = sub("^\\S+ ?", "", h)) %>%
    filter(rest != "") %>%
    mutate(organism = word(rest, 1, 2) %>% sub(",$", "", .) %>%
                        sub(" genes?$", "", .)) %>%
    select(label, organism)
}
