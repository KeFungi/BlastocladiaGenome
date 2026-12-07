library(tidyverse)
library(ape)

dir <- commandArgs(trailingOnly = TRUE)[1]

# ---- phylip, sequential, two spaces after the name as codeml expects ----------
fas <- list.files(dir, pattern = "\\.format\\.ali\\.best\\.fas$", full.names = TRUE)
fas <- fas[!str_detect(basename(fas), "\\.aa\\.")]
for (f in fas) {
  m <- ape::read.dna(f, format = "fasta", as.character = TRUE)
  mat <- toupper(apply(m, 1, paste, collapse = ""))
  stem <- str_remove(basename(f), "\\.format\\.ali\\.best\\.fas$")
  out <- file.path(dir, str_c(stem, ".phy"))
  writeLines(c(sprintf("  %d  %d", length(mat), nchar(mat[1])),
               str_c(names(mat), "  ", mat)), out)
}
cat(length(fas), "phylip files written\n")

# ---- topologies --------------------------------------------------------------
tr <- read.tree(file.path(dir, "allgene.format.ali.best.aa.fas.treefile")) %>% unroot()
tr$edge.length <- NULL
tr$node.label <- NULL

writeLines(c("  1", str_c(write.tree(tr), " ")), file.path(dir, "M0.trees"))

# one tree per branch: tips carry #1, internal branches carry $1, as in the 7-species set
mark <- function(f) gsub("%%", " $1", gsub("@@", " #1", f, fixed = TRUE), fixed = TRUE)
lines <- character(0)
for (i in seq_along(tr$tip.label)) {
  t2 <- tr
  t2$tip.label[i] <- str_c(t2$tip.label[i], "@@")
  lines <- c(lines, mark(write.tree(t2)))
}
# node 1 is the newick pseudo-root of an unrooted tree and has no branch of its own
for (k in seq_len(Nnode(tr))[-1]) {
  t2 <- tr
  lab <- rep("", Nnode(tr)); lab[k] <- "%%"
  t2$node.label <- lab
  w <- write.tree(t2)
  if (str_detect(w, "%%")) lines <- c(lines, mark(w))
}
writeLines(c(sprintf("  %d", length(lines)), str_c(lines, " ")),
           file.path(dir, "branch.trees"))
cat(length(lines), "labelled topologies written to branch.trees",
    "(", Ntip(tr), "tips +", Nnode(tr), "internal )\n")
