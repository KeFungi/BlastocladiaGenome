library(tidyverse)

sets_tb <- tribble(
  ~set,                           ~dir,                  ~fg_out,
  "all taxa, 9 genes",            "paml_11sp9gene",      "branch_YHK116fg.allgene.out",
  "no Coelomomyces, 14 genes",    "paml_10sp14gene",     "branch_YHK116fg.allgene.out")

num <- function(lines, pat, idx = 2) {
  str_match(grep(pat, lines, value = TRUE), "([-\\d.]+)\\s*$")[, idx] %>% as.numeric()
}
lnl <- function(lines) {
  grep("^lnL", lines, value = TRUE) %>% str_match("\\)\\: +([-\\d.]+)") %>% .[, 2] %>% as.numeric()
}

branch_w_tb <-
  pmap_dfr(sets_tb, function(set, dir, fg_out) {
    m0  <- read_lines(file.path(dir, "site_M0_F34_clean.allgene.out"))
    fg  <- read_lines(file.path(dir, fg_out))
    m0l <- lnl(m0); fgl <- lnl(fg)
    w   <- grep("w \\(dN/dS\\) for branches", fg, value = TRUE) %>%
             str_match("([\\d.]+)\\s+([\\d.]+)")
    n   <- length(read_lines(file.path(dir, "allgene.phy"))) - 1
    tibble(set,
           `genomes`          = n,
           `uniform w`        = num(m0, "omega \\(dN/dS\\)"),
           `background w`     = as.numeric(w[, 2]),
           `Blastocladia w`   = as.numeric(w[, 3]),
           `ln(L) uniform`    = round(m0l, 3),
           `ln(L) two-ratio`  = round(fgl, 3),
           `2*delta*l`        = round(2 * (fgl - m0l), 2),
           `p, two-sided`     = signif(pchisq(2 * (fgl - m0l), 1, lower.tail = FALSE), 3))
  }) %>%
  mutate(`p, one-sided (Blastocladia w higher)` =
           signif(if_else(`Blastocladia w` > `background w`,
                          `p, two-sided` / 2, 1 - `p, two-sided` / 2), 3))

stopifnot(all(branch_w_tb$`ln(L) two-ratio` >= branch_w_tb$`ln(L) uniform`))
write_csv(branch_w_tb, "tables/branch_w.csv")
print(branch_w_tb, width = Inf)
