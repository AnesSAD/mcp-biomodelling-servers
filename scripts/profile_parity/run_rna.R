# Runs inside the container. Classifies, normalizes and binarizes expression
# matrices with the RNA functions of the original TCGA notebook, unchanged.
# Only the notebook's function definitions (and its HUGO/Entrez table) are
# evaluated; the notebook's own data are not needed.
#
# Arguments: groups of four, CASE EXPRESSION REFERENCE TRANSFORM, where REFERENCE
# is "-" for none and TRANSFORM is "none" or "log2p1". Paths are relative to /work.
# Writes Results/RNA/CASE_{criteria,norm,bin}.csv, one column per gene.
suppressMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble); library(purrr); library(magrittr)
  library(mclust); library(diptest); library(moments)
})
setwd("/work")
pdf(NULL)

chunk <- function(path, label) {
  lines <- readLines(path)
  start <- grep(paste0("^```\\{r ", label, "[,}]"), lines)
  stopifnot(length(start) == 1)
  ends <- grep("^```[[:space:]]*$", lines)
  lines[(start + 1):(min(ends[ends > start]) - 1)]
}

is_definition <- function(expression) {
  is.call(expression) && identical(expression[[1]], as.name("<-")) && (
    (is.call(expression[[3]]) && identical(expression[[3]][[1]], as.name("function"))) ||
      as.character(expression[[2]]) %in% c("HUGO_Entrez", "rename", "select")
  )
}

rmd <- "Scripts/Profiles/Fumia_TCGA_profiles.Rmd"
labels <- c("packages_and_utilities", "TCGA_import", "binarization_normalization_utilities",
            "RNA_profiles_original_criteria", "RNA_profiles_original_profiles", "norm_profiles")
for (label in labels) {
  for (expression in parse(text = chunk(rmd, label))) {
    if (is_definition(expression)) eval(expression, globalenv())
  }
}
stopifnot(exists("compute_criteria"), exists("normalize_exp"), exists("binarize_exp"), exists("entrez_to_hugo"))

# As the notebook reads TCGA_RNA and TCGA_RNAref.
read_matrix <- function(path, transform) {
  matrix <- read_delim(path, delim = "\t", show_col_types = FALSE) %>% entrez_to_hugo %>% tibble_transpose
  if (transform == "log2p1") {
    matrix <- matrix %>% map_if(is.numeric, function(x) log2(x + 1)) %>% as_tibble
  }
  matrix
}

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %% 4 == 0)
dir.create("Results/RNA", recursive = TRUE, showWarnings = FALSE)
for (i in seq(1, length(args), by = 4)) {
  case <- args[i]
  expression <- read_matrix(args[i + 1], args[i + 3])
  reference <- if (args[i + 2] == "-") expression else read_matrix(args[i + 2], args[i + 3])
  criteria <- suppressWarnings(compute_criteria(reference))
  cat("\n", case, ": ", paste(names(table(criteria$Category)), table(criteria$Category), collapse = ", "), "\n", sep = "")
  write.csv(criteria, paste0("Results/RNA/", case, "_criteria.csv"), row.names = FALSE)
  write.csv(suppressWarnings(normalize_exp(expression, reference, criteria)), paste0("Results/RNA/", case, "_norm.csv"))
  write.csv(suppressWarnings(binarize_exp(expression, reference, criteria)), paste0("Results/RNA/", case, "_bin.csv"))
}
