# Runs inside the container. Evaluates the mutation and CNA code of the original
# notebooks, unchanged, one expression at a time: expressions that need data this
# study does not use (RNA, proteins, clinical tables, plots) fail and are logged.
suppressMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble); library(purrr); library(magrittr)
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

# Arguments: cohorts to run, "META" (the METABRIC notebook) and/or "TCGA".
for (cohort in commandArgs(trailingOnly = TRUE)) {
  rmd <- paste0("Scripts/Profiles/Fumia_", cohort, "_profiles.Rmd")
  env <- new.env(parent = globalenv())
  labels <- c("packages_and_utilities", paste0(cohort, "_import"), "Classical",
              "Mutations_profiles", "CNA_profiles", "merge_mut_CNA", "write")
  for (label in labels) {
    for (expression in parse(text = chunk(rmd, label))) {
      tryCatch(
        invisible(capture.output(suppressWarnings(suppressMessages(eval(expression, env))))),
        error = function(e) {
          cat("skipped [", cohort, " ", label, "] ", substr(deparse(expression)[1], 1, 90), " :: ",
              substr(conditionMessage(e), 1, 120), "\n", sep = "")
        }
      )
    }
  }
}
