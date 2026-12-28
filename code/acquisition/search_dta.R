# Search Stata (.dta) and SPSS (.sav) files for variables whose name, label or value labels match
# a set of keywords. Read-only: raw files are opened, never written.
#
# Usage: Rscript code/acquisition/search_dta.R OUT.csv "regex" DIR [DIR ...]
# The regex is case-insensitive and is matched against the variable name,
# the variable label and the concatenated value labels.

suppressMessages(library(haven))

args <- commandArgs(trailingOnly = TRUE)
out <- args[1]
pattern <- args[2]
dirs <- args[-(1:2)]

files <- unlist(lapply(dirs, list.files, pattern = "\\.(dta|sav)$", recursive = TRUE,
                       full.names = TRUE, ignore.case = TRUE))
rows <- list()
for (f in files) {
  d <- tryCatch(if (grepl("\\.sav$", f, ignore.case = TRUE)) read_sav(f) else read_dta(f), error = function(e) {
    message("cannot read ", f, ": ", conditionMessage(e)); NULL
  })
  if (is.null(d)) next
  for (v in names(d)) {
    lab <- attr(d[[v]], "label"); if (is.null(lab)) lab <- ""
    vl <- attr(d[[v]], "labels")
    vls <- if (is.null(vl)) "" else paste(paste0(vl, "=", names(vl)), collapse = "; ")
    hit_on <- c(name = grepl(pattern, v, ignore.case = TRUE),
                label = grepl(pattern, lab, ignore.case = TRUE),
                value_labels = grepl(pattern, vls, ignore.case = TRUE))
    if (!any(hit_on)) next
    x <- d[[v]]
    nonmiss <- if (is.character(x)) sum(!is.na(x) & trimws(x) != "") else sum(!is.na(x))
    rows[[length(rows) + 1]] <- data.frame(
      file = f, variable = v, label = lab,
      matched_on = paste(names(hit_on)[hit_on], collapse = "+"),
      n_rows = nrow(d), n_nonmissing = nonmiss,
      value_labels = substr(vls, 1, 300), stringsAsFactors = FALSE)
  }
}
res <- if (length(rows)) do.call(rbind, rows) else
  data.frame(file = character(), variable = character(), label = character(),
             matched_on = character(), n_rows = integer(), n_nonmissing = integer(),
             value_labels = character())
write.csv(res, out, row.names = FALSE)
cat(length(files), "files scanned,", nrow(res), "matches ->", out, "\n")
