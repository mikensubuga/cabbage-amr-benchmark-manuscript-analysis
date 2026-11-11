# Helper for building consolidated sample figures: re-run an existing figure script up to (but not
# including) its `fig <- ...` assembly line, and return the environment holding its panel objects (pa, pb, ...).
# Nothing is saved, so the published figures are untouched.
get_panels <- function(script) {
  src <- readLines(script, warn = FALSE)
  cut <- grep("^fig <- ", src)[1]
  if (is.na(cut)) cut <- length(src) + 1
  e <- new.env(parent = globalenv())
  eval(parse(text = paste(src[seq_len(cut - 1)], collapse = "\n")), envir = e)
  e
}
