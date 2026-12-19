# The rule an R script runs, as written by workflow/run.py: rule$input$x, rule$output$y, rule$params$z, rule$log$path.
# Read from the TSV next to the rule JSON (R in the images may lack jsonlite). Values are strings:
# convert numbers with as.numeric, lists with strsplit(x, ",")[[1]]; nested params have dotted keys.
load_rule <- function(path = sub("\\.json$", ".tsv", commandArgs(TRUE)[1])) {
  t <- read.delim(path, colClasses = "character", quote = "", na.strings = character(0))
  sections <- split(t, factor(t$section, unique(t$section)))
  lapply(sections, function(s) as.list(setNames(s$value, s$key)))
}
