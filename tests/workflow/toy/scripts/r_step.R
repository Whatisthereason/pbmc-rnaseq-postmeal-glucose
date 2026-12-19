# Toy R step: output = input * factor. Asserts what load_rule() returns against values the test set by hand.
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "rule.R"))
rule <- load_rule()
results <- Sys.getenv("TOY_RESULTS")
stopifnot(rule$input$b == file.path(results, "toy", "b.txt"),
          rule$output$out == file.path(results, "toy", "r.txt"),
          rule$log$path == file.path(results, "logs", "r_step.log"),
          as.numeric(rule$params$factor) == 2,
          identical(strsplit(rule$params$tags, ",")[[1]], c("x", "y", "z")),
          as.numeric(rule$params[["opts.k"]]) == 3)
value <- as.numeric(readLines(rule$input$b, warn = FALSE)) * as.numeric(rule$params$factor)
writeLines(format(value), rule$output$out)
cat("tsv ok; value", value, "\n")
