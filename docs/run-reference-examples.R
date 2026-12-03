# Run from the repository root with the development version of geneset installed.
# Use function names after the script path to refresh selected examples.
examples <- jsonlite::read_json("docs/reference-examples.json")
output_file <- "docs/reference-results.json"
results <- if (file.exists(output_file)) jsonlite::read_json(output_file) else list()
selected <- commandArgs(trailingOnly = TRUE)
if (!length(selected)) {
  selected <- names(Filter(function(example) !isTRUE(example$pending), examples))
}
options(geneset.annotation_message = FALSE, width = 76, timeout = 30)
failed <- character()
for (name in selected) {
  example <- examples[[name]]
  if (is.null(example)) stop("Unknown example: ", name)
  code <- paste(unlist(example$code, use.names = FALSE), collapse = "\n")
  tryCatch({
    output <- capture.output({
      value <- withVisible(eval(parse(text = code), envir = new.env()))
      if (value$visible) print(value$value)
    })
    results[[name]] <- list(
      sha256 = digest::digest(code, algo = "sha256", serialize = FALSE),
      output = as.list(output)
    )
    cat(name, "OK\n")
  }, error = function(error) {
    failed <<- c(failed, name)
    cat(name, conditionMessage(error), "\n")
  })
}
jsonlite::write_json(results[names(examples)[names(examples) %in% names(results)]],
                     output_file, pretty = TRUE, auto_unbox = TRUE)
if (length(failed)) stop("Examples to check: ", paste(failed, collapse = ", "))
