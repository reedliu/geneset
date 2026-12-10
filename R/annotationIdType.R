annotation_id_type <- local({
  types <- NULL
  function(source, org = "", version = NULL, upstream = NULL) {
    if (is.null(types)) {
      file <- system.file("extdata", "annotation-id-types.json", package = "geneset")
      types <<- jsonlite::fromJSON(file, simplifyVector = FALSE)
    }
    if (source == "go") {
      published <- upstream$gene_id_types[[org]]
      if (!is.null(published)) return(published)
      archive <- if (!is.null(version)) types$go[[version]][[org]]
      if (!is.null(archive)) return(archive)
    }
    if (source == "kegg" && org %in% names(types$kegg)) return(types$kegg[[org]])
    type <- types$sources[[source]]
    if (is.null(type)) "Unknown" else type
  }
})
