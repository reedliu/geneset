#' Make custom gene sets
#'
#' @param data A data frame or local CSV or TSV file with a header. Use one
#'   row per gene in a set.
#' @param org Organism name, such as `"human"` or `"Lingula anatina"`.
#' @param id_type Optional gene ID label, such as `"SYMBOL"` or `"ENTREZID"`.
#'
#' @details Prepare two columns, `id` for the set ID and `gene` for the
#'   gene ID. Repeat the set ID on every row that belongs to that set.
#'   An optional `name` column gives one display name per set. If the name
#'   is missing, the set ID is used. Repeated set–gene pairs are collapsed.
#'
#'   Pass the result to `genekitr::genORA()` or `genekitr::genGSEA()`
#'   as `geneset`. Use the same ID format in the table, input genes and
#'   background or ranking. Store IDs with leading zeros as text.
#'
#' @return A list with the membership table `geneset`, label table
#'   `geneset_name`, `organism`, and `type`. The `annotation` attribute
#'   records the organism and any supplied ID type.
#' @examples
#' members <- data.frame(
#'   id = c("interferon", "interferon", "cell_cycle"),
#'   gene = c("ISG15", "MX1", "CDK1")
#' )
#' sets <- makeGeneSet(members, org = "human", id_type = "SYMBOL")
#' sets$geneset
#' @md
#' @export
makeGeneSet <- function(data, org, id_type = NULL) {
  org <- custom_go_label(org, "org")
  if (!is.null(id_type)) id_type <- custom_go_label(id_type, "id_type")

  if (!is.data.frame(data)) {
    path <- path.expand(custom_go_label(data, "data"))
    sep <- switch(tolower(tools::file_ext(path)), csv = ",", tsv = "\t")
    if (is.null(sep) || !file.exists(path) || dir.exists(path)) {
      stop("Supply a data frame or an existing .csv or .tsv file.", call. = FALSE)
    }
    data <- utils::read.table(path, header = TRUE, sep = sep, quote = '"',
                              colClasses = "character", na.strings = NULL,
                              check.names = FALSE, comment.char = "",
                              fileEncoding = "UTF-8-BOM")
  }

  columns <- c("id", "gene", intersect("name", names(data)))
  if (!nrow(data) || !all(columns %in% names(data)) ||
      anyDuplicated(names(data)[names(data) %in% columns])) {
    stop("Supply a non-empty table with 'id' and 'gene' columns and an optional 'name' column.",
         call. = FALSE)
  }
  for (column in columns) {
    values <- data[[column]]
    if (!is.atomic(values) || !is.null(dim(values)) ||
        (is.numeric(values) && any(is.infinite(values)))) {
      stop("Use text or finite numbers in the '", column, "' column.", call. = FALSE)
    }
    data[[column]] <- trimws(as.character(values))
  }
  if (anyNA(data$id) || anyNA(data$gene) || any(!nzchar(data$id) | !nzchar(data$gene))) {
    stop("Fill in every 'id' and 'gene' value.", call. = FALSE)
  }

  # Older genekitr releases use the organism label to decide whether to map IDs.
  result <- collection_gene_sets(data$id, data$gene, org, "custom")
  if ("name" %in% columns) {
    named <- !is.na(data$name) & nzchar(data$name)
    labels <- unique(data.frame(id = data$id[named], name = data$name[named]))
    if (anyDuplicated(labels$id)) {
      stop("Use one display name per set ID in the 'name' column.", call. = FALSE)
    }
    matched <- match(labels$id, result$geneset_name$id)
    result$geneset_name$name[matched] <- labels$name
  }
  attr(result, "annotation") <- list(source = "custom", organism = org, id_type = id_type)
  result
}
