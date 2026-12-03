#' Make custom gene sets
#'
#' @param data A data frame or a local CSV, TSV, tab-delimited TXT, Excel
#'   (`.xlsx` or `.xls`), or GMT file.
#' @param org Organism name, such as `"human"` or `"Lingula anatina"`.
#' @param id_type Optional gene ID label, such as `"SYMBOL"` or `"ENTREZID"`.
#' @param sheet Excel sheet name or number. Defaults to the first sheet.
#'
#' @details In a table, use headers `id` and `gene` and one row per gene
#'   in a set. Add a `name` column for display names. Excel import uses
#'   the optional `readxl` package.
#'
#'   In a GMT file, use one tab-delimited line per set with no header.
#'   Put the set ID first, the description second, and the gene IDs
#'   in the remaining fields. Use `na` for a missing description.
#'   Missing display names default to the set ID. Repeated set–gene
#'   pairs are collapsed.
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
makeGeneSet <- function(data, org, id_type = NULL, sheet = NULL) {
  org <- custom_go_label(org, "org")
  if (!is.null(id_type)) id_type <- custom_go_label(id_type, "id_type")

  if (!is.data.frame(data)) {
    path <- path.expand(custom_go_label(data, "data"))
    if (!file.exists(path) || dir.exists(path)) {
      stop("File not found: ", path, call. = FALSE)
    }
    data <- read_gene_set_file(path, sheet)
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

read_gene_set_file <- function(path, sheet) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "gmt") return(read_gmt_pairs(path, include_names = TRUE))
  if (ext %in% c("xls", "xlsx")) {
    if (!requireNamespace("readxl", quietly = TRUE)) {
      stop("Install 'readxl' to import Excel files.", call. = FALSE)
    }
    return(readxl::read_excel(path, sheet = sheet, col_types = "text",
                             .name_repair = "minimal"))
  }
  sep <- switch(ext, csv = ",", tsv = "\t", txt = "\t")
  if (is.null(sep)) {
    stop("Use a .csv, .tsv, .txt, .xls, .xlsx or .gmt file.", call. = FALSE)
  }
  bom <- readBin(path, "raw", 2L)
  encoding <- if (identical(bom, as.raw(c(0xff, 0xfe)))) "UTF-16LE" else
    if (identical(bom, as.raw(c(0xfe, 0xff)))) "UTF-16BE" else "UTF-8-BOM"
  utils::read.table(path, header = TRUE, sep = sep, quote = '"',
                    colClasses = "character", na.strings = NULL,
                    check.names = FALSE, comment.char = "",
                    fileEncoding = encoding)
}
