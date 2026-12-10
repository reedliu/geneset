#' Import existing gene sets
#'
#' @param data A data frame, a folder path, or one or more local file paths.
#'   Supports CSV, TSV, tab-delimited TXT, Excel (`.xlsx` or `.xls`), and GMT
#'   (`.gmt` or `.gmt.gz`).
#' @param org Optional organism label, such as `"human"`.
#' @param id_type Optional gene ID label, such as `"SYMBOL"` or `"ENTREZID"`.
#' @param sheet Excel sheet name or number, applied to each workbook.
#'   Defaults to the first sheet.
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
#'   A folder imports supported files at its top level. Multiple files
#'   are combined into one collection. Set IDs shared by different files
#'   receive a filename prefix.
#'
#'   Pass the result to `genekitr::genORA()` or `genekitr::genGSEA()`
#'   as `geneset`. Use the same ID format in the table, input genes and
#'   background or ranking. Store IDs with leading zeros as text.
#'
#' @return A list with the membership table `geneset`, label table
#'   `geneset_name`, `organism`, and `type`. The `annotation` attribute
#'   records any supplied organism and ID type.
#' @examples
#' members <- data.frame(
#'   id = c("interferon", "interferon", "cell_cycle"),
#'   gene = c("ISG15", "MX1", "CDK1")
#' )
#' sets <- readSets(members, org = "human", id_type = "SYMBOL")
#' sets$geneset
#' @md
#' @export
readSets <- function(data, org = NULL, id_type = NULL, sheet = NULL) {
  if (!is.null(org)) org <- custom_go_label(org, "org")
  if (!is.null(id_type)) id_type <- custom_go_label(id_type, "id_type")

  data <- if (is.data.frame(data)) {
    prepare_gene_set_table(data)
  } else {
    import_gene_set_tables(data, sheet)
  }

  ids <- unique(data$id)
  result <- list(geneset = unique(data[c("id", "gene")]),
                 geneset_name = data.frame(id = ids, name = ids),
                 organism = if (is.null(org)) "custom" else paste0(org, " (custom)"),
                 type = "custom")
  named <- !is.na(data$name) & nzchar(data$name)
  labels <- unique(data.frame(id = data$id[named], name = data$name[named]))
  if (anyDuplicated(labels$id)) {
    stop("Use one display name per set ID in the 'name' column.", call. = FALSE)
  }
  matched <- match(labels$id, result$geneset_name$id)
  result$geneset_name$name[matched] <- labels$name
  attr(result, "annotation") <- list(source = "custom", organism = org, id_type = id_type)
  result
}

#' @rdname readSets
#' @export
makeGeneSet <- readSets

prepare_gene_set_table <- function(data) {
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

  data.frame(id = data$id, gene = data$gene,
             name = if ("name" %in% columns) data[["name"]] else NA_character_)
}

import_gene_set_tables <- function(paths, sheet) {
  if (!is.character(paths) || !length(paths) || anyNA(paths) ||
      any(!nzchar(trimws(paths)))) {
    stop("Supply a data frame, a folder path or one or more file paths.", call. = FALSE)
  }
  paths <- path.expand(trimws(paths))
  if (length(paths) == 1L && dir.exists(paths)) {
    folder <- paths
    paths <- list.files(folder, pattern = "\\.(csv|tsv|txt|xls|xlsx|gmt(\\.gz)?)$",
                        ignore.case = TRUE, full.names = TRUE)
    paths <- paths[!dir.exists(paths) & !startsWith(basename(paths), "~$")]
    if (!length(paths)) stop("No supported files in folder: ", folder, call. = FALSE)
  }
  invalid <- !file.exists(paths) | dir.exists(paths)
  if (any(invalid)) stop("Expected a file at: ", paths[which(invalid)[1L]], call. = FALSE)
  paths <- paths[!duplicated(normalizePath(paths, mustWork = TRUE))]
  tables <- lapply(paths, function(path) {
    tryCatch(prepare_gene_set_table(read_gene_set_file(path, sheet)),
             error = function(e) stop(basename(path), ": ", conditionMessage(e), call. = FALSE))
  })

  ids <- lapply(tables, function(table) unique(table$id))
  all_ids <- unlist(ids, use.names = FALSE)
  if (anyDuplicated(all_ids)) {
    shared <- duplicated(all_ids) | duplicated(all_ids, fromLast = TRUE)
    stems <- tools::file_path_sans_ext(sub("\\.gz$", "", basename(paths), ignore.case = TRUE))
    filenames <- rep(stems, lengths(ids))
    assigned <- all_ids
    assigned[shared] <- paste(filenames[shared], all_ids[shared], sep = "::")
    priority <- c(which(!shared), which(shared))
    assigned[priority] <- make.unique(assigned[priority])
    assigned <- split(assigned, rep(seq_along(tables), lengths(ids)))
    for (i in seq_along(tables)) {
      tables[[i]]$id <- assigned[[i]][match(tables[[i]]$id, ids[[i]])]
    }
  }
  do.call(rbind, tables)
}

read_gene_set_file <- function(path, sheet) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "gmt") return(read_gmt_pairs(path, include_names = TRUE))
  if (endsWith(tolower(path), ".gmt.gz")) {
    connection <- gzfile(path, open = "rt")
    on.exit(close(connection))
    return(read_gmt_pairs(connection, include_names = TRUE))
  }
  if (ext %in% c("xls", "xlsx")) {
    if (!requireNamespace("readxl", quietly = TRUE)) {
      stop("Install 'readxl' to import Excel files.", call. = FALSE)
    }
    return(readxl::read_excel(path, sheet = sheet, col_types = "text",
                             .name_repair = "minimal"))
  }
  sep <- switch(ext, csv = ",", tsv = "\t", txt = "\t")
  if (is.null(sep)) {
    stop("Use a .csv, .tsv, .txt, .xls, .xlsx, .gmt or .gmt.gz file.", call. = FALSE)
  }
  bom <- readBin(path, "raw", 2L)
  encoding <- if (identical(bom, as.raw(c(0xff, 0xfe)))) "UTF-16LE" else
    if (identical(bom, as.raw(c(0xfe, 0xff)))) "UTF-16BE" else "UTF-8-BOM"
  utils::read.table(path, header = TRUE, sep = sep, quote = '"',
                    colClasses = "character", na.strings = NULL,
                    check.names = FALSE, comment.char = "",
                    fileEncoding = encoding)
}
