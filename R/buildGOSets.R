#' Build GO gene sets from gene-to-GO annotations
#'
#' @param file Path to a gene-to-GO TSV, eggNOG-mapper annotations, or
#'   InterProScan 5 TSV with GO terms. Gzip-compressed files are supported.
#'   A gene-to-GO TSV uses `gene_id` and `go_id` columns.
#' @param ont GO ontology, one of `"bp"`, `"cc"`, or `"mf"`.
#' @param output Optional path to an RDS file. Reopen it with [readRDS()].
#' @param org Optional organism label. Feature IDs are kept as supplied.
#' @return A list with `geneset` and `geneset_name` tables ready for
#'   genekitr, plus the organism and ontology. The `annotation` attribute
#'   records the input file, its checksum, and the GO.db version.
#' @details Direct assignments are matched to IDs in the installed GO.db.
#'   GO IDs outside that dictionary are recorded in the annotation metadata.
#'   Use the same gene, transcript, or protein IDs in the annotation and
#'   the experiment. Install GO.db and AnnotationDbi with BiocManager.
#' @export
#' @examples
#' \dontrun{
#' go <- buildGOSets("gene-to-go.tsv", output = "go-bp.rds")
#' }
buildGOSets <- function(file, ont = c("bp", "cc", "mf"), output = NULL, org = "Custom organism") {
  ont <- match.arg(ont)
  file <- path.expand(custom_go_label(file, "file"))
  org <- custom_go_label(org, "org")
  if (!file.exists(file) || dir.exists(file)) {
    stop("Cannot open GO annotation file: ", file, call. = FALSE)
  }
  if (!requireNamespace("GO.db", quietly = TRUE) ||
      !requireNamespace("AnnotationDbi", quietly = TRUE)) {
    stop('Install GO.db and AnnotationDbi with BiocManager::install(c("GO.db", "AnnotationDbi")).',
         call. = FALSE)
  }

  annotation <- read_go_assignments(file)
  go_ids <- regmatches(annotation$go, gregexpr("GO:[0-9]{7}(?![0-9])", annotation$go, perl = TRUE))
  pairs <- unique(data.frame(id = unlist(go_ids, use.names = FALSE),
                             gene = rep.int(annotation$gene, lengths(go_ids))))
  pairs <- pairs[!is.na(pairs$gene) & nzchar(pairs$gene) & pairs$gene != "-", , drop = FALSE]
  if (!nrow(pairs)) stop("The file contains no gene-to-GO assignments.", call. = FALSE)

  dictionary <- AnnotationDbi::toTable(GO.db::GOTERM)
  positions <- match(pairs$id, dictionary$go_id)
  ontology <- dictionary$Ontology[positions]
  geneset <- pairs[which(ontology == toupper(ont)), , drop = FALSE]
  if (!nrow(geneset)) {
    stop("No ", toupper(ont), " assignments match the installed GO.db.", call. = FALSE)
  }

  ids <- unique(geneset$id)
  tables <- list(geneset = geneset,
                 geneset_name = data.frame(id = ids, name = dictionary$Term[match(ids, dictionary$go_id)]))
  metadata <- list(source = basename(file), organism = org, ontology = ont,
                   sha256 = annotation_sha256(file),
                   go_db_version = as.character(utils::packageVersion("GO.db")),
                   unmapped_go = sort(unique(pairs$id[is.na(positions)])))
  result <- custom_go_result(tables, ont, metadata)

  if (!is.null(output)) {
    output <- path.expand(custom_go_label(output, "output"))
    if (identical(normalizePath(file), normalizePath(output, mustWork = FALSE))) {
      stop("Choose a different path for the output RDS.", call. = FALSE)
    }
    staged <- tempfile(tmpdir = dirname(output))
    on.exit(unlink(staged), add = TRUE)
    saveRDS(result, staged)
    if (!file.rename(staged, output)) stop("Could not save ", output, ".", call. = FALSE)
  }
  result
}

#' @rdname buildGOSets
#' @export
makeGO <- buildGOSets

read_go_assignments <- function(file) {
  if (grepl("[.]emapper[.]annotations([.]gz)?$", file, ignore.case = TRUE)) {
    lines <- readLines(file, warn = FALSE)
    header <- grep("^#?query\\t", lines, value = TRUE)[1L]
    if (is.na(header)) stop("The eggNOG file needs a query and GOs header.", call. = FALSE)
    records <- lines[!startsWith(lines, "#") & lines != header]
    annotation <- utils::read.delim(text = c(sub("^#", "", header), records),
                                    quote = "", colClasses = "character")
    gene_column <- "query"
    go_column <- "GOs"
  } else {
    first_line <- readLines(file, n = 1L, warn = FALSE)
    if (!length(first_line)) stop("The GO annotation file is empty.", call. = FALSE)
    first <- strsplit(first_line, "\t", fixed = TRUE)[[1L]]
    if (length(first) >= 13L && grepl("^[[:xdigit:]]{32}$", first[2L])) {
      annotation <- utils::read.delim(file, header = FALSE, quote = "", comment.char = "",
                                      colClasses = "character", col.names = paste0("V", seq_len(15L)))
      gene_column <- "V1"
      go_column <- "V14"
    } else {
      annotation <- utils::read.delim(file, quote = "", colClasses = "character")
      gene_column <- intersect(c("gene_id", "GID", "gene"), names(annotation))[1L]
      go_column <- intersect(c("go_id", "GO", "GOs"), names(annotation))[1L]
    }
  }
  if (anyNA(c(gene_column, go_column)) || !all(c(gene_column, go_column) %in% names(annotation))) {
    stop("Use a TSV with gene_id and go_id columns, eggNOG annotations, or InterProScan TSV.",
         call. = FALSE)
  }
  data.frame(gene = trimws(annotation[[gene_column]]), go = annotation[[go_column]])
}
