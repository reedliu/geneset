#' Build GO gene sets for a custom organism
#'
#' Convert existing gene-to-GO annotations into the same two-table format as
#' [getGO()]. Each ontology can be passed directly to `genekitr::genORA()`
#' or `genekitr::genGSEA()` using the IDs supplied in the annotation.
#'
#' @param annotation A data frame or the path to a tab-separated file. Supports
#'   eggNOG-mapper `.emapper.annotations` and InterProScan 5 or 6 TSV output
#'   generated with `--goterms`, including gzip-compressed files. In a custom
#'   table, GO IDs can appear in separate rows or be separated by commas,
#'   semicolons, vertical bars or whitespace.
#' @param org Organism name used to label the result.
#' @param output_dir Optional path to a new directory for a versioned GO bundle
#'   with FST tables and a checksum manifest. Use [getGO()] with
#'   `annotation_dir` to read it later.
#' @param gene_col Name of the gene ID column. By default looks for
#'   `gene_id`, `gene`, `GID`, `query` or `query_name`.
#' @param go_col Name of the GO column. By default looks for `go_id`, `GO`,
#'   `GOs` or `GOID`.
#' @param id_type Optional label for the gene ID system, such as `"locus_tag"`
#'   or `"transcript_id"`. Keep IDs in character columns to retain leading zeros.
#' @param source Optional label for the annotation source or release. Defaults
#'   to `"InterProScan"` when an InterProScan TSV is detected.
#' @param propagate Include GO ancestor terms from the installed Bioconductor
#'   package `GO.db`. Use `FALSE` to keep the supplied terms only.
#' @param interpro2go Optional path to a local InterPro2GO mapping file from
#'   the Gene Ontology Consortium. If an InterProScan TSV contains no GO terms,
#'   map its InterPro accessions with this file.
#'
#' @return A named list with elements `bp`, `cc` and `mf` for the ontologies
#'   represented in the input. Each contains `geneset`, `geneset_name`,
#'   `organism` and `type` as in [getGO()]. The `annotation` attribute
#'   records the original organism, annotation source, GO.db version and date,
#'   and a content version. The `unmapped_go` attribute lists GO IDs absent
#'   from the installed GO.db. It is available on each ontology result and
#'   is restored when the corresponding bundle is loaded with [getGO()].
#'   The `coverage` attribute reports annotation counts across the input,
#'   including records without GO terms and IDs linked only to unknown terms.
#' @details
#' Install the Bioconductor packages `GO.db` and `AnnotationDbi` to build
#' new sets. This function starts from functional annotations. For organisms
#' with only sequence data, first produce functional annotations with a tool
#' such as InterProScan or eggNOG-mapper. InterProScan uses the sequence IDs
#' from the input FASTA. Use the same ID system in the annotation, enrichment
#' input and background. The organism label in the enrichment object carries
#' a custom GO suffix so genekitr preserves the supplied IDs.
#' @md
#' @export
#' @examples
#' if (requireNamespace("GO.db", quietly = TRUE) &&
#'     requireNamespace("AnnotationDbi", quietly = TRUE)) {
#'   mapping <- data.frame(
#'     gene_id = c("gene_001", "gene_002"),
#'     go_id = c("GO:0004672,GO:0006468", "GO:0004672")
#'   )
#'   sets <- buildGO(mapping, org = "Example species")
#'   head(sets$mf$geneset)
#' }
buildGO <- function(annotation, org, output_dir = NULL, gene_col = NULL,
                    go_col = NULL, id_type = NULL, source = NULL, propagate = TRUE,
                    interpro2go = NULL) {
  org <- custom_go_label(org, "org")
  if (!is.null(id_type)) id_type <- custom_go_label(id_type, "id_type")
  if (!is.null(source)) source <- custom_go_label(source, "source")
  if (!is.logical(propagate) || length(propagate) != 1L || is.na(propagate)) {
    stop("'propagate' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(output_dir)) {
    output_dir <- path.expand(custom_go_label(output_dir, "output_dir"))
    if (file.exists(output_dir)) {
      stop("'output_dir' must be a new path: ", output_dir, call. = FALSE)
    }
  }
  if (!requireNamespace("GO.db", quietly = TRUE) ||
      !requireNamespace("AnnotationDbi", quietly = TRUE)) {
    stop("Install GO.db and AnnotationDbi with BiocManager::install() to build GO sets.",
         call. = FALSE)
  }

  annotation <- read_custom_go_input(annotation, interpro2go)
  if (is.null(source)) source <- attr(annotation, "annotation_source", exact = TRUE)
  gene_col <- custom_go_column(annotation, gene_col, c("gene_id", "gene", "GID", "query", "query_name"), "gene_col")
  go_col <- custom_go_column(annotation, go_col, c("go_id", "GO", "GOs", "GOID"), "go_col")
  if (identical(gene_col, go_col)) {
    stop("Select different columns for gene IDs and GO IDs.", call. = FALSE)
  }
  genes <- trimws(as.character(annotation[[gene_col]]))
  raw_go <- as.character(annotation[[go_col]])
  raw_go[is.na(raw_go)] <- ""
  tokens <- strsplit(raw_go, "[,;|[:space:]]+")
  pairs <- unique(data.frame(id = toupper(unlist(tokens, use.names = FALSE)),
                             gene = rep.int(genes, lengths(tokens))))
  pairs <- pairs[!is.na(pairs$gene) & nzchar(pairs$gene) & pairs$gene != "-" &
                   !pairs$id %in% c("", "-", "NA"), , drop = FALSE]
  if (nrow(pairs) == 0L) {
    stop("The input contains no gene-to-GO assignments.", call. = FALSE)
  }
  input_ids <- unique(pairs$id)

  dictionary <- AnnotationDbi::toTable(GO.db::GOTERM)
  terms <- unique(data.frame(id = dictionary[[1L]], name = dictionary$Term,
                             ontology = tolower(dictionary$Ontology)))
  secondary <- dictionary$Secondary
  aliases <- !is.na(secondary) & grepl("^GO:[0-9]{7}$", secondary)
  canonical <- match(pairs$id, terms$id)
  replace <- is.na(canonical)
  pairs$id[replace] <- dictionary[[1L]][which(aliases)[match(pairs$id[replace], secondary[aliases])]]
  positions <- match(pairs$id, terms$id)
  # Keep original identifiers in the diagnostic, including retired IDs.
  known <- c(terms$id, secondary[aliases])
  unmapped <- sort(setdiff(input_ids, known), method = "radix")
  if (all(is.na(positions))) {
    stop("No supplied GO terms could be matched in the installed GO.db.", call. = FALSE)
  }
  if (length(unmapped)) {
    warning(sprintf("Skipped %d unrecognized GO IDs. Examples: %s",
                    length(unmapped), paste(utils::head(unmapped, 5L), collapse = ", ")),
            call. = FALSE)
  }

  by_ontology <- split(pairs[!is.na(positions), , drop = FALSE],
                       terms$ontology[positions[!is.na(positions)]])
  input_genes <- unique(genes[!is.na(genes) & nzchar(genes) & genes != "-"])
  with_terms <- unique(pairs$gene)
  matched_genes <- unique(pairs$gene[!is.na(positions)])
  coverage <- list(input = length(input_genes), annotated = length(matched_genes),
                   no_go = length(setdiff(input_genes, with_terms)),
                   unrecognized_only = length(setdiff(with_terms, matched_genes)),
                   by_ontology = lapply(by_ontology, function(x) length(unique(x$gene))))
  ontologies <- intersect(c("bp", "cc", "mf"), names(by_ontology))
  ancestors <- list(bp = GO.db::GOBPANCESTOR, cc = GO.db::GOCCANCESTOR,
                    mf = GO.db::GOMFANCESTOR)
  tables <- stats::setNames(lapply(ontologies, function(ont) {
    go <- by_ontology[[ont]]
    vocabulary <- terms[terms$ontology == ont, , drop = FALSE]
    if (propagate) {
      direct <- unique(go$id)
      # GO.db includes the graph root marker "all".
      parents <- as.list(ancestors[[ont]][direct])
      expanded <- Map(function(term, parent) c(term, parent[!is.na(parent) & parent != "all"]),
                      direct, parents[direct])
      expanded <- expanded[match(go$id, direct)]
      go <- data.frame(id = unlist(expanded, use.names = FALSE),
                       gene = rep.int(go$gene, lengths(expanded)))
    }
    go <- unique(go)
    go <- go[order(go$id, go$gene, method = "radix"), , drop = FALSE]
    rownames(go) <- NULL
    ids <- unique(go$id)
    labels <- vocabulary$name[match(ids, vocabulary$id)]
    list(geneset = go,
         geneset_name = data.frame(id = ids, name = labels))
  }), ontologies)

  db_metadata <- AnnotationDbi::metadata(GO.db::GO.db)
  metadata <- list(
    organism = org, id_type = id_type, annotation_source = source, propagate = propagate,
    go_db_version = as.character(utils::packageVersion("GO.db")),
    go_date = db_metadata$value[match("GOSOURCEDATE", db_metadata$name)]
  )
  mapping <- attr(annotation, "interpro2go", exact = TRUE)
  if (!is.null(mapping)) metadata$interpro2go <- mapping
  metadata$version <- substr(digest::digest(list(tables, metadata), algo = "sha256"), 1L, 12L)
  metadata$date <- format(Sys.Date(), "%Y-%m-%d")
  metadata$source <- "custom_go"
  if (!is.null(output_dir)) write_custom_go_bundle(tables, metadata, unmapped, coverage, output_dir)
  result <- stats::setNames(lapply(ontologies, function(ont) {
    custom_go_result(tables[[ont]], ont, metadata, unmapped, coverage)
  }), ontologies)
  attr(result, "annotation") <- metadata
  attr(result, "unmapped_go") <- unmapped
  attr(result, "coverage") <- coverage
  invisible(result)
}

custom_go_label <- function(value, argument) {
  if (!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(trimws(value))) {
    stop("'", argument, "' must be a non-empty character string.", call. = FALSE)
  }
  trimws(value)
}

read_custom_go_lines <- function(path, argument) {
  path <- path.expand(custom_go_label(path, argument))
  if (!file.exists(path) || dir.exists(path)) {
    stop("File for '", argument, "' does not exist: ", path, call. = FALSE)
  }
  handle <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(handle))
  readLines(handle, warn = FALSE, encoding = "UTF-8")
}

read_custom_go_input <- function(input, interpro2go) {
  if (is.data.frame(input)) {
    if (!is.null(interpro2go)) {
      stop("'interpro2go' requires an InterProScan TSV file.", call. = FALSE)
    }
    return(input)
  }
  lines <- read_custom_go_lines(input, "annotation")
  if (length(lines)) lines[1L] <- sub("^\uFEFF", "", lines[1L])
  lines <- lines[nzchar(trimws(lines)) & (!startsWith(lines, "#") |
                   grepl("^#(query|query_name)\t", lines))]
  if (!length(lines)) stop("The annotation file has no data.", call. = FALSE)
  lines[1L] <- sub("^#", "", lines[1L])
  fields <- strsplit(lines[1L], "\t", fixed = TRUE)[[1L]]
  if (length(fields) >= 11L && grepl("^[a-fA-F0-9]{32}$", fields[2L]) &&
      grepl("^[0-9]+$", fields[3L])) {
    return(read_interproscan_go(lines, interpro2go))
  }
  if (!is.null(interpro2go)) {
    stop("'interpro2go' requires an InterProScan TSV file.", call. = FALSE)
  }
  utils::read.delim(text = lines, colClasses = "character", quote = "",
                   comment.char = "", check.names = FALSE, na.strings = NULL, fill = FALSE)
}

read_interproscan_go <- function(lines, interpro2go) {
  rows <- strsplit(lines, "\t", fixed = TRUE)
  genes <- vapply(rows, `[[`, character(1), 1L)
  go <- vapply(rows, function(fields) {
    if (length(fields) < 14L) return("")
    # The GO column may contain source labels such as (InterPro,PANTHER).
    trimws(gsub("\\([^)]*\\)", "", fields[14L]))
  }, character(1))
  has_go <- grepl("(^|\\|)GO:[0-9]{7}(\\||$)", go)
  if (!any(has_go)) {
    if (is.null(interpro2go)) {
      stop(paste("No GO terms in the InterProScan TSV. Enable GO terms (--goterms)",
                 "or provide a local mapping file with 'interpro2go'."),
           call. = FALSE)
    }
    entries <- vapply(rows, function(fields) {
      if (length(fields) >= 12L) fields[12L] else ""
    }, character(1))
    return(map_interproscan_go(genes, entries, interpro2go))
  }
  # A TSV exported with pathways alone may have pathway IDs in column 14.
  go[!has_go] <- ""
  result <- data.frame(gene_id = genes, go_id = go)
  attr(result, "annotation_source") <- "InterProScan"
  result
}

map_interproscan_go <- function(genes, entries, path) {
  path <- path.expand(custom_go_label(path, "interpro2go"))
  lines <- read_custom_go_lines(path, "interpro2go")
  version <- sub("^!version date:[[:space:]]*", "", grep("^!version date:", lines, value = TRUE))
  records <- lines[nzchar(trimws(lines)) & !startsWith(lines, "!")]
  matches <- regmatches(records, regexec(
    "^InterPro:(IPR[0-9]+)[[:space:]].*;[[:space:]]*(GO:[0-9]{7})[[:space:]]*$", records
  ))
  if (!length(matches) || any(lengths(matches) != 3L)) {
    stop("Invalid InterPro2GO mapping file.", call. = FALSE)
  }
  by_entry <- split(vapply(matches, `[[`, character(1), 3L),
                    vapply(matches, `[[`, character(1), 2L))
  keep <- entries %in% names(by_entry)
  hits <- unique(data.frame(gene_id = genes[keep], entry = entries[keep]))
  if (!nrow(hits)) {
    stop("No InterProScan accessions matched the supplied InterPro2GO file.", call. = FALSE)
  }
  terms <- by_entry[hits$entry]
  result <- data.frame(gene_id = rep.int(hits$gene_id, lengths(terms)),
                       go_id = unlist(terms, use.names = FALSE))
  attr(result, "annotation_source") <- "InterProScan + InterPro2GO"
  attr(result, "interpro2go") <- list(version = version[1L], sha256 = annotation_sha256(path))
  result
}

custom_go_column <- function(input, specified, defaults, argument) {
  if (!is.null(specified)) specified <- custom_go_label(specified, argument)
  columns <- sub("^#", "", names(input))
  candidates <- if (is.null(specified)) intersect(defaults, columns) else specified
  column <- match(candidates[1L], columns)
  if (!length(column) || is.na(column) || sum(columns == columns[column]) > 1L) {
    stop("Select an existing, unambiguous column with '", argument, "'.", call. = FALSE)
  }
  column
}

custom_go_result <- function(tables, ont, metadata, unmapped, coverage = NULL) {
  tables$organism <- paste0(metadata$organism, " (custom GO)")
  tables$type <- ont
  attr(tables, "annotation") <- metadata
  attr(tables, "unmapped_go") <- unmapped
  attr(tables, "coverage") <- coverage
  tables
}

custom_go_stem <- function(org, ont) {
  label <- gsub("[^a-zA-Z0-9]+", "_", org)
  label <- tolower(gsub("^_+|_+$", "", label))
  if (!nzchar(label)) label <- "organism"
  paste0(ont, "/", substr(label, 1L, 80L), "_", ont)
}

write_custom_go_bundle <- function(tables, metadata, unmapped, coverage, output_dir) {
  parent <- dirname(output_dir)
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  staging <- tempfile(".geneset-go-", tmpdir = parent)
  if (!dir.create(staging)) stop("Could not create a GO bundle in ", parent, call. = FALSE)
  on.exit(unlink(staging, recursive = TRUE))
  root <- file.path(staging, "releases", annotation_release_id(metadata))
  checksums <- list()
  for (ont in names(tables)) {
    stem <- custom_go_stem(metadata$organism, ont)
    for (part in names(tables[[ont]])) {
      path <- paste0(stem, "_", part, ".fst")
      dest <- file.path(root, path)
      dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
      fst::write.fst(tables[[ont]][[part]], dest)
      checksums[[path]] <- annotation_sha256(dest)
    }
  }
  index <- c(list(schema_version = 1L, files = checksums, unmapped_go = as.list(unmapped),
                  coverage = coverage), metadata)
  jsonlite::write_json(index, file.path(staging, "manifest.json"), auto_unbox = TRUE,
                       null = "null", pretty = TRUE)
  if (file.exists(output_dir) || !file.rename(staging, output_dir)) {
    stop("Could not save the GO bundle at ", output_dir, call. = FALSE)
  }
}

read_custom_go_bundle <- function(annotation_dir, ont, org, version) {
  annotation_dir <- path.expand(custom_go_label(annotation_dir, "annotation_dir"))
  manifest <- file.path(annotation_dir, "manifest.json")
  if (!file.exists(manifest)) stop("No custom GO manifest at ", manifest, call. = FALSE)
  index <- parse_annotation_index(
    paste(readLines(manifest, warn = FALSE, encoding = "UTF-8"), collapse = "\n"), "custom_go"
  )
  organism <- custom_go_label(index$organism, "manifest organism")
  if (!is.null(org) && !identical(tolower(custom_go_label(org, "org")), tolower(organism))) {
    stop("This GO bundle is for ", organism, ".", call. = FALSE)
  }
  release <- annotation_release_id(index)
  if (!is.null(version) && !identical(version, "latest") && !identical(version, release)) {
    stop("This GO bundle contains version ", release, ".", call. = FALSE)
  }
  parts <- c("geneset", "geneset_name")
  paths <- stats::setNames(paste0(custom_go_stem(organism, ont), "_", parts, ".fst"), parts)
  tables <- read_annotation_release(index, paths, base_url = NULL, cache_dir = annotation_dir,
                                     method = NULL, download = FALSE)
  if (is.null(tables)) stop("No ", toupper(ont), " annotations in this GO bundle.", call. = FALSE)
  metadata <- index[setdiff(names(index), c("schema_version", "files", "unmapped_go", "coverage"))]
  if (isTRUE(getOption("geneset.annotation_message", TRUE))) {
    message("geneset custom GO annotation ", release, " for ", organism)
  }
  custom_go_result(tables, ont, metadata, as.character(unlist(index$unmapped_go, use.names = FALSE)),
                   index$coverage)
}
