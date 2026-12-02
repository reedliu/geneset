#' Build protein complex sets from a Complex Portal export
#'
#' @param file Local Complex Portal ComplexTab TSV for one species.
#' @param org Organism name used to label the result.
#' @param version Optional Complex Portal release identifier.
#' @return A list with `geneset`, `geneset_name`, `organism`, and `type`.
#'   Use UniProt protein accessions as enrichment inputs. The `annotation`
#'   attribute records the release, taxonomy ID, available evidence codes,
#'   file checksum, and the number of excluded participant entries.
#' @details Uses the expanded participant list for nested complexes. Plain
#'   UniProt accessions are kept, including isoform suffixes. Other entities
#'   and ambiguous alternatives are excluded. Use the same identifiers for
#'   enrichment input and background.
#' @md
#' @export
buildComplexPortal <- function(file, org, version = NULL) {
  file <- path.expand(custom_go_label(file, "file"))
  org <- custom_go_label(org, "org")
  if (!is.null(version)) version <- custom_go_label(version, "version")
  table <- utils::read.delim(file, check.names = FALSE, quote = "", comment.char = "",
                             colClasses = "character", na.strings = NULL, fill = FALSE)
  fields <- c("#Complex ac", "Recommended name", "Taxonomy identifier",
              "Expanded participant list", "Evidence Code")
  if (!nrow(table) || !all(fields %in% names(table)) ||
      any(!grepl("^CPX-[0-9]+$", table[[fields[1L]]])) ||
      anyDuplicated(table[[fields[1L]]]) || any(!nzchar(table[[fields[2L]]])) ||
      length(unique(table[[fields[3L]]])) != 1L ||
      !grepl("^[0-9]+$", table[[fields[3L]]][1L])) {
    stop("Invalid single-species ComplexTab export.", call. = FALSE)
  }

  entries <- strsplit(table[[fields[4L]]], "|", fixed = TRUE)
  proteins <- sub("\\([^()]*\\)$", "", unlist(entries, use.names = FALSE))
  complexes <- rep.int(table[[fields[1L]]], lengths(entries))
  # UniProt's six- and ten-character accession patterns with optional isoform.
  uniprot <- "^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})(-[0-9]+)?$"
  keep <- grepl(uniprot, proteins)
  if (!any(keep)) stop("No UniProt protein accessions in this ComplexTab export.", call. = FALSE)
  pairs <- unique(data.frame(id = complexes[keep], gene = proteins[keep]))
  records <- table[table[[fields[1L]]] %in% pairs$id, , drop = FALSE]
  names <- data.frame(id = records[[fields[1L]]], name = records[[fields[2L]]])
  evidence <- data.frame(id = records[[fields[1L]]], code = records[[fields[5L]]])
  hash <- annotation_sha256(file)
  structure(list(geneset = pairs, geneset_name = names, organism = paste0(org, " (Complex Portal)"),
                 type = "complexportal", evidence = evidence),
            annotation = list(source = "complexportal", date = NA_character_,
                              version = if (is.null(version)) substr(hash, 1L, 12L) else version,
                              id_type = "UNIPROT", organism = org, taxon = table[[fields[3L]]][1L],
                              sha256 = hash, excluded_participants = sum(!keep)))
}
