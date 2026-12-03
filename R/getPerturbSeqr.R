#' Get Perturb-Seqr drug response gene sets
#'
#' @param compound Optional compound names, matched exactly without regard to case.
#' @param version Snapshot ID from [annotationVersions()] or `"latest"`.
#' @param data_dir Data cache location.
#' @param download.method Download method passed to [utils::download.file()].
#' @param offline Read the verified local snapshot without accessing the network.
#' @return A gene-set object with human gene symbols and a `signatures` table
#'   with the compound, direction and experimental conditions.
#' @details The current collection is Ginkgo reFRAME (human THP-1 cells).
#'   Each up- or down-regulated set can be used in
#'   `genekitr::genORA()` or `genekitr::genGSEA()` with gene symbols. Use
#'   [perturbSet()] with a single gene set or [perturbDE()] with a full
#'   differential expression table.
#' @md
#' @export
getPerturbSeqr <- function(compound = NULL, version = NULL, data_dir = NULL,
                          download.method = NULL, offline = FALSE) {
  paths <- c(geneset = "Homo_sapiens_geneset.fst",
             geneset_name = "Homo_sapiens_geneset_name.fst")
  sets <- versioned_gene_sets("perturbseqr", paths, data_dir, download.method, version,
                             offline = offline)
  if (is.null(sets)) stop("No published or cached Perturb-Seqr snapshot.", call. = FALSE)

  ids <- sets$geneset_name$id
  conditions <- strsplit(sub(" (up|down)$", "", ids), "::", fixed = TRUE)
  field <- function(i) vapply(conditions, `[[`, character(1), i)
  signatures <- data.frame(id = ids, compound = field(1L), cell_line = field(2L),
                           time = field(4L), dose = field(5L),
                           direction = sub(".* ", "", ids))
  if (!is.null(compound)) {
    signatures <- signatures[tolower(signatures$compound) %in% tolower(compound), , drop = FALSE]
    if (!nrow(signatures)) stop("No matching compound in the Perturb-Seqr snapshot.", call. = FALSE)
    sets$geneset <- sets$geneset[sets$geneset$id %in% signatures$id, , drop = FALSE]
    sets$geneset_name <- sets$geneset_name[sets$geneset_name$id %in% signatures$id, , drop = FALSE]
  }
  rownames(signatures) <- NULL
  sets$signatures <- signatures
  sets$organism <- "human (Perturb-Seqr)"
  sets$type <- "perturbseqr"
  info <- attr(sets, "annotation")
  info$id_type <- "SYMBOL"
  attr(sets, "annotation") <- info
  if (isTRUE(getOption("geneset.annotation_message", TRUE))) {
    message("geneset Perturb-Seqr annotation ", annotation_release_id(info),
            " (Ginkgo reFRAME ", info$upstream$version, ")")
  }
  invisible(sets)
}
