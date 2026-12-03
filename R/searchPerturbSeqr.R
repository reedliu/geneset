#' Search for perturbations with a similar or opposite expression response
#'
#' @param up,down Character vectors of up- and down-regulated human gene symbols.
#' @param direction Rank by `"mimic"` (same direction) or `"reverse"` (opposite direction).
#' @param n Maximum number of results to return, from 1 to 1000.
#' @return A data frame with the original signature label, library, number of
#'   overlapping genes, and adjusted p-value for the selected direction.
#' @details Sends the two gene-symbol lists to the live Perturb-Seqr service.
#'   Results reflect the current upstream library inventory. The signature
#'   label retains any experimental conditions supplied by the source library.
#' @md
#' @export
searchPerturbSeqr <- function(up, down, direction = c("mimic", "reverse"), n = 10L) {
  direction <- match.arg(direction)
  clean <- function(genes) {
    if (!is.character(genes)) stop("Supply gene symbols as character vectors.", call. = FALSE)
    unique(toupper(trimws(genes[!is.na(genes) & nzchar(trimws(genes))])))
  }
  up <- clean(up)
  down <- clean(down)
  if (!length(up) || !length(down) || length(intersect(up, down))) {
    stop("Supply non-empty up and down lists with no shared gene symbols.", call. = FALSE)
  }
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 1 || n > 1000 || n != trunc(n)) {
    stop("'n' must be a whole number from 1 to 1000.", call. = FALSE)
  }

  query <- "
    query($up: [String]!, $down: [String]!, $sort: String!, $n: Int!) {
      currentBackground {
        pairedEnrich(genesUp: $up, genesDown: $down, sortby: $sort,
                     first: $n, topN: 10000, pvalueLe: 0.05) {
          nodes {
            adjPvalueMimic adjPvalueReverse mimickerOverlap reverserOverlap
            geneSet { nodes { term library { name } } }
          }
        }
      }
    }"
  body <- jsonlite::toJSON(list(query = query, variables = list(
    up = as.list(up), down = as.list(down), sort = paste0("pvalue_", direction),
    n = as.integer(n)
  )), auto_unbox = TRUE)
  response <- RCurl::getURL(
    "https://perturbseqr.k8s.maayanlab.cloud/graphql", postfields = as.character(body),
    httpheader = c("Content-Type" = "application/json"),
    connecttimeout = 10L, timeout = 60L, failonerror = TRUE
  )
  result <- jsonlite::fromJSON(response, simplifyVector = FALSE)
  if (length(result$errors)) {
    stop("Perturb-Seqr: ", result$errors[[1L]]$message, call. = FALSE)
  }
  paired <- result$data$currentBackground$pairedEnrich
  if (is.null(paired)) stop("Perturb-Seqr returned no query result.", call. = FALSE)
  value <- if (direction == "mimic") "adjPvalueMimic" else "adjPvalueReverse"
  overlap <- if (direction == "mimic") "mimickerOverlap" else "reverserOverlap"
  nodes <- paired$nodes
  first_set <- function(node) node$geneSet$nodes[[1L]]
  rows <- data.frame(
    signature = vapply(nodes, function(node) sub(" (up|down)$", "", first_set(node)$term), ""),
    library = vapply(nodes, function(node) first_set(node)$library$name, ""),
    overlap = vapply(nodes, `[[`, numeric(1), overlap),
    padj = vapply(nodes, `[[`, numeric(1), value)
  )
  rows <- rows[!is.na(rows$padj) & rows$padj <= 0.05, , drop = FALSE]
  rownames(rows) <- NULL
  rows
}
