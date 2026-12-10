\name{annotationCatalog}
\alias{annotationCatalog}
\title{Find gene-set collections, versions and Enrichr libraries}
\usage{
annotationCatalog(
  org = NULL,
  source = NULL,
  data_dir = NULL,
  offline = FALSE,
  show = c("collections", "versions", "libraries"),
  category = NULL,
  compact = FALSE,
  library = NULL,
  search = NULL
)
}
\arguments{
\item{org}{Scientific name, common name or organism code. Omit for all
species in the collection view. Enrichr and KEGG version queries default to
human when an organism is needed.}
\item{source}{Database name. The collection view accepts a vector of names.
Version queries use one source (GO by default). The library view uses Enrichr.}
\item{data_dir}{Directory for the local catalog cache.}
\item{offline}{Use locally available metadata.}
\item{show}{Choose \code{"collections"}, \code{"versions"} or \code{"libraries"}.}
\item{category}{Filter collections by category. For version queries, use this
argument with KEGG to find releases for the chosen organism and category.}
\item{compact}{In the collection view, combine categories and ID types into
one row per organism and code.}
\item{library}{Library name for an Enrichr version query.}
\item{search}{Case-insensitive regular expression for filtering Enrichr
library names when \code{show = "libraries"}.}
}
\value{
A data frame. The collection view includes the database, organism, code,
category, version and gene ID type. The \code{catalog_date} attribute records
the catalog date. Use the detailed view to see each category's version and ID
type. In the version view, pass an \code{id} to the getter's \code{version}
argument. In the library view, pass a \code{library} name to
\code{getEnrichrdb()}.
}
\description{
Find gene-set collections by species, list releases for reproducible analysis
and search Enrichr library names.
}
\examples{
\dontrun{
annotationCatalog("human", source = c("go", "kegg"))
annotationCatalog(source = "go", compact = TRUE)
annotationCatalog("human", source = "kegg", show = "versions", category = "ko")
annotationCatalog("human", show = "libraries", search = "ChEA")
}
}
