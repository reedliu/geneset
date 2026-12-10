\name{annotationCatalog}
\alias{annotationCatalog}
\title{Find gene-set collections by organism}
\usage{
annotationCatalog(org = NULL, source = NULL, data_dir = NULL, offline = FALSE)
}
\arguments{
\item{org}{Optional scientific name, common name or organism code.
Matching ignores case and accepts part of a name.}
\item{source}{Optional database name or vector of names.}
\item{data_dir}{Directory for the local catalog cache.}
\item{offline}{Use the locally cached catalog.}
}
\value{
A data frame with the database, organism, code, category, version and
gene ID type. Older catalogs may display \code{"Unknown"}.
The \code{catalog_date} attribute records the catalog date.
}
\description{
Find gene-set collections by organism.
}
\examples{
\dontrun{
annotationCatalog("human", source = c("go", "kegg"))
annotationCatalog("Arboribacterium acericorticis", source = "kegg")
}
}
