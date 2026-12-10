\name{supportedSpecies}
\alias{supportedSpecies}
\title{List species supported by a gene-set getter}
\usage{
supportedSpecies(getter, category = NULL, data_dir = NULL, offline = FALSE,
                 compact = FALSE)
}
\arguments{
\item{getter}{A getter such as \code{getKEGG}, or its name as a string.}
\item{category}{Optional catalog category, such as \code{"ko"} for KEGG.}
\item{data_dir}{Directory for the local catalog cache.}
\item{offline}{Use the locally cached catalog.}
\item{compact}{Return one row per organism code and combine its categories.}
}
\value{
A data frame of species, organism codes, categories, published versions
and gene ID types. The compact view lists the categories and ID types for
each species. Use the detailed view to see each category's version and ID type.
}
\description{
List species supported by a gene-set getter.
}
\examples{
\dontrun{
supportedSpecies(getKEGG, category = "ko")
supportedSpecies("getGO", compact = TRUE)
}
}
\seealso{\code{\link{annotationCatalog}}}
\keyword{internal}
