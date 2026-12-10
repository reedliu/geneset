\name{supportedSpecies}
\alias{supportedSpecies}
\title{List species supported by a gene-set getter}
\usage{
supportedSpecies(getter, category = NULL, data_dir = NULL, offline = FALSE)
}
\arguments{
\item{getter}{A getter such as \code{getKEGG}, or its name as a string.}
\item{category}{Optional catalog category, such as \code{"ko"} for KEGG.}
\item{data_dir}{Directory for the local catalog cache.}
\item{offline}{Use the locally cached catalog.}
}
\value{
A data frame of species, organism codes, categories and published versions.
}
\description{
List species supported by a gene-set getter.
}
\examples{
\dontrun{
supportedSpecies(getKEGG, category = "ko")
supportedSpecies("getWiki")
}
}
