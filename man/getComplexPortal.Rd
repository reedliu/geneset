\name{getComplexPortal}
\alias{getComplexPortal}
\title{Get curated protein complexes from Complex Portal}
\usage{
getComplexPortal(org = "human", version = NULL, data_dir = NULL, offline = FALSE)
}
\arguments{
\item{org}{Common name, scientific name or NCBI taxonomy ID.}
\item{version}{Release ID from \code{findSets(source = "complexportal", show = "versions")}
or \code{"latest"}.}
\item{data_dir}{Data cache location.}
\item{offline}{Read a verified local release without accessing the network.}
}
\description{Load curated protein complex memberships and evidence codes.}
\value{
A list of complex-member pairs (\code{geneset}), complex names
(\code{geneset_name}) and evidence codes (\code{evidence}). Members use
UniProt accessions. The \code{annotation} attribute records the release and taxon.
}
\examples{
\dontrun{
sets <- getComplexPortal("human")
subset(sets$geneset, id == "CPX-4526")
}
}
