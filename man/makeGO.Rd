% Generated from R/makeGO.R
\name{makeGO}
\alias{makeGO}
\title{Make GO gene sets from your annotation file}
\usage{
makeGO(file, ont = c("bp", "cc", "mf"), output = NULL, org = "Custom organism")
}
\arguments{
\item{file}{Path to a gene-to-GO TSV, eggNOG-mapper annotations, or
InterProScan 5 TSV with GO terms. Gzip-compressed files are supported.
A gene-to-GO TSV uses \code{gene_id} and \code{go_id} columns.}
\item{ont}{GO ontology, one of \code{"bp"}, \code{"cc"}, or \code{"mf"}.}
\item{output}{Optional path to an RDS file. Reopen it with \code{readRDS()}.}
\item{org}{Optional organism label. Feature IDs are kept as supplied.}
}
\value{
A list with \code{geneset} and \code{geneset_name} tables ready for genekitr,
plus the organism and ontology. The \code{annotation} attribute records the
input file, its checksum, and the GO.db version.
}
\description{Make GO gene sets from your annotation file.}
\details{
Direct assignments are matched to IDs in the installed GO.db.
GO IDs outside that dictionary are recorded in the annotation metadata.
Use the same gene, transcript, or protein IDs in the annotation and the
experiment. Install GO.db and AnnotationDbi with BiocManager.
}
\examples{
\dontrun{
go <- makeGO("gene-to-go.tsv", output = "go-bp.rds")
}
}
