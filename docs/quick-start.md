geneset Quick Start
================

- [Retrieve gene sets](#retrieve-gene-sets)
- [Review the annotation version](#review-the-annotation-version)
- [Run enrichment](#run-enrichment)

[geneset home](https://reedliu.github.io/geneset/) · [Function
reference](https://reedliu.github.io/geneset/reference.html)

## Retrieve gene sets

Install the current GitHub version and retrieve human WikiPathways sets.

``` r
remotes::install_github("reedliu/geneset")
library(geneset)

sets <- getWiki("human")
head(sets$geneset, 3)
head(sets$geneset_name, 3)
```

The first table associates pathway IDs with genes. The second supplies
the pathway names. For human WikiPathways, match your input and
background to NCBI Gene identifiers.

## Review the annotation version

``` r
versions <- annotationVersions("wikipathway")
head(versions, 3)

release <- attr(sets, "annotation")
release_id <- paste(release$date, release$version, sep = "-")
same_sets <- getWiki("human", version = release_id)
```

Save the release ID alongside the analysis. For an archived MSigDB
collection, find its ID with `annotationVersions("msigdb_archive")`.

## Run enrichment

Use the returned gene sets with genekitr. The worked example follows a
differential expression table through ORA and GSEA, including the
experimental background for ORA and a signed ranking for GSEA. [Pathway
enrichment
walkthrough](https://reedliu.github.io/geneset/pathway-enrichment.html)
